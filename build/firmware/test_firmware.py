"""Tests for the acquisition firmware (host side). Run: python build/firmware/test_firmware.py   -> prints PASS/FAIL per check, writes test_firmware.json.
The C streamer cannot be tested here (no Pi); everything it feeds is tested through the simulated ADC (same code -> pA conversion, same detector, same record format)."""
import json, sys, tempfile, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "analysis"))
import sinc5, acquire
from detect import OnlineEventDetector, detect_offline
from simbackend import SimConfig, SimSession

R = []


def chk(name, cond, detail=""):
    R.append(dict(name=name, ok=bool(cond), detail=str(detail)))
    print(("PASS " if cond else "FAIL ") + name + (f"  [{detail}]" if detail else ""), flush=True)


def main():
    # 1. true filter response vs the datasheet's Table 12
    t12 = {1: 6106.0, 2: 4807.0, 4: 3003.0, 8: 1615.0}
    for na, ds in t12.items():
        f3 = sinc5.minus3dB(na)
        chk(f"sinc5 -3 dB, Num_Ave {na}, within 0.5 % of datasheet Table 12 ({ds:g} Hz)", abs(f3 / ds - 1) < 0.005, f"{f3:.1f} Hz")
    f = np.array([100, 1000, 3000, 6106, 10000, 15000, 24000.0])
    err = float(np.max(np.abs(sinc5.fir_response(16, f) - sinc5.response(f))))
    chk("time-domain FIR (osr 16) equals Eq. 2 to 0.003 absolute below 24 kHz", err < 0.003, f"max diff {err:.4f}")
    # 2. code -> pA conversion round trip, and DC coupling of the chain
    cal = acquire.CAL_DEFAULT
    cur = np.array([-900.0, -0.5, 0.0, 0.5, 100.0, 900.0, 4000.0])
    v = cur * 1e-12 * cal["Rf_ohm"] / cal["divider"]
    code = np.rint(v / ((4 * cal["vref"] / cal["pga"]) / 2 ** 24))
    back = acquire.code_to_pA(code, cal)
    chk("ADC code -> pA round trip within one LSB of current", float(np.max(np.abs(back - cur))) < 0.7 * cal["divider"] * ((4 * 2.5) / 2 ** 24) / cal["Rf_ohm"] * 1e12 + 1e-9,
        f"max err {np.max(np.abs(back - cur)):.4f} pA; LSB = {cal['divider'] * (10 / 2 ** 24) / cal['Rf_ohm'] * 1e12:.3f} pA")
    held = 150e-3
    ac20, ac1 = float(np.exp(-2 * np.pi * 20 * held)), float(np.exp(-2 * np.pi * 1 * held))
    chk("AC coupling disqualified: a 150 ms held level keeps ~0 % at a 20 Hz corner and 39 % at 1 Hz (the brief's numbers)", ac20 < 1e-6 and abs(ac1 - 0.39) < 0.01, f"20 Hz {ac20:.2e}, 1 Hz {ac1:.3f}")
    sess = SimSession(SimConfig(i_white=0.0), 1)
    step = np.concatenate([np.full(1000 * 16, 900.0), np.full(int(0.15 * 480000), 675.0)])
    y = sinc5.apply(step, 16)
    chk("DC-coupled chain: a 150 ms held level is reproduced to < 0.01 % at its end", abs(y[-5] - 675.0) < 0.07, f"{y[-5]:.3f} vs 675")
    # 3. event detection against ground truth
    cfg = SimConfig(bases_per_s=1e3, s_b=0.0266, i_white=0.22)
    s = SimSession(cfg, 7)
    x, truth = s.trace(60)
    ev, base, noisy = detect_offline(x, sinc5.F_DATA)
    tstart = np.array([t["start_out"] for t in truth]); tend = np.array([t["end_out"] for t in truth])
    hit = 0; dur_err = []
    for t0, t1 in zip(tstart, tend):
        m = [e for e in ev if abs(e.start - t0) < 15 and abs(e.end - t1) < 30]
        hit += bool(m)
        if m:
            dur_err.append(m[0].end - m[0].start - (t1 - t0))
    rate = hit / len(truth)
    chk("event detection recall >= 0.95 at s_b 0.0266, 1e3 b/s, i_white 0.22", rate >= 0.95, f"{hit}/{len(truth)}; false events {len(ev) - hit}; baseline {base:.1f} pA (true {s.i_open:.1f})")
    chk("event duration error small (median |err| < 4 samples = 133 us)", float(np.median(np.abs(dur_err))) < 4, f"median {np.median(np.abs(dur_err)):.1f} samples")
    chk("false events <= 2 per 60", len(ev) - hit <= 2, len(ev) - hit)
    # 4. chunk invariance
    base_list = [(e.start, e.end) for e in ev]
    for ch in (3000, 777, 100):
        d = OnlineEventDetector(sinc5.F_DATA)
        for i in range(0, len(x), ch):
            d.feed(x[i:i + ch])
        d.flush()
        a = [(e.start, e.end) for e in d.events]
        same = len(a) == len(base_list) and all(abs(p[0] - q[0]) <= 2 and abs(p[1] - q[1]) <= 2 for p, q in zip(a, base_list))
        chk(f"streaming in chunks of {ch} gives the same events as the whole record (+-2 samples)", same, f"{len(a)} vs {len(base_list)}")
    # 5. a noisy record is flagged rather than thresholded blindly
    xn = SimSession(SimConfig(i_white=3.0), 3).trace(10)[0]
    _, _, nz = detect_offline(xn, sinc5.F_DATA)
    chk("a record whose 5-sigma floor exceeds the 15 % rule is flagged NOISY", nz is True, f"noisy={nz}")
    # 6. full session through acquire -> records -> run_all fitters
    import run_all, fit_psd_sinc5
    with tempfile.TemporaryDirectory() as td:
        t0 = time.time()
        cfg = SimConfig(pink_amp=27.0, i_white=0.22, bases_per_s=1e4)   # 27 pA rms puts the 1/f corner near 1 kHz at 100 mV (ASSUMED; the 3 pA first tried left 1/f below the PSD estimation noise)
        for pol in (1, -1):
            for V in (50, 100, 150, 200):
                for lab in ("open", "sealed"):
                    acquire.acquire(acquire.SimBackend(SimConfig(**{**cfg.__dict__, "V_mV": pol * V}), lab, seed=abs(V) + (pol < 0)), lab, pol * V, None, td, detector=False, log=lambda *_: None)
        for lab in ("polyA", "mixed"):
            acquire.acquire(acquire.SimBackend(cfg, lab, seed=11, n_events=120), lab, 150, None, td, log=lambda *_: None)
        out = run_all.main(td)
        out["M1_sinc5_corrected"] = fit_psd_sinc5.main(td)
        Gtrue = cfg.G_nS
        chk("run_all reads the acquired records: M2 conductance within 2 % of the simulated G", abs(out["M2_conductance"]["conductance_nS"] / Gtrue - 1) < 0.02, f"{out["M2_conductance"].get("conductance_nS")} vs {Gtrue}")
        n_naive, n_corr = out["M1_noise_psd"].get("noise_exponent_n"), out["M1_sinc5_corrected"]["noise_exponent_n"]
        chk("M1 exponent n (sealed-control subtracted, sinc5-corrected) within 0.3 of the simulated 2.0", abs(n_corr - 2.0) < 0.3, f"naive {n_naive:.3f}, corrected {n_corr:.3f}")
        sb = out["M3_blocked_levels"]
        chk("M3 s_b from the acquired polyA/mixed records within 25 % of the simulated 0.0266 (the project's own estimator is biased low at 1e4 b/s: A3)", sb.get("ok") and abs(sb["s_b"] / cfg.s_b - 1) < 0.25, f"{sb.get('s_b')}")
        m4 = out["M4_dwell"]
        chk("M4 bases/s within a factor 2 of the simulated 1e4 (A3: the estimator reads fast for a high-contrast pore)", m4.get("ok") and 0.5 < m4["bases_per_s"] / 1e4 < 2.0, f"{m4.get('bases_per_s')}")
        res = dict(M2=out["M2_conductance"].get("conductance_nS"), n_naive=n_naive, n_corrected=n_corr, s_b=sb.get("s_b"), bases_per_s=m4.get("bases_per_s"), secs=time.time() - t0)
    json.dump(dict(checks=R, session=res), open(HERE / "test_firmware.json", "w"), indent=1)
    bad = [r for r in R if not r["ok"]]
    print(f"{len(R) - len(bad)}/{len(R)} checks pass", "ALL PASS" if not bad else "FAILURES: " + ", ".join(r["name"] for r in bad))


if __name__ == "__main__":
    main()
