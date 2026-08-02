"""Synthetic bench records with KNOWN ground truth.

Every fitter in this directory is scored against these before it is trusted
with real data. The generator is deliberately independent of the project's
simulator: it writes the same .npz record format a real DAQ would, so a fitter
that passes here is reading a file, not calling a function.
"""
import json
from pathlib import Path

import numpy as np

E = 1.602176634e-19
KB = 1.380649e-23
T_K = 298.0
I_WHITE = 0.05          # pA/rtHz -> 11 pA RMS at 100 kHz (Lee 2014: sub-10 pA)


def conductance_nS(d_nm, L_nm, sigma_S_per_m=10.5):
    """Access-resistance-corrected cylindrical pore conductance."""
    d = d_nm * 1e-9
    L = L_nm * 1e-9
    R = (4.0 * L / (sigma_S_per_m * np.pi * d ** 2)
         + 1.0 / (sigma_S_per_m * d))
    return 1e9 / R


def pink(n, rng):
    """1/f noise by spectral shaping."""
    f = np.fft.rfftfreq(n, 1.0)
    s = np.zeros_like(f)
    s[1:] = 1.0 / np.sqrt(f[1:])
    ph = rng.normal(0, 1, f.shape[0]) + 1j * rng.normal(0, 1, f.shape[0])
    x = np.fft.irfft(ph * s, n)
    return x / (x.std() + 1e-12)


def make_open(fs, secs, V_mV, G_nS, i_white_pA_rthz, A_pink, n_exp, rng):
    """A 1/f + white open-pore record. The white floor is quoted per rtHz, so
    the RMS over the band is i_white * sqrt(fs/2) -- at 0.05 pA/rtHz and
    100 kHz that is 11 pA, which is the sub-10 pA RMS Lee 2014 reports."""
    n = int(fs * secs)
    i_dc = G_nS * V_mV                      # nS * mV = pA
    white = rng.normal(0, i_white_pA_rthz * np.sqrt(fs / 2.0), n)
    amp = np.sqrt(A_pink) * (abs(V_mV) / 100.0) ** (n_exp / 2.0)
    return (i_dc + white + amp * pink(n, rng) * np.sqrt(fs / 2.0) * 0.02
            ).astype(np.float32)


def make_events(fs, n_events, V_mV, G_nS, blockade, s_b, dwell_s, dwell_gsd,
                n_bases, i_white_pA_rthz, rng, homopolymer=False):
    """A trace with n_events single-file blockades of known depth and spread."""
    i_open = G_nS * V_mV
    gap = int(fs * 0.02)
    segs = [rng.normal(i_open, i_white_pA_rthz * np.sqrt(fs / 2.0), gap)]
    truth = []
    for _ in range(n_events):
        dur = float(np.exp(rng.normal(np.log(dwell_s), np.log(dwell_gsd))))
        m = max(4, int(fs * dur))
        base = i_open * (1.0 - blockade)
        # the event-to-event term: present for BOTH templates
        base = base * (1.0 + rng.normal(0, 0.030))
        if homopolymer:
            lvl = np.full(m, base)
        else:
            k = max(2, n_bases)
            per = np.repeat(rng.normal(0, 1, k), int(np.ceil(m / k)))[:m]
            lvl = base * (1.0 + s_b * per)
        segs.append(lvl + rng.normal(0, i_white_pA_rthz * np.sqrt(fs / 2.0), m))
        truth.append({"duration_s": dur, "mean_pA": float(lvl.mean())})
        segs.append(rng.normal(i_open, i_white_pA_rthz * np.sqrt(fs / 2.0),
                               gap))
    return np.concatenate(segs).astype(np.float32), truth


def write_suite(outdir, seed=74001):
    """The full synthetic session, with ground truth in truth.json."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    fs = 100_000.0
    d_nm, L_nm = 2.5, 2.4
    G = conductance_nS(d_nm, L_nm)
    truth = {"conductance_nS": float(G), "d_nm": d_nm, "L_eff_nm": L_nm,
             "noise_exponent_n": 2.0, "blockade": 0.25, "s_b": 0.0266,
             "dwell_s": 40.0 / 2.0e4, "dwell_gsd": 1.6, "n_bases": 40,
             "fs_Hz": fs, "bases_per_s": 2.0e4}
    recs = []
    for V in (25, 50, 75, 100, 125, 150, 175, 200):
        for pol in (1, -1):
            x = make_open(fs, 2.0, pol * V, G, I_WHITE, 4.0, 2.0, rng)
            f = out / f"open_V{pol * V}.npz"
            np.savez_compressed(f, current_pA=x, fs_Hz=fs, V_mV=float(pol * V),
                                label="open")
            recs.append(f.name)
            xs = rng.normal(0, I_WHITE * np.sqrt(fs / 2.0),
                            int(2 * fs)).astype(np.float32)
            f = out / f"sealed_V{pol * V}.npz"
            np.savez_compressed(f, current_pA=xs, fs_Hz=fs,
                                V_mV=float(pol * V), label="sealed")
            recs.append(f.name)
    for label, hp in (("polyA", True), ("mixed", False)):
        x, tr = make_events(fs, 120, 150.0, G, truth["blockade"],
                            truth["s_b"], truth["dwell_s"],
                            truth["dwell_gsd"], truth["n_bases"], I_WHITE,
                            rng, homopolymer=hp)
        f = out / f"{label}_V150.npz"
        np.savez_compressed(f, current_pA=x, fs_Hz=fs, V_mV=150.0,
                            label=label)
        recs.append(f.name)
        truth[f"{label}_n_events"] = len(tr)
    (out / "meta.json").write_text(json.dumps({"records": recs}, indent=1),
                                   encoding="utf-8")
    (out / "truth.json").write_text(json.dumps(truth, indent=1),
                                    encoding="utf-8")
    return truth


if __name__ == "__main__":
    import sys
    print(json.dumps(write_suite(sys.argv[1] if len(sys.argv) > 1
                                 else "synthetic"), indent=1))
