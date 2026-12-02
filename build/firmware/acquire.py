"""Acquisition host: backend (SPI streamer or simulator) -> calibrated current -> records in the format build/analysis/run_all.py reads
+ on-the-fly event detection + gap log.

    python build/firmware/acquire.py --backend sim --label polyA --V 150 --secs 30 --out records/session1
    python build/firmware/acquire.py --backend spi --label open  --V 100 --secs 10 --out records/session1     (needs ads1256_stream built)

Record format (BENCH_PROTOCOL 'Record format the analysis scripts expect'): one .npz per record with
    current_pA float32 (N,), fs_Hz float, V_mV float, label str in {open, sealed, polyA, mixed}   (+ extras: t_gaps, rate_measured_Hz, cal_json)
plus meta.json listing the records. File names follow synth.py: open_V150.npz, sealed_V-100.npz, polyA_V150.npz, mixed_V150.npz.
DC-COUPLED: the code -> pA conversion has no filter and no high-pass; the only filtering is the ADS1256's sinc5 (build/firmware/sinc5.py)."""
import argparse, json, struct, subprocess, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sinc5                      # noqa: E402
from detect import OnlineEventDetector   # noqa: E402

CAL_DEFAULT = dict(
    Rf_ohm=1.0e9,                 # feedback resistor, REPLACE by the value measured in ASSEMBLY step 6 (dummy cell)
    divider=3.4,                  # (24k + 10k) / 10k  (headstage R4/R5)
    vref=2.5, pga=1,              # ADS1256 full scale +-2*VREF/PGA
    stage2_sign=+1.0,             # TIA inverts (-I*Rf), stage 2 inverts again: + I*Rf at the ADC input (after the divider)
    offset_pA=0.0,                # open-pore offset with the bias at 0 V, from ASSEMBLY step 6
    fs_nominal=sinc5.F_DATA,
)


def code_to_pA(code, cal):
    """24-bit two's-complement ADC code -> input-referred current in pA. LSB = 4*VREF/PGA/2^24 (= 0.596 uV at PGA 1)."""
    v_adc = np.asarray(code, dtype=np.float64) * (4.0 * cal["vref"] / cal["pga"]) / 2 ** 24
    v_out2 = v_adc * cal["divider"]
    return (cal["stage2_sign"] * v_out2 / cal["Rf_ohm"]) * 1e12 - cal["offset_pA"]


class SpiBackend:
    """Reads the 12-byte records of ads1256_stream. Gaps (dt > 1.5 periods) are logged, never interpolated."""
    def __init__(self, exe="./ads1256_stream", rate=30000):
        self.p = subprocess.Popen([exe, str(rate)], stdout=subprocess.PIPE, bufsize=0)
        self.period_ns = 1e9 / rate; self.last_t = None; self.gaps = []

    def read(self, n):
        raw = b""
        while len(raw) < 12 * n:
            raw += self.p.stdout.read(12 * n - len(raw))
        a = np.frombuffer(raw, dtype=np.dtype([("c", "<i4"), ("t", "<u8")]))
        t = a["t"].astype(np.int64)
        d = np.diff(np.concatenate([[self.last_t if self.last_t is not None else t[0]], t]))
        for j in np.flatnonzero(d > 1.5 * self.period_ns):
            self.gaps.append((int(t[j]), float(d[j] / self.period_ns)))
        self.last_t = int(t[-1])
        return a["c"].astype(np.int64), t

    def close(self):
        self.p.terminate()


class SimBackend:
    """Software ADC: a simulated pore session pushed through the true sinc5 (simbackend.SimSession). Codes are produced by the inverse calibration."""
    def __init__(self, cfg, label, seed=1, n_events=40, cal=CAL_DEFAULT):
        from simbackend import SimSession
        self.s = SimSession(cfg, seed)
        self.cal = cal
        if label in ("polyA", "mixed"):
            bc = None if label == "mixed" else [[0] * cfg.n_blocks for _ in range(n_events)]
            if label == "polyA":                 # homopolymer control: no sequence content (all blocks the same level) and the same event-to-event scatter
                cfg_h = cfg.__class__(**{**cfg.__dict__, "s_b": 0.0})
                self.s = SimSession(cfg_h, seed)
            x, self.truth = self.s.trace(n_events, bc)
        elif label == "sealed":
            x, self.truth = self.s.open_record(10.0, sealed=True), []
        else:
            x, self.truth = self.s.open_record(10.0, V_mV=cfg.V_mV), []
        v = (x.astype(np.float64) + cal["offset_pA"]) * 1e-12 * cal["Rf_ohm"] / cal["divider"] / cal["stage2_sign"]
        self.codes = np.rint(v / ((4.0 * cal["vref"] / cal["pga"]) / 2 ** 24)).astype(np.int64)
        self.pos = 0; self.gaps = []

    def read(self, n):
        c = self.codes[self.pos:self.pos + n]; self.pos += len(c)
        return c, None

    def done(self):
        return self.pos >= len(self.codes)

    def close(self):
        pass


def acquire(backend, label, V_mV, secs, out, cal=CAL_DEFAULT, chunk=3000, detector=True, log=print):
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    fs = cal["fs_nominal"]
    n_total = int(secs * fs) if secs else None
    det = OnlineEventDetector(fs) if detector else None
    xs, events, got = [], [], 0
    t0 = time.time()
    while True:
        if hasattr(backend, "done") and backend.done():
            break
        n = chunk if n_total is None else min(chunk, n_total - got)
        if n <= 0:
            break
        codes, _t = backend.read(n)
        if len(codes) == 0:
            break
        x = code_to_pA(codes, cal).astype(np.float32)
        xs.append(x); got += len(x)
        if det is not None:
            for ev in det.feed(x):
                events.append(ev.as_dict())
                if len(events) % 20 == 0:
                    log(f"[acq] {len(events)} events at t = {ev.start / fs:.1f} s, last blockade {ev.blockade:.3f}")
    if det is not None:
        for ev in det.flush():
            events.append(ev.as_dict())
    x = np.concatenate(xs)
    name = f"{label}_V{int(round(V_mV))}.npz"
    gaps = getattr(backend, "gaps", [])
    rate = float("nan")
    np.savez_compressed(out / name, current_pA=x, fs_Hz=float(fs), V_mV=float(V_mV), label=label, t_gaps=np.array(gaps, dtype=float).reshape(-1, 2),
                        cal_json=json.dumps(cal))
    meta_p = out / "meta.json"
    meta = json.loads(meta_p.read_text()) if meta_p.exists() else {"records": []}
    if name not in meta["records"]:
        meta["records"].append(name)
    meta_p.write_text(json.dumps(meta, indent=1))
    (out / f"{Path(name).stem}_events.jsonl").write_text("\n".join(json.dumps(e) for e in events))
    log(f"[acq] wrote {out / name}: {len(x)} samples ({len(x) / fs:.1f} s), {len(events)} events, {len(gaps)} gaps, noisy={det.noisy if det else None}")
    return dict(file=name, n=len(x), events=len(events), gaps=len(gaps))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--backend", choices=["sim", "spi"], default="sim"); ap.add_argument("--label", required=True)
    ap.add_argument("--V", type=float, required=True); ap.add_argument("--secs", type=float, default=30.0)
    ap.add_argument("--out", required=True); ap.add_argument("--cal", default=None); ap.add_argument("--exe", default="./ads1256_stream")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    cal = dict(CAL_DEFAULT)
    if a.cal:
        cal.update(json.load(open(a.cal)))
    if a.backend == "spi":
        b = SpiBackend(a.exe)
    else:
        from simbackend import SimConfig
        b = SimBackend(SimConfig(V_mV=a.V), a.label, seed=a.seed)
    acquire(b, a.label, a.V, a.secs if a.backend == "spi" else None, a.out, cal)
    b.close()
