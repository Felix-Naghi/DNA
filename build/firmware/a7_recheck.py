"""B3-recheck: A7's 'the 6.1 kHz ADS1256 filter costs no accuracy' with the TRUE sinc5 response. Criterion registered in build/B4_PREREG.md before this ran.
Run: python build/firmware/a7_recheck.py   -> build/firmware/a7_recheck.json"""
import json, sys, time, itertools
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "analysis"))
import sinc5, decode, validate_decoder as V
from simbackend import SimConfig, SimSession

OSR = 16
FS_HI = sinc5.F_DATA * OSR


def paths(x_hi):
    out = {}
    out["true"] = (sinc5.apply(x_hi, OSR), sinc5.F_DATA, (len(sinc5.kernel(OSR)) - 1) / 2.0 / OSR)
    n = len(x_hi) // OSR * OSR
    out["raw"] = (x_hi[:n].reshape(-1, OSR).mean(1), sinc5.F_DATA, (OSR - 1) / 2.0 / OSR)
    X = np.fft.rfft(x_hi); f = np.fft.rfftfreq(len(x_hi), 1.0 / FS_HI); X[f > 6106.0] = 0
    lp = np.fft.irfft(X, len(x_hi)); step = int(round(FS_HI / 12212.0))
    out["proxy"] = (lp[::step], FS_HI / step, 0.0)
    return out


def match_t(res, truth, fs, ratio_hi, delay, tol_s=15 / 30000.0):
    ev = res["events"]; used = set(); pairs = []
    for t in truth:
        ts = (t["start_hi"] / FS_HI)
        best = None
        for j, e in enumerate(ev):
            if j in used:
                continue
            if abs((e["start"] - delay) / fs - ts) <= tol_s * 2:
                best = j; break
        if best is not None:
            used.add(best); pairs.append((t, ev[best]))
        else:
            pairs.append((t, None))
    return pairs


def main(n_ev=80):
    rows = []
    t0 = time.time()
    for i, (sb, v) in enumerate(itertools.product((0.0266, 0.10), (1e3, 1e4))):
        cfg = SimConfig(s_b=sb, bases_per_s=v, i_white=0.03, osr=OSR)
        s = SimSession(cfg, 990000 + i)
        _y, truth, x_hi = s.trace(n_ev, return_hi=True)
        row = dict(s_b=sb, v=v, i_white=0.03, n_events=n_ev)
        for name, (x, fs, delay) in paths(x_hi).items():
            r = decode.decode_trace(x, fs, n_symbols=cfg.n_blocks)
            pairs = match_t(r, truth, fs, None, delay)
            sc = V.score(pairs)
            row[name] = dict(fs=fs, recall=sum(e is not None for _, e in pairs) / len(truth), **sc)
        rows.append(row)
        print(sb, v, {k: (round(row[k]["recovery"], 3), None if row[k]["acc_called"] is None else round(row[k]["acc_called"], 3), round(row[k]["call_rate"], 2)) for k in ("true", "raw", "proxy")}, flush=True)
    ok_true = all(r["true"]["recovery"] >= r["raw"]["recovery"] - 0.03 and (r["true"]["acc_called"] or 0) >= (r["raw"]["acc_called"] or 0) - 0.03 for r in rows)
    ok_proxy = all(r["proxy"]["recovery"] >= r["raw"]["recovery"] - 0.03 and (r["proxy"]["acc_called"] or 0) >= (r["raw"]["acc_called"] or 0) - 0.03 for r in rows)
    verdict = dict(true_costs_no_accuracy=bool(ok_true), proxy_costs_no_accuracy=bool(ok_proxy))
    json.dump(dict(rows=rows, verdict=verdict, secs=time.time() - t0), open(HERE / "a7_recheck.json", "w"), indent=1)
    print("VERDICT", verdict)


if __name__ == "__main__":
    main()
