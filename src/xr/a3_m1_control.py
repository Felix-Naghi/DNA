"""A3-1 (post hoc, see PLAN_xreader.md): file-level M1 control at several record lengths, through synth.make_open + fit_psd.welch/fit_one,
the same code path as fit_psd.main but without writing files. Compares with the PSD-level simulation (a3_m1.json)."""
import json, sys
import numpy as np
from src.xr.a3_bench import fit_psd, synth, RESXR, SEED

FS = 1e5


def file_level_n(rng, secs):
    G = synth.conductance_nS(2.5, 2.4)
    rows = []
    for V in (25, 50, 75, 100, 125, 150, 175, 200):
        for pol in (1, -1):
            x = synth.make_open(FS, secs, pol * V, G, synth.I_WHITE, 4.0, 2.0, rng)
            xs = rng.normal(0, synth.I_WHITE * np.sqrt(FS / 2), int(secs * FS)).astype(np.float32)
            f, P = fit_psd.welch(np.asarray(x, float), FS)
            _, Ps = fit_psd.welch(np.asarray(xs, float), FS)
            fit = fit_psd.fit_one(f, P - Ps)
            rows.append((V, fit["A"]))
    V = np.array([r[0] for r in rows]); A = np.array([r[1] for r in rows])
    return float(np.polyfit(np.log(V), np.log(A), 1)[0])


def main():
    out = {}
    for secs, reps in ((2.0, 10), (6.0, 6), (20.0, 4), (60.0, 3)):
        rng = np.random.default_rng(SEED + int(secs) * 7)
        ns = [file_level_n(rng, secs) for _ in range(reps)]
        out[str(secs)] = dict(reps=reps, n_fit=ns, mean=float(np.mean(ns)), sd=float(np.std(ns, ddof=1)))
        print(secs, np.round(ns, 3), flush=True)
    json.dump(out, open(RESXR / "a3_m1_control.json", "w"), indent=1)


if __name__ == "__main__":
    main()
