"""A3-1 (post hoc): is the mixed zone of M1 one family? Fit n and curvature q2 (quadratic term of ln A vs ln V) for
A = a V^2 + r a (V=100 mV scale) versus the pure power law n_pl chosen to match the same fitted n. PSD-level simulation, K=1135, corner 5 kHz."""
import json
import numpy as np
from src.xr.a3_bench import fit_psd, synth, RESXR, SEED, best_threshold_err

FS = 1e5


def session(rng, A_of_V, K=1135.0):
    nper = int(FS // 10)
    f = np.fft.rfftfreq(nper, 1.0 / FS)
    W = synth.I_WHITE ** 2
    pts = []
    for V in (25, 50, 75, 100, 125, 150, 175, 200):
        for pol in (1, -1):
            So = np.full_like(f, W); So[1:] += A_of_V(V) / f[1:]
            Po = So * rng.gamma(K, 1.0 / K, f.shape); Ps = np.full_like(f, W) * rng.gamma(K, 1.0 / K, f.shape)
            fit = fit_psd.fit_one(f, Po - Ps)
            pts.append((V, fit["A"]))
    V = np.log([p[0] for p in pts]); A = np.log([p[1] for p in pts])
    c2, c1, c0 = np.polyfit(V, A, 2)
    return float(np.polyfit(V, A, 1)[0]), float(c2)


def main(reps=200):
    a100 = synth.I_WHITE ** 2 * 5000.0
    rng = np.random.default_rng(SEED + 3)
    out = {}
    # additive fraction family r = residual / A(100 mV) for the V^2 part
    fam = {}
    for r in (0.0, 0.1, 0.3, 0.6, 1.0, 3.0):
        res = [session(rng, lambda V, r=r: a100 * (V / 100.0) ** 2 + r * a100) for _ in range(reps)]
        fam[f"r={r}"] = dict(n=[x[0] for x in res], q2=[x[1] for x in res])
    pl = {}
    for npw in (0.5, 1.0, 1.5):
        res = [session(rng, lambda V, npw=npw: a100 * (V / 100.0) ** npw) for _ in range(reps)]
        pl[f"powerlaw_n={npw}"] = dict(n=[x[0] for x in res], q2=[x[1] for x in res])
    summ = {}
    for d in (fam, pl):
        for k, v in d.items():
            summ[k] = dict(n_median=float(np.median(v["n"])), n_lo=float(np.percentile(v["n"], 2.5)), n_hi=float(np.percentile(v["n"], 97.5)),
                           q2_median=float(np.median(v["q2"])), q2_lo=float(np.percentile(v["q2"], 2.5)), q2_hi=float(np.percentile(v["q2"], 97.5)))
    # matched-n discrimination: mixture family vs power law with the closest median n
    pairs = {}
    for kr, vr in fam.items():
        if kr in ("r=0.0",):
            continue
        kp = min(pl, key=lambda z: abs(np.median(pl[z]["n"]) - np.median(vr["n"])))
        pairs[f"{kr} vs {kp}"] = dict(n_only_misclass=best_threshold_err(vr["n"], pl[kp]["n"]), q2_misclass=best_threshold_err(vr["q2"], pl[kp]["q2"]),
                                      n_medians=[float(np.median(vr["n"])), float(np.median(pl[kp]["n"]))])
    out = dict(summary=summ, matched_pairs=pairs, reps=reps)
    json.dump(out, open(RESXR / "a3_m1_family.json", "w"), indent=1)
    for k, v in summ.items():
        print(k, {a: round(b, 3) for a, b in v.items()})
    for k, v in pairs.items():
        print(k, v)


if __name__ == "__main__":
    main()
