"""A2 analysis, registered definitions (PLAN_xreader.md QUEUE 3 / A2)."""
import json
import numpy as np
from scipy.stats import spearmanr
from src.xr.xr_common import RESXR

KEYS = ["p", "h", "sigma", "e", "w", "r"]


def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [float(c - h), float(c + h)]


def load(tag):
    D = json.load(open(RESXR / f"a2_lhs_{tag}.json"))
    return D, {k: np.array([d[k] for d in D["draws"]], dtype=float) for k in KEYS + ["eer_N1", "eer_N2", "eer_N3", "auc_N3"]}


def scaled(A, rng_):
    X = []
    for k in KEYS:
        v = np.log(A[k]) if k == "sigma" else A[k]
        lo, hi = (np.log(rng_[k][0]), np.log(rng_[k][1])) if k == "sigma" else (rng_[k][0], rng_[k][1])
        X.append((v - lo) / (hi - lo))
    return np.stack(X, 1)


def analyse(tag, rng):
    D, A = load(tag)
    n = len(A["p"])
    worst = np.max([A["eer_N1"], A["eer_N2"], A["eer_N3"]], axis=0)
    surv = worst <= 0.05
    k = int(surv.sum())
    amb = (worst >= 0.04) & (worst <= 0.06)
    R = dict(tag=tag, n=n, n_surv=k, P=k / n, P_wilson=wilson(k, n),
             n_ambiguous=int(amb.sum()), P_lower=float((worst < 0.04).sum() / n), P_upper=float((worst <= 0.06).sum() / n))
    X = scaled(A, rng)
    ly = np.log(np.clip(worst, 1e-4, None))
    Xd = np.column_stack([np.ones(n), X])
    beta = np.linalg.lstsq(Xd, ly, rcond=None)[0][1:]
    R["elasticity_per10pct_range"] = {kk: float(b * 0.1) for kk, b in zip(KEYS, beta)}
    R["spearman_rho"] = {kk: float(spearmanr(A[kk], worst)[0]) for kk in KEYS}
    # logistic regression (standardised), Newton
    Z = (X - X.mean(0)) / X.std(0)
    Zd = np.column_stack([np.ones(n), Z]); th = np.zeros(7)
    y = surv.astype(float)
    if 0 < k < n:
        for _ in range(60):
            pr = 1 / (1 + np.exp(-Zd @ th)); Wt = pr * (1 - pr) + 1e-9
            g = Zd.T @ (y - pr) - 1e-3 * th; Hm = (Zd.T * Wt) @ Zd + 1e-3 * np.eye(7)
            th = th + np.linalg.solve(Hm, g)
        R["logit_std_coef"] = {kk: float(t) for kk, t in zip(KEYS, th[1:])}
    # bootstrap CIs for elasticity and rho
    rg = np.random.default_rng(1)
    be, br = [], []
    for _ in range(200):
        ii = rg.integers(0, n, n)
        b = np.linalg.lstsq(Xd[ii], ly[ii], rcond=None)[0][1:]
        be.append(b * 0.1)
        br.append([spearmanr(A[kk][ii], worst[ii])[0] for kk in KEYS])
    R["elasticity_ci"] = {kk: [float(np.percentile(np.array(be)[:, j], 2.5)), float(np.percentile(np.array(be)[:, j], 97.5))] for j, kk in enumerate(KEYS)}
    R["spearman_ci"] = {kk: [float(np.percentile(np.array(br)[:, j], 2.5)), float(np.percentile(np.array(br)[:, j], 97.5))] for j, kk in enumerate(KEYS)}
    # survival by quintile
    q = {}
    for kk in KEYS:
        v = A[kk]
        if kk == "w":
            bins = [(1, 2), (3, 4), (5, 6), (7, 8), (9, 10)]
            q[kk] = [dict(lo=a, hi=b, n=int(((v >= a) & (v <= b)).sum()), P=float(surv[(v >= a) & (v <= b)].mean())) for a, b in bins]
        else:
            ed = np.quantile(v, np.linspace(0, 1, 6))
            q[kk] = [dict(lo=float(ed[i]), hi=float(ed[i + 1]), n=int(((v >= ed[i]) & (v <= ed[i + 1] + (1e-12 if i == 4 else -1e-12))).sum()),
                          P=float(surv[(v >= ed[i]) & (v < ed[i + 1] + (1e-9 if i == 4 else 0))].mean())) for i in range(5)]
    R["by_quintile"] = q
    R["survivor_box"] = {kk: [float(A[kk][surv].min()), float(A[kk][surv].max())] for kk in KEYS} if k else None
    R["survivor_w_counts"] = {int(w): int(((A["w"] == w) & surv).sum()) for w in range(1, 11)}
    c1 = A["sigma"] <= 0.7; c2 = A["e"] <= 0.02
    R["cond"] = {"sigma<=0.7": [int(c1.sum()), float(surv[c1].mean()) if c1.any() else None],
                 "e<=0.02": [int(c2.sum()), float(surv[c2].mean())],
                 "both": [int((c1 & c2).sum()), float(surv[c1 & c2].mean()) if (c1 & c2).any() else None]}
    R["survivors_with_e_gt_0"] = int((surv & (A["e"] > 0)).sum())
    R["survivors_e_gt_0.02"] = int((surv & (A["e"] > 0.02)).sum())
    R["median_worst_EER"] = float(np.median(worst)); R["min_worst_EER"] = float(worst.min())
    return R


def main():
    rngs = {t: {k: v[:2] for k, v in json.load(open(RESXR / f"a2_lhs_{t}.json"))["ranges"].items()} for t in ("primary", "wide", "tight")}
    out = {t: analyse(t, rngs[t]) for t in ("primary", "wide", "tight")}
    P = out["primary"]["P"]
    out["verdict"] = "ROBUST" if P >= 0.25 else ("KILL" if P < 0.10 else "FRAGILE")
    out["verdict_lower_upper"] = [("ROBUST" if x >= .25 else "KILL" if x < .10 else "FRAGILE") for x in (out["primary"]["P_lower"], out["primary"]["P_upper"])]
    json.dump(out, open(RESXR / "a2_summary.json", "w"), indent=1)
    for t in ("primary", "wide", "tight"):
        r = out[t]
        print(t, "n", r["n"], "surv", r["n_surv"], "P", round(r["P"], 4), "wilson", [round(x, 4) for x in r["P_wilson"]], "lower/upper", round(r["P_lower"], 4), round(r["P_upper"], 4), "amb", r["n_ambiguous"])
        print("  elast/10%range", {k: round(v, 3) for k, v in r["elasticity_per10pct_range"].items()})
        print("  rho", {k: round(v, 3) for k, v in r["spearman_rho"].items()})
        print("  box", r["survivor_box"]); print("  w", r["survivor_w_counts"]); print("  cond", r["cond"], "e>0 surv", r["survivors_with_e_gt_0"], "e>.02", r["survivors_e_gt_0.02"])
        print("  medianEER", round(r["median_worst_EER"], 3), "minEER", round(r["min_worst_EER"], 4))
    print("VERDICT", out["verdict"], out["verdict_lower_upper"])


if __name__ == "__main__":
    main()
