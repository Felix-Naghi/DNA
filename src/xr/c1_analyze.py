"""C1 (XR13) analysis of the coarse-detection run: reads results/xr/c1_{primary,wide,tight}_scores.npz, applies the registered gate, writes results/xr/c1_summary.json.
Gate (PLAN_xreader.md C1): a draw CLEARS iff DR >= 0.95, DR = fraction of positives with S* >= tau AND placed within 120; tau = the larger of the two negative classes' 95th percentiles.
KILL iff P(clear) < 0.25 on the PRIMARY prior (2000 draws)."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
from src.xr.xr_common import RESXR

TOL, THR = 120, 0.95


def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [float(c - h), float(c + h)]


def per_draw(Z, tol=TOL):
    Sp, SU, SS, dist = Z["Spos"], Z["SU"], Z["SS"], Z["dist"]
    tau = np.maximum(np.percentile(SU, 95, axis=1), np.percentile(SS, 95, axis=1))
    det = Sp >= tau[:, None]
    placed = dist <= tol
    DR = (det & placed).mean(1)
    return dict(DR=DR, presence=det.mean(1), placement=placed.mean(1), placement_of_detected=np.where(det.sum(1) > 0, (det & placed).sum(1) / np.maximum(det.sum(1), 1), np.nan),
                faU=(SU >= tau[:, None]).mean(1), faS=(SS >= tau[:, None]).mean(1), tau=tau)


def summarize(name, pre="c1"):
    Z = np.load(RESXR / f"{pre}_{name}_scores.npz")
    n = len(Z["p"])
    pd = per_draw(Z)
    clear = pd["DR"] >= THR
    out = dict(prior=name, n=int(n), n_clear=int(clear.sum()), P=float(clear.mean()), wilson95=wilson(int(clear.sum()), n))
    lo_b = float(((pd["DR"] >= 0.97)).mean()); hi_b = float(((pd["DR"] >= 0.93)).mean())
    out["ambiguity_bounds"] = [lo_b, hi_b]
    out["n_ambiguous_0p93_0p97"] = int(((pd["DR"] >= 0.93) & (pd["DR"] < 0.97)).sum())
    out["verdict"] = None
    out["mean_presence_only"] = float(pd["presence"].mean()); out["mean_placement_accuracy"] = float(pd["placement"].mean())
    out["P_clear_presence_only"] = float((pd["presence"] >= THR).mean())
    out["P_clear_placement_ge_0p95_among_all"] = float((pd["placement"] >= THR).mean())
    out["fa_max_mean"] = float(np.maximum(pd["faU"], pd["faS"]).mean())
    for tol in (60, 150):
        out[f"P_tol_{tol}"] = float((per_draw(Z, tol)["DR"] >= THR).mean())
    par = {k: Z[k] for k in ("p", "h", "sigma", "e", "w", "r")}
    out["spearman_with_DR"] = {k: float(spearmanr(v, pd["DR"])[0]) for k, v in par.items()}
    out["survivors_box"] = {k: [float(v[clear].min()), float(v[clear].max())] for k, v in par.items()} if clear.any() else None
    q = {}
    for k, v in par.items():
        edges = np.quantile(v, [0, .2, .4, .6, .8, 1.0]); idx = np.clip(np.searchsorted(edges, v, side="right") - 1, 0, 4)
        q[k] = [float(clear[idx == i].mean()) for i in range(5)]
    out["P_by_quintile"] = q
    out["P_given_sigma_le_0p7"] = float(clear[par["sigma"] <= 0.7].mean()) if (par["sigma"] <= 0.7).any() else None
    out["P_given_sigma_le_1p0"] = float(clear[par["sigma"] <= 1.0].mean()) if (par["sigma"] <= 1.0).any() else None
    out["P_given_w_le_3"] = float(clear[par["w"] <= 3].mean())
    return out, pd


def verdict_of(P):
    flips = (P["ambiguity_bounds"][0] < 0.25) != (P["ambiguity_bounds"][1] < 0.25)
    return "NOISE-LIMITED (the ambiguity bounds straddle the 0.25 gate)" if flips else ("KILL" if P["P"] < 0.25 else "SURVIVES")


def main(pre="c1"):
    P, pdp = summarize("primary", pre)
    P["verdict"] = verdict_of(P)
    S = dict(primary=P)
    for nm in ("wide", "tight"):
        if (RESXR / f"{pre}_{nm}_scores.npz").exists():
            S[nm], _ = summarize(nm, pre)
    if pre == "c1":
        a2 = json.load(open(RESXR / "a2_summary.json"))
        S["a2_primary_P_survive"] = a2.get("P_survive") or a2.get("primary", {}).get("P")
    json.dump(S, open(RESXR / ("c1_summary.json" if pre == "c1" else f"{pre}_summary.json"), "w"), indent=1)
    print(pre, "PRIMARY n", P["n"], "clear", P["n_clear"], "P", round(P["P"], 4), "Wilson", [round(x, 4) for x in P["wilson95"]], "ambiguity", [round(x, 4) for x in P["ambiguity_bounds"]], "->", P["verdict"])
    print("presence-only P", round(P["P_clear_presence_only"], 4), "placement>=0.95 P", round(P["P_clear_placement_ge_0p95_among_all"], 4), "tol60", round(P["P_tol_60"], 4), "tol150", round(P["P_tol_150"], 4))
    print("mean presence", round(P["mean_presence_only"], 3), "mean placement", round(P["mean_placement_accuracy"], 3))
    print("spearman", {k: round(v, 3) for k, v in P["spearman_with_DR"].items()})
    print("survivors box", P["survivors_box"])
    print("P by quintile", {k: [round(x, 3) for x in v] for k, v in P["P_by_quintile"].items()})
    print("P|sigma<=0.7", P["P_given_sigma_le_0p7"], "P|sigma<=1.0", P["P_given_sigma_le_1p0"], "P|w<=3", P["P_given_w_le_3"])
    for nm in ("wide", "tight"):
        if nm in S:
            print(nm, "P", round(S[nm]["P"], 4), "n", S[nm]["n"])


if __name__ == "__main__":
    import sys
    main(sys.argv[1] if len(sys.argv) > 1 else "c1")
