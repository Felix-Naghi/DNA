"""Checks for A2 (XR6), called from xr_check.main(chk, H, git, pre). Recomputes the verdict from the primary draws."""
import json, subprocess
import numpy as np
from scipy.stats import qmc
from src.xr.xr_common import ROOT, RESXR


def run(chk, H, git, pre):
    p6 = pre.get("XR6")
    chk("prereg XR6 carries the 0.25 / 0.10 gate, 4000 draws and the KILL consequence", p6 is not None and "0.25" in p6["gate"] and "0.10" in p6["gate"] and "4000" in p6["gate"] and "parameter artifact" in p6["gate"])
    rc = git("log", "--format=%H", "-S", '"id": "XR6"', "--", "results/s13/prereg13.jsonl").split()[-1]
    fin = git("show", "--name-only", "--format=", rc).split()
    chk("XR6 registration commit contains PLAN + prereg and no A2 code or result", "PLAN_xreader.md" in fin and not any("a2_" in f for f in fin), rc[:8])
    S = json.load(open(RESXR / "a2_summary.json"))
    tot = 0
    for tag, n in (("primary", 4000), ("wide", 2000), ("tight", 2000)):
        D = json.load(open(RESXR / f"a2_lhs_{tag}.json"))
        d = D["draws"]; R = D["ranges"]
        A = {k: np.array([x[k] for x in d]) for k in ("p", "h", "sigma", "e", "w", "r", "eer_N1", "eer_N2", "eer_N3")}
        chk(f"A2 {tag}: {n} draws, n per class {D['N_per_class']}", len(d) == n and D["N_per_class"] == 1500)
        inr = all((A[k] >= R[k][0] - 1e-12).all() and (A[k] <= R[k][1] + 1e-12).all() for k in R)
        chk(f"A2 {tag}: every draw inside its registered ranges", inr)
        # Latin hypercube property: each continuous parameter hits each of the n equal-probability strata exactly once
        ok = True
        for k in ("p", "h", "sigma", "e", "r"):
            lo, hi, sc = R[k]
            v = np.log(A[k]) if sc == "log" else A[k]
            l0, h0 = (np.log(lo), np.log(hi)) if sc == "log" else (lo, hi)
            st = np.minimum(((v - l0) / (h0 - l0) * n).astype(int), n - 1)
            ok &= len(np.unique(st)) == n
        chk(f"A2 {tag}: Latin-hypercube property (each of {n} strata hit once per continuous parameter)", ok)
        worst = np.max([A["eer_N1"], A["eer_N2"], A["eer_N3"]], axis=0)
        k = int((worst <= 0.05).sum())
        chk(f"A2 {tag}: survivors recomputed from the draws = summary", k == S[tag]["n_surv"], f"{k}/{n}")
        chk(f"A2 {tag}: w integer in 1..10", (A["w"] == np.round(A["w"])).all() and A["w"].min() >= 1 and A["w"].max() <= 10)
        if tag == "primary":
            P = k / n
            v = "ROBUST" if P >= 0.25 else ("KILL" if P < 0.10 else "FRAGILE")
            chk("A2 verdict recomputed from the registered gate", v == S["verdict"], f"{v}, P={P:.4f}")
            chk("A2 primary: at least 2000 draws (brief's floor)", n >= 2000)
            H["A2_verdict"] = v; H["A2_P"] = round(P, 4); H["A2_n_surv"] = k; H["A2_n"] = n
            H["A2_P_wilson"] = [round(x, 4) for x in S[tag]["P_wilson"]]
            H["A2_P_lower_upper"] = [round(S[tag]["P_lower"], 4), round(S[tag]["P_upper"], 4)]
            H["A2_elasticity"] = {kk: round(vv, 3) for kk, vv in S[tag]["elasticity_per10pct_range"].items()}
            H["A2_spearman"] = {kk: round(vv, 3) for kk, vv in S[tag]["spearman_rho"].items()}
            H["A2_box"] = {kk: [round(a, 3) for a in vv] for kk, vv in S[tag]["survivor_box"].items()}
            H["A2_survivor_w"] = {kk: vv for kk, vv in S[tag]["survivor_w_counts"].items() if vv}
            H["A2_cond"] = {kk: [vv[0], round(vv[1], 3)] for kk, vv in S[tag]["cond"].items()}
            H["A2_surv_e_gt_0.02"] = S[tag]["survivors_e_gt_0.02"]
        else:
            H[f"A2_{tag}_P"] = round(k / n, 4)
    # elasticity of a plain log-linear fit recomputed independently
    D = json.load(open(RESXR / "a2_lhs_primary.json")); d = D["draws"]; R = D["ranges"]
    X = np.column_stack([np.ones(len(d))] + [((np.log([x[k] for x in d]) - np.log(R[k][0])) / (np.log(R[k][1]) - np.log(R[k][0]))) if k == "sigma"
                                              else ((np.array([x[k] for x in d]) - R[k][0]) / (R[k][1] - R[k][0])) for k in ("p", "h", "sigma", "e", "w", "r")])
    ly = np.log(np.clip(np.max([[x["eer_N1"], x["eer_N2"], x["eer_N3"]] for x in d], axis=1), 1e-4, None))
    b = np.linalg.lstsq(X, ly, rcond=None)[0][1:] * 0.1
    chk("A2 elasticities (OLS ln worst-EER on range-scaled parameters x 0.1) recomputed", all(abs(b[i] - S["primary"]["elasticity_per10pct_range"][k]) < 1e-9 for i, k in enumerate(("p", "h", "sigma", "e", "w", "r"))))
    from src.xr import a2_lhs
    a2_lhs._init()
    c1 = a2_lhs.one((0, 0.01, 1.0, 0.5, 0.0, 3, 1.0, 5))   # X1 survivor cell (3, 0.5, 0) at the realistic point, warp-aware
    c2 = a2_lhs.one((1, 0.01, 1.0, 1.0, 0.1, 5, 1.0, 6))   # X1 operating cell
    w1 = max(c1["eer_N1"], c1["eer_N2"], c1["eer_N3"])
    chk("A2 control: the LHS simulator reproduces X1's operating-cell N3 EER (0.2605) within 0.04 and the survivor cell (3,0.5,0) worst EER (0.0315) within 0.03",
        abs(c2["eer_N3"] - 0.2605) < 0.04 and abs(w1 - 0.0315) < 0.03, f"op N3 {c2['eer_N3']:.3f}, survivor worst {w1:.3f}")
    chk("A2 survivors all have hop sd < 1.0 base and w <= 5 (consistent with X1's tolerance map)", S["primary"]["survivor_box"]["h"][1] < 1.0 and S["primary"]["survivor_box"]["w"][1] <= 5)
