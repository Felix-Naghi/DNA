"""X2 reduction: K*, error budget, SiN derived requirement, wall-clock arithmetic, comparability verdict (rule in PLAN_xreader.md X2)."""
import json
import numpy as np
import pandas as pd
from src.xr.xr_common import *
from src.xr.x2_fork import KS, CELLS

T_READ_MIN = 8.0                  # ASSUMED, PROJECT_SUMMARY s11
CAPTURE_PER_S_PER_NM = (0.1, 10.0)  # ASSUMED band, part_q41.py
CONC_NM = 1.0                     # CHOSEN illustrative concentration
SIN_EVENTS = 20


def main():
    Z = np.load(RESXR / "x2_fork_scores.npz")
    rows = []
    for (w, s, e) in CELLS:
        for dec in ("WA", "MM"):
            for k in KS:
                pos = Z[f"{w}|{s}|{e}|{k}|{dec}|pos"].astype(float)
                ee = {}
                for c in ("N1", "N2", "N3"):
                    a, er = auc_eer(pos, Z[f"{w}|{s}|{e}|{k}|{dec}|{c}"].astype(float)); ee[c] = er
                rows.append(dict(w=w, sigma=s, e=e, dec=dec, K=k, **{f"eer_{c}": round(v, 4) for c, v in ee.items()},
                                 worst=round(max(ee.values()), 4)))
    df = pd.DataFrame(rows); df.to_csv(RESXR / "x2_fork_table.csv", index=False)
    kstar = {}
    for (w, s, e) in CELLS:
        for dec in ("WA", "MM"):
            d = df[(df.w == w) & (df.sigma == s) & (df.e == e) & (df.dec == dec) & (df.worst <= 0.05)]
            kstar[f"{w}|{s}|{e}|{dec}"] = int(d.K.min()) if len(d) else None
    # error budget at the operating cell, X1 grid (OWW-2, n=2000, WA)
    x1 = pd.read_csv(RESXR / "x1_table.csv")
    bud = {}
    for lab, (p, h) in {"noise+flips only": (0.0, 0.0), "+ slip 0.01": (0.01, 0.0), "+ hop 1.0": (0.0, 1.0), "+ slip and hop (realistic)": (0.01, 1.0)}.items():
        r = x1[(x1.genome == "OWW-2") & (x1.n == 2000) & (x1.decoder == "WA") & (x1.w == 5) & (x1.sigma == 1.0) & (x1.e == 0.1) & (x1.p_slip == p) & (x1.s_hop == h) & (x1.cls == "N3")]
        bud[lab] = float(r.eer.iloc[0])
    # error budget at the best survivor (3, 0.5, 0.0)
    bud2 = {}
    for lab, (p, h) in {"noise only": (0.0, 0.0), "+ slip 0.01": (0.01, 0.0), "+ hop 1.0": (0.0, 1.0), "+ slip and hop (realistic)": (0.01, 1.0)}.items():
        r = x1[(x1.genome == "OWW-2") & (x1.n == 2000) & (x1.decoder == "WA") & (x1.w == 3) & (x1.sigma == 0.5) & (x1.e == 0.0) & (x1.p_slip == p) & (x1.s_hop == h) & (x1.cls == "N3")]
        bud2[lab] = float(r.eer.iloc[0])
    sin = json.load(open(RESXR / "x2_sin_derived.json"))
    cap_s = [SIN_EVENTS / (r * CONC_NM) for r in CAPTURE_PER_S_PER_NM]
    wall = dict(
        fork_serial_min={k: (v * T_READ_MIN if v else None) for k, v in kstar.items() if k.endswith("WA")},
        fork_parallel_min=T_READ_MIN,
        sin_capture_s_range=[min(cap_s), max(cap_s)], sin_translocation="unmeasured (bench step M4)")
    # comparability rule: AT A POINT needs MEASURED dominant parameters on both sides. Flags come from files (P12; K1 unpassed).
    flags = dict(sin_s_b_measured=False, sin_basis="bracket [0.0141, 0.0266] from published pores (Q49B)",
                 fork_sigma_z_measured=False, fork_w_measured=False, fork_slip_hop_measured=False, basis="K1-K5 unpassed")
    point = all(v for k, v in flags.items() if k.endswith("measured"))
    # registered rule: CONDITIONAL iff both sides can be expressed in reads and hours per verified claim at EER<=0.05
    common_units = all(v is not None for k, v in kstar.items() if k.endswith("WA")) and all(v is not None for v in sin["a_pos_star"].values())
    verdict = "AT A POINT" if point else ("CONDITIONALLY COMPARABLE" if common_units else "NOT COMPARABLE")
    S = dict(kstar=kstar, error_budget_op_cell_N3_WA=bud, error_budget_survivor_w3_s0p5_e0_N3_WA=bud2, sin=sin, wall=wall,
             flags=flags, verdict=verdict, t_read_min=T_READ_MIN, sin_events=SIN_EVENTS, conc_nM=CONC_NM)
    json.dump(S, open(RESXR / "x2_summary.json", "w"), indent=1)
    print(json.dumps(dict(kstar=kstar, bud=bud, bud2=bud2, verdict=verdict, wall=wall), indent=1))
    print(df[df.dec == "WA"].to_string())


if __name__ == "__main__":
    main()
