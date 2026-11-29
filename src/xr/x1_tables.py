"""Reduce results/xr/x1_scores_*.npz to results/xr/x1_table.csv and x1_summary.json (registered gate, tolerance map)."""
import csv, glob, json, itertools, re
import numpy as np
from src.xr.xr_common import *
from src.xr.x1_channel import REAL, P_GRID, H_GRID


def main():
    rows = []
    for f in sorted(glob.glob(str(RESXR / "x1_scores_*.npz"))):
        meta = json.load(open(f.replace("x1_scores_", "x1_meta_").replace(".npz", ".json")))
        Z = np.load(f)
        keys = set(Z.files)
        gens = sorted({k.split("|")[0] for k in keys})
        for gname in gens:
            for w, s, e in itertools.product(W_GRID, SIGMA_GRID, E_GRID):
                for dec in ("MM", "WA", "MM_dc", "WA_dc", "count"):
                    kp = f"{gname}|{w}|{s}|{e}|{dec}|pos"
                    if kp not in keys:
                        continue
                    pos = Z[kp].astype(np.float64)
                    for cls in CLASSES_ALL:
                        neg = Z[f"{gname}|{w}|{s}|{e}|{dec}|{cls}"].astype(np.float64)
                        a, er = auc_eer(pos, neg)
                        rows.append(dict(genome=gname, w=w, sigma=s, e=e, p_slip=meta["p_slip"], s_hop=meta["s_hop"], n=meta["N"],
                                         decoder=dec, cls=cls, auc=round(a, 4), eer=round(er, 4)))
    with open(RESXR / "x1_table.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
    print(len(rows), "rows")
    summarise(rows)


def summarise(rows):
    import pandas as pd
    df = pd.DataFrame(rows)
    S = {}
    # registered gate at the REALISTIC POINT, WA decoder, OWW-2, from the n=4000 'point' run
    pt = df[(df.genome == "OWW-2") & (df.n == 4000) & (df.p_slip == REAL[0]) & (df.s_hop == REAL[1]) & (df.decoder == "WA")]
    cells = []
    for (w, s, e), g in pt.groupby(["w", "sigma", "e"]):
        ee = {c: float(g[g.cls == c].eer.iloc[0]) for c in ("N1", "N2", "N3")}
        cells.append(dict(w=int(w), sigma=float(s), e=float(e), eer=ee, clears=all(v <= 0.05 for v in ee.values())))
    S["realistic_cells_WA"] = cells
    S["realistic_WA_survivors"] = [[c["w"], c["sigma"], c["e"]] for c in cells if c["clears"]]
    S["realistic_verdict"] = "SURVIVES" if S["realistic_WA_survivors"] else "KILL"
    mm = df[(df.genome == "OWW-2") & (df.n == 4000) & (df.p_slip == REAL[0]) & (df.s_hop == REAL[1]) & (df.decoder == "MM")]
    S["realistic_MM_survivors"] = [[int(w), float(s), float(e)] for (w, s, e), g in mm.groupby(["w", "sigma", "e"])
                                   if all(float(g[g.cls == c].eer.iloc[0]) <= 0.05 for c in ("N1", "N2", "N3"))]
    # tolerance map from the n=2000 grid (OWW-2), WA and MM
    gr = df[(df.genome == "OWW-2") & (df.n == 2000)]
    tol = {}
    for dec in ("WA", "MM"):
        for (w, s, e), g in gr[gr.decoder == dec].groupby(["w", "sigma", "e"]):
            ok = []
            for (p, h), gg in g.groupby(["p_slip", "s_hop"]):
                if all(float(gg[gg.cls == c].eer.iloc[0]) <= 0.05 for c in ("N1", "N2", "N3")):
                    ok.append([float(p), float(h)])
            tol[f"{dec}|{int(w)}|{s}|{e}"] = ok
    S["tolerance_map"] = tol
    json.dump(S, open(RESXR / "x1_summary.json", "w"), indent=1)
    print("realistic verdict:", S["realistic_verdict"], S["realistic_WA_survivors"], "| MM:", S["realistic_MM_survivors"])


CLASSES_ALL = ("N1", "N2", "N3", "N4")

if __name__ == "__main__":
    main()
