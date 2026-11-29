"""Reduce results/xr/xr1_q12_scores.npz to the primary tables (csv) and the registered gate verdict."""
import csv, json, itertools
import numpy as np
from src.xr.xr_common import *

def main():
    Z = np.load(RESXR / "xr1_q12_scores.npz"); meta = json.load(open(RESXR / "xr1_q12_meta.json"))
    genomes = list(meta["genomes"]); L = meta["genomes"]
    rng = np.random.default_rng(99)
    rows1, rows2 = [], []
    for k in genomes:
        for w, s, e in itertools.product(W_GRID, SIGMA_GRID, E_GRID):
            for arm in meta["arms"]:
                pos = Z[f"q1|{k}|{w}|{s}|{e}|{arm}|pos"].astype(np.float64)
                for cls in ("N1", "N2", "N3", "N4"):
                    neg = Z[f"q1|{k}|{w}|{s}|{e}|{arm}|{cls}"].astype(np.float64)
                    a, er = auc_eer(pos, neg)
                    ci = boot_ci(pos, neg, rng, B=100) if (w, s, e) == OP or (e == 0.0 and (w, s) == (5, 1.0)) else (["", ""], ["", ""])
                    rows1.append(dict(genome=k, w=w, sigma=s, e=e, arm=arm, cls=cls, auc=round(a, 4), eer=round(er, 4),
                                      auc_lo=ci[0][0], auc_hi=ci[0][1], eer_lo=ci[1][0], eer_hi=ci[1][1]))
            for tag in ("real", "null"):
                for arm in meta["arms"]:
                    err = Z[f"q2|{k}|{w}|{s}|{e}|{tag}|{arm}|err"].astype(int)
                    mg = Z[f"q2|{k}|{w}|{s}|{e}|{tag}|{arm}|margin"]
                    ok = Z[f"q2|{k}|{w}|{s}|{e}|{tag}|{arm}|orient_ok"]
                    row = dict(genome=k, w=w, sigma=s, e=e, src=tag, arm=arm, n=len(err),
                               p0=float((err == 0).mean()), p5=float((err <= 5).mean()), p25=float((err <= 25).mean()),
                               median=float(np.median(err)), p90=float(np.percentile(err, 90)), p99=float(np.percentile(err, 99)),
                               orient_acc=float(ok.mean()),
                               chance_p5=11 / L[k], chance_p25=51 / L[k], chance_median=L[k] / 4)
                    order = np.argsort(-mg)
                    for cov in (1.0, 0.9, 0.75, 0.5):
                        keep = order[: int(round(cov * len(err)))]
                        row[f"risk_cov{cov}"] = float((err[keep] > 10).mean())
                    rows2.append(row)
    for name, rows in (("xr1_q1_table.csv", rows1), ("xr1_q2_table.csv", rows2)):
        with open(RESXR / name, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
    # registered gate
    def get(g, cls, arm="ordered"):
        r = [x for x in rows1 if x["genome"] == g and (x["w"], x["sigma"], x["e"]) == OP and x["arm"] == arm and x["cls"] == cls][0]
        return r
    g2 = {c: get("OWW-2", c) for c in ("N1", "N2", "N3", "N4")}
    g1 = {c: get("OWW-1", c) for c in ("N1", "N2", "N3", "N4")}
    passed = all(g2[c]["eer"] <= 0.05 for c in ("N1", "N2", "N3"))
    killed = g2["N3"]["auc"] < 0.75 and g1["N3"]["auc"] < 0.75
    verdict = "PASS" if passed else ("KILL" if killed else "PARTIAL")
    failing = [c for c in ("N1", "N2", "N3") if g2[c]["eer"] > 0.05]
    json.dump(dict(operating_point=dict(w=OP[0], sigma=OP[1], e=OP[2]), verdict=verdict, failing_classes=failing,
                   OWW2={c: [g2[c]["auc"], g2[c]["eer"]] for c in g2}, OWW1={c: [g1[c]["auc"], g1[c]["eer"]] for c in g1}),
              open(RESXR / "xr1_q1_gate.json", "w"), indent=1)
    print(json.dumps(json.load(open(RESXR / "xr1_q1_gate.json"))))

if __name__ == "__main__":
    main()
