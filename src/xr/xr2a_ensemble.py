"""Amendment A2a-1 (PLAN_xreader.md): is the branching of the circular MFE fold robust across the ensemble?
(a) 1000 stochastic-backtrack samples at 37 C, md.circ=1; fraction unbranched (no multiloop, exactly 2 leaf loops).
(b) main axis (longest path in the loop tree) as pairs-on-axis / total pairs, for the MFE structure."""
import sys, json
sys.dont_write_bytecode = True
import numpy as np
import RNA
from src.xr.xr_common import *
from src.xr.xr2a_rod import loop_tree

NS = 1000


def classify(db):
    pr, ch, top = loop_tree(db)
    ml = sum(1 for p in pr if len(ch[p]) >= 2)
    leaves = sum(1 for p in pr if len(ch[p]) == 0) + (1 if len(top) == 1 else 0)
    return dict(multiloops=ml, leaves=leaves, unbranched=bool(ml == 0 and len(top) <= 2 and leaves == 2), n_pairs=len(pr))


def main_axis(db):
    """Main axis = path between two leaf loops with the most base pairs. Loops are tree nodes and base pairs are the EDGES
    between them, so pairs on a path = (loop nodes on the path) - 1. (A2b-2 corrects an earlier node-weight count that
    overcounted by one when the path avoids the exterior loop.)"""
    pr, ch, top = loop_tree(db)
    adj = {"X": [("p", p) for p in top]}
    for p in pr:
        adj[("p", p)] = [("p", c) for c in ch[p]]
    nbr = {}
    for a_, bs in adj.items():
        for b_ in bs:
            nbr.setdefault(a_, []).append(b_)
            nbr.setdefault(b_, []).append(a_)
    leaves = [n for n, v in nbr.items() if len(v) == 1]
    best = 0
    for s_ in leaves:
        dist = {s_: 0}
        st = [s_]
        while st:
            u = st.pop()
            for v in nbr[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    st.append(v)
        best = max(best, max(dist[t] for t in leaves))
    return dict(pairs_on_axis=int(best), total_pairs=len(pr), axis_fraction=best / len(pr))


def main():
    g = oww()
    out = {}
    for name in ("OWW-2", "OWW-1"):
        rna = g[name].replace("T", "U")
        md = RNA.md()
        md.circ = 1
        md.temperature = 37.0
        fc = RNA.fold_compound(rna, md)
        db, mfe = fc.mfe()
        RNA.init_rand(20261128)
        fc.exp_params_rescale(mfe)
        fc.pf()
        RNA.cvar.st_back = 1
        samples = list(fc.pbacktrack(NS))
        cl = [classify(s) for s in samples]
        out[name] = dict(n_samples=len(samples), frac_unbranched=float(np.mean([c["unbranched"] for c in cl])),
                         multiloops_mean=float(np.mean([c["multiloops"] for c in cl])),
                         multiloops_min=int(min(c["multiloops"] for c in cl)),
                         leaves_mean=float(np.mean([c["leaves"] for c in cl])),
                         mfe_axis=main_axis(db), mfe_class=classify(db))
        print(name, json.dumps(out[name]))
    json.dump(out, open(RESXR / "xr2a_ensemble.json", "w"), indent=1)


if __name__ == "__main__":
    main()
