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
    pr, ch, top = loop_tree(db)
    # tree: ext node 'X' connected to top-level pairs; pair node connected to children. node weight 1 per pair.
    adj = {"X": [("p", p) for p in top]}
    for p in pr:
        adj[("p", p)] = [("p", c) for c in ch[p]]
    nbr = {}
    for a, bs in adj.items():
        for b in bs:
            nbr.setdefault(a, []).append(b)
            nbr.setdefault(b, []).append(a)
    w = lambda n: 0 if n == "X" else 1

    def far(src):
        best = {src: w(src)}
        stack = [src]
        prev = {src: None}
        while stack:
            u = stack.pop()
            for v in nbr.get(u, []):
                if v not in best:
                    best[v] = best[u] + w(v)
                    prev[v] = u
                    stack.append(v)
        e = max(best, key=best.get)
        return e, best[e]
    a, _ = far("X")
    b, wt = far(a)
    return dict(pairs_on_axis=int(wt), total_pairs=len(pr), axis_fraction=wt / len(pr))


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
