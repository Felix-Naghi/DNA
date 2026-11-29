"""Q3 degeneracy structure: which windows collapse together and why. Reads xr1_q3_D.npz (primary)."""
import json
import numpy as np
from scipy.stats import spearmanr
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
from src.xr.xr_common import *
from src.xr.xr1_q3 import thr, nonoverlap

def feats(b):
    runs = np.diff(np.flatnonzero(np.diff(np.concatenate([[-1], b, [-1]])) != 0))
    p = np.bincount(runs) / len(runs); p = p[p > 0]
    c = b - b.mean(); ac = [abs((c[:-l] * c[l:]).mean()) / (c.var() + 1e-12) for l in range(2, 51)]
    return dict(gc=float(b.mean()), run_entropy=float(-(p * np.log2(p)).sum()), max_run=int(runs.max()),
                ac_peak=float(max(ac)), ac_lag=int(2 + int(np.argmax(ac))))

def main():
    Z = np.load(RESXR / "xr1_q3_D.npz"); gid, off = Z["gid"], Z["off"]
    g = oww(); names = ["OWW-2", "OWW-1"]; bits = {k: to_bits(g[k]) for k in names}; Ls = {0: len(bits["OWW-2"]), 1: len(bits["OWW-1"])}
    B = np.stack([windows(bits[names[i]], [o])[0] for i, o in zip(gid, off)])
    F = [feats(b) for b in B]
    M = nonoverlap(gid, off, Ls)
    out = {}
    for (w, s, e) in [(3, 1.0, 0.0), (10, 0.5, 0.0), (5, 1.0, 0.0)]:
        D = Z[f"D|{w}|dcblind"].astype(float); conf = (D < thr(s, e, w)) & M
        deg = conf.sum(1) / np.maximum(M.sum(1), 1)
        ncomp, lab = connected_components(csr_matrix(conf), directed=False)
        sizes = np.sort(np.bincount(lab))[::-1]
        T = run_mean(B, w); energy = ((T - T.mean(1, keepdims=True)) ** 2).sum(1)
        nn = np.where(M, D, np.inf).min(1)
        res = dict(w=w, sigma=s, e=e, n_windows=len(B), n_components=int(ncomp), top_component_sizes=[int(x) for x in sizes[:5]],
                   mean_confusable_fraction=float(deg.mean()))
        for name, v in [("signal_energy", energy)] + [(k, [f[k] for f in F]) for k in F[0]]:
            r = spearmanr(deg, v); res[f"spearman_conf_vs_{name}"] = [float(r.statistic), float(r.pvalue)]
        low = np.argsort(nn)[: max(1, len(B) // 10)]
        res["lowest_decile_nn_dist"] = [float(nn[low].min()), float(nn[low].max())]
        res["lowest_decile_windows"] = [dict(genome=names[gid[i]] if False else ["OWW-2", "OWW-1"][gid[i]], offset=int(off[i]),
                                              nn_dist=float(nn[i]), confusable_fraction=float(deg[i]), **F[i]) for i in low[:12]]
        res["decile_means"] = {k: [float(np.mean([F[i][k] for i in low])), float(np.mean([f[k] for f in F]))] for k in F[0]}
        out[f"w{w}_s{s}_e{e}"] = res
    json.dump(out, open(RESXR / "xr1_q3_degeneracy.json", "w"), indent=1)
    for k, r in out.items():
        print(k, "comps", r["n_components"], r["top_component_sizes"], "conf frac", round(r["mean_confusable_fraction"], 3))
        print("  spearman:", {x.replace('spearman_conf_vs_', ''): round(v[0], 2) for x, v in r.items() if x.startswith('spearman')})
        print("  lowest decile vs all (gc, run_entropy, max_run):", {k2: [round(a, 2) for a in v] for k2, v in r['decile_means'].items() if k2 in ('gc', 'run_entropy', 'max_run')})
main()
