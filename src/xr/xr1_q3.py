"""Task 1, Q3 discrimination. Primary tables -> results/xr/xr1_q3_*.{npz,csv,json}"""
import csv, json, itertools
import numpy as np
from scipy.spatial.distance import cdist
from scipy.stats import norm
from src.xr.xr_common import *

ZEPS = float(norm.isf(EPS))
STRIDE = 10
# A1-2: the Gaussian pairwise formula behind H3a/H3b/H3c is validated by simulation only at e=0 (xr1_q3_pairwise_check.py);
# at e=0.1 it understates pair error ~2.4x, so analytic rows exist for e=0 ONLY. Monte Carlo rows keep both e.
E_ANALYTIC = (0.0,)


def pair_D(T):
    """orientation-minimised Euclidean distance matrix for traces T (n,m); arms ordered, dcblind, count."""
    m = T.shape[1]
    def dd(X): return np.minimum(cdist(X, X), cdist(X, X[:, ::-1]))
    Tc = T - T.mean(1, keepdims=True)
    tb = T.mean(1)
    return dict(ordered=dd(T), dcblind=dd(Tc), count=np.abs(tb[:, None] - tb[None, :]) * np.sqrt(m))


def thr(s, e, w):
    return 2 * np.sqrt(s ** 2 + e / w) * ZEPS


def nonoverlap(gid, off, Ls):
    n = len(gid); M = np.ones((n, n), bool)
    same = gid[:, None] == gid[None, :]
    Lg = np.array([Ls[g] for g in gid])
    d = np.abs(off[:, None] - off[None, :]); d = np.minimum(d, Lg[:, None] - d)
    M &= ~(same & (d < WIN)); np.fill_diagonal(M, False)
    return M


def greedy_set(conf):
    A = conf.copy(); alive = np.ones(len(A), bool); chosen = 0
    while alive.any():
        deg = (A & alive[None, :]).sum(1); deg = np.where(alive, deg, 10 ** 9)
        i = int(np.argmin(deg)); chosen += 1
        alive[i] = False; alive &= ~A[i]
    return chosen


def main():
    g = oww(); names = ["OWW-2", "OWW-1"]
    bits = {k: to_bits(g[k]) for k in names}; Ls = {k: len(bits[k]) for k in names}
    store = {}; rows = []; mc_rows = []; shift_rows = []
    panels = {}
    for k in names:
        offs = np.arange(0, Ls[k], STRIDE)
        panels[k] = (np.full(len(offs), names.index(k)), offs)
    gid = np.concatenate([panels[k][0] for k in names]); off = np.concatenate([panels[k][1] for k in names])
    Lg = {i: Ls[names[i]] for i in range(2)}
    # catalogue sample
    cat = read_fasta(OBELISK / "obelisk_catalog.fasta")
    cn = sorted(cat); rng = np.random.default_rng(CAT_SEED)
    pick = [cn[i] for i in rng.choice(len(cn), 300, replace=False)]
    cwin = []
    for nm in pick:
        b = to_bits(cat[nm])
        if b is None: continue
        for o in range(0, len(b) - WIN + 1, WIN): cwin.append(b[o:o + WIN])
    cwin = np.array(cwin)
    json.dump(dict(catalogue_total=len(cn), sampled=pick, n_windows=len(cwin)), open(RESXR / "xr1_q3_catalogue_meta.json", "w"))
    cgid = np.arange(len(cwin)); coff = np.zeros(len(cwin), int)   # each its own 'genome' for non-overlap purposes
    Dmats = {}
    for w in W_GRID:
        Tpool = np.concatenate([templates(bits[k], panels[k][1], w) for k in names])
        D = pair_D(Tpool)
        for arm in D: store[f"D|{w}|{arm}"] = D[arm].astype(np.float32)
        Tc = run_mean(cwin, w); Dc = pair_D(Tc)
        for s, e in itertools.product(SIGMA_GRID, E_ANALYTIC):
            th = thr(s, e, w)
            for arm in ("ordered", "dcblind", "count"):
                # per genome (own panel, non-overlap pairs), pooled (all non-overlap), cross-only, catalogue
                for label, sel in (("OWW-2", gid == 0), ("OWW-1", gid == 1), ("pooled", np.ones(len(gid), bool))):
                    idx = np.where(sel)[0]
                    M = nonoverlap(gid[idx], off[idx], Lg)
                    Dm = D[arm][np.ix_(idx, idx)]
                    iu = np.triu(np.ones_like(M), 1).astype(bool)
                    tot = int((M & iu).sum()); conf = int(((Dm < th) & M & iu).sum())
                    allc = (Dm < th) & ~np.eye(len(idx), dtype=bool)
                    rows.append(dict(panel=label, w=w, sigma=s, e=e, arm=arm, pairs=tot, confusable=conf,
                                     H3a=conf / tot, N_panel=len(idx), H3b_Ndist=greedy_set(allc)))
                Mc = nonoverlap(cgid, coff, {i: 0 for i in cgid}); iu = np.triu(np.ones_like(Mc), 1).astype(bool)
                tot = int((Mc & iu).sum()); conf = int(((Dc[arm] < th) & Mc & iu).sum())
                rows.append(dict(panel="catalogue300", w=w, sigma=s, e=e, arm=arm, pairs=tot, confusable=conf,
                                 H3a=conf / tot, N_panel=len(cwin), H3b_Ndist=-1))
        # shift resolution (H3c): own-shift distances
        for k in names:
            offs = panels[k][1]; Tb = templates(bits[k], offs, w)
            for d in range(1, WIN + 1):
                Ts = templates(bits[k], (offs + d) % Ls[k], w)
                dist = {"ordered": np.minimum(np.linalg.norm(Tb - Ts, axis=1), np.linalg.norm(Tb - Ts[:, ::-1], axis=1))}
                Tbc = Tb - Tb.mean(1, keepdims=True); Tsc = Ts - Ts.mean(1, keepdims=True)
                dist["dcblind"] = np.minimum(np.linalg.norm(Tbc - Tsc, axis=1), np.linalg.norm(Tbc - Tsc[:, ::-1], axis=1))
                for arm, dv in dist.items():
                    for s, e in itertools.product(SIGMA_GRID, E_ANALYTIC):
                        shift_rows.append(dict(genome=k, w=w, sigma=s, e=e, arm=arm, d=d, frac_dist=float((dv >= thr(s, e, w)).mean())))
        # Monte Carlo N-way identification on pooled panel
        Tp = Tpool; Tpa = np.concatenate([Tp, Tp[:, ::-1]]); n2 = (Tpa ** 2).sum(1)
        Tpc = Tpa - Tpa.mean(1, keepdims=True); n2c = (Tpc ** 2).sum(1); tbp = Tpa.mean(1)
        for s, e in itertools.product(SIGMA_GRID, E_GRID):
            r = np.random.default_rng(777 + w * 13 + int(s * 10) + int(e * 100))
            nR = 2000; wi = r.integers(0, len(Tp), nR); orient = r.choice([-1, 1], nR)
            wb = np.stack([windows(bits[names[gid[i]]], [off[i]])[0] for i in wi])
            y = gen_reads(r, wb, orient, w, s, e); m = y.shape[1]
            S = {"ordered": y @ Tpa.T - 0.5 * n2}
            yc = y - y.mean(1, keepdims=True); S["dcblind"] = yc @ Tpc.T - 0.5 * n2c
            S["count"] = -(y.mean(1)[:, None] - tbp[None, :]) ** 2 * m + 1e-9 * r.random((nR, len(Tpa)))
            for arm in S:
                pred = S[arm].argmax(1) % len(Tp)
                acc = float((pred == wi).mean())
                # near-miss tolerance: same genome and |offset diff|<=STRIDE
                same = gid[pred] == gid[wi]
                dd = np.abs(off[pred] - off[wi]); dd = np.minimum(dd, np.array([Lg[x] for x in gid[wi]]) - dd)
                near = float((same & (dd <= STRIDE)).mean())
                mc_rows.append(dict(w=w, sigma=s, e=e, arm=arm, n=nR, N_panel=len(Tp), acc_top1=acc, acc_within_stride=near, chance=1 / len(Tp)))
    np.savez_compressed(RESXR / "xr1_q3_D.npz", gid=gid, off=off, **store)
    for name, rr in (("xr1_q3_table.csv", rows), ("xr1_q3_shift.csv", shift_rows), ("xr1_q3_mc.csv", mc_rows)):
        with open(RESXR / name, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rr[0])); wr.writeheader(); wr.writerows(rr)
    print("rows", len(rows), len(shift_rows), len(mc_rows), "cat windows", len(cwin))

if __name__ == "__main__":
    main()
