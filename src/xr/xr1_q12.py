"""Task 1, Q1 (verification, GATED) and Q2 (localisation). See PLAN_xreader.md. Primary tables -> results/xr/."""
import json, sys, time, itertools
import numpy as np
from src.xr.xr_common import *

N = 4000
SHIFT_NEAR = (1, 2, 3, 5)
ARMS = ("ordered", "dcblind", "count")


def tmpl_all(bits, w):
    L = len(bits)
    Tp = templates(bits, np.arange(L), w)
    return np.concatenate([Tp, Tp[:, ::-1]], axis=0)          # (2L, m): [+ offsets | - offsets]


def arm_scores_claim(y, Tc2, g, sigma):
    """y (n,m); Tc2 (n,2,m) claim templates (both orientations). Returns dict arm->(n,) LLR."""
    out = {}
    m = y.shape[1]
    ll = -((y[:, None, :] - Tc2) ** 2).sum(-1) / (2 * sigma ** 2)
    lln = -((y - g) ** 2).sum(-1) / (2 * sigma ** 2)
    out["ordered"] = ll.max(1) - lln
    yc = y - y.mean(1, keepdims=True)
    Tcc = Tc2 - Tc2.mean(-1, keepdims=True)
    llc = -((yc[:, None, :] - Tcc) ** 2).sum(-1) / (2 * sigma ** 2)
    out["dcblind"] = llc.max(1) + ((yc ** 2).sum(-1) / (2 * sigma ** 2))
    yb = y.mean(1); tb = Tc2.mean(-1)[:, 0]
    out["count"] = m * ((yb - g) ** 2 - (yb - tb) ** 2) / (2 * sigma ** 2)
    return out


def q1(bits, other, w, sigma, e, rng):
    L = len(bits); g = float(bits.mean())
    Tall = tmpl_all(bits, w)
    res = {}

    def run(src_bits_fn, claim):
        wb, orient = src_bits_fn
        y = gen_reads(rng, wb, orient, w, sigma, e)
        Tc2 = np.stack([Tall[claim], Tall[claim + L]], axis=1)
        return arm_scores_claim(y, Tc2, g, sigma)

    orient = rng.choice([-1, 1], N)
    claim = rng.integers(0, L, N)
    pos = run((windows(bits, claim), orient), claim)
    negs = {}
    d = rng.integers(10, L // 2 + 1, N) * rng.choice([-1, 1], N)
    negs["N1"] = run((windows(bits, (claim + d) % L), orient), claim)
    oc = rng.integers(0, len(other), N)
    negs["N2"] = run((windows(other, oc), orient), claim)
    wb = windows(bits, claim)
    perm = np.argsort(rng.random(wb.shape), axis=1)
    negs["N3"] = run((np.take_along_axis(wb, perm, axis=1), orient), claim)
    d4 = rng.choice(SHIFT_NEAR, N) * rng.choice([-1, 1], N)
    negs["N4"] = run((windows(bits, (claim + d4) % L), orient), claim)
    return pos, negs


def q2(bits, w, sigma, e, rng, null=False):
    L = len(bits); Tall = tmpl_all(bits, w)
    n2 = (Tall ** 2).sum(1)
    Tc = Tall - Tall.mean(1, keepdims=True); n2c = (Tc ** 2).sum(1)
    tb = Tall.mean(1)
    true_o = rng.integers(0, L, N); orient = rng.choice([-1, 1], N)
    wb = windows(bits, true_o)
    if null:
        wb = np.take_along_axis(wb, np.argsort(rng.random(wb.shape), axis=1), axis=1)
    y = gen_reads(rng, wb, orient, w, sigma, e)
    out = {}
    m = y.shape[1]
    S_o = (y @ Tall.T - 0.5 * n2) / sigma ** 2
    yc = y - y.mean(1, keepdims=True)
    S_d = (yc @ Tc.T - 0.5 * n2c) / sigma ** 2
    S_c = -m * (y.mean(1)[:, None] - tb[None, :]) ** 2 / (2 * sigma ** 2) + 1e-9 * rng.random((N, 2 * L))
    for arm, S in (("ordered", S_o), ("dcblind", S_d), ("count", S_c)):
        best = S.argmax(1); bo = best % L
        err = circ_dist(bo, true_o, L)
        # margin: best minus best candidate >10 nt away (offset circ dist)
        offs = np.arange(2 * L) % L
        far = circ_dist(offs[None, :], bo[:, None], L) > 10
        second = np.where(far, S, -np.inf).max(1)
        out[arm] = dict(err=err.astype(np.int16), margin=(S.max(1) - second).astype(np.float32),
                        orient_ok=((best >= L) == (orient < 0)).astype(np.int8))
    return out


def main():
    g = oww(); names = ["OWW-2", "OWW-1"]
    bits = {k: to_bits(g[k]) for k in names}
    assert all(b is not None for b in bits.values())
    sc = {}; q1tab = []; q2store = {}
    t0 = time.time()
    for gi, k in enumerate(names):
        other = bits[[x for x in names if x != k][0]]
        for ci, (w, s, e) in enumerate(itertools.product(W_GRID, SIGMA_GRID, E_GRID)):
            rng = np.random.default_rng(1000 * gi + ci + 1)
            pos, negs = q1(bits[k], other, w, s, e, rng)
            for arm in ARMS:
                for cls in ("N1", "N2", "N3", "N4"):
                    sc[f"q1|{k}|{w}|{s}|{e}|{arm}|pos"] = pos[arm].astype(np.float32)
                    sc[f"q1|{k}|{w}|{s}|{e}|{arm}|{cls}"] = negs[cls][arm].astype(np.float32)
            rng2 = np.random.default_rng(5000 + 1000 * gi + ci)
            for tag, null in (("real", False), ("null", True)):
                o = q2(bits[k], w, s, e, rng2, null=null)
                for arm in ARMS:
                    for f in ("err", "margin", "orient_ok"):
                        sc[f"q2|{k}|{w}|{s}|{e}|{tag}|{arm}|{f}"] = o[arm][f]
        print(k, "done", round(time.time() - t0), "s", flush=True)
    np.savez_compressed(RESXR / "xr1_q12_scores.npz", **sc)
    json.dump(dict(N=N, W=W_GRID, SIGMA=SIGMA_GRID, E=E_GRID, arms=ARMS, genomes={k: len(bits[k]) for k in names},
                   genome_gc={k: float(bits[k].mean()) for k in names}),
              open(RESXR / "xr1_q12_meta.json", "w"), indent=1)

if __name__ == "__main__":
    main()
