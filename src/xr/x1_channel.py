"""X1 (PLAN_xreader.md QUEUE 2, row XR3): Task 1 Q1 verification with registry slip and fork hopping.
Channel model and both decoders are as registered BEFORE this code was run. Primary tables -> results/xr/x1_*.
"""
import json, sys, time, itertools
import numpy as np
from src.xr.xr_common import *
from src.xr.xr1_q12 import arm_scores_claim, SHIFT_NEAR

M = 12            # generator margin / clip on cumulative slip (CHOSEN)
DEC = 8           # decoder drift range (CHOSEN)
REAL = (0.01, 1.0)  # REALISTIC POINT (p_slip, s_hop): CHOSEN, ASSUMED
P_GRID = (0.0, 0.005, 0.01, 0.02)
H_GRID = (0.0, 0.5, 1.0, 2.0)
CLASSES = ("N1", "N2", "N3", "N4")


def ext_windows(bits, offs):
    L = len(bits)
    idx = (np.asarray(offs)[:, None] - M + np.arange(WIN + 2 * M)[None, :]) % L
    return bits[idx]


def channel_reads(rng, E, orient, w, sigma, e, p, s_hop):
    """E (n, WIN+2M) extended sense-frame bits centred on the claim window. Slip, flips, sliding mean, hop, noise."""
    n = E.shape[0]
    if p > 0:
        step = (rng.random((n, WIN)) < p) * rng.choice([-1, 1], (n, WIN))
        d = np.zeros((n, WIN), dtype=np.int64)
        cur = np.zeros(n, dtype=np.int64)
        for i in range(1, WIN):
            cur = np.clip(cur + step[:, i], -M, M)
            d[:, i] = cur
    else:
        d = np.zeros((n, WIN), dtype=np.int64)
    i = np.arange(WIN)[None, :]
    fwd = (orient > 0)[:, None]
    idx = np.where(fwd, M + i + d, M + (WIN - 1) - i - d)
    idx = np.clip(idx, 0, WIN + 2 * M - 1)
    b = np.take_along_axis(E, idx, axis=1)
    if e > 0:
        b = b ^ (rng.random(b.shape) < e).astype(b.dtype)
    m = WIN - w + 1
    if s_hop > 0:
        c = np.cumsum(np.pad(b.astype(np.float64), ((0, 0), (1, 0))), axis=1)
        h = np.rint(s_hop * rng.standard_normal((n, m))).astype(np.int64)
        st = np.clip(np.arange(m)[None, :] + h, 0, WIN - w)
        x = (np.take_along_axis(c, st + w, axis=1) - np.take_along_axis(c, st, axis=1)) / w
    else:
        x = run_mean(b, w)
    return x + sigma * rng.standard_normal(x.shape)


def wa_loglik(y, T, p, sigma):
    """Forward algorithm. y (n,m); T (n,K,m) template at each drift state (K = 2*DEC+1, centre = drift 0).
    Returns log-likelihood up to the constant shared with the null model."""
    n, K, m = T.shape
    c = K // 2
    ll = np.zeros(n)
    a = np.zeros((n, K)); a[:, c] = 1.0
    for j in range(m):
        le = -(y[:, j:j + 1] - T[:, :, j]) ** 2 / (2 * sigma ** 2)
        if j == 0:
            sh = le.max(1, keepdims=True)
            a = a * np.exp(le - sh)
        else:
            nxt = a * (1 - p)
            nxt[:, 1:] += a[:, :-1] * (p / 2)
            nxt[:, :-1] += a[:, 1:] * (p / 2)
            sh = le.max(1, keepdims=True)
            a = nxt * np.exp(le - sh)
        s = a.sum(1)
        a = a / s[:, None]
        ll += np.log(s) + sh[:, 0]
    return ll


def wa_scores(y, claim, Tp, L, p, sigma, g, dc=False, chunk=1000):
    n, m = y.shape
    ds = np.arange(-DEC, DEC + 1)
    out_o = np.empty(n); out_d = np.empty(n) if dc else None
    for s0 in range(0, n, chunk):
        sl = slice(s0, min(n, s0 + chunk))
        yy = y[sl]; cl = claim[sl]
        Tf = Tp[(cl[:, None] + ds[None, :]) % L]                       # (nc,K,m) forward
        Tr = Tp[(cl[:, None] - ds[None, :]) % L][:, :, ::-1]           # reverse
        lln = -((yy - g) ** 2).sum(1) / (2 * sigma ** 2)
        lf = wa_loglik(yy, Tf, p, sigma); lr = wa_loglik(yy, Tr, p, sigma)
        out_o[sl] = np.maximum(lf, lr) - lln
        if dc:
            ycc = yy - yy.mean(1, keepdims=True)
            cf = Tf - Tf[:, DEC:DEC + 1, :].mean(-1, keepdims=True)
            cr = Tr - Tr[:, DEC:DEC + 1, :].mean(-1, keepdims=True)
            lf2 = wa_loglik(ycc, cf, p, sigma); lr2 = wa_loglik(ycc, cr, p, sigma)
            out_d[sl] = np.maximum(lf2, lr2) + (ycc ** 2).sum(1) / (2 * sigma ** 2)
    return out_o, out_d


def run_cell(bits, other, w, sigma, e, p, s_hop, rng, N, dc=False):
    """Returns {decoder: {class|pos: scores}} for ordered MM and WA (+ dcblind, count at dc=True)."""
    L = len(bits)
    Tp = templates(bits, np.arange(L), w).astype(np.float32)
    Tall = np.concatenate([Tp, Tp[:, ::-1]], axis=0).astype(np.float64)
    g = float(bits.mean())
    orient = rng.choice([-1, 1], N)
    claim = rng.integers(0, L, N)
    srcs = {}
    srcs["pos"] = ext_windows(bits, claim)
    d1 = rng.integers(10, L // 2 + 1, N) * rng.choice([-1, 1], N)
    srcs["N1"] = ext_windows(bits, (claim + d1) % L)
    oc = rng.integers(0, len(other), N)
    srcs["N2"] = ext_windows(other, oc)
    E3 = ext_windows(bits, claim).copy()
    core = E3[:, M:M + WIN]
    E3[:, M:M + WIN] = np.take_along_axis(core, np.argsort(rng.random(core.shape), axis=1), axis=1)
    srcs["N3"] = E3
    d4 = rng.choice(SHIFT_NEAR, N) * rng.choice([-1, 1], N)
    srcs["N4"] = ext_windows(bits, (claim + d4) % L)
    res = {"MM": {}, "WA": {}}
    if dc:
        res["MM_dc"] = {}; res["WA_dc"] = {}; res["count"] = {}
    for k, E in srcs.items():
        y = channel_reads(rng, E, orient, w, sigma, e, p, s_hop)
        Tc2 = np.stack([Tall[claim], Tall[claim + L]], axis=1)
        arms = arm_scores_claim(y, Tc2, g, sigma)
        res["MM"][k] = arms["ordered"].astype(np.float32)
        wo, wd = wa_scores(y, claim, Tp, L, p, sigma, g, dc=dc)
        res["WA"][k] = wo.astype(np.float32)
        if dc:
            res["MM_dc"][k] = arms["dcblind"].astype(np.float32)
            res["WA_dc"][k] = wd.astype(np.float32)
            res["count"][k] = arms["count"].astype(np.float32)
    return res


def main(argv):
    mode = argv[1]
    g = oww(); names = ["OWW-2", "OWW-1"]
    bits = {k: to_bits(g[k]) for k in names}
    if mode == "point":                      # one (p, s_hop) point, both genomes, n=4000
        p, s_hop, N = float(argv[2]), float(argv[3]), 4000
        gens = names
    elif mode == "grid":                     # one (p, s_hop) point, OWW-2, n=2000
        p, s_hop, N = float(argv[2]), float(argv[3]), 2000
        gens = ["OWW-2"]
    else:
        raise SystemExit("mode point|grid")
    tag = f"p{p}_h{s_hop}_{mode}"
    sc = {}; t0 = time.time()
    for gi, k in enumerate(gens):
        other = bits[[x for x in names if x != k][0]]
        for ci, (w, s, e) in enumerate(itertools.product(W_GRID, SIGMA_GRID, E_GRID)):
            seed = 700000 + 100000 * (0 if mode == "point" else 1) + 1000 * gi + ci + int(1e4 * p) + int(100 * s_hop)
            rng = np.random.default_rng(seed)
            dc = (mode == "point" and (w, s, e) == OP)
            res = run_cell(bits[k], other, w, s, e, p, s_hop, rng, N, dc=dc)
            for dec, d in res.items():
                for cls, v in d.items():
                    sc[f"{k}|{w}|{s}|{e}|{dec}|{cls}"] = v
        print(tag, k, "done", round(time.time() - t0), "s", flush=True)
    np.savez_compressed(RESXR / f"x1_scores_{tag}.npz", **sc)
    json.dump(dict(p_slip=p, s_hop=s_hop, N=N, mode=mode, seed_rule="700000+100000*[grid]+1000*gi+ci+1e4*p+100*s_hop", M=M, DEC=DEC),
              open(RESXR / f"x1_meta_{tag}.json", "w"))


if __name__ == "__main__":
    main(sys.argv)
