"""X2 (PLAN_xreader.md QUEUE 2, row XR4): FORK-TWEEZER reads-per-verified-claim. K independent re-reads of one molecule,
log-likelihoods summed per orientation (X1 realistic channel, warp-aware and mismatched decoders)."""
import json, sys, time
import numpy as np
from src.xr.xr_common import *
from src.xr.xr1_q12 import SHIFT_NEAR
from src.xr.x1_channel import (M, DEC, REAL, ext_windows, channel_reads, wa_loglik)

KS = (1, 2, 3, 4, 6, 8, 12, 16, 20)
CELLS = ((5, 1.0, 0.1), (3, 0.5, 0.0), (5, 0.5, 0.0), (3, 0.5, 0.1), (5, 0.5, 0.1))
N = 4000
CLS = ("pos", "N1", "N2", "N3")


def per_orient_ll(y, claim, Tp, L, p, sigma, g):
    """Returns (wa (n,2), mm (n,2), null (n,)) log-likelihoods up to the constant shared with the null."""
    ds = np.arange(-DEC, DEC + 1)
    n = len(y)
    wa = np.empty((n, 2)); mm = np.empty((n, 2))
    for s0 in range(0, n, 1000):
        sl = slice(s0, min(n, s0 + 1000)); yy = y[sl]; cl = claim[sl]
        Tf = Tp[(cl[:, None] + ds[None, :]) % L]
        Tr = Tp[(cl[:, None] - ds[None, :]) % L][:, :, ::-1]
        wa[sl, 0] = wa_loglik(yy, Tf, p, sigma); wa[sl, 1] = wa_loglik(yy, Tr, p, sigma)
        mm[sl, 0] = -((yy - Tf[:, DEC, :]) ** 2).sum(1) / (2 * sigma ** 2)
        mm[sl, 1] = -((yy - Tr[:, DEC, :]) ** 2).sum(1) / (2 * sigma ** 2)
    null = -((y - g) ** 2).sum(1) / (2 * sigma ** 2)
    return wa, mm, null


def run(bits, other, w, sigma, e, rng):
    L = len(bits); p, s_hop = REAL
    Tp = templates(bits, np.arange(L), w).astype(np.float32)
    g = float(bits.mean())
    orient = rng.choice([-1, 1], N); claim = rng.integers(0, L, N)
    src = {"pos": ext_windows(bits, claim)}
    d1 = rng.integers(10, L // 2 + 1, N) * rng.choice([-1, 1], N)
    src["N1"] = ext_windows(bits, (claim + d1) % L)
    src["N2"] = ext_windows(other, rng.integers(0, len(other), N))
    E3 = ext_windows(bits, claim).copy(); core = E3[:, M:M + WIN]
    E3[:, M:M + WIN] = np.take_along_axis(core, np.argsort(rng.random(core.shape), axis=1), axis=1)
    src["N3"] = E3
    acc = {k: dict(wa=np.zeros((N, 2)), mm=np.zeros((N, 2)), null=np.zeros(N)) for k in src}
    out = {}
    for k in range(1, max(KS) + 1):
        for cls, E in src.items():
            y = channel_reads(rng, E, orient, w, sigma, e, p, s_hop)
            wa, mm, nl = per_orient_ll(y, claim, Tp, L, p, sigma, g)
            acc[cls]["wa"] += wa; acc[cls]["mm"] += mm; acc[cls]["null"] += nl
        if k in KS:
            for cls in src:
                out[(k, "WA", cls)] = (acc[cls]["wa"].max(1) - acc[cls]["null"]).astype(np.float32)
                out[(k, "MM", cls)] = (acc[cls]["mm"].max(1) - acc[cls]["null"]).astype(np.float32)
    return out


def main():
    g = oww(); bits = {k: to_bits(g[k]) for k in ("OWW-2", "OWW-1")}
    sc = {}; t0 = time.time()
    for ci, (w, s, e) in enumerate(CELLS):
        rng = np.random.default_rng(940000 + ci)
        out = run(bits["OWW-2"], bits["OWW-1"], w, s, e, rng)
        for (k, dec, cls), v in out.items():
            sc[f"{w}|{s}|{e}|{k}|{dec}|{cls}"] = v
        print((w, s, e), "done", round(time.time() - t0), "s", flush=True)
    np.savez_compressed(RESXR / "x2_fork_scores.npz", **sc)
    json.dump(dict(KS=KS, CELLS=CELLS, N=N, realistic=REAL, seed="940000+cell index"), open(RESXR / "x2_fork_meta.json", "w"))


if __name__ == "__main__":
    main()
