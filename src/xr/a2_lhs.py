"""A2 (PLAN_xreader.md QUEUE 3, row XR6): Latin-hypercube test of the X1 survival. Registered before this code ran."""
import json, sys, time
import numpy as np
from multiprocessing import Pool
from scipy.stats import qmc
from src.xr.xr_common import *
from src.xr.x1_channel import ext_windows, channel_reads, wa_scores, M
from src.xr.xr1_q12 import arm_scores_claim, SHIFT_NEAR

N_PER = 1500
SEED = 20261128
PRIORS = {  # name: dict(param -> (lo, hi, scale))
    "primary": dict(p=(0, .02, "u"), h=(0, 2.0, "u"), sigma=(.5, 2.0, "log"), e=(0, .1, "u"), w=(1, 10, "int"), r=(0, 2, "u")),
    "wide": dict(p=(0, .02, "u"), h=(0, 2.0, "u"), sigma=(.1, 2.0, "log"), e=(0, .1, "u"), w=(1, 10, "int"), r=(0, 2, "u")),
    "tight": dict(p=(.005, .015, "u"), h=(.5, 1.5, "u"), sigma=(.5, 2.0, "log"), e=(0, .1, "u"), w=(1, 10, "int"), r=(.5, 1.5, "u")),
}
ORDER = ["p", "h", "sigma", "e", "w", "r"]


def draws(prior, n, seed):
    u = qmc.LatinHypercube(d=6, seed=seed, scramble=True).random(n)
    out = {}
    for j, k in enumerate(ORDER):
        lo, hi, sc = PRIORS[prior][k]
        if sc == "u":
            out[k] = lo + (hi - lo) * u[:, j]
        elif sc == "log":
            out[k] = np.exp(np.log(lo) + (np.log(hi) - np.log(lo)) * u[:, j])
        else:
            out[k] = np.minimum(hi, lo + np.floor((hi - lo + 1) * u[:, j])).astype(int)
    return out


_G = {}


def _init():
    g = oww()
    _G["b2"] = to_bits(g["OWW-2"]); _G["b1"] = to_bits(g["OWW-1"])


def one(args):
    idx, p, h, sigma, e, w, r, seed = args
    bits, other = _G["b2"], _G["b1"]
    L = len(bits)
    rng = np.random.default_rng(seed)
    N = N_PER
    Tp = templates(bits, np.arange(L), w).astype(np.float32)
    Tall = np.concatenate([Tp, Tp[:, ::-1]], axis=0).astype(np.float64)
    gm = float(bits.mean())
    orient = rng.choice([-1, 1], N)
    claim = rng.integers(0, L, N)
    srcs = {"pos": ext_windows(bits, claim)}
    d1 = rng.integers(10, L // 2 + 1, N) * rng.choice([-1, 1], N)
    srcs["N1"] = ext_windows(bits, (claim + d1) % L)
    srcs["N2"] = ext_windows(other, rng.integers(0, len(other), N))
    E3 = ext_windows(bits, claim).copy()
    core = E3[:, M:M + WIN]
    E3[:, M:M + WIN] = np.take_along_axis(core, np.argsort(rng.random(core.shape), axis=1), axis=1)
    srcs["N3"] = E3
    pdec = r * p
    sc = {}
    for k, E in srcs.items():
        y = channel_reads(rng, E, orient, w, sigma, e, p, h)
        if pdec <= 0:
            Tc2 = np.stack([Tall[claim], Tall[claim + L]], axis=1)
            sc[k] = arm_scores_claim(y, Tc2, gm, sigma)["ordered"]
        else:
            sc[k] = wa_scores(y, claim, Tp, L, min(pdec, 0.45), sigma, gm, dc=False)[0]
    res = dict(i=idx, p=p, h=h, sigma=sigma, e=e, w=int(w), r=r)
    for k in ("N1", "N2", "N3"):
        a, ee = auc_eer(sc["pos"], sc[k])
        res["auc_" + k] = a; res["eer_" + k] = ee
    return res


def run(prior, n, tag, procs=7):
    D = draws(prior, n, SEED + {"primary": 0, "wide": 1, "tight": 2}[prior])
    base = {"primary": 900000, "wide": 1900000, "tight": 2900000}[prior]
    args = [(i, float(D["p"][i]), float(D["h"][i]), float(D["sigma"][i]), float(D["e"][i]), int(D["w"][i]), float(D["r"][i]), base + i) for i in range(n)]
    t0 = time.time()
    with Pool(procs, initializer=_init) as pool:
        out = []
        for j, r in enumerate(pool.imap(one, args, chunksize=8)):
            out.append(r)
            if j % 500 == 0:
                print(prior, j, round(time.time() - t0), "s", flush=True)
    json.dump(dict(prior=prior, n=n, N_per_class=N_PER, seed=SEED, ranges={k: list(v) for k, v in PRIORS[prior].items()}, draws=out),
              open(RESXR / f"a2_lhs_{tag}.json", "w"))
    return out


if __name__ == "__main__":
    which = sys.argv[1]
    if which == "primary":
        run("primary", 4000, "primary")
    elif which == "wide":
        run("wide", 2000, "wide")
    elif which == "tight":
        run("tight", 2000, "tight")
