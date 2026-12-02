"""C1 Step 2 (XR13): coarse DETECTION of OWW-2 (presence + placement) under the A2 prior. Registered in PLAN_xreader.md before this ran.
Usage (repo root): python -m src.xr.c1_detect primary|wide|tight [n_draws] [procs]   -> results/xr/c1_{prior}.json + c1_{prior}_scores.npz"""
import json, sys, time
import numpy as np
from multiprocessing import Pool
from scipy.stats import qmc
from src.xr.xr_common import *
from src.xr.x1_channel import ext_windows, channel_reads, wa_scores, M
from src.xr.xr1_q12 import arm_scores_claim
from src.xr.a2_lhs import PRIORS, ORDER

N_PER = 1000
SEED = 20261202
G_STEP = 30
CLAIMS = np.arange(0, 1012, G_STEP)          # 34 claim centres (window starts) on OWW-2, L = 1012
N_CAT = 300
KMER = 30
_G = {}


def catalogue_negatives(g):
    """300 catalogue obelisks (CAT_SEED, as xr1_q3), minus any sharing a 30-mer with OWW-1/OWW-2 on either strand."""
    cat = read_fasta(OBELISK / "obelisk_catalog.fasta")
    cn = sorted(cat)
    rng = np.random.default_rng(CAT_SEED)
    pick = [cn[i] for i in rng.choice(len(cn), N_CAT, replace=False)]
    comp = str.maketrans("ACGTU", "TGCAA")

    def kmers(s):
        out = set()
        for q in (s, s.translate(comp)[::-1]):
            out.update(q[i:i + KMER] for i in range(len(q) - KMER + 1))
        return out
    bad = set()
    for k in ("OWW-1", "OWW-2"):
        bad |= kmers(g[k])
    keep, dropped = [], []
    for nme in pick:
        s = cat[nme]
        if to_bits(s) is None or len(s) < WIN + 2 * M:
            dropped.append((nme, "bad symbol or short")); continue
        if any(s[i:i + KMER] in bad for i in range(len(s) - KMER + 1)):
            dropped.append((nme, "shares 30-mer")); continue
        keep.append(nme)
    return cat, keep, dropped


def _init():
    g = oww()
    _G["b2"] = to_bits(g["OWW-2"])
    cat, keep, _ = catalogue_negatives(g)
    bits = [to_bits(cat[n]) for n in keep]
    _G["cat_cat"] = np.concatenate(bits)
    _G["cat_len"] = np.array([len(b) for b in bits])
    _G["cat_off"] = np.concatenate([[0], np.cumsum(_G["cat_len"])[:-1]])


def cat_windows(rng, n):
    j = rng.integers(0, len(_G["cat_len"]), n)
    Lj = _G["cat_len"][j]
    off = (rng.random(n) * Lj).astype(np.int64)
    idx = (off[:, None] - M + np.arange(WIN + 2 * M)[None, :]) % Lj[:, None]
    return _G["cat_cat"][_G["cat_off"][j][:, None] + idx]


def scan(y, Tp, Tall, L, pdec, sigma, gm):
    """S (n,K) log-likelihood ratios against every claim in CLAIMS; both orientations inside."""
    n = y.shape[0]
    S = np.empty((n, len(CLAIMS)))
    for ki, c in enumerate(CLAIMS):
        if pdec <= 0:
            Tc2 = np.broadcast_to(np.stack([Tall[c], Tall[c + L]], axis=0)[None], (n, 2, Tall.shape[1]))
            S[:, ki] = arm_scores_claim(y, Tc2, gm, sigma)["ordered"]
        else:
            S[:, ki] = wa_scores(y, np.full(n, c), Tp, L, pdec, sigma, gm, dc=False)[0]
    return S


def one(args):
    idx, p, h, sigma, e, w, r, seed = args
    bits = _G["b2"]; L = len(bits)
    rng = np.random.default_rng(seed)
    N = N_PER
    Tp = templates(bits, np.arange(L), w).astype(np.float32)
    Tall = np.concatenate([Tp, Tp[:, ::-1]], axis=0).astype(np.float64)
    gm = float(bits.mean())
    pdec = min(r * p, 0.45)
    t = rng.integers(0, L, N)
    srcs = {"pos": ext_windows(bits, t), "U": cat_windows(rng, N)}
    E3 = ext_windows(bits, rng.integers(0, L, N)).copy()
    core = E3[:, M:M + WIN]
    E3[:, M:M + WIN] = np.take_along_axis(core, np.argsort(rng.random(core.shape), axis=1), axis=1)
    srcs["S"] = E3
    Sstar, kstar = {}, {}
    for k, E in srcs.items():
        orient = rng.choice([-1, 1], N)
        y = channel_reads(rng, E, orient, w, sigma, e, p, h)
        S = scan(y, Tp, Tall, L, pdec, sigma, gm)
        Sstar[k] = S.max(1).astype(np.float32); kstar[k] = S.argmax(1)
    dist = circ_dist(CLAIMS[kstar["pos"]], t, L).astype(np.int16)
    return dict(i=idx, p=p, h=h, sigma=sigma, e=e, w=int(w), r=r, Spos=Sstar["pos"], SU=Sstar["U"], SS=Sstar["S"], dist=dist)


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


def run(prior, n, procs, block=200):
    """Blocks of `block` draws are checkpointed to results/xr/c1_parts/ so a crash loses at most one block (the first attempt lost 1300 draws to a memory error)."""
    D = draws(prior, n, SEED + {"primary": 0, "wide": 1, "tight": 2}[prior])
    base = {"primary": 4000000, "wide": 5000000, "tight": 6000000}[prior]
    args = [(i, float(D["p"][i]), float(D["h"][i]), float(D["sigma"][i]), float(D["e"][i]), int(D["w"][i]), float(D["r"][i]), base + i) for i in range(n)]
    parts_dir = RESXR / "c1_parts"; parts_dir.mkdir(exist_ok=True)
    t0 = time.time(); out = []
    for b0 in range(0, n, block):
        f = parts_dir / f"{prior}_{b0:05d}.npz"
        if f.exists():
            z = np.load(f)
            out += [dict(i=int(i), p=float(a), h=float(b), sigma=float(c), e=float(d), w=int(w), r=float(r), Spos=sp, SU=su, SS=ss, dist=di) for i, a, b, c, d, w, r, sp, su, ss, di in
                    zip(z["i"], z["p"], z["h"], z["sigma"], z["e"], z["w"], z["r"], z["Spos"], z["SU"], z["SS"], z["dist"])]
            continue
        chunk = []
        with Pool(procs, initializer=_init) as pool:
            for r in pool.imap(one, args[b0:b0 + block], chunksize=2):
                chunk.append(r)
        np.savez_compressed(f, i=np.array([c["i"] for c in chunk]), p=np.array([c["p"] for c in chunk]), h=np.array([c["h"] for c in chunk]), sigma=np.array([c["sigma"] for c in chunk]),
                            e=np.array([c["e"] for c in chunk]), w=np.array([c["w"] for c in chunk]), r=np.array([c["r"] for c in chunk]), Spos=np.stack([c["Spos"] for c in chunk]),
                            SU=np.stack([c["SU"] for c in chunk]), SS=np.stack([c["SS"] for c in chunk]), dist=np.stack([c["dist"] for c in chunk]))
        out += chunk
        print(prior, b0 + len(chunk), round(time.time() - t0), "s", flush=True)
    par = {k: np.array([o[k] for o in out]) for k in ("p", "h", "sigma", "e", "w", "r")}
    np.savez_compressed(RESXR / f"c1_{prior}_scores.npz", Spos=np.stack([o["Spos"] for o in out]), SU=np.stack([o["SU"] for o in out]),
                        SS=np.stack([o["SS"] for o in out]), dist=np.stack([o["dist"] for o in out]), **par)
    json.dump(dict(prior=prior, n=n, N_per_class=N_PER, seed=SEED, claims=CLAIMS.tolist(), ranges={k: list(v) for k, v in PRIORS[prior].items()},
                   secs=time.time() - t0), open(RESXR / f"c1_{prior}.json", "w"))
    return out


if __name__ == "__main__":
    which = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else {"primary": 2000, "wide": 1000, "tight": 1000, "test": 0}[which]
    procs = int(sys.argv[3]) if len(sys.argv) > 3 else 7
    if which == "test":
        _init()
        t0 = time.time(); o = one((0, 0.01, 1.0, 0.8, 0.05, 3, 1.0, 1)); print("r=1", time.time() - t0, o["Spos"][:3], o["SU"][:3], o["dist"][:10])
        t0 = time.time(); o = one((1, 0.01, 1.0, 0.8, 0.05, 3, 0.0, 1)); print("r=0", time.time() - t0)
        sys.exit()
    run(which, n, procs)
