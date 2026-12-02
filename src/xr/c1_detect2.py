"""C1-1 (XR13A): the amended detector (step-1 matched-filter scan + warp-aware re-score of the top 5). Registered in PLAN_xreader.md before this ran.
Usage: python -m src.xr.c1_detect2 control | primary [n] [procs] | wide [n] [procs] | tight [n] [procs]  -> results/xr/c1a_*"""
import json, sys, time
import numpy as np
from multiprocessing import Pool
from src.xr.xr_common import *
from src.xr.x1_channel import ext_windows, channel_reads, wa_scores, M
from src.xr.c1_detect import _G, _init, cat_windows, draws, N_PER, SEED
from src.xr.a2_lhs import PRIORS

TOPK, NMS = 5, 15


def mm_scan(y, Tall, gm, sigma, L):
    ll = -((y ** 2).sum(1)[:, None] - 2 * y @ Tall.T + (Tall ** 2).sum(1)[None, :]) / (2 * sigma ** 2)
    lln = -((y - gm) ** 2).sum(1) / (2 * sigma ** 2)
    return np.maximum(ll[:, :L], ll[:, L:]) - lln[:, None]          # (n, L) LLR at every start position


def top_candidates(S, L, k=TOPK, nms=NMS):
    n = S.shape[0]
    S = S.copy(); cand = np.zeros((n, k), dtype=np.int64)
    idx = np.arange(L)
    for j in range(k):
        a = S.argmax(1); cand[:, j] = a
        d = np.abs(idx[None, :] - a[:, None]); d = np.minimum(d, L - d)
        S[d <= nms] = -np.inf
    return cand


def score_class(y, Tp, Tall, L, pdec, sigma, gm):
    S = mm_scan(y, Tall, gm, sigma, L)
    if pdec <= 0:
        return S.max(1), S.argmax(1)
    cand = top_candidates(S, L)
    best = np.full(len(y), -np.inf); arg = np.zeros(len(y), dtype=np.int64)
    for j in range(cand.shape[1]):
        sc = wa_scores(y, cand[:, j], Tp, L, pdec, sigma, gm, dc=False)[0]
        better = sc > best
        best = np.where(better, sc, best); arg = np.where(better, cand[:, j], arg)
    return best, arg


def one(args):
    idx, p, h, sigma, e, w, r, seed = args
    bits = _G["b2"]; L = len(bits)
    rng = np.random.default_rng(seed)
    N = N_PER
    Tp = templates(bits, np.arange(L), w).astype(np.float32)
    Tall = np.concatenate([Tp, Tp[:, ::-1]], axis=0).astype(np.float64)
    gm = float(bits.mean()); pdec = min(r * p, 0.45)
    t = rng.integers(0, L, N)
    srcs = {"pos": ext_windows(bits, t), "U": cat_windows(rng, N)}
    E3 = ext_windows(bits, rng.integers(0, L, N)).copy()
    core = E3[:, M:M + WIN]
    E3[:, M:M + WIN] = np.take_along_axis(core, np.argsort(rng.random(core.shape), axis=1), axis=1)
    srcs["S"] = E3
    St, arg = {}, {}
    for k, E in srcs.items():
        orient = rng.choice([-1, 1], N)
        y = channel_reads(rng, E, orient, w, sigma, e, p, h)
        St[k], arg[k] = score_class(y, Tp, Tall, L, pdec, sigma, gm)
    dist = circ_dist(arg["pos"], t, L).astype(np.int16)
    return dict(i=idx, p=p, h=h, sigma=sigma, e=e, w=int(w), r=r, Spos=St["pos"].astype(np.float32), SU=St["U"].astype(np.float32), SS=St["S"].astype(np.float32), dist=dist)


def dr_of(o, tol=120):
    tau = max(np.percentile(o["SU"], 95), np.percentile(o["SS"], 95))
    return float(np.mean((o["Spos"] >= tau) & (o["dist"] <= tol))), float(np.mean(o["Spos"] >= tau)), float(np.mean(o["dist"] <= tol))


def control():
    _init()
    out = {}
    for name, a in (("noiseless_sigma0.02_w1", (0, 0.0, 0.0, 0.02, 0.0, 1, 0.0, 7000001)), ("sigma0.5_w1_clean", (1, 0.0, 0.0, 0.5, 0.0, 1, 0.0, 7000002)),
                    ("sigma1.0_w3_slip0.01_hop1_e0.05_r1", (2, 0.01, 1.0, 1.0, 0.05, 3, 1.0, 7000003))):
        o = one(a); d, pr, pl = dr_of(o); out[name] = dict(DR=d, presence=pr, placement=pl)
        print(name, out[name], flush=True)
    out["control_passes"] = bool(out["noiseless_sigma0.02_w1"]["DR"] >= 0.99)
    json.dump(out, open(RESXR / "c1a_control.json", "w"), indent=1)
    print("CONTROL", "PASS" if out["control_passes"] else "FAIL")


def run(prior, n, procs, block=200):
    D = draws(prior, n, SEED + {"primary": 0, "wide": 1, "tight": 2}[prior])
    base = {"primary": 7000000, "wide": 8000000, "tight": 9000000}[prior]
    args = [(i, float(D["p"][i]), float(D["h"][i]), float(D["sigma"][i]), float(D["e"][i]), int(D["w"][i]), float(D["r"][i]), base + i) for i in range(n)]
    pdir = RESXR / "c1_parts"; pdir.mkdir(exist_ok=True)
    t0 = time.time(); out = []
    keys = ("i", "p", "h", "sigma", "e", "w", "r", "Spos", "SU", "SS", "dist")
    for b0 in range(0, n, block):
        f = pdir / f"a_{prior}_{b0:05d}.npz"
        if f.exists():
            z = np.load(f); out += [{k: z[k][j] for k in keys} for j in range(len(z["i"]))]
            continue
        chunk = []
        with Pool(procs, initializer=_init) as pool:
            for r in pool.imap(one, args[b0:b0 + block], chunksize=2):
                chunk.append(r)
        np.savez_compressed(f, **{k: np.array([c[k] for c in chunk]) for k in keys})
        out += chunk
        print(prior, b0 + len(chunk), round(time.time() - t0), "s", flush=True)
    par = {k: np.array([o[k] for o in out]) for k in ("p", "h", "sigma", "e", "w", "r")}
    np.savez_compressed(RESXR / f"c1a_{prior}_scores.npz", Spos=np.stack([o["Spos"] for o in out]), SU=np.stack([o["SU"] for o in out]), SS=np.stack([o["SS"] for o in out]),
                        dist=np.stack([o["dist"] for o in out]), **par)
    json.dump(dict(prior=prior, n=n, secs=time.time() - t0, topk=TOPK, nms=NMS), open(RESXR / f"c1a_{prior}.json", "w"))


if __name__ == "__main__":
    which = sys.argv[1]
    if which == "control":
        control()
    else:
        n = int(sys.argv[2]) if len(sys.argv) > 2 else {"primary": 2000, "wide": 1000, "tight": 1000}[which]
        run(which, n, int(sys.argv[3]) if len(sys.argv) > 3 else 10)
