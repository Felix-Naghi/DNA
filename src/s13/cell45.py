"""The session-13 SIXTH-BRIEF worker cell: coverage to depth 100, several
pores at once, and per-position error classification.

WHY A THIRD CELL MODULE AND NOT AN EDIT TO `cell38`.
`cell38` is imported by part_q38/q39/q40/q41/q43, all of which are `done`, and
its `assert_matches_anchor` is the proof that every fifth-brief number was
measured on the anchored pore. Editing it now would put two briefs' numbers on
two versions of one file. So `cell38` is imported here and never touched:
`pore_kw`, `_build`, `total_rel_of`, `s_b_of`, `boost_of` and `agg` all come
from it unchanged, and a cell run here with one draw and no classification is
`cell38._cell38` with the same seeds.

WHAT IS NEW, and it is only these three things:

  1. SEVERAL LEVEL MAPS PER CELL. `job["draws"]` is a LIST. Read `ev` is
     simulated through `draws[ev % len(draws)]`. A level-map draw is this
     project's model of the per-pore idiosyncrasy of the k-mer level table, so
     a list of draws is a list of PORES and reading one region through several
     of them is the multi-pore purchase Q45E prices. The event seed uses the
     BASE draw, not the draw actually used, so the 1-pore and n-pore arms see
     the same noise realisations in the same order and differ only in the level
     table -- which is the whole comparison.

  2. PER-POSITION ERROR CLASSIFICATION, threshold-free. After the consensus is
     aligned to the target, every charged error is attributed to a TARGET
     index, and two properties of that index are reported: whether it sits
     inside a homopolymer run of >= 3, and the nearest-neighbour distance of
     its k-mer in the level table. Comparing the mean nearest-neighbour
     distance at ERROR positions against CORRECT positions needs no degeneracy
     threshold to be chosen, which is why it is done that way -- a chosen
     threshold is a chosen parameter, and this session has ten faults from
     those.

  3. DEPTH. Nothing here caps coverage, and `soft_consensus` is called with
     whatever depth the job asks for.

Everything else -- the regions, the offsets, the arms, the shuffled-label
control, `score_vs_target` -- is `part_q34`'s.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from src.s13.cell38 import _build, agg, paired  # noqa: F401  (re-exported)
from src.s13.common13 import log
from src.s13.part_q34 import (ARM_SPEC, FRAG_LEN, HMM_Q, OFF_SALT,
                              PER_MOL_OFF, SHOT_HI, SHOT_LO, SPAN_HI, SPAN_LO,
                              TGT_LEN, TGT_OFF, TARGET, _event_seed,
                              _ref_consensus, score_vs_target)

_NN: dict = {}


# ---------------------------------------------------------------------------
def nn_distance(w: int, draw: int, rho: float = 0.55):
    """For every k-mer, the distance to the NEAREST other k-mer's level.

    In level-table sd units (the table is standardised), so it is comparable
    across draws. A k-mer whose nearest neighbour is far away is one the
    decoder can resolve; one with a close neighbour is degenerate. Cached per
    (w, draw) in the worker.
    """
    key = (int(w), int(draw), round(float(rho), 6))
    if key not in _NN:
        from src.s12.coh2 import _mt, map_spec
        t = np.asarray(_mt(int(w), dict(map_spec("s10", int(draw), rho))),
                       dtype=np.float64).ravel()
        s = np.sort(t)
        gaps = np.diff(s)
        # nearest neighbour of each sorted element is the smaller adjacent gap
        left = np.concatenate([[np.inf], gaps])
        right = np.concatenate([gaps, [np.inf]])
        nn_sorted = np.minimum(left, right)
        order = np.argsort(t)
        nn = np.empty_like(nn_sorted)
        nn[order] = nn_sorted
        _NN[key] = (t, nn / max(float(t.std()), 1e-12))
    return _NN[key]


def _kmer_index_at(region, r_end, w):
    """Index of the w-mer ENDING at region position r_end, or None."""
    if r_end - w + 1 < 0:
        return None
    k = 0
    for b in region[r_end - w + 1:r_end + 1]:
        k = (k << 2) | int(b)
    return int(k)


def _hp_mask(seq, min_run=3):
    """Boolean per position: is this base inside a run of >= min_run?"""
    s = np.asarray(seq, dtype=np.int8)
    n = s.shape[0]
    out = np.zeros(n, dtype=bool)
    i = 0
    while i < n:
        j = i + 1
        while j < n and s[j] == s[i]:
            j += 1
        if j - i >= int(min_run):
            out[i:j] = True
        i = j
    return out


def _classify(target, cons, region, draw, w):
    """Attribute every CHARGED error to a target index and describe it.

    Returns counts, never rates, so the caller can pool them across cells
    before dividing -- averaging per-cell rates over cells with different
    denominators is one of the ways this project has fooled itself before.
    """
    from src.s13.part_q34 import glocal
    ops, st, _sc = glocal(np.asarray(target, dtype=np.int8),
                          np.asarray(cons, dtype=np.int8),
                          free_a=False, free_b=True)
    n_t = int(np.asarray(target).shape[0])
    err_at = np.zeros(n_t, dtype=bool)
    n_ins = 0
    for kind, i_t, _j_c in ops:
        if kind == "X" and 0 <= i_t < n_t:
            err_at[i_t] = True
        elif kind == "D" and 0 <= i_t < n_t:
            err_at[i_t] = True
        elif kind == "I":
            n_ins += 1
    hp = _hp_mask(target, 3)
    _t, nn = nn_distance(int(w), int(draw))
    nnd = np.full(n_t, np.nan, dtype=np.float64)
    for i in range(n_t):
        k = _kmer_index_at(region, TGT_OFF + i, int(w))
        if k is not None:
            nnd[i] = nn[k]
    ok = np.isfinite(nnd)
    return {
        "n_target_pos": n_t,
        "n_err_pos": int(err_at.sum()),
        "n_ins_ops": int(n_ins),
        "n_hp3": int(hp.sum()),
        "n_err_in_hp3": int((err_at & hp).sum()),
        "n_nonhp3": int((~hp).sum()),
        "n_err_in_nonhp3": int((err_at & ~hp).sum()),
        "nn_sum_err": float(np.nansum(nnd[err_at & ok])),
        "n_nn_err": int((err_at & ok).sum()),
        "nn_sum_ok": float(np.nansum(nnd[(~err_at) & ok])),
        "n_nn_ok": int(((~err_at) & ok).sum()),
    }


# ---------------------------------------------------------------------------
def _cell45(job):
    """One (arm, coverage, pool, base draw, site, pore-set) cell.

    `job["draws"]`  the level-map draws the coverage is spread over, in order.
                    A single-element list is the ordinary one-pore case.
    """
    t0 = time.time()
    from src.reg.align import error_profile
    from src.reg.s8_partB import soft_consensus
    from src.s12.coh2 import _mt, map_spec
    from src.s13.cell38 import _one_event
    from src.s13.part_q34 import regions
    arm = str(job["arm"])
    off_mode, cons_mode = ARM_SPEC[arm]
    c = int(job["c"])
    pool, draw, site = int(job["pool"]), int(job["draw"]), int(job["site"])
    draws = [int(x) for x in (job.get("draws") or [draw])]
    pore, dg = _build(dict(job.get("pore") or {}))
    lvs = [_mt(pore.w, dict(map_spec("s10", int(d), 0.55))) for d in draws]
    cfg = pore.as_channel7()
    region = np.asarray(regions(pool)[site], dtype=np.int8)
    target = region[TARGET]

    orng = np.random.default_rng(int(90_000_000 + 1009 * pool + 31 * draw
                                     + 7 * site + OFF_SALT[off_mode]))
    reads, singles, used = [], [], []
    for ev in range(c):
        if off_mode == "fixed":
            off = PER_MOL_OFF
        elif off_mode == "span":
            off = int(orng.integers(SPAN_LO, SPAN_HI + 1))
        else:
            off = int(orng.integers(SHOT_LO, SHOT_HI + 1))
        bases = region[off:off + FRAG_LEN]
        di = ev % len(draws)
        used.append(draws[di])
        calls, posts, _st, _su = _one_event(
            bases, pore, lvs[di], cfg, _event_seed(pool, draw, site, ev))
        reads.append((calls, posts))
        singles.append(float(error_profile(bases, calls)["acc"]))

    if cons_mode == "denovo":
        cons = np.asarray(soft_consensus([r[0] for r in reads],
                                         [r[1] for r in reads]), dtype=np.int8)
        cov_mean, cov_frac = float(c), 1.0
    else:
        cons, tcov, _mapped = _ref_consensus(region, reads)
        cov_mean = float(np.mean(tcov))
        cov_frac = float(np.mean(tcov > 0))

    ep = score_vs_target(target, cons)
    sh = target.copy()
    np.random.default_rng(_event_seed(pool, draw, site, 999)).shuffle(sh)
    ctrl = float(score_vs_target(sh, cons)["acc"])
    out = {"tag": job.get("tag", ""), "arm": arm, "c": c, "pool": pool,
           "draw": draw, "site": site, "draws": draws,
           "n_pores": len(draws),
           "acc": float(ep["acc"]), "ctrl": ctrl,
           "sub_rate": float(ep["sub_rate"]),
           "ins_rate": float(ep["ins_rate"]),
           "del_rate": float(ep["del_rate"]),
           "single_read_acc": float(np.mean(singles)),
           "mean_coverage_on_target": cov_mean,
           "frac_target_covered": cov_frac,
           "n_cons": int(cons.shape[0]), "n_target": int(target.shape[0]),
           "s_b_channel": float(dg["s_b"]),
           "f_c_channel": float(dg["f_c_Hz"]),
           "secs": time.time() - t0}
    if job.get("classify"):
        try:
            out.update(_classify(target, cons, region, draws[0], pore.w))
        except Exception as e:                                # noqa: BLE001
            out["classify_error"] = f"{type(e).__name__}: {e}"
    return out


def _init45(pool_ids):
    """Pool initializer. Resolves `part_q34` AT CALL TIME, in the child -- the
    reloaded-module identity trap documented in `cell38._init38`."""
    from src.s13.part_q34 import _init34
    _init34(pool_ids)


def run45(jobs, label=""):
    if not jobs:
        return []
    pool_ids = sorted({int(j["pool"]) for j in jobs})
    import pickle
    for f in (_init45, _cell45):
        try:
            pickle.dumps(f)
        except Exception as e:                               # noqa: BLE001
            raise RuntimeError(
                f"run45: {getattr(f, '__qualname__', f)} is not picklable "
                f"({type(e).__name__}: {e}). See `cell38._init38`.") from e
    n_workers = max(1, min(22, (os.cpu_count() or 4) - 2))
    t0 = time.time()
    rows = []
    n_ev = sum(int(j["c"]) for j in jobs)
    log(f"    [{label}] {len(jobs)} cells / {n_ev} events / {n_workers} "
        f"workers / {len(pool_ids)} pools")
    with Pool(n_workers, initializer=_init45, initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_cell45, jobs, 1)):
            rows.append(r)
            step = max(1, len(jobs) // 6)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                    f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


def jobs45(tag, pore_spec, arm="cross_span_denovo", c=5, pools=range(8),
           draws=range(8), sites=range(4), n_pores=1, classify=False,
           n_draws_total=8):
    """Cells for one (tag, coverage, pore) point.

    `n_pores` > 1 spreads each cell's coverage over `n_pores` CONSECUTIVE map
    draws starting at the cell's base draw (wrapping at `n_draws_total`), so
    every base draw contributes one cell and the draw-averaged number is still
    an average over all of them.
    """
    out = []
    for p in pools:
        for d in draws:
            ds = [int((int(d) + k) % int(n_draws_total))
                  for k in range(int(n_pores))]
            for s in sites:
                out.append(dict(tag=tag, arm=arm, c=int(c), pool=int(p),
                                draw=int(d), site=int(s), draws=ds,
                                pore=dict(pore_spec),
                                classify=bool(classify)))
    return out


def agg45(rows):
    """`cell38.agg` plus the pooled classification counts.

    Counts are summed and divided ONCE, so a cell with 4 homopolymer positions
    does not carry the same weight as one with 40.
    """
    a = agg(rows)
    if a is None:
        return None
    ks = ("n_target_pos", "n_err_pos", "n_ins_ops", "n_hp3", "n_err_in_hp3",
          "n_nonhp3", "n_err_in_nonhp3", "n_nn_err", "n_nn_ok")
    tot = {k: int(sum(int(r.get(k, 0) or 0) for r in rows)) for k in ks}
    nn_err = float(sum(float(r.get("nn_sum_err", 0.0) or 0.0) for r in rows))
    nn_ok = float(sum(float(r.get("nn_sum_ok", 0.0) or 0.0) for r in rows))
    a.update(
        n_pores=int(np.mean([r.get("n_pores", 1) for r in rows])),
        counts=tot,
        err_rate_pos=(tot["n_err_pos"] / tot["n_target_pos"]
                      if tot["n_target_pos"] else None),
        err_rate_hp3=(tot["n_err_in_hp3"] / tot["n_hp3"]
                      if tot["n_hp3"] else None),
        err_rate_nonhp3=(tot["n_err_in_nonhp3"] / tot["n_nonhp3"]
                         if tot["n_nonhp3"] else None),
        nn_mean_at_err=(nn_err / tot["n_nn_err"] if tot["n_nn_err"] else None),
        nn_mean_at_ok=(nn_ok / tot["n_nn_ok"] if tot["n_nn_ok"] else None),
    )
    return a


if __name__ == "__main__":
    r = run45(jobs45("smoke", dict(boost=3.0), c=2, pools=[0], draws=[0],
                     sites=[0], classify=True), "smoke")
    print(agg45(r))
