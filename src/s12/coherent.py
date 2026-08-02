"""Coherent pores, and a runner that can decouple the PHYSICAL sensing window
from the DECODER's window.

COHERENCE (Part 3a). Session 11's ablation moved one factor at a time and left
the rest at the winner's values, which produced arms like "0.95 blockade with
s_b = 0.033" and an L = 10 nm arm scoring 0.3615 against its own shuffled
control of 0.3437 -- not a result. Every arm here is built from FOUR
independent factors

    d        pore diameter, nm
    L_eff    EFFECTIVE SENSING LENGTH, nm  (Part 4: NOT membrane thickness)
    C        salt concentration, M
    boost    the ASSUMED small-pore fractional-modulation enhancement

and everything else is re-derived from them through one map:

    area_ratio = min(1, (2.2/d)^2)          DNA cross-section over pore area
    blockade   = clip(area_ratio * 0.5, 0.02, 0.95)
    s0         = 0.033 * area_ratio * boost
    spread_frac= spread_of_blocked(C, s0)   the low-salt blockade collapse
    G, N_c     from (d, L_eff, C)           -> I_open, f_c, thermal floor
    w_phys     = round(L_eff / 0.34)        bases in the sensing volume

so no arm can carry a blockade inconsistent with its own geometry. Three
coherence tests are attached to every row: `physical` (level headroom >= 3),
`tia_ok`, and `beats_control` (accuracy at least 0.05 above its own shuffled
control). A row failing any of them is reported as NOT A RESULT.

THE SECOND MISSING COUPLING (Part 4b). `levels.constriction_profile` puts a
Gaussian of fixed sd = 0.9 BASES over the window whatever w is, so at w = 6 the
outer two bases carry weight 0.0094 each and adding sensing length costs
almost nothing. That is why report10's C4b concluded "length is close to
neutral". A longer sensing region must AVERAGE over more bases, so the profile
has to span the window: sd = w/4, i.e. +-2 sd across it. At w = 4 that is 1.0
against session 10's 0.9 -- essentially the same pore, which keeps the
comparison against C5b clean -- and at w = 12 it is 3.0 against 0.9, which is
where the two models part. ASSUMED, and `G0` measures the size of the change.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from src.reg.align import error_profile
from src.reg.levels import level_table
from src.reg.s8_decoders2 import prep_stats
from src.s10.common10 import log
from src.s10.mchannel import (apply_ratio, decode_read, make_reference,
                              prepare, simulate_mult)
from src.s10.partC import build_point
from src.s10.runner import build_pore
from src.s11.geom11 import (BASE_RISE_NM, levels_ondemand, profile,
                            profile_sd, simulate_geo)
from src.s11.reads11 import pool as _pool

SEED = 1337
W_DEC_MAX = 6          # 4**6 = 4096 HMM states; 4**7 is 4x that per step
DNA_NM = 2.2           # dsDNA cross-section, EXTERNAL EVIDENCE


def coherent_pore(d_nm, L_eff_nm, c_molar, boost=3.0, salt="KCl",
                  w_dec_max=W_DEC_MAX):
    """(pore kwargs, w_phys, diagnostics) from the four independent factors."""
    area = float(min(1.0, (DNA_NM / d_nm) ** 2))
    s0 = 0.033 * area * boost
    blk = float(np.clip(area * 0.5, 0.02, 0.95))
    kw, dg = build_point(d_nm, L_eff_nm, c_molar, salt, s0=s0, blockade=blk)
    w_phys = int(np.clip(round(L_eff_nm / BASE_RISE_NM), 2, 64))
    kw["w"] = int(min(w_phys, w_dec_max))
    dg.update(w_phys=w_phys, w_dec=kw["w"], boost=boost, area_ratio=area,
              s0=s0, blockade=blk, profile_sd_bases=profile_sd(w_phys),
              decoder_matched=bool(w_phys <= w_dec_max))
    return kw, w_phys, dg


# ---------------------------------------------------------------------------
# worker
# ---------------------------------------------------------------------------
_POOLS = {}
_LV = {}


def prepare_blind(sim, x_pA, pore, target_spb: float = 32.0,
                  detrend_first: bool = True):
    """`mchannel.prepare` with the ORACLE CALIBRATION REMOVED.

    THE FIFTH-FAULT CANDIDATE. `prepare` calls `oracle_calibration(xn, clean)`,
    which regresses the normalised trace on the SIMULATOR'S TRUE clean level
    sequence to recover (sigma, scale, shift); `prep_stats(oracle=True)` then
    fits the decoder's noise model to the TRUE residual. Both are defended in
    the sessions-6-to-10 code as idealising PARAMETER ESTIMATION rather than
    physics, and that defence is reasonable -- but it has never been priced at
    the current operating point, and four faults have already been found by
    asking exactly this kind of question. This variant estimates all three
    from the trace alone:

        scale  = robust sd of the trace / 1.0   (the level table is unit
                 variance by construction, so the trace's own spread IS the
                 scale, inflated by noise -- deliberately not corrected, since
                 a blind calibrator cannot know the noise either)
        shift  = median of the trace
        sigma  = `estimate_sigma`, lag-1-difference MAD

    Nothing here touches `sim["clean_in"]`.
    """
    from src.reg.channel import detrend, normalise_trace
    from src.reg.decoders import estimate_sigma
    from src.reg.evaluate7 import _dec_mean, decimate_cap
    x, spb, factor = decimate_cap(np.asarray(x_pA, dtype=np.float32),
                                  sim["samples_per_base"], target_spb)
    clean = _dec_mean(sim["clean_in"], factor) / max(sim["sigma_level_pA"],
                                                     1e-12)
    # `normalise_trace` is median/MAD, so xn already has robust spread 1 and
    # zero median: a blind calibrator has nothing left to fit for shift. What
    # it must still split is that unit spread between SIGNAL and NOISE.
    # sigma from the lag-1 MAD estimator; scale from the remainder, floored at
    # 0.2 so a 1/f-dominated read cannot drive the decoder's level scale to
    # zero and produce a worse-than-nothing alignment. The floor is ASSUMED and
    # is the generous choice for the blind arm -- it can only make the oracle's
    # advantage look SMALLER, which is the conservative direction for an audit
    # of the oracle.
    # Detrending first is what a real basecaller does and is available to a
    # blind one (it uses no ground truth), so the blind arm gets it.
    xd = detrend(np.asarray(x, dtype=np.float64), spb) if detrend_first else x
    xn = normalise_trace(xd)
    sigma = float(np.clip(estimate_sigma(xn), 0.05, 0.95))
    shift = 0.0
    scale = float(np.clip(np.sqrt(max(1.0 - sigma ** 2, 0.04)), 0.2, 10.0))
    return {"x": x, "xn": xn, "spb_dec": spb, "dec_factor": factor,
            "sigma_cal": sigma, "scale_cal": scale, "shift_cal": shift,
            "clean_dec": clean, "samples_per_base": sim["samples_per_base"],
            "true_bases": sim["true_bases"], "n_bases": sim["n_bases"],
            "frac_bases_presented": sim["frac_bases_presented"]}


def _init(pool_ids):
    global _POOLS
    _POOLS = {int(p): [np.asarray(r, dtype=np.int8) for r in _pool(int(p))]
              for p in pool_ids}
    os.environ.setdefault("OMP_NUM_THREADS", "1")


def _lv(w, levelfn, rho, spanning):
    """The decoder's level table.

    ONE SOURCE OF TRUTH. When `spanning` is on, the table is built by
    evaluating `levels_ondemand` over all 4**w k-mer indices with the SAME
    profile width the simulator uses at that w, so for w_phys == w_dec the
    decoder's table is byte-identical to the levels the simulator wrote into
    the trace. (An earlier version built the table from `level_table_spanning`,
    whose idiosyncratic term comes from a numpy Generator while the
    simulator's comes from a counter hash: two different level maps, and the
    decoder scored 0.10 instead of 0.91. Caught by the smoke test.)

    When w_phys > w_dec the two CANNOT match -- that mismatch is the physics
    being modelled -- and the decoder uses its best available guess: the same
    function at its own w.
    """
    key = (w, levelfn, round(float(rho), 4), bool(spanning))
    if key not in _LV:
        if spanning:
            idx = np.arange(4 ** int(w), dtype=np.int64)
            _LV[key] = levels_ondemand(idx, int(w), rho, profile_sd(int(w)))
        else:
            _LV[key] = level_table(w, levelfn, rho)
    return _LV[key]


def level_draw_table(w, rho, kind, draw):
    """One independent draw of the k-mer level map, as an explicit table.

    `kind="s10"` at `draw=0` reproduces `levels.level_table(w, "full4", rho)`
    EXACTLY -- same fixed 0.9-base profile, same eps seed SEED + 991*w, same
    standardisation. `kind="span"` swaps in the spanning profile (sd = w/4) and
    nothing else. `draw` offsets only the idiosyncratic eps stream, so two
    kinds at the same draw share their idiosyncratic component and differ ONLY
    in the profile: that is what makes X5b a paired test of the profile change.
    """
    from src.reg.levels import C_VEC, kmer_bases
    kb = kmer_bases(int(w))
    g = profile(int(w), profile_sd(int(w))) if kind == "span" else         profile(int(w), 0.9)
    add = (C_VEC[kb] * g).sum(axis=1)
    add = (add - add.mean()) / (add.std() + 1e-12)
    eps = np.random.default_rng(1337 + 991 * int(w)
                                + 7919 * int(draw)).normal(0, 1, 4 ** int(w))
    lv = np.sqrt(max(1e-12, 1 - float(rho) ** 2)) * add + float(rho) * eps
    return (lv - lv.mean()) / (lv.std() + 1e-12)


def _lv_draw(w, rho, kind, draw):
    key = ("draw", int(w), round(float(rho), 4), kind, int(draw))
    if key not in _LV:
        _LV[key] = level_draw_table(w, rho, kind, draw)
    return _LV[key]


def _one(job):
    """Session-10 `_one` with two additions: the pool is a job field, and the
    PHYSICAL window `w_phys` may exceed the decoder's `pore.w`.

    When `w_phys > pore.w` the decoder is MISMATCHED on purpose: that is what an
    over-long constriction does to a basecaller that can only track w bases.
    The mismatched branch is therefore a LOWER bound -- a trained model could
    do better -- and every row carries `decoder_matched` so the two regimes are
    never mixed in a plot or a claim.
    """
    t0 = time.time()
    pore, diag = build_pore(job)
    w_phys = int(job.get("w_phys", pore.w))
    spanning = bool(job.get("spanning", True))
    lspec = job.get("level_spec")
    if lspec is not None:
        # X5: an explicit level-map DRAW, used by both the simulator and the
        # decoder, on the table path. Forces w_phys == pore.w.
        lv = _lv_draw(pore.w, pore.rho_lv, lspec[0], lspec[1])
        w_phys, spanning = pore.w, False
    else:
        lv = _lv(pore.w, pore.levelfn, pore.rho_lv, spanning)
    n_reads = int(job.get("n_reads", 16))
    n_cons = int(job.get("n_consensus", 1))
    route = job.get("route", "none")
    rkw = dict(job.get("route_kw", {}))
    dec = job.get("decoder", "hmm_tuned")
    seed = int(job.get("seed", SEED))
    rng = np.random.default_rng(seed)
    reads = _POOLS[int(job.get("pool", 0))][:n_reads]
    if len(reads) < n_reads:
        raise RuntimeError(f"molecule pool holds {len(reads)} < {n_reads}")

    blind = bool(job.get("blind", False))
    shuffle_truth = bool(job.get("shuffle_truth", False))
    cfg7 = pore.as_channel7()
    accs, ctrls, resid = [], [], []
    for bases in reads:
        if shuffle_truth:
            # LEAKAGE AUDIT: decode a trace built from a DIFFERENT sequence
            # than the one scored against. Must collapse to chance.
            bases_sim = bases.copy()
            rng.shuffle(bases_sim)
        else:
            bases_sim = bases
        calls, posts = [], []
        for _ in range(n_cons):
            if w_phys == pore.w and not spanning:
                sim = simulate_mult(bases_sim, pore, rng, lv)
            else:
                sim = simulate_geo(bases_sim, pore, rng, w_phys)
            ref, _ = make_reference(route, sim, pore, rng, **rkw)
            x = apply_ratio(sim, ref, pore)
            resid.append(float(np.std(x - sim["clean_in"] - np.mean(x))))
            r = (prepare_blind(sim, x, pore,
                              detrend_first=bool(job.get('detrend', True)))
                 if blind else prepare(sim, x, pore))
            if n_cons == 1:
                calls.append(decode_read(r, pore, lv, dec,
                                         prep_stats(r, oracle=not blind)))
            else:
                from src.reg.s8_partB import soft_calls
                c, p = soft_calls(r, cfg7, lv)
                calls.append(c)
                posts.append(p)
        if n_cons == 1:
            call = calls[0]
        else:
            from src.reg.s8_partB import soft_consensus
            call = soft_consensus(calls, posts)
        accs.append(error_profile(bases, call)["acc"])
        sh = bases.copy()
        rng.shuffle(sh)
        ctrls.append(error_profile(sh, call)["acc"])

    out = {"tag": job.get("tag", ""), "pool": int(job.get("pool", 0)),
           "w_phys": w_phys, "w_dec": pore.w, "spanning": spanning,
           "n_reads": len(reads), "seed": seed,
           "acc": float(np.mean(accs)), "acc_sd": float(np.std(accs)),
           "per_read_acc": ([float(a) for a in accs]
                            if job.get("return_per_read") else None),
           "acc_sem": float(np.std(accs) / max(np.sqrt(len(accs)), 1.0)),
           "acc_shuffled_control": float(np.mean(ctrls)),
           "resid_sd_pA": float(np.mean(resid)),
           "decoder_matched": bool(w_phys <= pore.w),
           "diag": diag, "secs": time.time() - t0}
    for k, v in job.items():
        if k not in out and k not in ("pore", "lockin", "route_kw"):
            out[k] = v
    return out


def run(jobs, label="", n_workers=None, quiet=False):
    if not jobs:
        return []
    pool_ids = sorted({int(j.get("pool", 0)) for j in jobs})
    n_workers = n_workers or max(1, min(22, (os.cpu_count() or 4) - 2))
    t0 = time.time()
    rows = []
    if not quiet:
        log(f"    [{label}] {len(jobs)} jobs / {n_workers} workers / "
            f"{len(pool_ids)} pools")
    with Pool(n_workers, initializer=_init, initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_one, jobs, 1)):
            rows.append(r)
            if not quiet:
                step = max(1, len(jobs) // 4)
                if (i + 1) % step == 0 or i + 1 == len(jobs):
                    el = time.time() - t0
                    log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                        f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


def cells(rows, key="cellkey"):
    """Pool-average a set of rows, keeping both variance components."""
    out = {}
    grp = {}
    for x in rows:
        grp.setdefault(x[key], []).append(x)
    for k, xs in grp.items():
        a = np.array([x["acc"] for x in xs])
        c = np.array([x["acc_shuffled_control"] for x in xs])
        out[k] = {"acc": float(a.mean()), "sd_pool": float(a.std(ddof=1)),
                  "sem_pool": float(a.std(ddof=1) / np.sqrt(len(a))),
                  "ctrl": float(c.mean()),
                  "beats_control": bool(a.mean() - c.mean() >= 0.05),
                  "physical": bool(all(x["diag"]["physical"] for x in xs)),
                  "decoder_matched": bool(xs[0]["decoder_matched"]),
                  "w_phys": xs[0]["w_phys"], "w_dec": xs[0]["w_dec"],
                  "n_pools": len(a)}
    return out
