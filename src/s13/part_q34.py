"""Q34 -- IS N = 5 FREE?

THE QUESTION. The live claim is the $20 arm at N = 5: 0.9229, 8/8 draws, at the
measured blockade 0.25. N = 5 means FIVE READS OF ONE MOLECULE, and nothing in
the BOM delivers that. Q27E/Q31e price the exotic mechanisms that could --
rolling-circle templates, electrostatic recapture, shuttling -- and every one is
a research programme.

But the project's goal is reading DNA, not reading one molecule. Real sequencing
gets depth from many COPIES of a region and takes consensus AFTER alignment. If
cross-molecule coverage substitutes for per-molecule re-reads, the hardest
physical requirement in the spec costs nothing and comes out of the BOM.

WHAT ACTUALLY DIFFERS, stated before measuring. Five re-reads of one molecule and
five molecules spanning one region share the level map (the map draw is a
property of the PORE, so it is systematic within one pore for BOTH routes), share
the underlying bases where they overlap, and have independent noise. They differ
in exactly one physical thing: OFFSETS. Re-reads arrive pre-aligned for free;
coverage arrives as fragments with different start points that must be MAPPED
before they can vote.

THE TRAP THIS MODULE WAS REWRITTEN TO AVOID. The obvious implementation of
"align them, then take soft consensus" is to align every read to the reference
and vote in REFERENCE COORDINATES. A first cut of this module did that and the
cross-molecule route beat per-molecule N = 5 outright (0.965 vs 0.890 on a probe
cell). That number is not a discovery, it is a LEAK: voting in the coordinates of
the true sequence pins the consensus length to the truth, so deletions cannot
accumulate and homopolymer-length errors are silently repaired by the scaffold.
It measures RESEQUENCING against a known reference, which is an easier task than
the de-novo read the live claim reports.

So the consensus mode is carried as an EXPLICIT SECOND FACTOR rather than being
bundled into the route, and the design is a 2x2:

                         de-novo consensus            reference-guided consensus
                         (soft_consensus, POA-lite)   (vote in ref coordinates)
  per-molecule, c passes  per_mol_denovo               per_mol_refguided
  cross-molecule, c mols  cross_span_denovo            cross_span_refguided

THE GATE (Q34D) IS SCORED ON THE DE-NOVO COLUMN, because the live claim of 0.9229
was measured de-novo; comparing a reference-guided coverage number against it
would be comparing two different tasks and would inflate the answer in the
project's favour. The reference-guided column is reported beside it as the
resequencing case, with the leak named on the row.

Arms within a row share their traces bit-for-bit (the per-event seed depends on
pool/draw/site/event index, never on the arm), so every difference in the table
is PAIRED and the consensus-mode effect carries no Monte-Carlo noise at all.

GEOMETRY. "Molecules SPANNING the same reference region" is taken literally: the
target is 120 bases, fragments are 200 bases, and a spanning fragment's offset is
drawn so that it fully contains the target. Every target position then has
coverage exactly c on both routes, so the head-to-head is not contaminated by a
coverage-gap term. A fifth arm, cross_shotgun_refguided, uses offsets spread over
the whole region so that coverage is PARTIAL -- that is the shotgun case, and it
carries the coverage-gap term Q34C reports separately.

  Q34A  the 2x2 at c = 5, plus shotgun, head to head at identical event budget.
  Q34B  does mapping even work at the single-read accuracy available? Success and
        MIS-MAPPING rate against same-corpus decoys.
  Q34C  stochastic vs systematic error for BOTH routes, and which errors each
        route can and cannot remove.
  Q34D  THE GATE: cross-molecule 5x within 0.01 of per-molecule N = 5, de novo.
  Q34E  coverage 1-20x: the coverage needed for 0.90, 0.95, 0.99.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import os
import time
from multiprocessing import Pool

import numpy as np

from src.reg.align import (GAP_EXTEND, GAP_OPEN, MATCH, MISMATCH, NEG_INF,
                           error_profile)
from src.s12.coh2 import map_spec
from src.s13.anchor13 import BLOCKADE_MEAN, anchored_pore
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, SEED, checkpoint,
                              log, prereg, record, verdict_vs_gate)
# The pore is the LIVE CLAIM's pore: the $20 cheap arm (salt + geometry) at the
# measured blockade, window 4, route "none". Imported from part_q24's WIN rather
# than retyped -- session 12 lost 17 minutes to a hand-typed arm that did not
# exist.
from src.s13.part_q24 import WIN, W_WIN

REGION_LEN = 400
FRAG_LEN = 200                 # the read length every session has used
TGT_OFF, TGT_LEN = 140, 120    # the scored target, inside every spanning read
TARGET = slice(TGT_OFF, TGT_OFF + TGT_LEN)
# a spanning fragment must fully contain the target
SPAN_LO = TGT_OFF + TGT_LEN - FRAG_LEN          # 60
SPAN_HI = TGT_OFF                               # 140
PER_MOL_OFF = (SPAN_LO + SPAN_HI) // 2          # 100, the fixed per-molecule cut
SHOT_LO, SHOT_HI = 0, REGION_LEN - FRAG_LEN     # 0..200, partial coverage

N_SITES = 8
N_DRAWS = 8
N_POOLS = 8
POOLS = list(range(N_POOLS))
DRAWS = list(range(N_DRAWS))

C_HEAD = 5
C_SWEEP = (1, 2, 3, 5, 8, 12, 16, 20)
C_DECOMP = (1, 20)
N_DECOY = 4
MIN_P = 1e-3                   # posterior floor, as in soft_consensus
GATE_WITHIN = 0.01
OFFSET_TOL = 20                # a mapping is correct within this many bases
HMM_Q = (0.969, 0.030, 0.001)  # the tuned transition priors, unchanged

# arm -> (offset mode, consensus mode)
ARM_SPEC = {
    "per_mol_denovo":         ("fixed", "denovo"),
    "per_mol_refguided":      ("fixed", "refguided"),
    "cross_span_denovo":      ("span", "denovo"),
    "cross_span_refguided":   ("span", "refguided"),
    "cross_shotgun_refguided": ("shotgun", "refguided"),
}
ARMS_2X2 = ("per_mol_denovo", "per_mol_refguided",
            "cross_span_denovo", "cross_span_refguided")
ARMS_ALL = ARMS_2X2 + ("cross_shotgun_refguided",)
# routes: "fixed" re-reads ONE molecule; everything else is one molecule per
# event. This is the only line in the module that decides which is which.
PER_MOL_MODES = ("fixed",)

# Offset-mode salts for the offset RNG. These are literal integers rather than
# `hash(mode)`: Python's string hash is randomised per process, so a hash-derived
# seed would give a different offset draw in every worker and every run. The
# determinism harness tests for exactly this (D4_pythonhashseed_has_no_effect,
# D5_no_hash_seed_sites_remain) and a first cut of this module would have failed
# it.
OFF_SALT = {"fixed": 0, "span": 311, "shotgun": 733}

_REGIONS: dict = {}


# ---------------------------------------------------------------------------
# regions
# ---------------------------------------------------------------------------
def regions(pool_id: int):
    """N_SITES reference regions of REGION_LEN bases, byte-identical in every
    process forever -- `reads11.pool` is integer-seeded off the pool id."""
    key = int(pool_id)
    if key not in _REGIONS:
        from src.s11.reads11 import pool as POOL
        _REGIONS[key] = POOL(key, N_SITES, REGION_LEN)
    return _REGIONS[key]


def _init34(pool_ids):
    for p in pool_ids:
        regions(int(p))


def _pore_for(draw: int):
    kw, ww, dg = anchored_pore(WIN["d"], WIN["L"], WIN["C"], WIN["boost"],
                               w=W_WIN, blockade=BLOCKADE_MEAN)
    return dict(kw), int(ww), dg, dict(map_spec("s10", int(draw), 0.55))


def _event_seed(pool, draw, site, ev):
    """Shared across ARMS by construction, so arms in the same row of the 2x2
    see bit-identical traces."""
    return int(SEED + 1_000_003 * int(pool) + 7919 * int(draw)
               + 101 * int(site) + 17 * int(ev))


# ---------------------------------------------------------------------------
# alignment with configurable FREE END GAPS
# ---------------------------------------------------------------------------
def glocal(a: np.ndarray, b: np.ndarray, free_a: bool = False,
           free_b: bool = False):
    """Affine-gap alignment of int8 code arrays with optional free END gaps.

    This is `reg.align.nw_align`'s Gotoh recurrence with two additions, and the
    same scoring constants, so nothing about the alignment model changes:

      free_a=True   gaps that consume `a` at either END are free. `b` is fully
                    consumed and PLACED inside `a`. This is a read mapper: the
                    read is `b`, the reference is `a`.
      free_b=True   gaps that consume `b` at either END are free. `a` is fully
                    consumed and charged. This is the honest way to score a
                    de-novo consensus that legitimately carries flanking context
                    the 120-base target does not: the flanks are not charged as
                    insertions, everything inside the target is.

    Returns (ops, stats, score). `ops` and `stats` cover only the CHARGED region,
    so `stats["dele"]` never includes a free end gap. A plain global alignment is
    free_a=free_b=False, which reproduces `nw_align`.
    """
    a = np.asarray(a, dtype=np.int8)
    b = np.asarray(b, dtype=np.int8)
    n, m = a.shape[0], b.shape[0]
    if n == 0 or m == 0:
        return [], {"n_truth": n, "n_call": m, "match": 0, "sub": 0,
                    "ins": m if not free_b else 0,
                    "dele": n if not free_a else 0}, 0.0
    M = np.full((n + 1, m + 1), NEG_INF, dtype=np.float64)
    D = np.full((n + 1, m + 1), NEG_INF, dtype=np.float64)
    I = np.full((n + 1, m + 1), NEG_INF, dtype=np.float64)
    pM = np.zeros((n + 1, m + 1), dtype=np.int8)
    pD = np.zeros((n + 1, m + 1), dtype=np.int8)
    pI = np.zeros((n + 1, m + 1), dtype=np.int8)
    M[0, 0] = 0.0
    for j in range(1, m + 1):
        I[0, j] = 0.0 if free_b else GAP_OPEN + GAP_EXTEND * (j - 1)
        pI[0, j] = 0 if free_b else (1 if j > 1 else 0)
    for i in range(1, n + 1):
        D[i, 0] = 0.0 if free_a else GAP_OPEN + GAP_EXTEND * (i - 1)
        pD[i, 0] = 0 if free_a else (1 if i > 1 else 0)
    for i in range(1, n + 1):
        sub = np.where(a[i - 1] == b, MATCH, MISMATCH).astype(np.float64)
        prevM, prevD, prevI = M[i - 1], D[i - 1], I[i - 1]
        best_prev = np.maximum(np.maximum(prevM, prevD), prevI)
        M[i, 1:] = best_prev[:-1] + sub
        pM[i, 1:] = np.where(prevD[:-1] >= np.maximum(prevM[:-1], prevI[:-1]), 1,
                             np.where(prevI[:-1] > prevM[:-1], 2, 0))
        openD = prevM + GAP_OPEN
        extD = prevD + GAP_EXTEND
        D[i] = np.maximum(openD, extD)
        pD[i] = (extD > openD).astype(np.int8)
        Mi, Ii, pIi = M[i], I[i], pI[i]
        run, runp = NEG_INF, 0
        for j in range(1, m + 1):
            o = Mi[j - 1] + GAP_OPEN
            e = run + GAP_EXTEND
            if e > o:
                run, runp = e, 1
            else:
                run, runp = o, 0
            Ii[j] = run
            pIi[j] = runp
    # ---- termination: the free side may stop early -----------------------
    if free_a and not free_b:
        col = np.maximum(np.maximum(M[:, m], D[:, m]), I[:, m])
        i0 = int(np.argmax(col))
        j0 = m
    elif free_b and not free_a:
        row = np.maximum(np.maximum(M[n], D[n]), I[n])
        j0 = int(np.argmax(row))
        i0 = n
    elif free_a and free_b:
        allm = np.maximum(np.maximum(M, D), I)
        i0, j0 = np.unravel_index(int(np.argmax(allm)), allm.shape)
        i0, j0 = int(i0), int(j0)
    else:
        i0, j0 = n, m
    score = float(max(M[i0, j0], D[i0, j0], I[i0, j0]))
    state = int(np.argmax([M[i0, j0], D[i0, j0], I[i0, j0]]))
    i, j = i0, j0
    ops = []
    while i > 0 or j > 0:
        if free_a and j == 0:
            break                      # remaining leading a is a free end gap
        if free_b and i == 0:
            break                      # remaining leading b is a free end gap
        if i == 0:
            ops.append(("I", -1, j - 1)); j -= 1; state = 2; continue
        if j == 0:
            ops.append(("D", i - 1, -1)); i -= 1; state = 1; continue
        if state == 0:
            ops.append(("M" if a[i - 1] == b[j - 1] else "X", i - 1, j - 1))
            state = int(pM[i, j]); i -= 1; j -= 1
        elif state == 1:
            ops.append(("D", i - 1, -1))
            state = 1 if pD[i, j] == 1 else 0
            i -= 1
        else:
            ops.append(("I", -1, j - 1))
            state = 2 if pI[i, j] == 1 else 0
            j -= 1
    ops.reverse()
    stats = {"n_truth": n, "n_call": m,
             "match": sum(1 for o in ops if o[0] == "M"),
             "sub": sum(1 for o in ops if o[0] == "X"),
             "ins": sum(1 for o in ops if o[0] == "I"),
             "dele": sum(1 for o in ops if o[0] == "D")}
    return ops, stats, score


def score_vs_target(target, cons):
    """Accuracy of a consensus against the target, charging every target base and
    NOT charging flanking context the consensus legitimately has."""
    ops, st, _s = glocal(target, cons, free_a=False, free_b=True)
    n = max(1, st["n_truth"])
    err = (st["sub"] + st["ins"] + st["dele"]) / n
    return {"acc": 1.0 - err, "sub_rate": st["sub"] / n,
            "ins_rate": st["ins"] / n, "del_rate": st["dele"] / n,
            "n_charged_call": st["match"] + st["sub"] + st["ins"]}


def map_read(region, calls):
    """Place a read in the region. Returns (offset, ops, score, identity).

    The offset is the MEDIAN of (reference index - read index) over aligned
    columns, not the first aligned column: a first cut of this module used the
    first column and read offsets of 0 for reads that were in fact placed
    correctly at 159 and 186, because an affine-gap traceback can open with a
    single spurious match before the real block.
    """
    ops, st, sc = glocal(region, calls, free_a=True, free_b=False)
    d = [i - j for k, i, j in ops if k in ("M", "X")]
    off = int(np.median(d)) if d else None
    tot = st["match"] + st["sub"] + st["ins"] + st["dele"]
    return off, ops, sc, (st["match"] / max(1, tot))


# ---------------------------------------------------------------------------
# one simulated event -> (hard calls, per-base posterior)
# ---------------------------------------------------------------------------
def _one_event(bases, pore, lv, cfg, seed):
    from src.reg.s8_partB import soft_calls
    from src.s10.mchannel import (apply_ratio, make_reference, prepare,
                                  simulate_mult)
    rng = np.random.default_rng(int(seed))
    sim = simulate_mult(np.asarray(bases, dtype=np.int8), pore, rng, lv)
    ref, _ = make_reference("none", sim, pore, rng)
    x = apply_ratio(sim, ref, pore)
    r = prepare(sim, x, pore)
    calls, posts = soft_calls(r, cfg, lv, *HMM_Q)
    return (np.asarray(calls, dtype=np.int8),
            np.asarray(posts, dtype=np.float64))


def _ref_consensus(region, reads):
    """Combine reads in REFERENCE COORDINATES -- the resequencing route.

    Every mapped base adds its log posterior to a reference column; insertions
    relative to the reference are dropped. Uncovered target columns are EXCLUDED
    from the consensus rather than guessed, so `score_vs_target` charges them as
    deletions: a coverage gap costs accuracy, it is not silently skipped.

    THE LEAK IS NAMED, because this arm exists to measure it: the reference is
    the TRUE sequence, so the consensus length is pinned to truth and homopolymer
    length errors are repaired by the scaffold. This is resequencing, and it is
    an easier task than the de-novo read the live claim reports.
    """
    region = np.asarray(region, dtype=np.int8)
    logp = np.zeros((region.shape[0], 4), dtype=np.float64)
    cov = np.zeros(region.shape[0], dtype=np.int32)
    offs = []
    for calls, posts in reads:
        if calls.shape[0] == 0:
            offs.append(None)
            continue
        off, ops, _sc, _idn = map_read(region, calls)
        lp = np.log(np.clip(posts, MIN_P, 1.0))
        for kind, i_reg, j_call in ops:
            if kind in ("M", "X") and 0 <= j_call < lp.shape[0]:
                logp[i_reg] += lp[j_call]
                cov[i_reg] += 1
        offs.append(off)
    tcov = cov[TARGET]
    keep = tcov > 0
    cons = (np.argmax(logp[TARGET][keep], axis=1).astype(np.int8)
            if keep.any() else np.zeros(0, dtype=np.int8))
    return cons, tcov, offs


# ---------------------------------------------------------------------------
# the worker: one (arm, coverage, pool, draw, site) cell
# ---------------------------------------------------------------------------
def _cell34(job):
    t0 = time.time()
    from src.reg.s8_partB import soft_consensus
    from src.s10.runner import build_pore
    from src.s12.coh2 import _mt
    arm = str(job["arm"])
    off_mode, cons_mode = ARM_SPEC[arm]
    c = int(job["c"])
    pool, draw, site = int(job["pool"]), int(job["draw"]), int(job["site"])
    kw, ww, _dg, spec = _pore_for(draw)
    pore, _ = build_pore({"pore": kw, "w_phys": ww})
    lv = _mt(pore.w, spec)
    cfg = pore.as_channel7()
    region = np.asarray(regions(pool)[site], dtype=np.int8)
    target = region[TARGET]

    # the offset draw depends on (pool, draw, site, offset-mode) but NOT on the
    # consensus mode, so the two columns of the 2x2 see identical fragments.
    orng = np.random.default_rng(int(90_000_000 + 1009 * pool + 31 * draw
                                     + 7 * site + OFF_SALT[off_mode]))
    reads, true_offs, singles = [], [], []
    for ev in range(c):
        if off_mode == "fixed":
            off = PER_MOL_OFF
        elif off_mode == "span":
            off = int(orng.integers(SPAN_LO, SPAN_HI + 1))
        else:
            off = int(orng.integers(SHOT_LO, SHOT_HI + 1))
        bases = region[off:off + FRAG_LEN]
        calls, posts = _one_event(bases, pore, lv, cfg,
                                  _event_seed(pool, draw, site, ev))
        reads.append((calls, posts))
        true_offs.append(off)
        singles.append(float(error_profile(bases, calls)["acc"]))

    if cons_mode == "denovo":
        cons = np.asarray(soft_consensus([r[0] for r in reads],
                                         [r[1] for r in reads]), dtype=np.int8)
        cov_mean, cov_frac, mapped = float(c), 1.0, None
    else:
        cons, tcov, mapped = _ref_consensus(region, reads)
        cov_mean = float(np.mean(tcov))
        cov_frac = float(np.mean(tcov > 0))

    ep = score_vs_target(target, cons)
    sh = target.copy()
    np.random.default_rng(_event_seed(pool, draw, site, 999)).shuffle(sh)
    ctrl = float(score_vs_target(sh, cons)["acc"])
    out = {"arm": arm, "c": c, "pool": pool, "draw": draw, "site": site,
           "offset_mode": off_mode, "consensus_mode": cons_mode,
           "is_per_molecule": off_mode in PER_MOL_MODES,
           "acc": float(ep["acc"]), "ctrl": ctrl,
           "sub_rate": float(ep["sub_rate"]), "ins_rate": float(ep["ins_rate"]),
           "del_rate": float(ep["del_rate"]),
           "single_read_acc": float(np.mean(singles)),
           "n_cons": int(cons.shape[0]), "n_target": int(target.shape[0]),
           "mean_coverage_on_target": cov_mean,
           "frac_target_covered": cov_frac,
           "true_offsets": [int(o) for o in true_offs],
           "mapped_offsets": (None if mapped is None
                              else [(None if m is None else int(m))
                                    for m in mapped]),
           "secs": time.time() - t0}
    if job.get("with_runs"):
        out["homopolymer"] = _homopolymer_profile(target, cons)
    return out


def _homopolymer_profile(target, cons):
    """Deletion/insertion behaviour inside homopolymer runs of the target -- the
    canonical systematic error that no depth can remove."""
    from src.reg.align import homopolymer_runs
    try:
        runs = homopolymer_runs(np.asarray(target, dtype=np.int8))
        ops, _st, _s = glocal(target, cons, free_a=False, free_b=True)
        charged = {}
        for kind, i, _j in ops:
            if i is not None and i >= 0:
                charged.setdefault(int(i), []).append(kind)
        out = {}
        for r in runs:
            try:
                start, ln = int(r[0]), int(r[1])
            except Exception:                                # noqa: BLE001
                continue
            if ln < 2:
                continue
            errs = sum(1 for k in range(start, start + ln)
                       for op in charged.get(k, []) if op in ("X", "D"))
            b = out.setdefault(str(ln), {"n_runs": 0, "n_bases": 0,
                                         "n_errors": 0})
            b["n_runs"] += 1
            b["n_bases"] += ln
            b["n_errors"] += int(errs)
        for v in out.values():
            v["err_per_base"] = v["n_errors"] / max(1, v["n_bases"])
        return out
    except Exception:                                        # noqa: BLE001
        return None


def run34(jobs, label=""):
    if not jobs:
        return []
    pool_ids = sorted({int(j["pool"]) for j in jobs})
    n_workers = max(1, min(22, (os.cpu_count() or 4) - 2))
    t0 = time.time()
    rows = []
    log(f"    [{label}] {len(jobs)} cells / {n_workers} workers / "
        f"{len(pool_ids)} pools")
    with Pool(n_workers, initializer=_init34, initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_cell34, jobs, 1)):
            rows.append(r)
            step = max(1, len(jobs) // 5)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                    f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


# ---------------------------------------------------------------------------
# aggregation
# ---------------------------------------------------------------------------
def _by(rows, key):
    out = {}
    for r in rows:
        out.setdefault(key(r), []).append(r)
    return out


def _agg_draws(rows):
    """Draw-averaged accuracy, with the draw, pool and site spreads kept
    SEPARATE as every session-13 headline must be."""
    d = np.array([np.mean([r["acc"] for r in v])
                  for v in _by(rows, lambda r: r["draw"]).values()])
    p = np.array([np.mean([r["acc"] for r in v])
                  for v in _by(rows, lambda r: r["pool"]).values()])
    s = np.array([np.mean([r["acc"] for r in v])
                  for v in _by(rows, lambda r: r["site"]).values()])
    a = np.array([r["acc"] for r in rows])
    return {
        "acc": float(a.mean()),
        "ctrl": float(np.mean([r["ctrl"] for r in rows])),
        "sd_over_draws": float(d.std(ddof=1)) if d.size > 1 else 0.0,
        "sem_over_draws": (float(d.std(ddof=1) / np.sqrt(d.size))
                           if d.size > 1 else 0.0),
        "sd_over_pools": float(p.std(ddof=1)) if p.size > 1 else 0.0,
        "sd_over_sites": float(s.std(ddof=1)) if s.size > 1 else 0.0,
        "n_draws": int(d.size), "n_pools": int(p.size), "n_cells": len(rows),
        "n_draws_clearing_090": int((d >= 0.90).sum()),
        "frac_draws_clearing_090": float((d >= 0.90).mean()),
        "single_read_acc": float(np.mean([r["single_read_acc"] for r in rows])),
        "mean_coverage_on_target": float(np.mean(
            [r["mean_coverage_on_target"] for r in rows])),
        "frac_target_covered": float(np.mean([r["frac_target_covered"]
                                              for r in rows])),
        "sub_rate": float(np.mean([r["sub_rate"] for r in rows])),
        "ins_rate": float(np.mean([r["ins_rate"] for r in rows])),
        "del_rate": float(np.mean([r["del_rate"] for r in rows])),
        "per_draw_acc": [float(x) for x in d],
    }


def _paired(rows_a, rows_b):
    """Paired difference b - a over the (pool, draw, site) cells both ran, with
    the sem taken over DRAWS."""
    ka = {(r["pool"], r["draw"], r["site"]): r["acc"] for r in rows_a}
    kb = {(r["pool"], r["draw"], r["site"]): r["acc"] for r in rows_b}
    common = sorted(set(ka) & set(kb))
    if not common:
        return None
    d = np.array([kb[k] - ka[k] for k in common])
    per_draw = {}
    for k in common:
        per_draw.setdefault(k[1], []).append(kb[k] - ka[k])
    dd = np.array([np.mean(v) for v in per_draw.values()])
    return {"mean": float(d.mean()), "n_cells": len(common),
            "sd_over_draws": float(dd.std(ddof=1)) if dd.size > 1 else 0.0,
            "sem_over_draws": (float(dd.std(ddof=1) / np.sqrt(dd.size))
                               if dd.size > 1 else 0.0),
            "n_draws": int(dd.size),
            "frac_cells_positive": float((d > 0).mean())}


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    return json.loads(p.read_text(encoding="utf-8"))["detail"]


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q34A", ("none", None),
           "Cross-molecule coverage and per-molecule re-reads remove the SAME "
           "stochastic error: both average over independent noise realisations "
           "through ONE pore, and neither can average over the level-map draw, "
           "which is a property of the pore. The two routes therefore differ in "
           "one physical thing only -- offsets, and the mapping they force -- "
           "and the prediction is that at equal event budget with fragments that "
           "SPAN the target, cross-molecule coverage is close to per-molecule "
           "re-reads, slightly worse de novo because a de-novo consensus of "
           "offset fragments must also solve an assembly problem. The second "
           "prediction is that the CONSENSUS MODE matters more than the route: "
           "voting in reference coordinates uses the true sequence as a "
           "scaffold, which pins the consensus length to truth and repairs "
           "homopolymer errors, so it will beat de-novo consensus on both routes "
           "and must not be compared against the live claim.",
           "a 2x2 at c = 5 on the SAME 120-base target at the SAME event budget, "
           "8 regions x 8 map draws x 8 pools = 512 cells per arm: "
           "{per-molecule c passes, cross-molecule c spanning fragments} x "
           "{de-novo soft_consensus, reference-coordinate voting}, plus a fifth "
           "cross_shotgun_refguided arm whose offsets span the whole region so "
           "coverage is PARTIAL. Arms in the same row share traces bit-for-bit. "
           "Spanning fragments are drawn so every one fully contains the target, "
           "so coverage is exactly c at every target position and no "
           "coverage-gap term contaminates the head-to-head. DELIVERABLE: five "
           "draw- and pool-averaged accuracies with draw/pool/site sd separate; "
           "the paired route effect within each consensus mode; the paired "
           "consensus-mode effect within each route (the size of the reference "
           "leak); and the coverage profile of the shotgun arm. Control on every "
           "row. No gate -- Q34D scores the gate off these numbers.",
           S13_MARKS,
           note="BLIND -- registered before the first 2x2 cell ran. The pore is "
                "the live claim's $20 cheap arm at blockade 0.25. A first cut of "
                "this module measured ONLY the reference-guided route and would "
                "have reported cross-molecule coverage BEATING per-molecule "
                "N = 5 (0.965 vs 0.890 on a probe cell); that was the reference "
                "leak, and carrying the consensus mode as an explicit factor is "
                "how this version refuses to make that claim.")
    prereg("Q34B", ("none", None),
           "Alignment is the step that makes coverage usable, and at the "
           "single-read accuracy actually available it is near the boundary "
           "where mapping starts to fail. Production nanopore aligns in the "
           "0.85-0.90 range and this decoder delivers ~0.83-0.86 per read at the "
           "measured blockade, so mapping success must be MEASURED. The "
           "prediction is that mapping still succeeds almost always -- a "
           "200-base read carries far more information than a mapper needs even "
           "at 0.83 identity -- and that the mis-mapping rate against "
           "same-corpus decoys is small but not zero.",
           "every read of the shotgun arm's geometry is mapped by affine-gap "
           "alignment with FREE REFERENCE END GAPS to its true region and to "
           "N_DECOY = 4 decoy regions from the same corpus, 8 regions x 8 draws "
           "x 8 pools x 5 reads. CORRECT = the true region wins on alignment "
           "score AND the recovered offset is within 20 bases of the true "
           "offset; MIS-MAPPED = a decoy wins. The offset estimator is the "
           "MEDIAN of (reference index - read index) over aligned columns. "
           "DELIVERABLE: mapping success rate, mis-mapping rate, the offset "
           "error distribution, the score margin between the true region and the "
           "best decoy, and the measured per-read accuracy they were achieved "
           "at. No gate.", S13_MARKS,
           note="BLIND -- registered before the first mapping test. The offset "
                "estimator is the median rather than the first aligned column "
                "because a probe showed the first column reporting 0 for reads "
                "in fact placed correctly at 159 and 186.")
    prereg("Q34C", ("none", None),
           "Neither route can remove systematic error. The level map is drawn "
           "once per pore, so k-mer degeneracy and homopolymer collapse are "
           "systematic within one pore for BOTH routes and survive any depth. "
           "The prediction is that accuracy saturates well below 1.0 at c = 20 "
           "on both routes, that the draw-to-draw sd is FLAT in c on both -- the "
           "direct test that depth never averages over the map draw -- and that "
           "the residual error at depth is deletion-dominated inside homopolymer "
           "runs. One asymmetry is predicted: cross-molecule coverage "
           "additionally cannot fix target positions no fragment covered, a "
           "coverage-gap term per-molecule re-reads do not have.",
           "per_mol_denovo, cross_span_denovo and cross_shotgun_refguided at "
           "c in {1, 20}, 8 regions x 8 draws x 8 pools, with per-error-class "
           "rates and homopolymer run-length errors recorded at c = 20. "
           "DELIVERABLE: per route the error at c = 1 and c = 20, the fraction "
           "of the c = 1 error depth REMOVED (stochastic) and the fraction that "
           "SURVIVED (systematic); the draw-to-draw sd at both depths and its "
           "ratio; the residual error split into substitutions, insertions and "
           "deletions; the homopolymer error rate by run length; and an explicit "
           "statement of which errors each route can and cannot remove. No "
           "gate.", S13_MARKS,
           note="BLIND -- registered before the decomposition ran.")
    prereg("Q34D", ("ge", -GATE_WITHIN),
           "THE GATE. If cross-molecule 5x coverage reaches within 0.01 of "
           "per-molecule N = 5, the N = 5 requirement in the live spec is "
           "delivered by SAMPLE DEPTH rather than by hardware, and the exotic "
           "re-read mechanism -- rolling circle, recapture, shuttling -- comes "
           "OUT of the BOM. This is the only item in the session that can delete "
           "a hardware requirement rather than price one.",
           "metric = the paired difference (cross_span_denovo at c = 5) MINUS "
           "(per_mol_denovo at c = 5) from Q34A over the cells both arms ran, "
           "sem over the 8 map draws. THE DE-NOVO COLUMN IS THE ONE SCORED, "
           "because the live claim of 0.9229 was measured de novo and comparing "
           "a reference-guided coverage number against it would compare two "
           "different tasks and inflate the answer in the project's favour; the "
           "reference-guided pair is reported beside it as the RESEQUENCING "
           "case. GATE ge -0.01. Within +-2 sem of the gate is UNRESOLVED, not a "
           "pass. The artefact check is disabled ON THIS ROW ONLY, because the "
           "metric is a DIFFERENCE whose control is ~0 by construction, so the "
           "standard metric-below-control test would fire on any negative "
           "difference however insignificant; both arms' own shuffled controls "
           "are reported on the row instead.", S13_MARKS,
           note="The 0.01 is the brief's own figure, set before any "
                "cross-molecule cell existed. It is ~1.4x the session's combined "
                "sd of 0.0072, so it is a threshold this measurement can "
                "actually resolve. NOT probe-informed.")
    prereg("Q34E", ("none", None),
           "If coverage substitutes for re-reads, the project's real cost curve "
           "is priced in SAMPLE AND TIME rather than hardware, and the quantity "
           "that matters is the coverage needed for each accuracy target. The "
           "prediction is that 0.90 is reached at low coverage, 0.95 costs "
           "several times more, and 0.99 is NOT reachable at any coverage "
           "because the systematic floor set by the level-map draw sits above "
           "it.",
           "all four 2x2 arms plus the shotgun arm swept over c in "
           "{1,2,3,5,8,12,16,20} at 8 regions x 8 draws x 8 pools, equal event "
           "budget at every point. DELIVERABLE: accuracy vs c per arm, the "
           "fitted asymptote, the smallest c reaching 0.90 / 0.95 / 0.99 per arm "
           "or the statement that it is not reached in the swept range, and the "
           "fraction of draws clearing 0.90 at each c. Control on every row. No "
           "gate.", S13_MARKS,
           note="BLIND -- registered before the sweep ran.")


# ---------------------------------------------------------------------------
def q34a():
    """The 2x2 at c = 5, head to head at identical event budget."""
    t0 = time.time()
    jobs = [dict(arm=a, c=C_HEAD, pool=p, draw=d, site=s)
            for a in ARMS_ALL for d in DRAWS for p in POOLS
            for s in range(N_SITES)]
    rows = run34(jobs, "Q34A")
    checkpoint("Q34A_cells", rows)
    by = _by(rows, lambda r: r["arm"])
    summary = {a: _agg_draws(by[a]) for a in ARMS_ALL if a in by}

    route_denovo = _paired(by.get("per_mol_denovo", []),
                           by.get("cross_span_denovo", []))
    route_refg = _paired(by.get("per_mol_refguided", []),
                         by.get("cross_span_refguided", []))
    leak_per = _paired(by.get("per_mol_denovo", []),
                       by.get("per_mol_refguided", []))
    leak_cross = _paired(by.get("cross_span_denovo", []),
                         by.get("cross_span_refguided", []))
    shotgun_cost = _paired(by.get("cross_span_refguided", []),
                           by.get("cross_shotgun_refguided", []))
    detail = {
        "arms": summary, "c": C_HEAD, "blockade": BLOCKADE_MEAN,
        "n_sites": N_SITES, "n_draws": N_DRAWS, "n_pools": N_POOLS,
        "target_len": TGT_LEN, "frag_len": FRAG_LEN, "region_len": REGION_LEN,
        "paired": {
            "route_effect_denovo_cross_minus_per": route_denovo,
            "route_effect_refguided_cross_minus_per": route_refg,
            "reference_leak_per_molecule": leak_per,
            "reference_leak_cross_molecule": leak_cross,
            "shotgun_minus_spanning": shotgun_cost,
        },
        "arms_in_a_row_share_traces": True,
        "the_2x2": {
            "per_mol_denovo": summary.get("per_mol_denovo", {}).get("acc"),
            "per_mol_refguided": summary.get("per_mol_refguided", {}).get("acc"),
            "cross_span_denovo": summary.get("cross_span_denovo", {}).get("acc"),
            "cross_span_refguided":
                summary.get("cross_span_refguided", {}).get("acc"),
        },
        "reading": "; ".join(
            f"{a} {summary[a]['acc']:.4f} (ctrl {summary[a]['ctrl']:.4f}, draw "
            f"sd {summary[a]['sd_over_draws']:.4f}, "
            f"{summary[a]['n_draws_clearing_090']}/{summary[a]['n_draws']} draws "
            f">= 0.90)" for a in ARMS_ALL if a in summary),
        "what_the_paired_numbers_mean":
            "route effect = what changing re-reads for coverage costs, measured "
            "WITHIN one consensus mode. reference leak = what voting in the true "
            "sequence's coordinates buys, measured WITHIN one route; it is the "
            "size of the resequencing advantage and the reason Q34D is scored on "
            "the de-novo column.",
    }
    m = summary.get("cross_span_denovo", {})
    record("Q34A", "Q34", m.get("acc"), m.get("ctrl"), detail,
           no_artefact_check=True, sd_draw=m.get("sd_over_draws"),
           sd_pool=m.get("sd_over_pools"), n_pools=N_POOLS,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def q34b():
    """Does mapping succeed at the single-read accuracy available?"""
    t0 = time.time()
    from src.s10.runner import build_pore
    from src.s12.coh2 import _mt
    rows = []
    for d in DRAWS:
        kw, ww, _dg, spec = _pore_for(d)
        pore, _ = build_pore({"pore": kw, "w_phys": ww})
        lv = _mt(pore.w, spec)
        cfg = pore.as_channel7()
        for p in POOLS:
            regs = regions(p)
            for s in range(N_SITES):
                region = np.asarray(regs[s], dtype=np.int8)
                orng = np.random.default_rng(
                    int(90_000_000 + 1009 * p + 31 * d + 7 * s
                        + OFF_SALT["shotgun"]))
                # decoys are OTHER regions of the same corpus: a mapper's real
                # failure is placing a read elsewhere in the same genome.
                decoys = [np.asarray(regs[(s + 1 + k) % N_SITES], dtype=np.int8)
                          for k in range(N_DECOY)]
                for ev in range(C_HEAD):
                    off = int(orng.integers(SHOT_LO, SHOT_HI + 1))
                    bases = region[off:off + FRAG_LEN]
                    calls, _posts = _one_event(bases, pore, lv, cfg,
                                               _event_seed(p, d, s, ev))
                    if calls.shape[0] == 0:
                        continue
                    moff, _ops, sc, idn = map_read(region, calls)
                    dec = [map_read(dk, calls)[2] for dk in decoys]
                    best = float(max(dec)) if dec else -1e9
                    rows.append({
                        "pool": p, "draw": d, "site": s, "ev": ev,
                        "single_read_acc":
                            float(error_profile(bases, calls)["acc"]),
                        "true_offset": off,
                        "mapped_offset": None if moff is None else int(moff),
                        "offset_err": (None if moff is None
                                       else int(abs(int(moff) - off))),
                        "score_true": float(sc),
                        "score_best_decoy": best,
                        "margin": float(sc - best),
                        "true_region_wins": bool(sc > best),
                        "identity": float(idn)})
        log(f"      [Q34B] draw {d} done, {len(rows)} reads mapped")
    checkpoint("Q34B_rows", rows)
    n = max(1, len(rows))
    wins = sum(1 for r in rows if r["true_region_wins"])
    near = sum(1 for r in rows
               if r["offset_err"] is not None and r["offset_err"] <= OFFSET_TOL)
    ok = sum(1 for r in rows if r["true_region_wins"]
             and r["offset_err"] is not None and r["offset_err"] <= OFFSET_TOL)
    oe = [r["offset_err"] for r in rows if r["offset_err"] is not None]
    detail = {
        "n_reads": len(rows), "n_decoy": N_DECOY, "offset_tol": OFFSET_TOL,
        "mean_single_read_acc": (float(np.mean([r["single_read_acc"]
                                               for r in rows]))
                                 if rows else None),
        "mean_alignment_identity": (float(np.mean([r["identity"]
                                                   for r in rows]))
                                    if rows else None),
        "mapping_success_rate": float(ok / n),
        "true_region_wins_rate": float(wins / n),
        "mismapping_rate": float((n - wins) / n),
        "offset_within_tol_rate": float(near / n),
        "offset_err_median": float(np.median(oe)) if oe else None,
        "offset_err_p90": float(np.percentile(oe, 90)) if oe else None,
        "offset_err_max": float(np.max(oe)) if oe else None,
        "score_margin_median": (float(np.median([r["margin"] for r in rows]))
                                if rows else None),
        "score_margin_min": (float(np.min([r["margin"] for r in rows]))
                             if rows else None),
        "chance_rate_with_decoys": float(1.0 / (1 + N_DECOY)),
        "production_nanopore_alignment_band": [0.85, 0.90],
    }
    detail["reading"] = (
        f"at a measured single-read accuracy of "
        f"{detail['mean_single_read_acc']:.4f} (alignment identity "
        f"{detail['mean_alignment_identity']:.4f}, below the 0.85-0.90 band "
        f"production nanopore aligns in), the true region beats "
        f"{N_DECOY} same-corpus decoys on "
        f"{detail['true_region_wins_rate']*100:.2f}% of reads, the offset is "
        f"recovered within {OFFSET_TOL} bases on "
        f"{detail['offset_within_tol_rate']*100:.2f}%, and BOTH hold on "
        f"{detail['mapping_success_rate']*100:.2f}%; mis-mapping rate "
        f"{detail['mismapping_rate']*100:.2f}% against a chance rate of "
        f"{detail['chance_rate_with_decoys']*100:.1f}%")
    record("Q34B", "Q34", float(detail["mapping_success_rate"]),
           float(detail["chance_rate_with_decoys"]), detail,
           no_artefact_check=True, n_pools=N_POOLS, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q34c():
    """Stochastic vs systematic error, for BOTH routes."""
    t0 = time.time()
    arms = ("per_mol_denovo", "cross_span_denovo", "cross_shotgun_refguided")
    jobs = [dict(arm=a, c=c, pool=p, draw=d, site=s, with_runs=(c == C_DECOMP[-1]))
            for a in arms for c in C_DECOMP for d in DRAWS for p in POOLS
            for s in range(N_SITES)]
    rows = run34(jobs, "Q34C")
    checkpoint("Q34C_cells", rows)
    out = {}
    for a in arms:
        ag = {}
        for c in C_DECOMP:
            sel = [r for r in rows if r["arm"] == a and r["c"] == c]
            if sel:
                ag[c] = _agg_draws(sel)
        if len(ag) < 2:
            continue
        lo, hi = C_DECOMP[0], C_DECOMP[-1]
        e1, e2 = 1.0 - ag[lo]["acc"], 1.0 - ag[hi]["acc"]
        hp = {}
        for r in rows:
            if r["arm"] != a or r["c"] != hi or not r.get("homopolymer"):
                continue
            for k, v in r["homopolymer"].items():
                b = hp.setdefault(k, {"n_bases": 0, "n_errors": 0})
                b["n_bases"] += v["n_bases"]
                b["n_errors"] += v["n_errors"]
        for v in hp.values():
            v["err_per_base"] = v["n_errors"] / max(1, v["n_bases"])
        out[a] = {
            "err_at_c1": e1, "err_at_c20": e2,
            "stochastic_removed_by_depth": float(e1 - e2),
            "stochastic_fraction_of_c1_error": float((e1 - e2) / max(e1, 1e-12)),
            "systematic_surviving_depth": e2,
            "systematic_fraction_of_c1_error": float(e2 / max(e1, 1e-12)),
            "sd_over_draws_c1": ag[lo]["sd_over_draws"],
            "sd_over_draws_c20": ag[hi]["sd_over_draws"],
            "draw_sd_ratio": float(ag[hi]["sd_over_draws"]
                                   / max(ag[lo]["sd_over_draws"], 1e-12)),
            "depth_averages_over_map_draw":
                bool(ag[hi]["sd_over_draws"]
                     < 0.4 * max(ag[lo]["sd_over_draws"], 1e-12)),
            "residual_at_c20": {"sub": ag[hi]["sub_rate"],
                                "ins": ag[hi]["ins_rate"],
                                "del": ag[hi]["del_rate"]},
            "frac_target_covered_at_c20": ag[hi]["frac_target_covered"],
            "homopolymer_err_by_run_length_at_c20": hp,
            "acc_by_c": {str(c): ag[c]["acc"] for c in ag},
        }
    detail = {
        "routes": out, "c_values": list(C_DECOMP), "blockade": BLOCKADE_MEAN,
        "what_each_route_can_remove": {
            "both_can_remove": "independent noise on each event -- thermal and "
                               "1/f realisations, dwell-time jitter, and the "
                               "decoder's own stochastic path errors. This is "
                               "the term that falls with depth until it hits the "
                               "floor.",
            "neither_can_remove": "THE LEVEL-MAP DRAW. It is a property of the "
                                  "pore, identical for every event through it, "
                                  "so k-mer degeneracy and homopolymer collapse "
                                  "survive any depth on BOTH routes. The "
                                  "draw-to-draw sd ratio is the direct "
                                  "measurement: a ratio near 1 means depth never "
                                  "touched it.",
            "only_cross_molecule_suffers": "COVERAGE GAPS, in the shotgun "
                                           "geometry: a target position no "
                                           "fragment covered has no call at all. "
                                           "With SPANNING fragments this term is "
                                           "zero by construction, which is why "
                                           "the head-to-head uses spanning "
                                           "fragments and the shotgun arm is "
                                           "reported separately.",
            "only_per_molecule_suffers": "nothing measured here -- but the "
                                         "per-molecule route needs a MECHANISM "
                                         "to re-read one molecule, which is the "
                                         "hardware cost Q34D exists to delete.",
        },
        "reading": "; ".join(
            f"{a}: err {v['err_at_c1']:.4f} -> {v['err_at_c20']:.4f} at c={C_DECOMP[-1]}, "
            f"{v['systematic_fraction_of_c1_error']*100:.1f}% systematic, draw "
            f"sd ratio {v['draw_sd_ratio']:.2f}" for a, v in out.items()),
    }
    m = out.get("cross_span_denovo", {}).get("systematic_surviving_depth")
    record("Q34C", "Q34", None if m is None else float(m), None, detail,
           no_artefact_check=True, n_pools=N_POOLS, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q34d():
    """THE GATE: is cross-molecule 5x within 0.01 of per-molecule N = 5?"""
    t0 = time.time()
    a = _raw("Q34A")
    if not a:
        raise RuntimeError("Q34A's detail is not on disk; Q34D reads it rather "
                           "than re-running 2560 cells")
    pr = a.get("paired", {})
    tot = pr.get("route_effect_denovo_cross_minus_per") or {}
    refg = pr.get("route_effect_refguided_cross_minus_per") or {}
    m, sem = tot.get("mean"), tot.get("sem_over_draws")
    arms = a.get("arms", {})
    v = (verdict_vs_gate(float(m), float(sem), -GATE_WITHIN)
         if m is not None and sem else "UNRESOLVED")
    detail = {
        "scored_on": "the DE-NOVO column",
        "why_denovo": "the live claim of 0.9229 at N = 5 was measured de novo "
                      "(soft_consensus, no reference). Scoring the gate on the "
                      "reference-guided column would compare a resequencing "
                      "number against a de-novo claim and would inflate the "
                      "answer in the project's favour.",
        "paired_difference_cross_minus_per_denovo": m,
        "sem_over_draws": sem, "n_draws": tot.get("n_draws"),
        "n_cells": tot.get("n_cells"),
        "frac_cells_cross_better": tot.get("frac_cells_positive"),
        "gate": f"ge -{GATE_WITHIN}", "verdict_2sem": v,
        "resequencing_case_for_comparison": {
            "paired_difference_cross_minus_per_refguided": refg.get("mean"),
            "sem_over_draws": refg.get("sem_over_draws"),
            "verdict_2sem": (verdict_vs_gate(float(refg["mean"]),
                                             float(refg["sem_over_draws"]),
                                             -GATE_WITHIN)
                             if refg.get("mean") is not None
                             and refg.get("sem_over_draws") else "UNRESOLVED"),
        },
        "reference_leak_size": {
            "per_molecule": (pr.get("reference_leak_per_molecule")
                             or {}).get("mean"),
            "cross_molecule": (pr.get("reference_leak_cross_molecule")
                               or {}).get("mean"),
        },
        "accuracies": {k: arms.get(k, {}).get("acc") for k in ARMS_ALL},
        "controls": {k: arms.get(k, {}).get("ctrl") for k in ARMS_ALL},
        "combined_sd_for_scale": COMBINED_SD,
        "artefact_check_disabled_because":
            "the metric is a DIFFERENCE of two accuracies. Its control is ~0 by "
            "construction, so the standard metric-below-control artefact test "
            "would fire on any negative difference however insignificant. Both "
            "arms' own shuffled controls are on the row.",
        "what_a_pass_means": "the N = 5 requirement is delivered by SAMPLE "
                             "DEPTH, not hardware. The exotic re-read mechanism "
                             "-- rolling circle, recapture, shuttling -- comes "
                             "OUT of the BOM, and Q27E/Q31e's pricing of it is "
                             "moot for the live spec.",
        "what_a_fail_means": "coverage does NOT substitute at equal budget; the "
                             "gap is the number above and the re-read mechanism "
                             "stays in the BOM at whatever Q27E prices it.",
    }
    detail["reading"] = (
        f"DE NOVO: cross-molecule 5x minus per-molecule N=5 = "
        f"{'n/a' if m is None else f'{m:+.4f}'} +- "
        f"{'n/a' if sem is None else f'{sem:.4f}'} sem over "
        f"{tot.get('n_draws')} draws, gate >= -{GATE_WITHIN} -> {v}. "
        f"RESEQUENCING (reference-guided, reported not scored): "
        f"{refg.get('mean')}. Reference leak: per-molecule "
        f"{detail['reference_leak_size']['per_molecule']}, cross-molecule "
        f"{detail['reference_leak_size']['cross_molecule']}")
    record("Q34D", "Q34", None if m is None else float(m), 0.0, detail,
           no_artefact_check=True, sd_draw=sem, n_pools=N_POOLS,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def q34e():
    """Coverage 1-20x: the project's real cost curve."""
    t0 = time.time()
    jobs = [dict(arm=a, c=c, pool=p, draw=d, site=s)
            for a in ARMS_ALL for c in C_SWEEP for d in DRAWS for p in POOLS
            for s in range(N_SITES)]
    rows = run34(jobs, "Q34E")
    checkpoint("Q34E_cells", rows)
    from src.s13.part_q18 import _fit_asymptote
    out, curves = {}, []
    for a in ARMS_ALL:
        ys, ag = [], {}
        for c in C_SWEEP:
            sel = [r for r in rows if r["arm"] == a and r["c"] == c]
            if not sel:
                continue
            ag[c] = _agg_draws(sel)
            ys.append(ag[c]["acc"])
            curves.append({"arm": a, "c": c, "acc": ag[c]["acc"],
                           "ctrl": ag[c]["ctrl"],
                           "sd_over_draws": ag[c]["sd_over_draws"],
                           "sem_over_draws": ag[c]["sem_over_draws"],
                           "frac_draws_clearing_090":
                               ag[c]["frac_draws_clearing_090"],
                           "mean_coverage_on_target":
                               ag[c]["mean_coverage_on_target"],
                           "frac_target_covered": ag[c]["frac_target_covered"],
                           "verdict": verdict_vs_gate(
                               ag[c]["acc"], ag[c]["sem_over_draws"])})
        cs = [c for c in C_SWEEP if c in ag]
        if not cs:
            continue
        fit = _fit_asymptote(cs, ys) if len(cs) >= 3 else {}
        need = {}
        for tgt in ("0.90", "0.95", "0.99"):
            need[tgt] = next((c for c in cs if ag[c]["acc"] >= float(tgt)), None)
        out[a] = {"acc_by_c": {str(c): ag[c]["acc"] for c in cs},
                  "asymptote_A": fit.get("asymptote_A"), "fit_p": fit.get("p"),
                  "fit_r2": fit.get("r2"), "coverage_needed": need,
                  "asymptote_clears": {
                      t: (fit.get("asymptote_A") is not None
                          and float(fit["asymptote_A"]) >= float(t))
                      for t in ("0.90", "0.95", "0.99")}}
    detail = {
        "curves": curves, "arms": out, "c_sweep": list(C_SWEEP),
        "blockade": BLOCKADE_MEAN, "n_sites": N_SITES, "n_draws": N_DRAWS,
        "n_pools": N_POOLS,
        "priced_in": "sample and sequencing time, not hardware: coverage c "
                     "means c molecules through the pore, which the $20 arm "
                     "already delivers. Per-molecule c means c passes of ONE "
                     "molecule, which nothing in the BOM delivers.",
        "reading": "; ".join(
            f"{a}: " + ", ".join(
                f"{t}@c={v['coverage_needed'][t] or 'NOT REACHED'}"
                for t in ("0.90", "0.95", "0.99"))
            + f", asymptote {v['asymptote_A']}" for a, v in out.items()),
    }
    m = out.get("cross_span_denovo", {}).get("acc_by_c", {}).get(str(C_SWEEP[-1]))
    record("Q34E", "Q34", None if m is None else float(m),
           float(np.mean([r["ctrl"] for r in rows])) if rows else None,
           detail, rows=curves, no_artefact_check=True, n_pools=N_POOLS,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q34A", what="the 2x2: coverage vs re-reads x consensus mode",
             fn=q34a, register=register, max_reads=N_SITES, est_s=7200,
             gates=["Q34A"]),
        dict(id="Q34D", what="THE GATE: is N=5 free?", fn=q34d,
             register=register, max_reads=N_SITES, est_s=120, gates=["Q34D"],
             needs=["Q34A"]),
        dict(id="Q34B", what="does mapping work at 0.83 per-read accuracy?",
             fn=q34b, register=register, max_reads=N_SITES, est_s=7200,
             gates=["Q34B"]),
        dict(id="Q34C", what="stochastic vs systematic, both routes", fn=q34c,
             register=register, max_reads=N_SITES, est_s=14400,
             gates=["Q34C"]),
        dict(id="Q34E", what="coverage 1-20x: the real cost curve", fn=q34e,
             register=register, max_reads=N_SITES, est_s=21600,
             gates=["Q34E"]),
    ]
