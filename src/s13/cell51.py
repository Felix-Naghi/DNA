"""The session-13 SEVENTH-BRIEF worker cell: the LEVEL MAP with an explicit
per-base contrast vector, so `BASE_C` can be flipped, permuted or replaced
without editing `src/reg/levels.py`.

WHY THIS EXISTS. Q44B found a SIGN DISAGREEMENT that no parameter can fix: the
model's `BASE_C` puts A HIGHEST, so a poly-A homopolymer blocks LEAST, while the
published homopolymer amplitudes have poly-A blocking MOST. Q44E then measured
that 61% of the validation failure is scale-free SHAPE -- i.e. `BASE_C` -- and
therefore unreachable by s_b or by the noise. The sign flip is the one-line test
of that finding and it has never been run.

WHY NOT JUST EDIT `src/reg/levels.py`. Because every accuracy number in sessions
6 to 13 was measured with `BASE_C = {A:+1.00, C:-0.80, G:+0.60, T:-0.90}`, and a
module-level edit would silently re-baseline all of them the next time anything
imported it. The vector is therefore threaded through the job dict, the baseline
variant is asserted BIT-IDENTICAL to `coh2.map_table` before anything is scored,
and `src/reg/levels.py` is not touched.

WHAT A SIGN FLIP ACTUALLY DOES, stated before the run so it can be wrong. The
map is

    lv = sqrt(1-rho^2) * standardise( sum_j g_j c[base_j] )  +  rho * eps

Flipping the sign of c flips the sign of the ADDITIVE term but NOT of the
idiosyncratic term eps, so the flipped table is NOT the negative of the original
and is not a relabelling of it either -- at rho = 0.55 it is a genuinely
different table with the same additive/idiosyncratic budget. Accuracy is
therefore expected to be near-invariant (the decoder gets the same table the
simulator used, and the table's spread and its degeneracy statistics are
unchanged in distribution), while the PAIRWISE ORDERING of the homopolymer
levels reverses exactly. That is the whole point: the flip should fix the
external validation without moving accuracy. "Expected invariant" has been wrong
repeatedly in this project, which is why it is measured on >= 8 draws x >= 8
pools rather than asserted.

THE PICKLE TRAP. This module is NOT in `q13items.PARTS` and is never reloaded,
so `_init51` and `_cell51` keep stable qualified names -- see `cell38._init38`.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from src.reg.levels import BASE_C
from src.s12.coh2 import DRAW_STRIDE, SEED, map_spec, map_table, weights
from src.s13.cell45 import agg45, paired  # noqa: F401  (re-exported)
from src.s13.common13 import log
from src.s13.part_q34 import (ARM_SPEC, FRAG_LEN, HMM_Q, OFF_SALT,
                              PER_MOL_OFF, SHOT_HI, SHOT_LO, SPAN_HI, SPAN_LO,
                              TARGET, _event_seed, _ref_consensus,
                              score_vs_target)

BASES = "ACGT"
C_BASELINE = tuple(float(BASE_C[b]) for b in BASES)
C_FLIPPED = tuple(-x for x in C_BASELINE)

# The named contrast variants this brief tests. Every one is a hypothesis about
# the SHAPE of the level map and none of them is a fitted quantity.
VARIANTS = {
    "baseline": {
        "c_vec": C_BASELINE,
        "what": "src/reg/levels.BASE_C, unchanged. A +1.00, C -0.80, G +0.60, "
                "T -0.90. Every accuracy number in sessions 6-13.",
        "mark": "CHOSEN (session 6; 0 derivations -- part_audit's BASE_C row)"},
    "sign_flip": {
        "c_vec": C_FLIPPED,
        "what": "the pure sign flip: A -1.00, C +0.80, G -0.60, T +0.90. Makes "
                "poly-A block MOST, which is the direction the published "
                "homopolymer amplitudes actually have.",
        "mark": "TESTED HERE (Q51A). Flagged expected-accuracy-invariant and "
                "UNTESTED by Q44B."},
}

_MAPS51: dict = {}


# ---------------------------------------------------------------------------
def signed_map_table(w: int, spec: dict, c_vec=None) -> np.ndarray:
    """`coh2.map_table` with the per-base contrast vector passed in.

    Byte-identical to `coh2.map_table` when `c_vec` is `C_BASELINE` -- asserted
    by `assert_baseline_identical`, which runs before any Q51 number is scored.
    """
    w = int(w)
    cv = np.asarray(C_BASELINE if c_vec is None else c_vec, dtype=np.float64)
    if cv.shape != (4,):
        raise ValueError(f"c_vec must have 4 entries, got {cv.shape}")
    rho = float(spec.get("rho", 0.55))
    g = weights(w, spec.get("mode", "gauss"), spec.get("spread_bases"),
                spec.get("center_frac", 0.5))
    from src.reg.levels import kmer_bases
    kb = kmer_bases(w)
    add = (cv[kb] * g).sum(axis=1)
    add = (add - add.mean()) / (add.std() + 1e-12)
    eps = np.random.default_rng(SEED + 991 * w
                                + DRAW_STRIDE * int(spec.get("draw", 0))
                                ).normal(0, 1, 4 ** w)
    lv = np.sqrt(max(1e-12, 1.0 - rho ** 2)) * add + rho * eps
    s = lv.std()
    return (lv - lv.mean()) / (s if s > 1e-12 else 1.0)


def _mt51(w, spec, c_vec):
    key = (int(w), spec["kind"], int(spec["draw"]), round(spec["rho"], 6),
           spec["mode"], spec["spread_bases"], round(spec["center_frac"], 6),
           tuple(round(float(x), 12) for x in c_vec))
    if key not in _MAPS51:
        _MAPS51[key] = signed_map_table(w, spec, c_vec)
    return _MAPS51[key]


def assert_baseline_identical(ws=(3, 4, 5), draws=(0, 1, 2, 3, 4, 5, 6, 7),
                              rho: float = 0.55) -> dict:
    """At `C_BASELINE`, `signed_map_table` must equal `coh2.map_table` EXACTLY.

    Raises rather than warns. Without this the sign-flip difference could be
    measuring the copy of the map builder rather than the contrast vector, which
    is the W0 pattern this session applies to every cloned worker.
    """
    worst = 0.0
    n = 0
    for w in ws:
        for d in draws:
            spec = map_spec("s10", int(d), rho)
            a = np.asarray(map_table(int(w), spec), dtype=np.float64).ravel()
            b = np.asarray(_mt51(int(w), spec, C_BASELINE),
                           dtype=np.float64).ravel()
            if a.shape != b.shape:
                raise RuntimeError(f"shape mismatch at w={w} draw={d}: "
                                   f"{a.shape} vs {b.shape}")
            worst = max(worst, float(np.max(np.abs(a - b))))
            n += 1
    if worst != 0.0:
        raise RuntimeError(
            f"signed_map_table is NOT bit-identical to coh2.map_table at the "
            f"baseline contrast vector: worst abs difference {worst!r} over "
            f"{n} (w, draw) pairs. Every Q51 difference would be measuring the "
            f"copy rather than BASE_C.")
    return {"n_tables_compared": n, "worst_abs_difference": worst,
            "verdict": "signed_map_table is BIT-IDENTICAL to coh2.map_table at "
                       "C_BASELINE over w in {3,4,5} x 8 draws"}


def hp_index(base: str, w: int) -> int:
    b = BASES.index(base)
    n = 0
    for _ in range(int(w)):
        n = (n << 2) | b
    return int(n)


def homopolymer_levels(w: int, draw: int, c_vec, rho: float = 0.55) -> dict:
    """The four homopolymer levels of one table, in level-sd units."""
    t = np.asarray(_mt51(int(w), map_spec("s10", int(draw), rho), c_vec),
                   dtype=np.float64).ravel()
    return {b: float(t[hp_index(b, int(w))]) for b in BASES}


# ---------------------------------------------------------------------------
def _cell51(job):
    """`cell45._cell45` with the level map built from an explicit contrast
    vector. At `C_BASELINE` it is the same measurement with the same seeds."""
    t0 = time.time()
    from src.reg.align import error_profile
    from src.reg.s8_partB import soft_consensus
    from src.s13.cell38 import _build, _one_event
    from src.s13.part_q34 import regions
    arm = str(job["arm"])
    off_mode, cons_mode = ARM_SPEC[arm]
    c = int(job["c"])
    pool, draw, site = int(job["pool"]), int(job["draw"]), int(job["site"])
    cv = tuple(float(x) for x in (job.get("c_vec") or C_BASELINE))
    pore, dg = _build(dict(job.get("pore") or {}))
    lv = _mt51(pore.w, map_spec("s10", int(draw), 0.55), cv)
    cfg = pore.as_channel7()
    region = np.asarray(regions(pool)[site], dtype=np.int8)
    target = region[TARGET]

    orng = np.random.default_rng(int(90_000_000 + 1009 * pool + 31 * draw
                                     + 7 * site + OFF_SALT[off_mode]))
    reads, singles = [], []
    for ev in range(c):
        if off_mode == "fixed":
            off = PER_MOL_OFF
        elif off_mode == "span":
            off = int(orng.integers(SPAN_LO, SPAN_HI + 1))
        else:
            off = int(orng.integers(SHOT_LO, SHOT_HI + 1))
        bases = region[off:off + FRAG_LEN]
        calls, posts, _st, _su = _one_event(
            bases, pore, lv, cfg, _event_seed(pool, draw, site, ev))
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
    return {"tag": job.get("tag", ""), "arm": arm, "c": c, "pool": pool,
            "draw": draw, "site": site, "variant": job.get("variant", ""),
            "c_vec": list(cv),
            "acc": float(ep["acc"]), "ctrl": ctrl,
            "sub_rate": float(ep["sub_rate"]),
            "ins_rate": float(ep["ins_rate"]),
            "del_rate": float(ep["del_rate"]),
            "single_read_acc": float(np.mean(singles)),
            "mean_coverage_on_target": cov_mean,
            "frac_target_covered": cov_frac,
            "n_cons": int(cons.shape[0]), "n_target": int(target.shape[0]),
            "s_b_channel": float(dg["s_b"]),
            "secs": time.time() - t0}


def _init51(pool_ids):
    from src.s13.part_q34 import _init34
    _init34(pool_ids)


def run51(jobs, label=""):
    if not jobs:
        return []
    pool_ids = sorted({int(j["pool"]) for j in jobs})
    import pickle
    for f in (_init51, _cell51):
        try:
            pickle.dumps(f)
        except Exception as e:                                # noqa: BLE001
            raise RuntimeError(
                f"run51: {getattr(f, '__qualname__', f)} is not picklable "
                f"({type(e).__name__}: {e}). See `cell38._init38`.") from e
    n_workers = max(1, min(22, (os.cpu_count() or 4) - 2))
    t0 = time.time()
    rows = []
    log(f"    [{label}] {len(jobs)} cells / {n_workers} workers / "
        f"{len(pool_ids)} pools")
    with Pool(n_workers, initializer=_init51, initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_cell51, jobs, 1)):
            rows.append(r)
            step = max(1, len(jobs) // 5)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                    f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


def jobs51(tag, variant, pore_spec, arm="cross_span_denovo", c=5,
           pools=range(8), draws=range(8), sites=range(4)):
    cv = VARIANTS[variant]["c_vec"] if variant in VARIANTS else variant
    out = []
    for p in pools:
        for d in draws:
            for s in sites:
                out.append(dict(tag=tag, arm=arm, c=int(c), pool=int(p),
                                draw=int(d), site=int(s),
                                variant=str(variant), c_vec=list(cv),
                                pore=dict(pore_spec)))
    return out


if __name__ == "__main__":
    print(assert_baseline_identical())
    for v in VARIANTS:
        print(v, homopolymer_levels(4, 0, VARIANTS[v]["c_vec"]))
