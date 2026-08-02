"""The session-13 FIFTH-BRIEF worker cell: `part_q34._cell34` with the pore's
LEVEL SPREAD and NOISE TERMS opened up as job fields.

WHY THIS IS A NEW FILE AND NOT AN EDIT TO part_q34.
`part_q34` was running Q34E under a live multiprocessing Pool when this brief
arrived. Editing a module that a worker pool is importing means two items in one
session are measured with different code, and `src/s12/coherent.py` was already
left unedited once for exactly this reason. So `part_q34` is imported here and
never touched: `regions`, `_init34`, `_event_seed`, `TARGET`, `score_vs_target`,
`error_profile`, `map_read` and `_ref_consensus` all come from it unchanged.

WHAT IS ACTUALLY NEW. Three things, and nothing else:

  1. `pore_kw(boost=, i_white_amp=, fc_mult=, blockade=, ...)` builds the live
     spec's pore with the level spread and the two noise terms as explicit
     arguments. `assert_matches_anchor()` proves that at the DEFAULTS it is
     bit-identical to `anchor13.anchored_pore(WIN, boost=3.0)`, which is the
     pore every session-13 headline was measured on. That assertion runs before
     any Q38/Q39/Q40 number is scored -- it is the W0 pattern.

  2. A CHANNEL/DECODER NOISE SPLIT. `job["decoder_pore"]`, when present, gives
     the decoder a Channel7 built from a DIFFERENT pore than the one that
     generated the trace. With it, the 2x2 {channel noise} x {decoder noise} is
     measurable, which is the only way to tell a real noise improvement from a
     decoder that was quietly told the answer. Q39D needs exactly this.

  3. `s_b_of(boost)` and `boost_of(s_b)`, the one place the boost <-> level
     spread mapping is written down, so Q38's derived s_b and the historic x3
     are expressed on the same axis.

Everything else -- the alignment, the consensus, the shuffled-label control,
the seeds -- is `part_q34`'s, so a cell run here at the defaults IS a cell run
there.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from src.s13.anchor13 import BLOCKADE_MEAN, anchored_pore
from src.s13.common13 import SEED, log
from src.s13.part_q24 import WIN, W_WIN
from src.s13.part_q34 import (ARM_SPEC, FRAG_LEN, HMM_Q, OFF_SALT,
                              PER_MOL_OFF, SHOT_HI, SHOT_LO, SPAN_HI, SPAN_LO,
                              TARGET, _event_seed, _ref_consensus,
                              score_vs_target)

# the live spec, restated for the log rather than re-chosen
LIVE = dict(WIN)
LIVE_W = int(W_WIN)
DNA_NM = 2.2                       # dsDNA cross-section, EXTERNAL EVIDENCE
S0_BASE = 0.033                    # partC.build_point's default s0
BASE_RISE_NM = 0.34                # EXTERNAL EVIDENCE
I_WHITE_AMP_DEFAULT = 0.060        # partC.build_point's amplifier white term
C_STAR = 0.37                      # the blockade-collapse crossover (ASSUMED)


# ---------------------------------------------------------------------------
# the boost <-> s_b axis
# ---------------------------------------------------------------------------
def s_b_of(boost: float, d: float = None, C: float = None) -> float:
    """The k-mer level spread as a FRACTION OF THE BLOCKED CURRENT that a given
    boost produces at the live spec.

        area = min(1, (2.2/d)^2)                    (coherent.coherent_pore)
        s0   = 0.033 * area * boost                 (           ""          )
        s_b  = s0 * (1 - C*/C) / (1 - C*)           (partC.spread_of_blocked)

    At the live spec (d = 1.5 nm, C = 4.0 M) this is s_b = 0.047536 * boost, so
    the historic x3 is s_b = 0.14261 and a derived s_b maps back through
    `boost_of`.
    """
    d = LIVE["d"] if d is None else float(d)
    C = LIVE["C"] if C is None else float(C)
    area = float(min(1.0, (DNA_NM / d) ** 2))
    s0 = S0_BASE * area * float(boost)
    return float(max(0.0, s0 * (1.0 - C_STAR / max(C, 1e-6))) / (1 - C_STAR))


def boost_of(s_b: float, d: float = None, C: float = None) -> float:
    per_unit = s_b_of(1.0, d=d, C=C)
    return float(s_b) / max(per_unit, 1e-30)


# ---------------------------------------------------------------------------
# the pore, with the level spread and the noise terms exposed
# ---------------------------------------------------------------------------
def pore_kw(boost: float = None, i_white_amp: float = I_WHITE_AMP_DEFAULT,
            fc_mult: float = 1.0, blockade: float = BLOCKADE_MEAN,
            d: float = None, L: float = None, C: float = None,
            salt: str = "KCl", w: int = None, mult_frac: float = 1.0):
    """(kw, w_phys, diag) for the live spec with three knobs opened up.

    `fc_mult` scales the 1/f corner. f_c = I_open^2 * (alpha_H / N_c)
    / (mult_frac * i_w^2), so scaling alpha_H by k scales f_c by k EXACTLY --
    multiplying the corner afterwards is therefore the same operation as
    re-anchoring the Hooge parameter, with no second code path.
    """
    from src.s10.partC import build_point
    boost = LIVE["boost"] if boost is None else float(boost)
    d = LIVE["d"] if d is None else float(d)
    L = LIVE["L"] if L is None else float(L)
    C = LIVE["C"] if C is None else float(C)
    w = LIVE_W if w is None else int(w)
    area = float(min(1.0, (DNA_NM / d) ** 2))
    s0 = S0_BASE * area * float(boost)
    # `coherent_pore` passes the AREA-RATIO blockade into build_point and
    # `anchored_pore` then overwrites the field with the measured value. The
    # same two steps are done here, in the same order, so the kw dict is
    # bit-identical -- build_point's other outputs do not depend on blockade.
    blk_area = float(np.clip(area * 0.5, 0.02, 0.95))
    kw, dg = build_point(d, L, C, salt, i_white_amp=float(i_white_amp),
                         s0=s0, blockade=blk_area)
    w_phys = int(np.clip(round(L / BASE_RISE_NM), 2, 64))
    kw["w"] = int(min(w_phys, w))
    kw["blockade"] = float(blockade)
    kw["mult_frac"] = float(mult_frac)
    kw["f_c"] = float(kw["f_c"]) * float(fc_mult)
    dg = dict(dg)
    dg.update(w_phys=w_phys, w_dec=kw["w"], boost=float(boost),
              area_ratio=area, s0=s0, blockade=float(blockade),
              blockade_mark="MEASURED", s_b=float(kw["spread_frac"]),
              i_white_amp=float(i_white_amp), fc_mult=float(fc_mult),
              f_c_Hz=float(kw["f_c"]), mult_frac=float(mult_frac))
    return kw, w_phys, dg


def assert_matches_anchor() -> dict:
    """At the defaults, `pore_kw` must reproduce `anchored_pore` FIELD FOR FIELD.

    Every Q38/Q39/Q40 number is a difference against the live spec, so if the
    two pore builders disagree by even one field the difference is measuring the
    builder and not the parameter. Raises rather than warns.
    """
    a_kw, a_w, _ = anchored_pore(LIVE["d"], LIVE["L"], LIVE["C"],
                                 LIVE["boost"], w=LIVE_W,
                                 blockade=BLOCKADE_MEAN)
    b_kw, b_w, _ = pore_kw()
    if int(a_w) != int(b_w):
        raise RuntimeError(f"w_phys mismatch: anchored={a_w} pore_kw={b_w}")
    bad = []
    for k in sorted(set(a_kw) | set(b_kw)):
        va, vb = a_kw.get(k, "<absent>"), b_kw.get(k, "<absent>")
        same = (va == vb) or (isinstance(va, float) and isinstance(vb, float)
                              and va == vb)
        if not same:
            bad.append((k, va, vb))
    if bad:
        raise RuntimeError(f"pore_kw does not reproduce anchored_pore: {bad}")
    return {"w_phys": int(a_w), "n_fields_checked": len(a_kw),
            "s_b_at_boost_3": float(a_kw["spread_frac"]),
            "s_b_per_unit_boost": s_b_of(1.0),
            "verdict": "pore_kw is bit-identical to anchored_pore at the "
                       "defaults"}


# ---------------------------------------------------------------------------
# one event, with the decoder's channel separable from the simulator's
# ---------------------------------------------------------------------------
def total_rel_of(spec: dict) -> float:
    """In-band RMS as a multiple of the level spread, for one pore spec.

    This is the quantity the DECODER's `sigma_cal` is an estimate of: `prepare`
    normalises the trace and `oracle_calibration` splits its unit spread into
    signal and noise, so sigma_cal is the noise-to-level ratio in exactly these
    units. It is computed analytically from the pore, with no simulation.
    """
    from src.s13.part_q18 import noise_split
    kw, _w, _dg = pore_kw(**dict(spec))
    return float(noise_split(kw)["total_rel"])


def _one_event(bases, pore, lv, cfg, seed, sigma_scale=None):
    """`part_q34._one_event`, with two things passed in rather than derived.

    `cfg`          the decoder's Channel7. Identical when it comes from the
                   same pore, which is what every ordinary row does.
    `sigma_scale`  a multiplier on the decoder's OWN noise estimate.

    WHY `sigma_scale` EXISTS, and it is the whole point of Q39D. Swapping `cfg`
    alone does NOT change what the decoder believes about the noise: `cfg`
    supplies only the window width to `soft_calls`, and the decoder's noise
    comes from `r["sigma_cal"]`, which `prepare` obtains by ORACLE CALIBRATION
    against the simulator's own clean level sequence. A first cut of this module
    built the channel-vs-decoder 2x2 out of a `cfg` swap, and the paired
    difference was EXACTLY 0.0 on every cell -- a null by construction, which is
    the most dangerous kind of passing audit. `sigma_scale` is the manipulation
    that actually moves the decoder's belief while leaving the trace untouched.

    Only `sigma_cal` is scaled, not `scale_cal`: a decoder told the noise fell
    would also infer a larger signal scale, and scaling both would confound the
    two beliefs. Isolating the noise belief is the conservative choice for an
    audit whose null hypothesis is "the gain is information".
    """
    from src.reg.s8_partB import soft_calls
    from src.s10.mchannel import (apply_ratio, make_reference, prepare,
                                  simulate_mult)
    rng = np.random.default_rng(int(seed))
    sim = simulate_mult(np.asarray(bases, dtype=np.int8), pore, rng, lv)
    ref, _ = make_reference("none", sim, pore, rng)
    x = apply_ratio(sim, ref, pore)
    r = prepare(sim, x, pore)
    sig_true = float(r["sigma_cal"])
    sig_used = sig_true
    if sigma_scale is not None and abs(float(sigma_scale) - 1.0) > 1e-12:
        r = dict(r)
        sig_used = float(np.clip(sig_true * float(sigma_scale), 0.02, 0.98))
        r["sigma_cal"] = sig_used
    calls, posts = soft_calls(r, cfg, lv, *HMM_Q)
    return (np.asarray(calls, dtype=np.int8),
            np.asarray(posts, dtype=np.float64), sig_true, sig_used)


def _build(spec: dict):
    from src.s10.runner import build_pore
    kw, ww, dg = pore_kw(**spec)
    pore, _ = build_pore({"pore": kw, "w_phys": ww})
    return pore, dg


def _cell38(job):
    """One (arm, coverage, pool, draw, site) cell at an explicit pore spec.

    `job["pore"]`         kwargs for `pore_kw` -- the CHANNEL that generates the
                          trace.
    `job["decoder_pore"]` optional kwargs for a SECOND pore whose Channel7 the
                          decoder is given instead. Absent means parity, which
                          is what every ordinary row uses.
    """
    t0 = time.time()
    from src.reg.align import error_profile
    from src.reg.s8_partB import soft_consensus
    from src.s12.coh2 import _mt, map_spec
    arm = str(job["arm"])
    off_mode, cons_mode = ARM_SPEC[arm]
    c = int(job["c"])
    pool, draw, site = int(job["pool"]), int(job["draw"]), int(job["site"])
    pore, dg = _build(dict(job.get("pore") or {}))
    lv = _mt(pore.w, dict(map_spec("s10", int(draw), 0.55)))
    if job.get("decoder_pore"):
        dpore, ddg = _build(dict(job["decoder_pore"]))
        cfg = dpore.as_channel7()
        # the decoder is given the OTHER pore's noise-to-level ratio, so its
        # belief about the noise moves while the trace does not.
        sigma_scale = (total_rel_of(dict(job["decoder_pore"]))
                       / max(total_rel_of(dict(job.get("pore") or {})), 1e-30))
        parity = False
    else:
        ddg, cfg, parity, sigma_scale = dg, pore.as_channel7(), True, 1.0
    # resolved at call time, in the child, so it shares the region cache
    # `_init38` warmed rather than a stale copy of it
    from src.s13.part_q34 import regions
    region = np.asarray(regions(pool)[site], dtype=np.int8)
    target = region[TARGET]

    orng = np.random.default_rng(int(90_000_000 + 1009 * pool + 31 * draw
                                     + 7 * site + OFF_SALT[off_mode]))
    reads, singles, sig_true, sig_used = [], [], [], []
    for ev in range(c):
        if off_mode == "fixed":
            off = PER_MOL_OFF
        elif off_mode == "span":
            off = int(orng.integers(SPAN_LO, SPAN_HI + 1))
        else:
            off = int(orng.integers(SHOT_LO, SHOT_HI + 1))
        bases = region[off:off + FRAG_LEN]
        calls, posts, s_t, s_u = _one_event(
            bases, pore, lv, cfg, _event_seed(pool, draw, site, ev),
            sigma_scale=sigma_scale)
        reads.append((calls, posts))
        sig_true.append(s_t)
        sig_used.append(s_u)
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
            "draw": draw, "site": site,
            "acc": float(ep["acc"]), "ctrl": ctrl,
            "sub_rate": float(ep["sub_rate"]),
            "ins_rate": float(ep["ins_rate"]),
            "del_rate": float(ep["del_rate"]),
            "single_read_acc": float(np.mean(singles)),
            "mean_coverage_on_target": cov_mean,
            "frac_target_covered": cov_frac,
            "n_cons": int(cons.shape[0]), "n_target": int(target.shape[0]),
            "s_b_channel": float(dg["s_b"]), "s_b_decoder": float(ddg["s_b"]),
            "f_c_channel": float(dg["f_c_Hz"]),
            "f_c_decoder": float(ddg["f_c_Hz"]),
            "i_white_channel": float(dg["i_white_pA"]),
            "i_white_decoder": float(ddg["i_white_pA"]),
            "noise_parity": bool(parity),
            "sigma_scale_applied": float(sigma_scale),
            "sigma_cal_channel_truth": float(np.mean(sig_true)),
            "sigma_cal_decoder_used": float(np.mean(sig_used)),
            "secs": time.time() - t0}


def _init38(pool_ids):
    """Pool initializer. Resolves `part_q34` AT CALL TIME, in the child.

    THE BUG THIS FIXES, written down because it cost three items and it is a
    trap any future cross-module worker will fall into.

    `q13items` calls `importlib.reload` on every module in PARTS on every
    manifest pass, and `part_q34` is in PARTS. A reload rebinds
    `part_q34._init34` to a NEW function object while `cell38`'s module-level
    `from ... import _init34` still holds the OLD one -- `cell38` is not in
    PARTS and is never reloaded. `multiprocessing` pickles the initializer BY
    QUALIFIED NAME and verifies identity, so it looked up
    `src.s13.part_q34._init34`, found a different object, and raised

        PicklingError: Can't pickle <function _init34 ...>:
        it's not the same object as src.s13.part_q34._init34

    on every call. Q38D, Q39C and Q39D each burned their three attempts and
    were BLOCKED. The item code was fine; the import was not.

    The rule this establishes: a Pool initializer or worker function must live
    in a module that is NEVER reloaded, and anything it needs from a reloaded
    module must be imported INSIDE the function. `_cell38` itself is safe -- it
    is defined here, so its qualified name always resolves to itself.
    """
    from src.s13.part_q34 import _init34
    _init34(pool_ids)


def run38(jobs, label=""):
    if not jobs:
        return []
    pool_ids = sorted({int(j["pool"]) for j in jobs})
    # fail LOUDLY and immediately if the worker entry points are not picklable,
    # rather than after the Pool has been built and the error is one frame deep
    # inside multiprocessing.
    import pickle
    for f in (_init38, _cell38):
        try:
            pickle.dumps(f)
        except Exception as e:                               # noqa: BLE001
            raise RuntimeError(
                f"run38: {getattr(f, '__qualname__', f)} is not picklable "
                f"({type(e).__name__}: {e}). This is the reloaded-module "
                f"identity trap -- see `_init38`'s docstring.") from e
    n_workers = max(1, min(22, (os.cpu_count() or 4) - 2))
    t0 = time.time()
    rows = []
    log(f"    [{label}] {len(jobs)} cells / {n_workers} workers / "
        f"{len(pool_ids)} pools")
    with Pool(n_workers, initializer=_init38, initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_cell38, jobs, 1)):
            rows.append(r)
            step = max(1, len(jobs) // 5)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                    f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


# ---------------------------------------------------------------------------
def agg(rows):
    """Draw-averaged accuracy with pool / draw / site spreads kept SEPARATE.

    A local copy of `part_q34._agg_draws` minus the fields this brief's rows do
    not carry, so that importing it cannot break if part_q34 is later edited by
    a different session.
    """
    if not rows:
        return None
    def by(key):
        o = {}
        for r in rows:
            o.setdefault(key(r), []).append(r["acc"])
        return np.array([float(np.mean(v)) for v in o.values()])
    d = by(lambda r: r["draw"])
    p = by(lambda r: r["pool"])
    s = by(lambda r: r["site"])
    a = np.array([r["acc"] for r in rows], dtype=float)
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
        "per_draw_acc": [float(x) for x in d],
        "single_read_acc": float(np.mean([r["single_read_acc"]
                                          for r in rows])),
        "sub_rate": float(np.mean([r["sub_rate"] for r in rows])),
        "ins_rate": float(np.mean([r["ins_rate"] for r in rows])),
        "del_rate": float(np.mean([r["del_rate"] for r in rows])),
    }


def paired(rows_a, rows_b):
    """Paired difference b - a over the cells both ran, sem over DRAWS."""
    ka = {(r["pool"], r["draw"], r["site"]): r["acc"] for r in rows_a}
    kb = {(r["pool"], r["draw"], r["site"]): r["acc"] for r in rows_b}
    common = sorted(set(ka) & set(kb))
    if not common:
        return None
    dv = np.array([kb[k] - ka[k] for k in common])
    per = {}
    for k in common:
        per.setdefault(k[1], []).append(kb[k] - ka[k])
    dd = np.array([float(np.mean(v)) for v in per.values()])
    return {"mean": float(dv.mean()), "n_cells": len(common),
            "sd_over_draws": float(dd.std(ddof=1)) if dd.size > 1 else 0.0,
            "sem_over_draws": (float(dd.std(ddof=1) / np.sqrt(dd.size))
                               if dd.size > 1 else 0.0),
            "n_draws": int(dd.size),
            "frac_cells_positive": float((dv > 0).mean())}


def jobs_for(tag, pore_spec, arm="cross_span_denovo", c=5, pools=range(8),
             draws=range(8), sites=range(8), decoder_pore=None):
    out = []
    for p in pools:
        for d in draws:
            for s in sites:
                j = dict(tag=tag, arm=arm, c=int(c), pool=int(p), draw=int(d),
                         site=int(s), pore=dict(pore_spec))
                if decoder_pore is not None:
                    j["decoder_pore"] = dict(decoder_pore)
                out.append(j)
    return out


if __name__ == "__main__":
    print(assert_matches_anchor())
