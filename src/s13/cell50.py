"""The session-13 SEVENTH-BRIEF worker cell: TWO PORE CLASSES, each with its
own level spread, its own noise TYPE, its own blockade and its own acquisition.

WHY A FOURTH CELL MODULE AND NOT AN EDIT TO `cell45`.
`cell45` is imported by part_q45/q46/q47/q48, all of which are `done`. Editing
it now would put two briefs' numbers on two versions of one file, which is the
thing this session has refused to do three times already. So `cell38` and
`cell45` are imported here and never touched, and a `solid_state` cell run here
is `cell45._cell45` with the same seeds, the same regions and the same pore.

WHAT IS NEW, and it is only this: a pore-CLASS axis.

Session 8's D4 chose solid-state over protein on LEVEL SPREAD IN pA (45 pA vs
10 pA) -- an absolute-current comparison made before the additive/multiplicative
split existed and before s_b was ever externally anchored. Q44D then found four
published s_b endpoints with an EMPTY intersection, and the split is not random:
both SOLID-STATE sources sit low and the PROTEIN-PORE source sits high. If s_b
is pore-type-dependent then D4 compared two classes on one axis while holding
constant the parameter that actually separates them.

A pore class here is FIVE things, and every one of them is a separate field so
that no two can be confounded:

  s_b            the k-mer level spread as a fraction of the BLOCKED current.
                 Solid-state and protein brackets come from Q49A/Q49B.
  noise TYPE     `mult_frac`. Solid-state = 1.0 (Hooge / surface-charge
                 flicker, multiplicative, scales with the current that carries
                 it). Protein = 0.0 (membrane dielectric loss and amplifier
                 flicker, additive, independent of the current). `mchannel`'s
                 calibration keeps the OPEN-PORE noise POWER identical across
                 mult_frac, so a difference between the two is a difference of
                 noise type and not of noise amount -- which is the only way
                 this comparison can be honest.
  f_c            the 1/f corner. Solid-state SiN sits in the tens of kHz at the
                 live spec (20.5 kHz, derived from alpha_H/N_c). A protein pore
                 in a lipid or triblock bilayer is quiet at low frequency and
                 its corner is ASSUMED here over [100, 1000] Hz and SWEPT.
  blockade       solid-state 0.25 MEASURED (Lee 2014). Protein 0.55-0.75
                 ASSUMED from the open/blocked currents ONT-class rigs report
                 (~230 pA open, 60-120 pA blocked).
  acquisition    a protein pore with a motor runs at ~400 bases/s into a ~4 kHz
                 acquisition; the solid-state spec runs 1000 bases/s into
                 16 kHz. This changes the NOISE BAND, so it is carried as an
                 explicit variant rather than folded into the baseline.

EVERY PROTEIN NUMBER HERE IS ASSUMED OR EXTERNAL-EVIDENCE-RANGE. None of them
was re-read from a primary source during this run. They are swept for that
reason, and the output is an interval, never a point.

THE PICKLE TRAP. This module is NOT in `q13items.PARTS` and is therefore never
reloaded, so `_init50` and `_cell50` keep stable qualified names for
multiprocessing -- see `cell38._init38` for the failure this avoids.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from src.s10.partA import K_B, T_K
from src.s10.partC import V_BIAS
from src.s13.cell38 import boost_of, pore_kw, s_b_of  # noqa: F401
from src.s13.cell45 import agg45, paired  # noqa: F401  (re-exported)
from src.s13.common13 import log
from src.s13.part_q34 import (ARM_SPEC, FRAG_LEN, HMM_Q, OFF_SALT,
                              PER_MOL_OFF, SHOT_HI, SHOT_LO, SPAN_HI, SPAN_LO,
                              TARGET, _event_seed, _ref_consensus,
                              score_vs_target)

# ---------------------------------------------------------------------------
# THE PROTEIN-PORE PARAMETER BLOCK. Every entry carries its own mark.
# ---------------------------------------------------------------------------
PROTEIN = {
    "I_open_pA": (180.0, 260.0),
    "I_open_mark": "EXTERNAL EVIDENCE, RANGE ONLY -- NEEDS VERIFICATION. "
                   "ONT-class protein-pore rigs report an open-pore current "
                   "around 200-260 pA at their operating bias. Not re-read "
                   "from a primary source in this run.",
    "blockade": (0.55, 0.75),
    "blockade_mark": "ASSUMED from the pairing of the open-pore current above "
                     "with the 60-120 pA blocked current used as the "
                     "denominator of Q44D's protein endpoint. Consistent with "
                     "that endpoint BY CONSTRUCTION, which is why it is not "
                     "independent evidence for it.",
    "f_c_Hz": (100.0, 1000.0),
    "f_c_mark": "ASSUMED. A protein pore in a bilayer has no SiN surface and "
                "no Hooge flicker; what is left is membrane dielectric loss "
                "and the amplifier, both of which corner low. The RANGE is "
                "the honest object and it is swept.",
    "i_white_amp_pA_rtHz": (0.020, 0.060),
    "i_white_mark": "ASSUMED. The upper end is the SAME amplifier the "
                    "solid-state spec uses, which is the like-for-like "
                    "comparison (only the pore changes). The lower end is a "
                    "quieter front end and is reported as a separate row, "
                    "never merged into the baseline.",
    "mult_frac": 0.0,
    "mult_frac_mark": "MODELLED. Protein-pore noise is dielectric-loss and "
                      "amplifier dominated, i.e. ADDITIVE. mchannel's "
                      "calibration holds the open-pore noise POWER fixed "
                      "across mult_frac, so this changes the noise TYPE and "
                      "not its amount.",
    "v_bases": 400.0,
    "f_sample": 4000.0,
    "acq_mark": "ASSUMED (motor-controlled translocation at ~400 bases/s into "
                "a ~4 kHz acquisition). Carried as a VARIANT, not as the "
                "baseline, because changing the band at the same time as the "
                "pore class would confound the two.",
}

SOLID_STATE = {
    "blockade": 0.25,
    "blockade_mark": "MEASURED (Lee et al. 2014, Sci Rep 4:7448)",
    "mult_frac": 1.0,
    "mult_frac_mark": "MODELLED (Hooge / surface-charge flicker, "
                      "multiplicative; alpha_H = 1.1e-4 EXTERNAL EVIDENCE, "
                      "Smeets PNAS 2008)",
    "v_bases": 1000.0,
    "f_sample": 16000.0,
    "acq_mark": "the session's live spec, unchanged",
}

# The in-tree third opinion on both classes, quoted verbatim from
# `src/s10/mchannel.py` lines 143-146. It is EXTERNAL EVIDENCE that predates
# this brief by three sessions and was written down for a different purpose,
# which is what makes it usable as a check on Q44D's two RANGE-ONLY endpoints.
MCHANNEL_SB = {
    "protein": (0.10, 0.15),
    "solid_state": (0.03, 0.03),
    "quote": "ONT-class protein pores run sigma_level/I_blocked ~ 0.10-0.15, "
             "solid-state SiN ~ 0.03",
    "where": "src/s10/mchannel.py, MPore.spread_ref docstring (session 10)",
    "mark": "EXTERNAL EVIDENCE, in-tree, RANGE ONLY. Same definition as s_b "
            "(spread as a fraction of the BLOCKED current), so it is directly "
            "comparable with no conversion. NEEDS VERIFICATION against a "
            "primary source; it is a third opinion, not an arbiter.",
}


def protein_pore_kw(s_b: float, i_open_pA: float = None,
                    blockade: float = None, f_c_Hz: float = None,
                    i_white_amp: float = None, v_bases: float = None,
                    f_sample: float = None, w: int = None,
                    nc_block_exp: float = 0.0):
    """(kw, w_phys, diag) for a PROTEIN pore at an explicit level spread.

    Built by taking the live spec's kw dict -- so every kinetics, motion and
    calibration field is IDENTICAL to the solid-state arm -- and replacing
    exactly the six fields that define the pore class. Nothing else moves, so a
    difference between the two arms is the class and cannot be anything else.
    """
    base_kw, w_phys, base_dg = pore_kw()
    i_open = float(np.mean(PROTEIN["I_open_pA"]) if i_open_pA is None
                   else i_open_pA)
    blk = float(np.mean(PROTEIN["blockade"]) if blockade is None else blockade)
    fc = float(np.mean(PROTEIN["f_c_Hz"]) if f_c_Hz is None else f_c_Hz)
    iwa = float(PROTEIN["i_white_amp_pA_rtHz"][1] if i_white_amp is None
                else i_white_amp)
    # thermal floor from the pore's OWN conductance, by partC's formula, so the
    # two classes' white terms are computed the same way from different pores
    G = float(i_open) * 1e-12 / V_BIAS
    i_th = float(np.sqrt(4 * K_B * T_K * G) * 1e12)
    i_w = float(np.sqrt(i_th ** 2 + iwa ** 2))
    kw = dict(base_kw)
    kw.update(i_open=float(i_open), blockade=float(blk),
              spread_frac=float(s_b), spread_ref="blocked",
              i_white=i_w, f_c=float(fc), mult_frac=float(PROTEIN["mult_frac"]),
              nc_block_exp=float(nc_block_exp),
              v_bases=float(SOLID_STATE["v_bases"] if v_bases is None
                            else v_bases),
              f_sample=float(SOLID_STATE["f_sample"] if f_sample is None
                             else f_sample))
    if w is not None:
        kw["w"] = int(w)
    dg = {"pore_class": "protein", "i_open_pA": float(i_open),
          "blockade": float(blk), "s_b": float(s_b),
          "i_dc_pA": float(i_open * (1.0 - blk)),
          "sigma_level_pA": float(s_b * i_open * (1.0 - blk)),
          "i_thermal_pA": i_th, "i_white_pA": i_w, "i_white_amp": iwa,
          "f_c_Hz": float(fc), "mult_frac": float(PROTEIN["mult_frac"]),
          "v_bases": kw["v_bases"], "f_sample": kw["f_sample"],
          "w_dec": int(kw["w"]),
          "level_headroom": float(1.0 / max(float(s_b), 1e-12)),
          "physical": bool(1.0 / max(float(s_b), 1e-12) >= 3.0),
          "marks": {k: v for k, v in PROTEIN.items() if k.endswith("mark")}}
    return kw, w_phys, dg


def solid_state_pore_kw(s_b: float, blockade: float = None,
                        i_white_amp: float = None, fc_mult: float = 1.0,
                        v_bases: float = None, f_sample: float = None,
                        w: int = None):
    """(kw, w_phys, diag) for the SOLID-STATE class at an explicit s_b.

    This is `cell38.pore_kw` with the boost solved for the requested s_b, so it
    is bit-identical to the pore every session-13 headline was measured on when
    called at that session's s_b.
    """
    kwargs = dict(boost=float(boost_of(float(s_b))), fc_mult=float(fc_mult))
    if blockade is not None:
        kwargs["blockade"] = float(blockade)
    if i_white_amp is not None:
        kwargs["i_white_amp"] = float(i_white_amp)
    if w is not None:
        kwargs["w"] = int(w)
    kw, w_phys, dg = pore_kw(**kwargs)
    if v_bases is not None:
        kw["v_bases"] = float(v_bases)
    if f_sample is not None:
        kw["f_sample"] = float(f_sample)
    dg = dict(dg)
    dg.update(pore_class="solid_state", i_dc_pA=float(kw["i_open"]
                                                     * (1 - kw["blockade"])),
              sigma_level_pA=float(kw["spread_frac"] * kw["i_open"]
                                   * (1 - kw["blockade"])),
              level_headroom=float(1.0 / max(float(kw["spread_frac"]), 1e-12)),
              physical=bool(1.0 / max(float(kw["spread_frac"]), 1e-12) >= 3.0),
              v_bases=float(kw["v_bases"]), f_sample=float(kw["f_sample"]))
    return kw, w_phys, dg


def class_pore_kw(spec: dict):
    """Dispatch on `spec["pore_class"]`. Everything else is passed through."""
    s = dict(spec)
    cls = str(s.pop("pore_class", "solid_state"))
    if cls == "protein":
        return protein_pore_kw(**s)
    if cls == "solid_state":
        return solid_state_pore_kw(**s)
    raise ValueError(f"unknown pore class {cls!r}")


def class_noise(spec: dict, n_bases: int = 200) -> dict:
    """The in-band white/pink split for one class spec, analytically."""
    from src.s13.part_q18 import noise_split
    kw, _w, dg = class_pore_kw(spec)
    out = dict(noise_split(kw, n_bases))
    out.update(pore_class=dg.get("pore_class"), s_b=float(kw["spread_frac"]),
               blockade=float(kw["blockade"]), f_c_Hz=float(kw["f_c"]),
               mult_frac=float(kw["mult_frac"]), i_open_pA=float(kw["i_open"]),
               v_bases=float(kw["v_bases"]), f_sample=float(kw["f_sample"]),
               level_headroom=float(dg.get("level_headroom", np.nan)),
               physical=bool(dg.get("physical", True)))
    return out


def assert_solid_state_matches_anchor() -> dict:
    """The W0 guard: at the session's own s_b the solid-state class builder
    must reproduce `cell38.pore_kw` FIELD FOR FIELD.

    Without this, every Q50 difference could be measuring the builder.
    """
    from src.s13.cell38 import assert_matches_anchor
    inner = assert_matches_anchor()
    a_kw, a_w, _ = pore_kw(boost=3.0)
    b_kw, b_w, _ = solid_state_pore_kw(s_b_of(3.0))
    if int(a_w) != int(b_w):
        raise RuntimeError(f"w_phys mismatch: {a_w} vs {b_w}")
    bad = [(k, a_kw.get(k, "<absent>"), b_kw.get(k, "<absent>"))
           for k in sorted(set(a_kw) | set(b_kw))
           if not (a_kw.get(k, "<absent>") == b_kw.get(k, "<absent>")
                   or (isinstance(a_kw.get(k), float)
                       and isinstance(b_kw.get(k), float)
                       and abs(a_kw[k] - b_kw[k])
                       <= 1e-12 * max(1.0, abs(a_kw[k]))))]
    if bad:
        raise RuntimeError(f"solid_state_pore_kw does not reproduce pore_kw at "
                           f"boost 3.0: {bad}")
    return {**inner, "solid_state_class_builder": "bit-identical to "
                                                  "cell38.pore_kw at boost 3.0",
            "n_fields_checked": len(a_kw)}


# ---------------------------------------------------------------------------
def _build50(spec: dict):
    from src.s10.runner import build_pore
    kw, ww, dg = class_pore_kw(spec)
    pore, _ = build_pore({"pore": kw, "w_phys": ww})
    return pore, dg


def _cell50(job):
    """One (arm, coverage, pool, draw, site) cell at an explicit pore CLASS.

    Identical to `cell45._cell45` except that the pore comes from
    `class_pore_kw` instead of `pore_kw`, so a `solid_state` job with the
    equivalent s_b is the same measurement with the same seeds.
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
    pore, dg = _build50(dict(job.get("pore") or {}))
    lvs = [_mt(pore.w, dict(map_spec("s10", int(d), 0.55))) for d in draws]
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
            bases, pore, lvs[ev % len(lvs)], cfg,
            _event_seed(pool, draw, site, ev))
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
            "draw": draw, "site": site, "draws": draws, "n_pores": len(draws),
            "pore_class": str(dg.get("pore_class")),
            "acc": float(ep["acc"]), "ctrl": ctrl,
            "sub_rate": float(ep["sub_rate"]),
            "ins_rate": float(ep["ins_rate"]),
            "del_rate": float(ep["del_rate"]),
            "single_read_acc": float(np.mean(singles)),
            "mean_coverage_on_target": cov_mean,
            "frac_target_covered": cov_frac,
            "n_cons": int(cons.shape[0]), "n_target": int(target.shape[0]),
            "s_b_channel": float(dg.get("s_b", np.nan)),
            "f_c_channel": float(dg.get("f_c_Hz", np.nan)),
            "i_dc_pA": float(dg.get("i_dc_pA", np.nan)),
            "sigma_level_pA": float(dg.get("sigma_level_pA", np.nan)),
            "level_headroom": float(dg.get("level_headroom", np.nan)),
            "physical": bool(dg.get("physical", True)),
            "secs": time.time() - t0}


def _init50(pool_ids):
    """Pool initializer. Resolves `part_q34` AT CALL TIME, in the child -- the
    reloaded-module identity trap documented in `cell38._init38`."""
    from src.s13.part_q34 import _init34
    _init34(pool_ids)


def run50(jobs, label=""):
    if not jobs:
        return []
    pool_ids = sorted({int(j["pool"]) for j in jobs})
    import pickle
    for f in (_init50, _cell50):
        try:
            pickle.dumps(f)
        except Exception as e:                                # noqa: BLE001
            raise RuntimeError(
                f"run50: {getattr(f, '__qualname__', f)} is not picklable "
                f"({type(e).__name__}: {e}). See `cell38._init38`.") from e
    n_workers = max(1, min(22, (os.cpu_count() or 4) - 2))
    t0 = time.time()
    rows = []
    n_ev = sum(int(j["c"]) for j in jobs)
    log(f"    [{label}] {len(jobs)} cells / {n_ev} events / {n_workers} "
        f"workers / {len(pool_ids)} pools")
    with Pool(n_workers, initializer=_init50, initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_cell50, jobs, 1)):
            rows.append(r)
            step = max(1, len(jobs) // 5)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                    f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


def jobs50(tag, pore_spec, arm="cross_span_denovo", c=5, pools=range(8),
           draws=range(8), sites=range(4), n_pores=1, n_draws_total=8):
    out = []
    for p in pools:
        for d in draws:
            ds = [int((int(d) + k) % int(n_draws_total))
                  for k in range(int(n_pores))]
            for s in sites:
                out.append(dict(tag=tag, arm=arm, c=int(c), pool=int(p),
                                draw=int(d), site=int(s), draws=ds,
                                pore=dict(pore_spec)))
    return out


if __name__ == "__main__":
    print(assert_solid_state_matches_anchor())
    for sp in (dict(pore_class="solid_state", s_b=0.0237),
               dict(pore_class="protein", s_b=0.12)):
        print(sp, {k: round(v, 4) for k, v in class_noise(sp).items()
                   if isinstance(v, float)})
