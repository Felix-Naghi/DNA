"""The session-13 EIGHTH-BRIEF worker cell: the KINETICS opened up.

WHY A FIFTH CELL MODULE AND NOT AN EDIT TO `cell45`/`cell50`.
Both are imported by items that are `done`, and this session has three times
refused to put two briefs' numbers on two versions of one file. `cell38._build`
and `cell45._cell45` are imported here and never touched.

WHAT IS NEW, and it is only this: `job["override"]` is applied to the pore
kwargs AFTER `pore_kw` has built them, so the MOTION MODEL, the translocation
speed, the dwell dispersion and the sampling rate become measurable axes.

WHY THAT MATTERS ENOUGH TO EXIST. The live spec's kinetics are
`v_bases = 1000 b/s`, `motion = "braked"`, `dwell_cv = 0.75` -- monotone,
one base at a time, gamma-distributed dwells with a controlled coefficient of
variation. Those are the kinetics of a MOTOR-CONTROLLED pore. A bare solid-state
pore with no enzyme has no brake at all: ssDNA is driven electrophoretically at
1e5-1e7 bases/s, which is 100-10000x the assumed speed, and its dwell process is
exponential rather than regularised. The BOM this project costs contains no
enzyme. So the kinetics block is a parameter set whose value implies a different
device class from the one being priced -- the same shape of fault as the s_b
one, and the standing check the eighth brief adds is what found it.

THE PICKLE TRAP. This module is NOT in `q13items.PARTS` and is therefore never
reloaded, so `_init59` and `_cell59` keep stable qualified names for
multiprocessing -- see `cell38._init38` for the failure this avoids.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from src.s13.cell38 import agg, paired, pore_kw  # noqa: F401 (re-exported)
from src.s13.cell45 import agg45  # noqa: F401 (re-exported)
from src.s13.common13 import log
from src.s13.part_q34 import (ARM_SPEC, FRAG_LEN, OFF_SALT, PER_MOL_OFF,
                              SHOT_HI, SHOT_LO, SPAN_HI, SPAN_LO, TARGET,
                              _event_seed, _ref_consensus, score_vs_target)

# The kinetics the live spec carries, and what each value implies about the
# DEVICE. Every entry is quoted from the code rather than restated.
LIVE_KINETICS = {
    "v_bases": 1000.0,
    "motion": "braked",
    "dwell_cv": 0.75,
    "f_sample": 16000.0,
}

# EXTERNAL EVIDENCE, RANGE ONLY, NEEDS VERIFICATION. Unbraked ssDNA
# translocation through a small solid-state pore is routinely reported in the
# 1-100 ns/base range at 100-300 mV, i.e. 1e4-1e9 bases/s, with the slow end
# reached only in high-viscosity or high-salt conditions and with strong
# pore-wall interaction. The range is the honest object and it is swept.
UNBRAKED_V_BASES = (1.0e4, 1.0e5, 1.0e6)
UNBRAKED_MARK = ("EXTERNAL EVIDENCE, RANGE ONLY -- NEEDS VERIFICATION. "
                 "Electrophoretic ssDNA transit through a sub-2 nm solid-state "
                 "pore without an enzyme is reported at 1e4-1e9 bases/s. The "
                 "sweep uses the SLOW three decades, which is the choice most "
                 "favourable to the device.")


def _build59(spec: dict):
    """`cell38._build` with a post-hoc override of the kinetics fields.

    `spec["pore_class"]`, when present, dispatches to `cell50.class_pore_kw`
    instead, so the SAME kinetics axis is measurable on the protein arm. The
    override is applied identically in both cases, which is what makes the
    motor question (Q55D) a like-for-like comparison.
    """
    from src.s10.runner import build_pore
    s = dict(spec)
    ov = dict(s.pop("override", {}) or {})
    if s.get("pore_class"):
        from src.s13.cell50 import class_pore_kw
        kw, ww, dg = class_pore_kw(s)
    else:
        kw, ww, dg = pore_kw(**s)
    kw = dict(kw)
    kw.update({k: v for k, v in ov.items() if v is not None})
    dg = dict(dg)
    dg.update(override=ov, v_bases=float(kw.get("v_bases", np.nan)),
              motion=str(kw.get("motion", "")),
              dwell_cv=float(kw.get("dwell_cv", np.nan)),
              f_sample=float(kw.get("f_sample", np.nan)),
              samples_per_base=float(kw.get("f_sample", np.nan)
                                     / max(float(kw.get("v_bases", 1.0)),
                                           1e-12)))
    pore, _ = build_pore({"pore": kw, "w_phys": ww})
    return pore, dg


def _cell59(job):
    """`cell45._cell45` with `job["pore"]["override"]` honoured.

    One level-map draw per cell; the multi-pore axis is not re-implemented here
    because Q52C and Q54B already measure it and this cell exists for the
    kinetics axis only.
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
    pore, dg = _build59(dict(job.get("pore") or {}))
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
        calls, posts, _st, _su = _one_event(bases, pore, lvs[ev % len(lvs)],
                                            cfg,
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
            "v_bases": float(dg["v_bases"]), "motion": str(dg["motion"]),
            "dwell_cv": float(dg["dwell_cv"]),
            "samples_per_base": float(dg["samples_per_base"]),
            "secs": time.time() - t0}


def _init59(pool_ids):
    from src.s13.part_q34 import _init34
    _init34(pool_ids)


def workers_for_w(w: int, gib_per_worker: float = 1.2) -> int:
    """How many workers a decoder window of `w` can afford.

    THE FAILURE THIS EXISTS TO PREVENT, recorded because it cost an item. The
    HMM's forward matrix is (n_samples x 4^w) float64: at w = 4 that is 6 MiB
    and 22 workers is free, at w = 7 it is 372 MiB and 22 workers asks for
    8 GiB of transient allocation. Q54A's first launch died three times on
    `Unable to allocate 372. MiB for an array with shape (2979, 16384)` and was
    BLOCKED -- a memory limit, not a result. The worker count is therefore
    DERIVED from the window rather than fixed at 22.
    """
    w = int(w)
    cap = max(1, min(22, (os.cpu_count() or 4) - 2))
    if w <= 5:
        return cap
    fwd_gib = 3200 * (4 ** w) * 8 / 2 ** 30          # one forward matrix
    per_worker = max(0.3, 3.0 * fwd_gib)             # matrix + its copies
    budget = 10.0                                    # GiB held at once
    return max(1, min(cap, int(budget / per_worker)))


def run59(jobs, label="", n_workers=None):
    if not jobs:
        return []
    pool_ids = sorted({int(j["pool"]) for j in jobs})
    import pickle
    for f in (_init59, _cell59):
        try:
            pickle.dumps(f)
        except Exception as e:                               # noqa: BLE001
            raise RuntimeError(
                f"run59: {getattr(f, '__qualname__', f)} is not picklable "
                f"({type(e).__name__}: {e}). See `cell38._init38`.") from e
    if n_workers is None:
        w = int((jobs[0].get("pore") or {}).get("w") or 4)
        n_workers = workers_for_w(w)
    n_workers = max(1, int(n_workers))
    t0 = time.time()
    rows = []
    log(f"    [{label}] {len(jobs)} cells / "
        f"{sum(int(j['c']) for j in jobs)} events / {n_workers} workers")
    with Pool(n_workers, initializer=_init59, initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_cell59, jobs, 1)):
            rows.append(r)
            step = max(1, len(jobs) // 4)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                    f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


def jobs59(tag, pore_spec, arm="cross_span_denovo", c=5, pools=range(8),
           draws=range(8), sites=range(4), n_pores=1, n_draws_total=8):
    """`cell45.jobs45`'s signature, so the two are interchangeable at the call
    site. `n_pores` > 1 spreads the coverage over consecutive map draws."""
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
    r = run59(jobs59("smoke", dict(boost=0.4,
                                   override=dict(v_bases=1.0e5,
                                                 motion="free",
                                                 dwell_cv=1.0)),
                     c=2, pools=[0], draws=[0], sites=[0]), "smoke")
    print(agg45(r))
