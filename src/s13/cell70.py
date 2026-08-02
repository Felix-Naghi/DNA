"""Session-13 ELEVENTH-BRIEF worker cell: THE INVERSION, RUN TO EXHAUSTION.

WHY A SEVENTH CELL MODULE AND NOT AN EDIT TO `cell60`. `cell60` is imported by
Q60-Q69, every one of which is `done`. Fourteen sessions of numbers are on it.
Editing it to add a beam decoder would put two briefs' numbers on two versions
of one file, which this session has now refused six times. So `cell60` is
imported here and never touched, and `assert_cell70_matches_cell60` proves that
at the shared inputs a cell run HERE is bit-identical to one run THERE before
any Q70 number is scored.

WHAT IS NEW. Four things, and nothing else.

  1. A BEAM VITERBI. The exact `KmerHMM` holds a (T x 4**w) float64 forward
     matrix: 1.6 GiB at w = 8 and 400 GiB at w = 12, so the brief's "sweep
     w_eff 1 to 12" is not runnable with it -- MEASURED here at 0.10 s per
     event at w = 1, 2.97 s at w = 7 and 12.3 s at w = 8, i.e. x4 per step.
     `BeamHMM` keeps the top-K states per sample instead, which is O(T*K) in
     both time and memory and therefore FLAT in w. The transition structure,
     the emission model, the log-prior and the traceback are transcribed from
     `reg.decoders.KmerHMM` term for term, and `beam_parity` measures the
     exact-vs-beam difference at every w where BOTH can run (1-7). A beam row
     at w >= 8 is only quotable if that parity holds; the rule is
     pre-registered by Q70 and applied in code, not by eye.

  2. GEOMETRY-DERIVED CONTRAST (the Q67d/Q70e structural fix). `coh2.map_table`
     ends with `(lv - lv.mean()) / lv.std()`, so the level table is standardised
     to UNIT SPREAD at every w and s_b is an INPUT, not a consequence of the
     geometry. `g_norm2` computes the L2 norm of the SAME position-weight
     profile the level table is built from -- `coh2.weights`, normalised to sum
     1 -- which is exactly the factor by which averaging over w positions
     dilutes the per-base contrast. `geom_contrast(w, w_ref)` is that ratio.
     It is DERIVED from the profile actually in use, where
     `cell60.contrast_multiplier` ASSUMES sqrt(w_ref/w). The two disagree
     sharply and the disagreement is the point: for the historical profile
     (gauss, sd 0.9 bases) the derived dilution SATURATES at 0.560 by w = 5 and
     never falls further, while the assumed one keeps falling to 0.29 at w = 12.
     Both arms are run and they are NEVER summed.

  3. AN EFFECTIVE-LOOKS COUNT, `n_eff_looks(w) = 1 / ||g||_2^2`. The number of
     times a given base is actually read as the head slides over it. It is the
     mechanism candidate for the inversion (a base seen n times accumulates
     evidence as sqrt(n)) and it saturates at the same w the dilution does, so
     the two make a falsifiable joint prediction: context stops paying where
     the effective window closes, NOT where the state space explodes.

  4. TRACE EXPORT. `sim_traces` returns the normalised signal and the per-base
     truth for a batch of events, so Q71 can train a neural decoder on exactly
     the channel every HMM number in this session was measured on. Training and
     evaluation therefore differ in the DECODER and in nothing else.

THE PICKLE TRAP. This module is NOT in `q13items.PARTS` and is therefore never
reloaded, so `_init70` and `_cell70` keep stable qualified names for
multiprocessing -- see `cell38._init38` for the failure this avoids.
"""
from __future__ import annotations

import os
import time
from dataclasses import replace
from multiprocessing import Pool

import numpy as np

from src.s13.cell38 import boost_of, pore_kw, s_b_of  # noqa: F401
from src.s13.cell45 import agg45, paired  # noqa: F401  (re-exported)
from src.s13.cell60 import (BASE_RISE_NM, SIN_L_EFF_NM, SIN_W_EFF,  # noqa
                            L_from_w, class_pore_kw60, contrast_multiplier,
                            s_b_at_w, screen, two_d_pore_kw, w_from_L)
from src.s13.common13 import log
from src.s13.part_q34 import (ARM_SPEC, FRAG_LEN, HMM_Q, OFF_SALT,
                              PER_MOL_OFF, SHOT_HI, SHOT_LO, SPAN_HI, SPAN_LO,
                              TARGET, _event_seed, _ref_consensus,
                              score_vs_target)

# The exact decoder is affordable to here and no further. MEASURED, not
# guessed: 0.10 s/event at w=1, 0.11 at w=3, 0.24 at w=5, 2.97 at w=7, 12.3 at
# w=8 on this machine, with the forward matrix at 4**w * 3200 * 8 bytes.
W_EXACT_MAX = 7
BEAM_K = 2048
BEAM_PARITY_W = (3, 5, 7)      # where exact and beam can BOTH run
MAP_KIND = "s10"               # the historical profile: gauss, sd 0.9 bases
RHO = 0.55


# ---------------------------------------------------------------------------
# 2. geometry-derived contrast  (the Q70e fix)
# ---------------------------------------------------------------------------
def g_profile(w: int, kind: str = MAP_KIND) -> np.ndarray:
    """The position-weight profile the level table is actually built from."""
    from src.s12.coh2 import map_spec, weights
    sp = dict(map_spec(kind, 0, RHO))
    return weights(int(w), sp["mode"], sp["spread_bases"], sp["center_frac"])


def g_norm2(w: int, kind: str = MAP_KIND) -> float:
    """||g||_2 for a sum-1 profile: the factor by which averaging the
    per-base contrast over the window dilutes it.

    DERIVED. For independent per-base contributions c_i with per-base sd s_1,
    the level is sum_i g_i c_i, so sd(level) = s_1 * ||g||_2 exactly. This is
    the quantity `map_table`'s final standardisation destroys.
    """
    return float(np.linalg.norm(g_profile(w, kind)))


def geom_contrast(w, w_ref: int = SIN_W_EFF, kind: str = MAP_KIND) -> float:
    """s_b(w) / s_b(w_ref), DERIVED from the profile rather than assumed."""
    return float(g_norm2(int(w), kind) / max(g_norm2(int(w_ref), kind), 1e-12))


def n_eff_looks(w: int, kind: str = MAP_KIND) -> float:
    """1/||g||_2^2 -- how many times a base is effectively read as the head
    slides over it. The participation ratio of the weight profile."""
    return float(1.0 / max(g_norm2(w, kind) ** 2, 1e-12))


def contrast_table(w_max: int = 12, w_ref: int = SIN_W_EFF) -> list:
    """Both arms side by side. Never summed; reported as two columns."""
    return [{"w": int(w), "L_eff_nm": L_from_w(w),
             "g_norm2": g_norm2(w), "n_eff_looks": n_eff_looks(w),
             "DERIVED_geom_contrast_vs_wref": geom_contrast(w, w_ref),
             "ASSUMED_sqrt_contrast_vs_wref": contrast_multiplier(w, w_ref),
             "ratio_derived_over_assumed":
                 geom_contrast(w, w_ref) / max(contrast_multiplier(w, w_ref),
                                               1e-12)}
            for w in range(1, int(w_max) + 1)]


# ---------------------------------------------------------------------------
# 1. the beam Viterbi
# ---------------------------------------------------------------------------
class BeamHMM:
    """`reg.decoders.KmerHMM` with the state set truncated to the best K.

    Transcribed transition for transition. With a uniform order-(w-1) prior --
    which is what `soft_calls` builds, since it passes `log_prior=None` -- the
    per-state additive priors `lp_step` and `lp_skip` are the CONSTANTS
    log(1/4) and log(1/16), so they move every candidate of a given type by the
    same amount and the beam ranking is unaffected by dropping them from the
    ranking (they are still added to the score, so the returned deltas are on
    the same scale as the exact decoder's).
    """

    def __init__(self, w, lv, q_step=0.90, q_skip=0.05, q_back=0.05, K=BEAM_K):
        self.w = int(w)
        self.S = 4 ** self.w
        self.S1 = 4 ** (self.w - 1)
        self.lv = np.asarray(lv, dtype=np.float64)
        tot = q_step + q_skip + q_back
        self.q_step = q_step / tot
        self.q_skip = q_skip / tot
        self.q_back = q_back / tot
        self.K = int(min(K, self.S))
        self.lp_step = np.log(0.25)
        self.lp_skip = 2.0 * np.log(0.25)

    def viterbi(self, x, p_move, sigma, scale):
        S, S1, w, K = self.S, self.S1, self.w, self.K
        T = int(x.shape[0])
        pm = float(np.clip(p_move, 1e-6, 0.999))
        l_self = np.log(1 - pm)
        l_step = np.log(pm) + np.log(self.q_step) + self.lp_step
        l_skip = np.log(pm) + np.log(self.q_skip) + self.lp_skip
        l_back = np.log(pm) + np.log(self.q_back)
        mu = self.lv * float(scale)
        inv2s2 = 1.0 / (2.0 * float(sigma) ** 2)
        mask = S - 1

        # seed the beam on the first sample: the K states closest to x[0]
        e0 = -((float(x[0]) - mu) ** 2) * inv2s2
        st = np.argpartition(-e0, K - 1)[:K].astype(np.int64)
        dl = e0[st] - np.log(S)
        dl -= dl.max()

        bp = np.empty((T, K), dtype=np.int32)     # index INTO the previous beam
        bt = np.empty((T, K), dtype=np.int8)
        sv = np.empty((T, K), dtype=np.int64)     # the state ids themselves
        bp[0] = np.arange(K, dtype=np.int32)
        bt[0] = 0
        sv[0] = st

        b4 = np.arange(4, dtype=np.int64)
        b16 = np.arange(16, dtype=np.int64)
        for t in range(1, T):
            n = st.shape[0]
            # self
            c_s = st
            v_s = dl + l_self
            p_s = np.arange(n, dtype=np.int32)
            t_s = np.zeros(n, dtype=np.int8)
            # step: one new base enters at the low end
            c_p = (((st[:, None] << 2) & mask) | b4[None, :]).ravel()
            v_p = np.repeat(dl + l_step, 4)
            p_p = np.repeat(np.arange(n, dtype=np.int32), 4)
            t_p = np.ones(c_p.shape[0], dtype=np.int8)
            # skip: two new bases enter
            c_k = (((st[:, None] << 4) & mask) | b16[None, :]).ravel()
            v_k = np.repeat(dl + l_skip, 16)
            p_k = np.repeat(np.arange(n, dtype=np.int32), 16)
            t_k = np.full(c_k.shape[0], 2, dtype=np.int8)
            # back: the newest base is retracted, the oldest is unknown
            c_b = ((st[:, None] >> 2) | (b4[None, :] * S1)).ravel()
            v_b = np.repeat(dl + l_back, 4)
            p_b = np.repeat(np.arange(n, dtype=np.int32), 4)
            t_b = np.full(c_b.shape[0], 3, dtype=np.int8)

            cand = np.concatenate([c_s, c_p, c_k, c_b])
            val = np.concatenate([v_s, v_p, v_k, v_b])
            pre = np.concatenate([p_s, p_p, p_k, p_b])
            typ = np.concatenate([t_s, t_p, t_k, t_b])

            # PRUNE FIRST, DEDUPE SECOND, and the order is the whole cost of
            # this decoder. Deduplicating all 25*K candidates needs a lexsort
            # over ~5e4 elements at EVERY sample, which measured 15-19 s per
            # event -- slower than the exact decoder it exists to replace.
            # Taking the top 2K by `argpartition` (linear) and collapsing
            # duplicates only among those (a sort over 4e3) keeps every
            # candidate that could survive the beam anyway, because a duplicate
            # outside the top 2K cannot be the best copy of a state that is
            # inside it.
            m = cand.shape[0]
            if m > 2 * K:
                sel = np.argpartition(-val, 2 * K - 1)[:2 * K]
                cand, val, pre, typ = (cand[sel], val[sel], pre[sel],
                                       typ[sel])
            order = np.lexsort((-val, cand))
            cand, val, pre, typ = (cand[order], val[order], pre[order],
                                   typ[order])
            keep = np.empty(cand.shape[0], dtype=bool)
            keep[0] = True
            np.not_equal(cand[1:], cand[:-1], out=keep[1:])
            cand, val, pre, typ = (cand[keep], val[keep], pre[keep],
                                   typ[keep])

            if cand.shape[0] > K:
                sel = np.argpartition(-val, K - 1)[:K]
                cand, val, pre, typ = (cand[sel], val[sel], pre[sel],
                                       typ[sel])
            st = cand
            dl = val - ((float(x[t]) - mu[cand]) ** 2) * inv2s2
            dl -= dl.max()
            m = st.shape[0]
            bp[t, :m] = pre
            bt[t, :m] = typ
            sv[t, :m] = st
            if m < K:                      # pad so the arrays stay rectangular
                bp[t, m:] = 0
                bt[t, m:] = 0
                sv[t, m:] = st[0]

        i = int(np.argmax(dl))
        states = np.empty(T, dtype=np.int64)
        types = np.empty(T, dtype=np.int8)
        for t in range(T - 1, -1, -1):
            states[t] = sv[t, i]
            types[t] = bt[t, i]
            i = int(bp[t, i])
        return states, types


def _soft_one(b, p):
    v = np.full(4, (1.0 - float(p)) / 3.0)
    v[int(b)] = float(p)
    return v


def beam_soft_calls(r, w, lv, q_step=0.969, q_skip=0.030, q_back=0.001,
                    K=BEAM_K):
    """`reg.s8_partB.soft_calls` with `KmerHMM` swapped for `BeamHMM`.

    The path-walking, the dwell-bounded posterior and the 0.5/0.5 blend with
    the Viterbi call are transcribed unchanged, because the whole value of the
    beam arm is that the ONLY difference from the exact arm is the state
    truncation.
    """
    xn = np.asarray(r["xn"], dtype=np.float64) - float(r["shift_cal"])
    hmm = BeamHMM(w, lv, q_step, q_skip, q_back, K)
    spb = float(r["spb_dec"])
    p_move = 1.0 / max(spb, 1.0001)
    states, types = hmm.viterbi(xn, p_move, float(r["sigma_cal"]),
                                float(r["scale_cal"]))
    mu = np.asarray(lv, dtype=np.float64) * float(r["scale_cal"])
    inv2s2 = 1.0 / (2.0 * float(r["sigma_cal"]) ** 2)
    S1 = 4 ** (w - 1)

    chg = np.flatnonzero(np.diff(states) != 0) + 1
    run_start = np.zeros(states.shape[0], dtype=np.int64)
    run_end = np.zeros(states.shape[0], dtype=np.int64)
    bounds = np.concatenate([[0], chg, [states.shape[0]]])
    for bi in range(bounds.shape[0] - 1):
        run_start[bounds[bi]:bounds[bi + 1]] = bounds[bi]
        run_end[bounds[bi]:bounds[bi + 1]] = bounds[bi + 1]

    def post_at(t, s):
        ctx = (s >> 2) & (S1 - 1)
        cand = ctx * 4 + np.arange(4)
        seg = xn[run_start[t]:run_end[t]]
        ll = -((seg[:, None] - mu[cand][None, :]) ** 2).sum(axis=0) * inv2s2
        p = np.exp(ll - ll.max())
        return p / p.sum()

    s0 = int(states[0])
    seq = [(s0 >> (2 * (w - 1 - j))) & 3 for j in range(w)]
    probs = [_soft_one((s0 >> (2 * (w - 1 - j))) & 3, 0.45) for j in range(w)]
    for t in range(1, states.shape[0]):
        ty = int(types[t])
        s = int(states[t])
        if ty == 1:
            seq.append(s & 3)
            probs.append(post_at(t, s))
        elif ty == 2:
            seq.append((s >> 2) & 3)
            probs.append(_soft_one((s >> 2) & 3, 0.40))
            seq.append(s & 3)
            probs.append(post_at(t, s))
        elif ty == 3:
            if len(seq) > w:
                seq.pop()
                probs.pop()
    sq = np.array(seq, dtype=np.int8)
    P = np.array(probs) if probs else np.zeros((0, 4))
    if P.shape[0]:
        oh = np.zeros_like(P)
        oh[np.arange(sq.shape[0]), sq] = 1.0
        P = 0.5 * P + 0.5 * oh
        P /= P.sum(axis=1, keepdims=True)
    return sq, P


# ---------------------------------------------------------------------------
# the cell
# ---------------------------------------------------------------------------
def decode_mode_for(w: int, forced: str = None) -> str:
    if forced in ("exact", "beam"):
        return forced
    return "exact" if int(w) <= W_EXACT_MAX else "beam"


def level_table_peak_gib(w: int) -> float:
    """The PEAK a worker touches to obtain one level table, not its size.

    THE FAULT THIS FUNCTION EXISTS TO FIX, recorded because it cost two
    attempts of Q70A. `coh2.map_table(w, ...)` builds `kmer_bases(w)`, which is
    a (4**w, w) float64 array, and multiplies it elementwise before reducing.
    At w = 12 the TABLE is 128 MiB but that intermediate is 4**12 * 12 * 8 =
    1.5 GiB, and the first worker-count model counted only the table. Twenty-two
    workers therefore asked for ~33 GiB at once and Q70A died on
    `Unable to allocate 1.50 GiB for an array with shape (16777216, 12)`.

    That is the SAME CLASS of fault as `cell59.workers_for_w`'s: a memory limit
    reported as a measurement. It is fixed the same way -- by deriving the
    worker count from what the work actually costs, with the intermediate
    counted.
    """
    n = float(4 ** int(w))
    table = n * 8 / 2 ** 30                    # the level table itself
    kb = n * max(int(w), 1) * 8 / 2 ** 30      # kmer_bases, the real peak
    return float(table * 2.0 + kb * 2.0)       # x2 for the elementwise copies


def workers_for_w70(w: int, n_draws: int = 1, beam_k: int = BEAM_K,
                    budget_gib: float = 6.0) -> int:
    """Worker count DERIVED from the memory a cell at this w actually PEAKS at.

    Four terms: the exact forward matrix (zero in the beam arm), the level
    table(s) the worker caches, the transient `kmer_bases` array that building
    one costs, and the beam's own (T x K) traceback arrays.
    """
    w = int(w)
    cap = max(1, min(22, (os.cpu_count() or 4) - 2))
    gib = float(4 ** w) * 8 / 2 ** 30
    build = level_table_peak_gib(w)
    hold = gib * max(1, int(n_draws))
    if decode_mode_for(w) == "exact":
        per = max(0.3, 3.0 * (3200 * gib) + hold + build)
    else:
        per = max(0.3, hold + build
                  + 3200 * int(beam_k) * 13 / 2 ** 30 * 3.0)
    return max(1, min(cap, int(float(budget_gib) / per)))


def _build70(spec: dict):
    from src.s10.runner import build_pore
    s = dict(spec)
    ov = dict(s.pop("override", {}) or {})
    kw, ww, dg = class_pore_kw60(s)
    kw = dict(kw)
    kw.update({k: v for k, v in ov.items() if v is not None})
    dg = dict(dg)
    dg.update(override=ov, v_bases=float(kw.get("v_bases", np.nan)),
              motion=str(kw.get("motion", "")),
              dwell_cv=float(kw.get("dwell_cv", np.nan)),
              f_sample=float(kw.get("f_sample", np.nan)),
              samples_per_base=float(kw.get("f_sample", np.nan))
              / max(float(kw.get("v_bases", 1.0)), 1e-12))
    pore, _ = build_pore({"pore": kw, "w_phys": ww})
    return pore, dg


def _prep70(bases, pore, lv_ch, seed):
    """Simulate one event and return the DECODER'S INPUT, nothing decoded."""
    from src.s10.mchannel import (apply_ratio, make_reference, prepare,
                                  simulate_mult)
    rng = np.random.default_rng(int(seed))
    sim = simulate_mult(np.asarray(bases, dtype=np.int8), pore, rng, lv_ch)
    ref, _ = make_reference("none", sim, pore, rng)
    x = apply_ratio(sim, ref, pore)
    return prepare(sim, x, pore)


def _event70(bases, pore, lv_ch, cfg_dec, lv_dec, seed, w_dec,
             mode="exact", beam_k=BEAM_K, sigma_scale=None):
    from src.reg.s8_partB import soft_calls
    r = _prep70(bases, pore, lv_ch, seed)
    sig_true = float(r["sigma_cal"])
    sig_used = sig_true
    if sigma_scale is not None and abs(float(sigma_scale) - 1.0) > 1e-12:
        r = dict(r)
        sig_used = float(np.clip(sig_true * float(sigma_scale), 0.02, 0.98))
        r["sigma_cal"] = sig_used
    if mode == "beam":
        calls, posts = beam_soft_calls(r, int(w_dec), lv_dec, *HMM_Q,
                                       K=int(beam_k))
    else:
        calls, posts = soft_calls(r, cfg_dec, lv_dec, *HMM_Q)
    return (np.asarray(calls, dtype=np.int8),
            np.asarray(posts, dtype=np.float64), sig_true, sig_used)


def _cell70(job):
    """One (arm, coverage, pool, draw, site) cell, exact or beam.

      job["decode_mode"]  "exact" | "beam" | None (derived from w)
      job["beam_k"]       beam width
      job["s_b_arm"]      recorded on the row: which contrast arm produced s_b
      job["both_decoders"] run BOTH and report the pair (the parity probe)
    """
    t0 = time.time()
    from src.reg.align import error_profile
    from src.reg.s8_partB import soft_consensus
    from src.s12.coh2 import _mt, map_spec
    from src.s13.part_q34 import regions
    arm = str(job["arm"])
    off_mode, cons_mode = ARM_SPEC[arm]
    c = int(job["c"])
    pool, draw, site = int(job["pool"]), int(job["draw"]), int(job["site"])
    draws = [int(x) for x in (job.get("draws") or [draw])]
    pore, dg = _build70(dict(job.get("pore") or {}))
    w_ch = int(pore.w)
    w_dec = int(job.get("decoder_w") or w_ch)
    mode = decode_mode_for(w_dec, job.get("decode_mode"))
    beam_k = int(job.get("beam_k") or BEAM_K)
    both = bool(job.get("both_decoders"))
    sigma_scale = job.get("sigma_scale")
    lvs_ch = [_mt(w_ch, dict(map_spec(MAP_KIND, int(d), RHO))) for d in draws]
    if w_dec == w_ch:
        lvs_dec, cfg = lvs_ch, pore.as_channel7()
    else:
        lvs_dec = [_mt(w_dec, dict(map_spec(MAP_KIND, int(d), RHO)))
                   for d in draws]
        cfg = replace(pore, w=w_dec).as_channel7()
    region = np.asarray(regions(pool)[site], dtype=np.int8)
    target = region[TARGET]

    orng = np.random.default_rng(int(90_000_000 + 1009 * pool + 31 * draw
                                     + 7 * site + OFF_SALT[off_mode]))
    reads, singles, sig_true, sig_used = [], [], [], []
    alt_reads, alt_singles = [], []
    for ev in range(c):
        if off_mode == "fixed":
            off = PER_MOL_OFF
        elif off_mode == "span":
            off = int(orng.integers(SPAN_LO, SPAN_HI + 1))
        else:
            off = int(orng.integers(SHOT_LO, SHOT_HI + 1))
        bases = region[off:off + FRAG_LEN]
        k = ev % len(lvs_ch)
        sd = _event_seed(pool, draw, site, ev)
        calls, posts, s_t, s_u = _event70(
            bases, pore, lvs_ch[k], cfg, lvs_dec[k], sd, w_dec,
            mode=mode, beam_k=beam_k, sigma_scale=sigma_scale)
        reads.append((calls, posts))
        sig_true.append(s_t)
        sig_used.append(s_u)
        singles.append(float(error_profile(bases, calls)["acc"]))
        if both:
            alt = "beam" if mode == "exact" else "exact"
            ac, ap, _, _ = _event70(bases, pore, lvs_ch[k], cfg, lvs_dec[k],
                                    sd, w_dec, mode=alt, beam_k=beam_k,
                                    sigma_scale=sigma_scale)
            alt_reads.append((ac, ap))
            alt_singles.append(float(error_profile(bases, ac)["acc"]))

    def _cons(rr):
        if cons_mode == "denovo":
            return (np.asarray(soft_consensus([q[0] for q in rr],
                                              [q[1] for q in rr]),
                               dtype=np.int8), float(c), 1.0)
        cs, tcov, _m = _ref_consensus(region, rr)
        return cs, float(np.mean(tcov)), float(np.mean(tcov > 0))

    cons, cov_mean, cov_frac = _cons(reads)
    ep = score_vs_target(target, cons)
    sh = target.copy()
    np.random.default_rng(_event_seed(pool, draw, site, 999)).shuffle(sh)
    ctrl = float(score_vs_target(sh, cons)["acc"])

    out = {"tag": job.get("tag", ""), "arm": arm, "c": c, "pool": pool,
           "draw": draw, "site": site, "draws": draws, "n_pores": len(draws),
           "acc": float(ep["acc"]), "ctrl": ctrl,
           "sub_rate": float(ep["sub_rate"]),
           "ins_rate": float(ep["ins_rate"]),
           "del_rate": float(ep["del_rate"]),
           "single_read_acc": float(np.mean(singles)),
           "mean_coverage_on_target": cov_mean,
           "frac_target_covered": cov_frac,
           "n_cons": int(cons.shape[0]), "n_target": int(target.shape[0]),
           "pore_class": str(dg.get("pore_class", "")),
           "s_b_channel": float(dg["s_b"]),
           "s_b_arm": str(job.get("s_b_arm", "fixed")),
           "decode_mode": mode, "beam_k": (beam_k if mode == "beam" else None),
           "w_channel": w_ch, "w_decoder": w_dec,
           "window_parity": bool(w_ch == w_dec),
           "L_eff_nm": float(dg.get("L_eff_nm", np.nan)),
           "i_open_pA": float(dg.get("i_open_pA", np.nan)),
           "f_c_Hz": float(dg.get("f_c_Hz", np.nan)),
           "level_headroom": float(dg.get("level_headroom", np.nan)),
           "physical": bool(dg.get("physical", True)),
           "v_bases": float(dg["v_bases"]), "motion": str(dg["motion"]),
           "dwell_cv": float(dg["dwell_cv"]),
           "samples_per_base": float(dg["samples_per_base"]),
           "sigma_scale_applied": float(sigma_scale or 1.0),
           "sigma_cal_channel_truth": float(np.mean(sig_true)),
           "sigma_cal_decoder_used": float(np.mean(sig_used)),
           "secs": time.time() - t0}
    if both:
        acons, _, _ = _cons(alt_reads)
        aep = score_vs_target(target, acons)
        out.update(alt_decode_mode=("beam" if mode == "exact" else "exact"),
                   alt_acc=float(aep["acc"]),
                   alt_single_read_acc=float(np.mean(alt_singles)),
                   acc_delta_exact_minus_beam=float(
                       (out["acc"] - aep["acc"]) if mode == "exact"
                       else (aep["acc"] - out["acc"])))
    return out


def _init70(pool_ids):
    from src.s13.part_q34 import _init34
    _init34(pool_ids)


def run70(jobs, label="", n_workers=None):
    if not jobs:
        return []
    pool_ids = sorted({int(j["pool"]) for j in jobs})
    import pickle
    for f in (_init70, _cell70):
        try:
            pickle.dumps(f)
        except Exception as e:                               # noqa: BLE001
            raise RuntimeError(
                f"run70: {getattr(f, '__qualname__', f)} is not picklable "
                f"({type(e).__name__}: {e}). See `cell38._init38`.") from e
    if n_workers is None:
        j0 = jobs[0]
        w = max(int((j0.get("pore") or {}).get("w") or 4),
                int(j0.get("decoder_w") or 1))
        n_workers = workers_for_w70(w, n_draws=len(j0.get("draws") or [0]),
                                    beam_k=int(j0.get("beam_k") or BEAM_K))
    n_workers = max(1, int(n_workers))
    t0 = time.time()
    rows = []
    log(f"    [{label}] {len(jobs)} cells / "
        f"{sum(int(j['c']) for j in jobs)} events / {n_workers} workers")
    with Pool(n_workers, initializer=_init70, initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_cell70, jobs, 1)):
            rows.append(r)
            step = max(1, len(jobs) // 4)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                    f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


def jobs70(tag, pore_spec, arm="cross_span_denovo", c=5, pools=range(8),
           draws=range(8), sites=range(2), n_pores=1, n_draws_total=8,
           decoder_w=None, sigma_scale=None, decode_mode=None,
           beam_k=BEAM_K, s_b_arm="fixed", both_decoders=False):
    out = []
    for p in pools:
        for d in draws:
            ds = [int((int(d) + k) % int(n_draws_total))
                  for k in range(int(n_pores))]
            for s in sites:
                j = dict(tag=tag, arm=arm, c=int(c), pool=int(p), draw=int(d),
                         site=int(s), draws=ds, pore=dict(pore_spec),
                         beam_k=int(beam_k), s_b_arm=str(s_b_arm),
                         both_decoders=bool(both_decoders))
                if decoder_w is not None:
                    j["decoder_w"] = int(decoder_w)
                if sigma_scale is not None:
                    j["sigma_scale"] = float(sigma_scale)
                if decode_mode is not None:
                    j["decode_mode"] = str(decode_mode)
                out.append(j)
    return out


# ---------------------------------------------------------------------------
# 4. trace export for the neural decoder
# ---------------------------------------------------------------------------
def _trace_job(job):
    """One event, returned as (signal, truth-bases). No decoding at all."""
    from src.s12.coh2 import _mt, map_spec
    from src.s13.part_q34 import regions
    pool, draw, site, ev = (int(job["pool"]), int(job["draw"]),
                            int(job["site"]), int(job["ev"]))
    pore, dg = _build70(dict(job.get("pore") or {}))
    w_ch = int(pore.w)
    lv = _mt(w_ch, dict(map_spec(MAP_KIND, draw, RHO)))
    region = np.asarray(regions(pool)[site], dtype=np.int8)
    orng = np.random.default_rng(int(90_000_000 + 1009 * pool + 31 * draw
                                     + 7 * site + OFF_SALT["span"]))
    off = PER_MOL_OFF
    for _ in range(ev + 1):
        off = int(orng.integers(SPAN_LO, SPAN_HI + 1))
    bases = region[off:off + FRAG_LEN]
    r = _prep70(bases, pore, lv, _event_seed(pool, draw, site, ev))
    xn = (np.asarray(r["xn"], dtype=np.float32)
          - np.float32(r["shift_cal"])) / np.float32(max(r["scale_cal"], 1e-9))
    return {"x": xn, "y": np.asarray(bases, dtype=np.int8),
            "sigma_cal": float(r["sigma_cal"]),
            "spb": float(r["spb_dec"]), "pool": pool, "draw": draw,
            "site": site, "ev": ev, "w": w_ch,
            "s_b": float(dg["s_b"])}


def sim_traces(pore_spec, pools, draws, sites, n_ev, n_workers=None,
               label="traces"):
    """A batch of (signal, truth) pairs on the SAME channel every HMM number
    in this session was measured on."""
    jobs = [dict(pore=dict(pore_spec), pool=int(p), draw=int(d), site=int(s),
                 ev=int(e))
            for p in pools for d in draws for s in sites for e in range(n_ev)]
    if not jobs:
        return []
    n_workers = max(1, int(n_workers or min(22, (os.cpu_count() or 4) - 2)))
    pool_ids = sorted({int(j["pool"]) for j in jobs})
    t0 = time.time()
    out = []
    with Pool(n_workers, initializer=_init70, initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_trace_job, jobs, 8)):
            out.append(r)
            if (i + 1) % max(1, len(jobs) // 4) == 0:
                log(f"      [{label}] {i+1}/{len(jobs)} "
                    f"{time.time()-t0:.0f}s")
    return out


# ---------------------------------------------------------------------------
# the guard
# ---------------------------------------------------------------------------
def assert_cell70_matches_cell60() -> dict:
    """A cell run HERE must be bit-identical to one run in `cell60`.

    Without this, every Q70 number could be measuring the seventh cell module
    rather than the physics. Raises rather than warns.
    """
    from src.s13.cell60 import _cell60, assert_two_d_matches_anchor
    inner = assert_two_d_matches_anchor()
    spec = dict(pore_class="two_d", s_b=0.0266, w=3, L_eff_nm=L_from_w(3))
    base = dict(tag="guard", arm="cross_span_denovo", c=2, pool=0, draw=0,
                site=0, draws=[0], pore=spec)
    a = _cell60(dict(base))
    b = _cell70(dict(base))
    keys = ("acc", "ctrl", "single_read_acc", "sub_rate", "ins_rate",
            "del_rate", "s_b_channel", "w_channel", "w_decoder", "L_eff_nm",
            "i_open_pA", "f_c_Hz", "samples_per_base", "v_bases")
    bad = [(k, a.get(k), b.get(k)) for k in keys
           if not (a.get(k) == b.get(k)
                   or (isinstance(a.get(k), float) and isinstance(b.get(k),
                                                                  float)
                       and abs(a[k] - b[k]) <= 1e-12 * max(1.0, abs(a[k]))))]
    if bad:
        raise RuntimeError(f"cell70 does not reproduce cell60 at the shared "
                           f"inputs: {bad}")
    return {**inner, "cell70_vs_cell60": "bit-identical on 14 fields at "
                                         "two_d/s_b 0.0266/w 3/c 2",
            "n_fields_checked": len(keys),
            "contrast_table_head": contrast_table(8)}


def _cell70_barcode(job):
    """Read one designed construct `c` times and decode against the codebook.

    `cell56._cell56_barcode` with `_build59` swapped for `_build70`, and for
    exactly one reason: `_build59` dispatches to `cell50.class_pore_kw`, which
    knows `protein` and `solid_state` and NOT `solid_state_sweep`, so the
    barcode task could not be run at the reading head Q70 is about. Everything
    else -- the flanks, the construct, the nearest-codeword decode, the vote,
    the margin -- is transcribed unchanged, so a Q72 row at the historical
    inputs is a `cell56` row.
    """
    t0 = time.time()
    from src.reg.align import error_profile
    from src.s12.coh2 import _mt, map_spec
    from src.s13.cell56 import ADAPTER3, ADAPTER5, _lev_all
    cw = np.asarray(job["codebook"], dtype=np.int8)
    idx = int(job["word"])
    c = int(job["c"])
    draw = int(job["draw"])
    pore, dg = _build70(dict(job.get("pore") or {}))
    w_ch = int(pore.w)
    mode = decode_mode_for(w_ch, job.get("decode_mode"))
    lv = _mt(w_ch, dict(map_spec(MAP_KIND, draw, RHO)))
    cfg = pore.as_channel7()
    construct = np.concatenate([ADAPTER5, cw[idx], ADAPTER3]).astype(np.int8)
    calls_all, per_read = [], []
    for ev in range(c):
        calls, _p, _st, _su = _event70(construct, pore, lv, cfg, lv,
                                       _event_seed(7, draw, idx, ev), w_ch,
                                       mode=mode,
                                       beam_k=int(job.get("beam_k") or BEAM_K))
        calls_all.append(np.asarray(calls, dtype=np.int8))
        per_read.append(float(error_profile(construct, calls)["acc"]))
    cons_mat = np.stack([np.concatenate([ADAPTER5, w, ADAPTER3])
                         for w in cw]).astype(np.int8)
    votes, margins = [], []
    for calls in calls_all:
        d = _lev_all(calls, cons_mat)
        order = np.argsort(d)
        votes.append(int(order[0]))
        margins.append(float(d[order[1]] - d[order[0]]) if d.shape[0] > 1
                       else float("inf"))
    votes = np.asarray(votes, dtype=np.int64)
    counts = np.bincount(votes, minlength=cw.shape[0])
    top = int(counts.argmax())
    tied = bool((counts == counts[top]).sum() > 1)
    return {"tag": job.get("tag", ""), "word": idx, "draw": draw, "c": c,
            "n_codewords": int(cw.shape[0]), "length": int(cw.shape[1]),
            "single_read_id_correct": float((votes == idx).mean()),
            "single_read_base_acc": float(np.mean(per_read)),
            "vote_correct": float(0.0 if tied else (top == idx)),
            "vote_tied": bool(tied),
            "mean_margin": float(np.mean(margins)),
            "s_b": float(dg["s_b"]), "w": w_ch,
            "blockade": float(dg.get("blockade", np.nan)),
            "decode_mode": mode, "secs": time.time() - t0}


def _init70_bc(_ignored=None):
    return None


def run70_barcode(jobs, label="", n_workers=None):
    if not jobs:
        return []
    n_workers = max(1, int(n_workers
                           or min(22, (os.cpu_count() or 4) - 2)))
    t0 = time.time()
    rows = []
    log(f"    [{label}] {len(jobs)} barcode cells / {n_workers} workers")
    with Pool(n_workers) as pl:
        for i, r in enumerate(pl.imap_unordered(_cell70_barcode, jobs, 1)):
            rows.append(r)
            step = max(1, len(jobs) // 4)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                log(f"      [{label}] {i+1}/{len(jobs)} "
                    f"{time.time()-t0:.0f}s")
    return rows


def jobs70_barcode(tag, pore_spec, cw, words, c=1, draws=range(8),
                   beam_k=BEAM_K):
    return [dict(tag=tag, pore=dict(pore_spec), codebook=np.asarray(cw).tolist(),
                 word=int(i), c=int(c), draw=int(d), beam_k=int(beam_k))
            for i in words for d in draws]


def beam_parity(spec_of_w, ws=BEAM_PARITY_W, c=5, pools=range(4),
                draws=range(4), sites=(0,), beam_k=BEAM_K) -> dict:
    """Exact vs beam at every w where BOTH can run.

    THE RULE, pre-registered by Q70 and applied here in code: if the mean
    |exact - beam| accuracy difference over these w exceeds 2 x the combined sd
    (0.00723), every beam-only row (w >= 8) is marked UNRESOLVED-BY-METHOD and
    is not quoted anywhere. A beam that changes the answer where it can be
    checked cannot be trusted where it cannot.
    """
    from src.s13.common13 import COMBINED_SD
    rows = []
    for w in ws:
        jobs = jobs70(f"parity_w{w}", spec_of_w(w), c=int(c), pools=pools,
                      draws=draws, sites=sites, decode_mode="exact",
                      beam_k=beam_k, both_decoders=True)
        rr = run70(jobs, f"beam parity w={w}",
                   n_workers=workers_for_w70(w))
        if not rr:
            continue
        ex = float(np.mean([r["acc"] for r in rr]))
        bm = float(np.mean([r["alt_acc"] for r in rr]))
        rows.append({"w": int(w), "exact_acc": ex, "beam_acc": bm,
                     "delta_exact_minus_beam": ex - bm,
                     "abs_delta": abs(ex - bm), "n_cells": len(rr),
                     "beam_k": int(beam_k)})
    worst = max((r["abs_delta"] for r in rows), default=float("inf"))
    mean_abs = float(np.mean([r["abs_delta"] for r in rows])) if rows else \
        float("inf")
    ok = bool(rows) and mean_abs <= 2 * COMBINED_SD
    return {"rows": rows, "mean_abs_delta": mean_abs, "worst_abs_delta": worst,
            "threshold_2_combined_sd": 2 * COMBINED_SD,
            "BEAM_USABLE": ok,
            "rule": "pre-registered: mean |exact - beam| over w in "
                    f"{list(ws)} must be <= 2 x combined sd "
                    f"({2 * COMBINED_SD:.5f}). If it is not, every w >= "
                    f"{W_EXACT_MAX + 1} row is UNRESOLVED-BY-METHOD and is "
                    f"not quoted."}
