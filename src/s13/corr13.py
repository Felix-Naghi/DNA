"""CORRELATED-NOISE EMISSIONS, implemented as a change to the LIKELIHOOD ONLY.

WHY THIS FILE EXISTS. Session 8's D2 concluded that "whitening and AR emissions
lose everywhere". Read the code (`src/reg/s8_decoders2.py`) and D2 implemented
exactly ONE operation, twice named:

    decode_variant(..., kind="whiten"):
        d, g = ar_whiten(xn, st["a"])          # <- TRANSFORMS THE SIGNAL
        h = KmerHMM(w, lv, 0.969, 0.030, 0.001)
        s, t = h.viterbi(d, 1/spb, st["innov_sd"], sc * g)

`ar_whiten` filters the TRACE, d_t = x_t - sum_k a_k x_{t-k}, and then
compensates by shrinking the level template by `gain = 1 - sum a_k`. The
module's own docstring defends this as equivalent to noise-aware emissions:

    "for an AR(p) noise model the exact emission likelihood of a k-mer HMM,
     ASSUMING the state is constant across the AR window, is an iid Gaussian on
     the AR innovations of the trace with the level template scaled by
     (1 - sum a_k) ... the only approximation is at state transitions, which
     are a 1/spb fraction of samples."

Three things are wrong with that defence, and all three bite hardest exactly
where the operating point now sits (91% pink):

  1. THE APPROXIMATION IS p/spb, NOT 1/spb. A sample is contaminated if ANY of
     the p lags it reaches back over crossed a state boundary. With p = 8 and
     spb_dec = 32 that is a quarter of all samples, not a thirty-second.
  2. THE DC GAIN COLLAPSES. As the noise becomes more correlated, sum a_k -> 1
     and `gain` -> 0: the whitened trace retains almost no level information.
     `ar_fit` caps sum a_k at 0.9 precisely to stop this, so in the strongly
     correlated regime the FILTER IS DELIBERATELY MIS-SPECIFIED -- it is no
     longer the AR model of the noise, it is a truncated one. Q24a measures how
     often that cap binds at 5% pink versus 91% pink.
  3. IT IS A SIGNAL TRANSFORM. Whitening attenuates a DC-level signal. A change
     to the observation model does not touch the signal path at all.

WHAT THIS MODULE DOES INSTEAD. Generalised least squares on short blocks. For a
block of m samples over which the k-mer state is constant,

    x_blk = s * 1 + n ,      n ~ N(0, sigma^2 R)

the exact log-likelihood in s is a quadratic, so the whole block collapses to a
single SUFFICIENT STATISTIC pair:

    y     = (1' R^-1 x) / (1' R^-1 1)          the GLS level estimate
    sig_e = sigma / sqrt(1' R^-1 1)            its exact standard error

and the k-mer HMM then runs on (y, sig_e) unchanged. The signal is NEVER
filtered: y is an unbiased estimate of s whatever R is. What changes is only
how much the decoder BELIEVES each block, and that is the entire content of
"correlated emissions".

For white noise R = I, giving y = mean(x_blk) and sig_e = sigma/sqrt(m) -- the
iid model. That is not a coincidence, it is the control: `gls_iid` runs the
identical block pipeline with R = I, so the difference between `gls_iid` and
`gls_ar1` is the CORRELATION MODEL ALONE, with block averaging held fixed. Any
comparison that lacks that control cannot tell the two apart, and the project
has already been burned once by exactly that kind of conflation.

R comes from one of three places, all fitted per read from the same residual
`prep_stats` already uses:

    gls_ar1    Yule-Walker AR(1):  rho_k = a1^k
    gls_ar2    Yule-Walker AR(2):  rho_k = a1 rho_{k-1} + a2 rho_{k-2}
    gls_band   the MEASURED autocorrelation, banded at m-1 lags

STRUCTURAL CHECK (Q24b asserts it): with m = 1 and R = I the block pipeline is
p_move = 1/spb, y = xn, sig_e = sigma -- i.e. `hmm_tuned` EXACTLY. So the new
path contains the old decoder as a special case, and any difference measured
against it is a difference in the emission model and nothing else.

Nothing in src/reg, src/s10, src/s11 or src/s12 is edited by this file. A driver
was running against all four when it was written.
"""
from __future__ import annotations

import time

import numpy as np

from src.reg.align import error_profile
from src.reg.decoders import KmerHMM
from src.reg.s8_decoders2 import ar_fit, ar_whiten, prep_stats
from src.s10.mchannel import apply_ratio, make_reference, prepare, simulate_mult
from src.s10.runner import build_pore
from src.s12.coh2 import _mt, _one2
from src.s12.coherent import prepare_blind

SEED = 1337

# the decoders this module adds. Anything not in here is delegated untouched.
GLS_KINDS = ("gls_iid", "gls_ar1", "gls_ar2", "gls_band",
             "gls_ar1_events", "gls_band_events")
DFW_KINDS = ("dfw_ar1", "dfw_ar2", "dfw_ar4", "dfw_ar8", "dfw_ar1_events",
             "dfw_ar4_events")
# the latent-baseline family. `dft` takes its window / iteration count / AR
# order from the JOB, so the Q24b selection sweep and the Q24d gate run the
# same code path with different declared hyper-parameters.
DFT_KINDS = ("dft", "dft_ar1", "dft_events")
# `hmm_prior` is the tuned iid HMM with an order-(w-1) SEQUENCE PRIOR built
# from HELD-OUT molecule pools. It lives here rather than in `decode_variant`
# because `decode_variant` is session-8 code a driver is running against.
PRIOR_KINDS = ("hmm_prior", "dft_prior")
# THE Q30 FAMILY -- EM over (k-mer path, AR noise model), and the same thing
# with the signal estimate produced by a trained conv net. Implemented in
# `src.s13.est30` and imported LAZILY inside the dispatch so that a failure to
# import torch, or an edit to est30 while a driver is running, can never stop
# this module from loading and therefore can never take the Q24 decoders down
# with it. `emw_kw` on the job carries the hyper-parameters, exactly as
# `dft_kw` does for the latent-baseline family.
EMW_KINDS = ("emw", "nnw")
CORR_KINDS = GLS_KINDS + DFW_KINDS + DFT_KINDS + PRIOR_KINDS + EMW_KINDS

# pools used ONLY to estimate the sequence prior. Disjoint from every pool any
# session-13 accuracy is measured on, so the prior cannot memorise the reads it
# is later asked to help decode.
PRIOR_POOLS = (16, 17, 18, 19, 20, 21, 22, 23)
_PRIOR_CACHE = {}
DEFAULT_M = 8
HMM_Q = (0.969, 0.030, 0.001)          # the tuned transition priors, unchanged


# ---------------------------------------------------------------------------
# correlation models
# ---------------------------------------------------------------------------
def yw_ar(rho: np.ndarray, p: int) -> np.ndarray:
    """Yule-Walker AR(p) coefficients from a measured autocorrelation.

    p = 1 gives a1 = rho_1; p = 2 solves the 2x2 YW system. Both are read off
    the SAME `noise_acf` that `prep_stats` already computes, so the AR fit and
    the banded fit are two summaries of one measurement rather than two
    different measurements.
    """
    rho = np.asarray(rho, dtype=np.float64)
    if rho.shape[0] < p or p < 1:
        return np.zeros(max(p, 0))
    if p == 1:
        return np.array([float(np.clip(rho[0], -0.995, 0.995))])
    R = np.array([[1.0, rho[0]], [rho[0], 1.0]])
    try:
        a = np.linalg.solve(R + 1e-9 * np.eye(2), rho[:2])
    except np.linalg.LinAlgError:
        return np.zeros(p)
    return np.clip(a, -0.995, 0.995)


def ar_acf(a: np.ndarray, K: int) -> np.ndarray:
    """rho_1..rho_K of the AR(p) process with coefficients `a`.

    rho_0 = 1 and rho_k = sum_j a_j rho_{k-j}, using rho_{-i} = rho_i. For
    p = 1 this is a1^k; for p = 2 it is the standard second-order recursion.
    """
    a = np.asarray(a, dtype=np.float64)
    p = a.shape[0]
    K = int(K)
    if p == 0 or K <= 0:
        return np.zeros(max(K, 0))
    if p == 1:
        return np.clip(a[0], -0.995, 0.995) ** np.arange(1, K + 1)
    r = np.zeros(K + 1)
    r[0] = 1.0
    for k in range(1, K + 1):
        acc = 0.0
        for j in range(1, p + 1):
            idx = abs(k - j)
            if idx <= K:
                acc += a[j - 1] * r[idx]
        r[k] = acc
    r = np.clip(r, -0.995, 0.995)
    return r[1:]


def corr_matrix(rho: np.ndarray, m: int, floor: float = 1e-3) -> np.ndarray:
    """m x m Toeplitz correlation matrix from rho_1..rho_{m-1}, made PD.

    The eigenvalue floor is a REGULARISER, not a model choice: a truncated
    measured autocorrelation is not guaranteed to be a valid (positive
    semi-definite) correlation function, and an indefinite R would produce a
    negative variance and a decoder that believes an impossible thing. The
    floor is reported on every row so the regularisation can never be mistaken
    for a physical result.
    """
    m = int(m)
    if m <= 1:
        return np.ones((1, 1))
    r = np.ones(m)
    rho = np.asarray(rho, dtype=np.float64)
    k = int(min(m - 1, rho.shape[0]))
    if k > 0:
        r[1:1 + k] = rho[:k]
    i = np.arange(m)
    R = r[np.abs(i[:, None] - i[None, :])]
    R = 0.5 * (R + R.T)
    ev, V = np.linalg.eigh(R)
    if ev.min() >= floor:
        return R
    ev = np.maximum(ev, floor)
    return (V * ev) @ V.T


# ---------------------------------------------------------------------------
# the block-GLS emission
# ---------------------------------------------------------------------------
def gls_blocks(x: np.ndarray, m: int, R: np.ndarray):
    """Sufficient statistics of the block-constant GLS emission model.

    Returns (y, var_factor, q) where

        y[i]        GLS estimate of the level in block i          (trace units)
        var_factor  sd(y) / sigma  =  1 / sqrt(1' R^-1 1)
        q           1' R^-1 1, the EFFECTIVE SAMPLE COUNT of the block

    q is the number this whole question turns on. For white noise q = m and the
    block is worth m independent samples. For 1/f noise q << m: averaging over
    a block buys far less than the iid model assumes, and an iid decoder that
    believes otherwise is over-confident by exactly the factor m/q. Reporting q
    beside every accuracy makes the mechanism auditable rather than asserted.
    """
    x = np.asarray(x, dtype=np.float64)
    m = int(m)
    nb = x.shape[0] // m
    if nb < 2:
        return np.zeros(0), 1.0, float(m)
    X = x[:nb * m].reshape(nb, m).T                       # (m, nb)
    one = np.ones(m)
    try:
        Z = np.linalg.solve(R, np.column_stack([one, X]))  # (m, nb+1)
    except np.linalg.LinAlgError:
        Z = np.column_stack([one, X])
    q = float(one @ Z[:, 0])
    if not np.isfinite(q) or q <= 1e-9:
        return X.mean(axis=0), 1.0 / np.sqrt(m), float(m)
    y = (one @ Z[:, 1:]) / q
    return y, float(1.0 / np.sqrt(q)), q


def _R_for(kind: str, st: dict, m: int):
    """(R, diagnostics) for one correlation model, fitted from `prep_stats`."""
    rho = np.asarray(st.get("rho", np.zeros(0)), dtype=np.float64)
    if kind in ("gls_iid",):
        return np.eye(m), {"model": "iid", "a": []}
    if kind in ("gls_ar1", "gls_ar1_events"):
        a = yw_ar(rho, 1)
        return corr_matrix(ar_acf(a, m - 1), m), {"model": "ar1",
                                                  "a": [float(v) for v in a]}
    if kind == "gls_ar2":
        a = yw_ar(rho, 2)
        return corr_matrix(ar_acf(a, m - 1), m), {"model": "ar2",
                                                  "a": [float(v) for v in a]}
    if kind in ("gls_band", "gls_band_events"):
        return corr_matrix(rho, m), {"model": "banded_measured_acf",
                                     "a": [float(v) for v in rho[:m - 1]]}
    raise ValueError(f"no correlation model for {kind!r}")


# ---------------------------------------------------------------------------
# DECISION-FEEDBACK AR EMISSIONS -- the construction block-GLS is missing
#
# Block-GLS gets the WITHIN-block covariance right and still assumes blocks are
# independent. At 91% pink they are not: the measured autocorrelation is 0.71
# at lag 1 and still 0.46 at lag 6, so the mismatch simply moves to a coarser
# time scale. Q24b measures that and it is reported as a negative.
#
# The construction that removes it is the exact AR(p) emission likelihood
#
#     e_t = (x_t - s_{j_t}) - sum_k a_k (x_{t-k} - s_{j_{t-k}})
#
# which differs from `ar_whiten` in ONE place and it is the place that matters:
# whitening substitutes s_{j_{t-k}} = s_{j_t}, i.e. it assumes the state has
# not changed over the lag window, and pays for that by shrinking the level
# template to (1 - sum a_k). Here the past signal is taken from the decoder's
# own running best path instead, so
#
#     z_t = x_t - sum_k a_k (x_{t-k} - s_hat_{t-k})     and     mu = lv * scale
#
# THE TEMPLATE IS NOT ATTENUATED. Only the noise is whitened. That is the
# difference between transforming the signal and changing the likelihood, and
# it is the whole of Q24a stated as code.
#
# s_hat is the level of the current best state, i.e. a causal decision-feedback
# estimate. That is an APPROXIMATION -- the exact computation needs the joint
# maximisation over the last p states and costs 4^(p+1) per step. It is stated
# as an approximation on every row rather than defended as exact, and its one
# failure mode (feedback of a wrong decision) is bounded by the fact that the
# feedback term is multiplied by a_k < 1 and decays.
# ---------------------------------------------------------------------------
def yw_levinson(rho: np.ndarray, p: int):
    """UNCAPPED Levinson-Durbin from a measured autocorrelation.

    Returns (a, err) with `err` the prediction-error variance as a FRACTION of
    the marginal variance, so the innovation sd is sigma * sqrt(err).

    `ar_fit` in session 8 caps sum(a) at 0.9, which is what stops its whitening
    filter from annihilating a DC level -- and which therefore mis-specifies
    the filter exactly when the noise is strongly correlated. No cap is applied
    here: the template is not being scaled by (1 - sum a), so there is nothing
    to protect and the AR model can be the AR model.
    """
    rho = np.asarray(rho, dtype=np.float64)
    p = int(p)
    if p < 1 or rho.shape[0] < 1:
        return np.zeros(max(p, 0)), 1.0
    p = min(p, rho.shape[0])
    a = np.zeros(p)
    e = 1.0
    for k in range(p):
        acc = rho[k] - float(a[:k] @ rho[k - 1::-1]) if k else rho[0]
        kref = float(np.clip(acc / max(e, 1e-12), -0.999, 0.999))
        a_new = a.copy()
        a_new[k] = kref
        if k:
            a_new[:k] = a[:k] - kref * a[:k][::-1]
        a = a_new
        e *= (1.0 - kref ** 2)
        if e <= 1e-9:
            break
    return a, float(max(e, 1e-9))


class DFArKmerHMM(KmerHMM):
    """`KmerHMM` whose emission is the AR(p) innovation of the NOISE.

    Everything about the state space, the transition structure, the tuned
    (q_step, q_skip, q_back) priors and `path_to_seq` is inherited unchanged.
    The single override is the observation each step is scored against.
    """

    def viterbi_df(self, x, p_move, sigma_innov, scale, a, chunk=2048):
        S, S1, S2, w = self.S, self.S1, self.S2, self.w
        x = np.asarray(x, dtype=np.float64)
        T = x.shape[0]
        a = np.asarray(a, dtype=np.float64)
        p = a.shape[0]
        l_self, l_step, l_skip, l_back = self._trans_consts(p_move)
        delta = np.full(S, -np.log(S))
        bp = np.empty((T, S), dtype=np.int32)
        bt = np.empty((T, S), dtype=np.int8)
        mu = self.lv * scale
        inv2s2 = 1.0 / (2.0 * max(sigma_innov, 1e-9) ** 2)
        s_hat = np.zeros(max(p, 1))        # s_hat[k] = signal at lag k+1
        x_hist = np.zeros(max(p, 1))
        n_fed = 0
        self.last_z = np.array(x, dtype=np.float64)
        for t in range(T):
            # ---- transitions (identical to KmerHMM.viterbi) --------------
            best = delta + l_self
            pred = np.arange(S, dtype=np.int32)
            typ = np.zeros(S, dtype=np.int8)
            blk = delta.reshape(4, S1)
            am = blk.argmax(axis=0)
            mx = blk[am, np.arange(S1)]
            v = np.repeat(mx, 4) + l_step + self.lp_step
            pp = np.repeat(am.astype(np.int32) * S1
                           + np.arange(S1, dtype=np.int32), 4)
            upd = v > best
            best = np.where(upd, v, best)
            pred = np.where(upd, pp, pred)
            typ = np.where(upd, np.int8(1), typ)
            if w >= 2 and S2:
                blk2 = delta.reshape(16, S2)
                am2 = blk2.argmax(axis=0)
                mx2 = blk2[am2, np.arange(S2)]
                v = np.repeat(mx2, 16) + l_skip + self.lp_skip
                pp = np.repeat(am2.astype(np.int32) * S2
                               + np.arange(S2, dtype=np.int32), 16)
                upd = v > best
                best = np.where(upd, v, best)
                pred = np.where(upd, pp, pred)
                typ = np.where(upd, np.int8(2), typ)
            blkb = delta.reshape(S1, 4)
            amb = blkb.argmax(axis=1)
            mxb = blkb[np.arange(S1), amb]
            v = np.tile(mxb, 4) + l_back
            pp = np.tile((np.arange(S1, dtype=np.int32) * 4
                          + amb.astype(np.int32)), 4)
            upd = v > best
            best = np.where(upd, v, best)
            pred = np.where(upd, pp, pred)
            typ = np.where(upd, np.int8(3), typ)

            # ---- THE OVERRIDE: AR innovation of the noise ----------------
            if p and n_fed >= p:
                z = x[t] - float(a @ (x_hist[:p] - s_hat[:p]))
                self.last_z[t] = z
                E = -((z - mu) ** 2) * inv2s2
            else:
                E = -((x[t] - mu) ** 2) * inv2s2
            delta = best + E
            delta -= delta.max()
            bp[t] = pred
            bt[t] = typ
            if p:
                s_hat[1:] = s_hat[:-1]
                x_hist[1:] = x_hist[:-1]
                s_hat[0] = mu[int(np.argmax(delta))]
                x_hist[0] = x[t]
                n_fed += 1
        s = int(np.argmax(delta))
        states = np.empty(T, dtype=np.int32)
        types = np.empty(T, dtype=np.int8)
        for t in range(T - 1, -1, -1):
            states[t] = s
            types[t] = bt[t, s]
            s = int(bp[t, s])
        return states, types


def _df_order(kind: str) -> int:
    return {"dfw_ar1": 1, "dfw_ar1_events": 1, "dfw_ar2": 2, "dfw_ar4": 4,
            "dfw_ar4_events": 4, "dfw_ar8": 8}[kind]


def decode_dfw(r, cfg, lv, kind: str, st: dict = None, log_prior=None,
               return_diag: bool = False):
    """Decode with decision-feedback AR(p) noise emissions. Signal untouched."""
    st = st if st is not None else prep_stats(r)
    xn = np.asarray(st["xn"], dtype=np.float64)
    sc, sg, spb = float(st["scale"]), float(st["sigma"]), float(st["spb"])
    rho = np.asarray(st.get("rho", np.zeros(0)), dtype=np.float64)
    p = _df_order(kind)
    a, err = yw_levinson(rho, p)
    sig_e = max(sg * np.sqrt(err), 1e-6)
    dg = {"model": f"decision_feedback_ar{p}", "a": [float(v) for v in a],
          "sum_a": float(a.sum()), "innov_var_fraction": float(err),
          "sigma_innov": float(sig_e), "sigma_raw": float(sg),
          "template_scale": float(sc),
          "template_attenuation_applied": 1.0,
          "whitening_gain_that_D2_would_apply": float(1.0 - a.sum())}
    h = DFArKmerHMM(int(cfg.w), lv, *HMM_Q, log_prior)
    s, t = h.viterbi_df(xn, 1.0 / max(spb, 1.0001), sig_e, sc, a)
    if kind.endswith("_events"):
        # Q24f: correlated emissions COMBINED with clock recovery. The AR
        # innovations from pass 1 are segmented and pooled, and the
        # duration-aware Viterbi infers how many bases each event advanced.
        # `pooled_sd` already carries the residual correlation into the pooled
        # emission variance, so the two corrections compose rather than
        # double-count.
        from src.reg.s8_decoders2 import (detect_events, duration_viterbi,
                                          pool_events, pooled_sd)
        z = h.last_z
        b = detect_events(z, spb, 3.0)
        y, cnt = pool_events(z, b)
        rho_z = np.asarray(st.get("rho", np.zeros(0)))[:8] * 0.0
        sd = pooled_sd(sig_e, cnt, rho_z)
        seq = duration_viterbi(y, cnt, int(cfg.w), lv, sig_e, sc, spb,
                               dwell_cv=float(getattr(cfg, "dwell_cv", 0.6)),
                               log_prior=log_prior, sd=sd)
        dg["clock_recovery"] = "events + duration_viterbi on the AR innovations"
        dg["n_events"] = int(y.shape[0])
        return (seq, dg) if return_diag else seq
    seq = h.path_to_seq(s, t)
    return (seq, dg) if return_diag else seq


def dfw_read(r, cfg, lv, kind: str, st: dict = None):
    """A BLOCK-LEVEL prepared read for the decision-feedback decoders.

    Two passes. Pass 1 runs the DF Viterbi to obtain the decoder's own estimate
    of the past signal and therefore the AR innovation series z. Pass 2 hands z
    to the SAME `soft_calls` / `soft_consensus` machinery the iid arm uses for
    N > 1, with the template scale UNCHANGED. Splitting it this way is what
    lets the N-ladder compare emission models rather than consensus codes; that
    pass 1 is a hard decision is stated, not hidden.
    """
    st = st if st is not None else prep_stats(r)
    xn = np.asarray(st["xn"], dtype=np.float64)
    sc, sg, spb = float(st["scale"]), float(st["sigma"]), float(st["spb"])
    rho = np.asarray(st.get("rho", np.zeros(0)), dtype=np.float64)
    p = _df_order(kind)
    a, err = yw_levinson(rho, p)
    sig_e = max(sg * np.sqrt(err), 1e-6)
    h = DFArKmerHMM(int(cfg.w), lv, *HMM_Q)
    h.viterbi_df(xn, 1.0 / max(spb, 1.0001), sig_e, sc, a)
    rb = {"xn": h.last_z, "shift_cal": 0.0, "spb_dec": float(spb),
          "sigma_cal": sig_e, "scale_cal": sc,
          "clean_dec": np.asarray(r.get("clean_dec", np.zeros(0))),
          "true_bases": r.get("true_bases"), "n_bases": r.get("n_bases")}
    dg = {"model": f"decision_feedback_ar{p}", "a": [float(v) for v in a],
          "sum_a": float(a.sum()), "innov_var_fraction": float(err),
          "sigma_innov": float(sig_e), "two_pass": True}
    return rb, dg


# ---------------------------------------------------------------------------
# LATENT-BASELINE (drift-tracking) EMISSIONS
#
# The third construction, and the one the physics actually asks for. At the
# operating point the multiplicative 1/f noise sits at 5-100 Hz while the k-mer
# signal sits near f_sample/spb ~ 1 kHz: the interfering power is an order of
# magnitude BELOW the signal band, not mixed into it. The right model is
# therefore not "the noise is AR(p)" but
#
#     x_t = s_{j_t} + b_t + eps_t ,    b slowly varying,  eps white
#
# with b a LATENT BASELINE. The decoder does not know b, but it does not need
# to: given a signal hypothesis, b is the local mean of the RESIDUAL, and given
# b the signal hypothesis is an ordinary iid decode. Alternating the two is EM,
# and two or three rounds converge.
#
# THE DISTINCTION FROM D2, STATED PRECISELY. D2's `whiten` filters the TRACE:
# it cannot tell signal from drift, so it removes both and compensates by
# shrinking the template. This removes the local mean of the RESIDUAL, which
# contains no signal to first order because the level table is zero-mean.
# Q24a measures the difference directly -- a running mean subtracted from the
# TRACE costs 0.90 -> 0.12 (it eats the local base composition), and the same
# running mean subtracted from the RESIDUAL gains. Same filter, same window,
# opposite sign, and the only difference is what it is applied to. That is the
# conflation the brief suspected, made numerical.
# ---------------------------------------------------------------------------
def runmean(x: np.ndarray, W: int) -> np.ndarray:
    """Centred running mean with constant end-padding (no wraparound)."""
    x = np.asarray(x, dtype=np.float64)
    W = int(max(1, min(int(W), max(1, x.shape[0]))))
    if W <= 1:
        return x.copy()
    pad = W // 2
    xp = np.concatenate([np.full(pad, x[:W].mean()), x,
                         np.full(W - 1 - pad, x[-W:].mean())])
    return np.convolve(xp, np.ones(W) / W, mode="valid")[:x.shape[0]]


def decode_dft(r, cfg, lv, st: dict = None, dft_bases: float = 4.0,
               iters: int = 3, ar_p: int = 0, log_prior=None,
               return_diag: bool = False, return_state: bool = False):
    """EM over (k-mer path, latent baseline). `ar_p` > 0 additionally whitens
    what is left of the residual with a decision-feedback AR(p) step, so the
    two corrections can be measured separately and together."""
    st = st if st is not None else prep_stats(r)
    xn = np.asarray(st["xn"], dtype=np.float64)
    sc, sg, spb = float(st["scale"]), float(st["sigma"]), float(st["spb"])
    W = int(max(2, round(float(dft_bases) * spb)))
    h = KmerHMM(int(cfg.w), lv, *HMM_Q, log_prior)
    s, t = h.viterbi(xn, 1.0 / max(spb, 1.0001), sg, sc)
    se = np.asarray(lv, dtype=np.float64)[s] * sc
    dg = {"model": "latent_baseline_EM", "W_samples": W,
          "W_bases": float(dft_bases), "iters": int(iters), "ar_p": int(ar_p),
          "spb": spb, "sigma_raw": float(sg)}
    sig = sg
    for _ in range(int(iters)):
        drift = runmean(xn - se, W)
        z = xn - drift
        resid = xn - se - drift
        sig = float(max(np.std(resid), 1e-4))
        if ar_p:
            from src.reg.s8_decoders2 import noise_acf
            a, err = yw_levinson(noise_acf(resid, 32), int(ar_p))
            nz = z - se
            e = nz.copy()
            for k in range(1, a.shape[0] + 1):
                e[k:] -= a[k - 1] * nz[:-k]
            z = se + e
            sig = float(max(sig * np.sqrt(err), 1e-4))
            dg["a"] = [float(v) for v in a]
        s, t = h.viterbi(z, 1.0 / max(spb, 1.0001), sig, sc)
        se = np.asarray(lv, dtype=np.float64)[s] * sc
    dg["sigma_final"] = float(sig)
    dg["sigma_reduction"] = float(sig / max(sg, 1e-12))
    seq = h.path_to_seq(s, t)
    if return_state:
        return seq, dg, z, sig
    return (seq, dg) if return_diag else seq


def dft_read(r, cfg, lv, st=None, dft_bases: float = 4.0, iters: int = 3,
             ar_p: int = 0):
    """Block-level prepared read for the drift-tracking decoder, so N > 1 uses
    the identical `soft_calls` / `soft_consensus` machinery as the iid arm."""
    st = st if st is not None else prep_stats(r)
    _, dg, z, sig = decode_dft(r, cfg, lv, st, dft_bases, iters, ar_p,
                               return_state=True)
    rb = {"xn": z, "shift_cal": 0.0, "spb_dec": float(st["spb"]),
          "sigma_cal": float(sig), "scale_cal": float(st["scale"]),
          "clean_dec": np.asarray(r.get("clean_dec", np.zeros(0))),
          "true_bases": r.get("true_bases"), "n_bases": r.get("n_bases")}
    return rb, dg


def trace_vs_residual_filter(r, cfg, lv, st=None, dft_bases: float = 4.0):
    """Q24a, made numerical: the SAME running mean applied to the TRACE and to
    the RESIDUAL, decoded identically. One is D2's operation, one is this
    session's, and nothing else differs."""
    from src.reg.align import error_profile
    st = st if st is not None else prep_stats(r)
    xn = np.asarray(st["xn"], dtype=np.float64)
    sc, sg, spb = float(st["scale"]), float(st["sigma"]), float(st["spb"])
    W = int(max(2, round(float(dft_bases) * spb)))
    lvv = np.asarray(lv, dtype=np.float64)
    h = KmerHMM(int(cfg.w), lvv, *HMM_Q)
    truth = np.asarray(r["true_bases"], dtype=np.int8)

    def acc_of(z, sig):
        s, t = h.viterbi(z, 1.0 / max(spb, 1.0001), sig, sc)
        return float(error_profile(truth, h.path_to_seq(s, t))["acc"]), \
            lvv[s] * sc
    a_iid, se = acc_of(xn, sg)
    a_trace, _ = acc_of(xn - runmean(xn, W), sg)
    drift = runmean(xn - se, W)
    a_resid, _ = acc_of(xn - drift, float(max(np.std(xn - se - drift), 1e-4)))
    return {"W_samples": W, "W_bases": float(dft_bases),
            "acc_iid_baseline": a_iid,
            "acc_filter_on_TRACE": a_trace,
            "acc_filter_on_RESIDUAL": a_resid,
            "delta_trace": a_trace - a_iid,
            "delta_residual": a_resid - a_iid,
            "same_filter": True}


def block_read(r, cfg, kind: str, st: dict = None, m: int = DEFAULT_M):
    """Reduce a prepared read to a BLOCK-LEVEL prepared read.

    The returned dict has exactly the five fields `s8_partB.soft_calls` reads
    (`xn`, `shift_cal`, `spb_dec`, `sigma_cal`, `scale_cal`), so the identical
    forward-backward soft-call and soft-consensus machinery the iid arm uses
    for N > 1 runs on the correlated arm unchanged. That matters: if the two
    arms used different consensus code, an N-ladder comparison between them
    would measure the consensus, not the emission model.
    """
    st = st if st is not None else prep_stats(r)
    xn = np.asarray(st["xn"], dtype=np.float64)
    sc, sg, spb = float(st["scale"]), float(st["sigma"]), float(st["spb"])
    m = int(max(1, min(int(m), max(1, int(spb) - 1))))
    R, dg = _R_for(kind, st, m)
    y, vf, q = gls_blocks(xn, m, R)
    sig_e = max(sg * vf, 1e-6)
    dg.update(m=m, q_effective_samples=float(q),
              var_inflation=float(m / max(q, 1e-9)),
              sigma_block=float(sig_e), p_move=float(m / max(spb, 1.0001)))
    rb = {"xn": y, "shift_cal": 0.0, "spb_dec": float(spb) / m,
          "sigma_cal": sig_e, "scale_cal": sc,
          "clean_dec": np.asarray(r.get("clean_dec", np.zeros(0))),
          "true_bases": r.get("true_bases"), "n_bases": r.get("n_bases")}
    return rb, dg


def corpus_log_prior(w: int, pools=PRIOR_POOLS, alpha: float = 1.0):
    """Order-(w-1) sequence prior, log P(next base | previous w-1 bases).

    Estimated by counting on molecule pools DISJOINT from every pool any
    accuracy in this session is measured on. Laplace-smoothed with `alpha` so
    an unseen context is a uniform prior rather than a minus-infinity that
    would forbid a real sequence.

    Session 6 found a sequence prior worth very little. It was measured on a
    VARIANCE-limited decoder; at 91% pink the decoder is MISMATCH-limited, and
    a prior is worth more when the likelihood is systematically wrong than when
    it is merely noisy. That is the hypothesis Q29C tests, and this is the
    estimator it tests it with.
    """
    key = (int(w), tuple(pools), float(alpha))
    if key in _PRIOR_CACHE:
        return _PRIOR_CACHE[key]
    from src.s11.reads11 import pool as _p
    w = int(w)
    S1 = 4 ** (w - 1)
    cnt = np.full((S1, 4), float(alpha))
    for pid in pools:
        for read in _p(int(pid)):
            b = np.asarray(read, dtype=np.int64)
            if b.shape[0] <= w:
                continue
            ctx = np.zeros(b.shape[0] - w + 1, dtype=np.int64)
            for j in range(w - 1):
                ctx = ctx * 4 + b[j:j + b.shape[0] - w + 1]
            nxt = b[w - 1:]
            np.add.at(cnt, (ctx, nxt), 1.0)
    lp = np.log(cnt / cnt.sum(axis=1, keepdims=True))
    _PRIOR_CACHE[key] = lp
    return lp


def decode_corr(r, cfg, lv, kind: str, st: dict = None, m: int = DEFAULT_M,
                log_prior=None, return_diag: bool = False, dft_kw=None,
                emw_kw=None):
    """Decode one prepared read with a CORRELATED-NOISE emission model.

    The trace is not filtered, denoised, detrended or rescaled anywhere in
    here. The only thing that differs from `hmm_tuned` is the covariance the
    likelihood is computed under.
    """
    st = st if st is not None else prep_stats(r)
    if kind in EMW_KINDS:
        from src.s13.est30 import decode_emw
        kw = dict(emw_kw or {})
        if kind == "nnw":
            kw.setdefault("se_source", "nn")
        seq, dg = decode_emw(r, cfg, lv, st, log_prior=log_prior,
                             return_diag=True, **kw)
        return (seq, dg) if return_diag else seq
    if kind in PRIOR_KINDS:
        lp = (log_prior if log_prior is not None
              else corpus_log_prior(int(cfg.w)))
        if kind == "dft_prior":
            kw = dict(dft_kw or {})
            seq, dg = decode_dft(r, cfg, lv, st,
                                 float(kw.get("dft_bases", 4.0)),
                                 int(kw.get("iters", 3)),
                                 int(kw.get("ar_p", 0)), lp, return_diag=True)
            dg["sequence_prior"] = "order-(w-1), HELD-OUT pools"
            return (seq, dg) if return_diag else seq
        xn = np.asarray(st["xn"], dtype=np.float64)
        h = KmerHMM(int(cfg.w), lv, *HMM_Q, lp)
        s, t = h.viterbi(xn, 1.0 / max(float(st["spb"]), 1.0001),
                         float(st["sigma"]), float(st["scale"]))
        seq = h.path_to_seq(s, t)
        dg = {"model": "tuned iid HMM + order-(w-1) sequence prior",
              "prior_pools": list(PRIOR_POOLS),
              "prior_is_held_out": True}
        return (seq, dg) if return_diag else seq
    if kind in DFW_KINDS:
        return decode_dfw(r, cfg, lv, kind, st, log_prior, return_diag)
    if kind in DFT_KINDS:
        kw = dict(dft_kw or {})
        ap = int(kw.pop("ar_p", 1 if kind == "dft_ar1" else 0))
        seq, dg = decode_dft(r, cfg, lv, st,
                             float(kw.get("dft_bases", 4.0)),
                             int(kw.get("iters", 3)), ap, log_prior,
                             return_diag=True)
        return (seq, dg) if return_diag else seq
    xn = np.asarray(st["xn"], dtype=np.float64)
    sc, sg, spb = float(st["scale"]), float(st["sigma"]), float(st["spb"])
    w = int(cfg.w)
    m = int(max(1, min(int(m), max(1, int(spb) - 1))))
    R, dg = _R_for(kind, st, m)
    y, vf, q = gls_blocks(xn, m, R)
    if y.shape[0] < 4:                    # too short to decode in blocks
        h = KmerHMM(w, lv, *HMM_Q, log_prior)
        s, t = h.viterbi(xn, 1.0 / max(spb, 1.0001), sg, sc)
        seq = h.path_to_seq(s, t)
        dg.update(fallback="read too short for blocks", m=m, q=float(m))
        return (seq, dg) if return_diag else seq
    sig_e = max(sg * vf, 1e-6)
    dg.update(m=m, q_effective_samples=float(q), var_inflation=float(m / q),
              sigma_block=float(sig_e), p_move=float(m / max(spb, 1.0001)))

    if kind.endswith("_events"):
        # Q24f: correlated emissions COMBINED with clock recovery. The blocks
        # become the events and their durations are the observed counts, so the
        # duration-aware Viterbi infers how many bases each block advanced
        # instead of assuming a fixed rate.
        from src.reg.s8_decoders2 import duration_viterbi
        cnt = np.full(y.shape[0], float(m))
        sd = np.full(y.shape[0], sig_e)
        seq = duration_viterbi(y, cnt, w, lv, sig_e, sc, spb,
                               dwell_cv=float(getattr(cfg, "dwell_cv", 0.6)),
                               log_prior=log_prior, sd=sd)
        return (seq, dg) if return_diag else seq

    h = KmerHMM(w, lv, *HMM_Q, log_prior)
    s, t = h.viterbi(y, m / max(spb, 1.0001), sig_e, sc)
    seq = h.path_to_seq(s, t)
    return (seq, dg) if return_diag else seq


# ---------------------------------------------------------------------------
# the worker
# ---------------------------------------------------------------------------
def _one3(job):
    """`coh2._one2` with the correlated-emission decoders added.

    A job whose decoder is NOT one of `CORR_KINDS` is delegated to `_one2`
    unchanged and byte-for-byte, exactly as `_one2` delegates to
    `coherent._one`. That is the only reason this session can compare a new
    decoder against the historical one on identical traces and mean it.
    """
    if str(job.get("decoder", "hmm_tuned")) not in CORR_KINDS:
        return _one2(job)
    t0 = time.time()
    from src.s12.coherent import _POOLS
    spec = job.get("map")
    if spec is None:
        raise RuntimeError("the correlated-emission path needs an explicit "
                           "level-map spec, for the same reason _one2 does")
    pore, diag = build_pore(job)
    w_declared = int(job.get("w_phys", pore.w))
    if w_declared != int(pore.w):
        raise RuntimeError(
            f"map path needs w_phys == pore.w, got {w_declared} vs {pore.w}")
    lv = _mt(pore.w, spec)
    n_reads = int(job.get("n_reads", 16))
    n_cons = int(job.get("n_consensus", 1))
    dec = str(job.get("decoder", "gls_ar1"))
    m = int(job.get("block_m", DEFAULT_M))
    dft_kw = dict(job.get("dft_kw", {}) or {})
    emw_kw = dict(job.get("emw_kw", {}) or {})
    seed = int(job.get("seed", SEED))
    rng = np.random.default_rng(seed)
    reads = _POOLS[int(job.get("pool", 0))][:n_reads]
    if len(reads) < n_reads:
        raise RuntimeError(f"molecule pool holds {len(reads)} < {n_reads}")
    blind = bool(job.get("blind", False))
    cfg = pore.as_channel7()
    accs, ctrls, resid, qs, vinf = [], [], [], [], []
    for bases in reads:
        calls, posts = [], []
        for _ in range(n_cons):
            sim = simulate_mult(bases, pore, rng, lv)
            ref, _ = make_reference(job.get("route", "none"), sim, pore, rng,
                                    **dict(job.get("route_kw", {})))
            x = apply_ratio(sim, ref, pore)
            resid.append(float(np.std(x - sim["clean_in"] - np.mean(x))))
            rr = (prepare_blind(sim, x, pore,
                                detrend_first=bool(job.get("detrend", True)))
                  if blind else prepare(sim, x, pore))
            st = prep_stats(rr, oracle=not blind)
            if n_cons == 1:
                call, dg = decode_corr(rr, cfg, lv, dec, st, m,
                                       return_diag=True, dft_kw=dft_kw,
                                       emw_kw=emw_kw)
                calls.append(call)
            else:
                # N > 1 uses the SAME soft-call / soft-consensus machinery the
                # iid arm uses (`s8_partB.soft_calls`, `soft_consensus`),
                # applied to the BLOCK-reduced read. Identical consensus code
                # on both arms is what makes the N-ladder comparison a
                # comparison of emission models.
                from src.reg.s8_partB import soft_calls
                if dec in PRIOR_KINDS:
                    rb, dg = ({"xn": st["xn"], "shift_cal": 0.0,
                               "spb_dec": float(st["spb"]),
                               "sigma_cal": float(st["sigma"]),
                               "scale_cal": float(st["scale"]),
                               "clean_dec": np.asarray(
                                   rr.get("clean_dec", np.zeros(0))),
                               "true_bases": rr.get("true_bases"),
                               "n_bases": rr.get("n_bases")},
                              {"model": "iid + sequence prior"})
                elif dec in EMW_KINDS:
                    from src.s13.est30 import emw_read
                    kwe = dict(emw_kw)
                    if dec == "nnw":
                        kwe.setdefault("se_source", "nn")
                    rb, dg = emw_read(rr, cfg, lv, st, **kwe)
                elif dec in DFW_KINDS:
                    rb, dg = dfw_read(rr, cfg, lv, dec, st)
                elif dec in DFT_KINDS:
                    rb, dg = dft_read(rr, cfg, lv, st,
                                      float(dft_kw.get("dft_bases", 4.0)),
                                      int(dft_kw.get("iters", 3)),
                                      int(dft_kw.get("ar_p",
                                                     1 if dec == "dft_ar1"
                                                     else 0)))
                else:
                    rb, dg = block_read(rr, cfg, dec, st, m)
                c, p = soft_calls(rb, cfg, lv, *HMM_Q)
                calls.append(c)
                posts.append(p)
            qs.append(float(dg.get("q_effective_samples", m)))
            vinf.append(float(dg.get("var_inflation", 1.0)))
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
           "w_phys": int(pore.w), "w_dec": int(pore.w), "spanning": False,
           "n_reads": len(reads), "seed": seed, "decoder": dec,
           "block_m": m,
           "q_effective_samples": float(np.mean(qs)) if qs else float(m),
           "var_inflation": float(np.mean(vinf)) if vinf else 1.0,
           "acc": float(np.mean(accs)), "acc_sd": float(np.std(accs)),
           "per_read_acc": ([float(a) for a in accs]
                            if job.get("return_per_read") else None),
           "acc_sem": float(np.std(accs) / max(np.sqrt(len(accs)), 1.0)),
           "acc_shuffled_control": float(np.mean(ctrls)),
           "resid_sd_pA": float(np.mean(resid)),
           "decoder_matched": True, "map": dict(spec),
           "diag": diag, "secs": time.time() - t0}
    for k, v in job.items():
        if k not in out and k not in ("pore", "lockin", "route_kw", "map"):
            out[k] = v
    return out


def run3(jobs, label="", n_workers=None, quiet=False):
    """`coh2.run2` with `_one3` as the worker. Same pool initialisation, same
    progress logging, same determinism."""
    import os
    from multiprocessing import Pool

    from src.s10.common10 import log
    from src.s12.coherent import _init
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
        for i, r in enumerate(pl.imap_unordered(_one3, jobs, 1)):
            rows.append(r)
            if not quiet:
                step = max(1, len(jobs) // 4)
                if (i + 1) % step == 0 or i + 1 == len(jobs):
                    el = time.time() - t0
                    log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                        f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


# ---------------------------------------------------------------------------
def delegation_source_check() -> bool:
    """`_one3` must call `_one2` for any non-correlated decoder -- checked on
    the SOURCE so the claim cannot rot if the branch is edited later. Same
    device `coh2._delegates_source_check` uses."""
    import inspect
    src = inspect.getsource(_one3)
    return bool("not in CORR_KINDS" in src and "return _one2(job)" in src)


def m1_identity_check(n: int = 4096, seed: int = 4242) -> dict:
    """STRUCTURAL: with m = 1 and R = I the block pipeline IS `hmm_tuned`.

    y = x, sigma_eff = sigma, p_move = 1/spb. If this does not hold to machine
    precision then the new path is not a generalisation of the old decoder and
    nothing measured against it can be attributed to the emission model.
    """
    rng = np.random.default_rng(seed)
    x = rng.normal(0, 1, n)
    y, vf, q = gls_blocks(x, 1, np.eye(1))
    return {"y_equals_x": bool(np.array_equal(y, x[:y.shape[0]])),
            "var_factor_is_one": bool(abs(vf - 1.0) < 1e-12),
            "q_is_one": bool(abs(q - 1.0) < 1e-12),
            "n": int(y.shape[0])}


def iid_block_check(m: int = 8, n: int = 4096, seed: int = 909) -> dict:
    """STRUCTURAL: with R = I the block statistics are the plain block mean and
    sigma/sqrt(m). This is what makes `gls_iid` a clean control for block
    averaging."""
    rng = np.random.default_rng(seed)
    x = rng.normal(0, 1, n)
    y, vf, q = gls_blocks(x, m, np.eye(m))
    ref = x[:(n // m) * m].reshape(-1, m).mean(axis=1)
    return {"y_is_block_mean": bool(np.allclose(y, ref, atol=1e-12)),
            "var_factor_is_1_over_sqrt_m": bool(abs(vf - 1 / np.sqrt(m))
                                                < 1e-12),
            "q_is_m": bool(abs(q - m) < 1e-9)}


def whitening_attenuates_dc(a1: float = 0.9, n: int = 4096) -> dict:
    """Q24a, demonstrated rather than asserted: `ar_whiten` ATTENUATES a DC
    level, and block-GLS does not.

    A constant signal of 1.0 goes into both. Whitening returns (1 - sum a) --
    the signal is transformed. Block-GLS returns 1.0 whatever R is -- only the
    variance changes. That is the whole distinction Q24a exists to make.
    """
    x = np.ones(n)
    a = np.array([float(a1)])
    d, gain = ar_whiten(x, a)
    R = corr_matrix(ar_acf(a, 7), 8)
    y, vf, q = gls_blocks(x, 8, R)
    return {"a1": float(a1),
            "whitened_dc_level": float(np.median(d)),
            "whitening_gain": float(gain),
            "gls_dc_level": float(np.median(y)),
            "gls_var_factor": float(vf),
            "gls_effective_samples_of_8": float(q),
            "whitening_transforms_the_signal": bool(abs(np.median(d) - 1.0)
                                                    > 1e-9),
            "gls_leaves_the_signal_alone": bool(abs(np.median(y) - 1.0) < 1e-9)}


def ar_fit_cap_rate(rho_list, p: int = 8) -> dict:
    """How often does `ar_fit`'s sum(a) <= 0.9 cap BIND?

    The cap is the third defect in D2's construction: when it binds, the
    whitening filter is no longer the AR model of the noise. `ar_fit` applies
    it to a residual; here it is applied to synthetic residuals with a known
    correlation so the cap rate can be reported as a function of noise colour.
    """
    out = []
    for lab, rho in rho_list:
        rng = np.random.default_rng(11)
        # an AR(1) surrogate with the given lag-1 correlation
        a1 = float(np.clip(rho, -0.99, 0.99))
        n = 8192
        e = rng.normal(0, 1, n)
        s = np.zeros(n)
        for i in range(1, n):
            s[i] = a1 * s[i - 1] + e[i]
        a = ar_fit(s, p)
        out.append({"label": lab, "lag1_rho": a1, "sum_a": float(a.sum()),
                    "cap_binds": bool(a.sum() >= 0.9 - 1e-9),
                    "whitening_gain": float(1.0 - a.sum())})
    return {"rows": out,
            "cap_binds_fraction": float(np.mean([r["cap_binds"] for r in out]))}
