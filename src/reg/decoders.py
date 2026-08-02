"""Decoders: (1) fixed-rate threshold, (2) HMM Viterbi / posterior over w-mers.

The point of Part 4 is that a decoder never needs to KNOW how many bases went
past: it marginalises over alignment. The HMM does this exactly; the threshold
decoder is the straw man that must register explicitly, and is here so the two
can be compared (Part 4d, "what a CTC decoder is worth in units of braking").

HMM structure
  states   : all 4**w k-mers
  per SAMPLE transitions
      self  : 1 - p_move                  (oversampling AND enzyme stays)
      step  : p_move * q_step  * P(b | context)     -> 4 successors
      skip  : p_move * q_skip  * P(b1,b2 | context) -> 16 successors
      back  : p_move * q_back  * 1/4                -> 4 predecessors
  emissions: N(level[state], sigma), sigma and scale estimated FROM THE TRACE
             (median/MAD + lag-1 difference estimator) unless overridden.
  prior    : optional order-(w-1) Markov sequence prior estimated from real
             genomes -- this is outlet RO3.
"""
from __future__ import annotations

import numpy as np

from .channel import normalise_trace
from .levels import level_table

NEG = -1e30


# ----------------------------- noise estimation -----------------------------
def estimate_sigma(x: np.ndarray) -> float:
    """Robust per-sample noise estimate from lag-1 differences.

    For an oversampled trace most adjacent samples sit on the same level, so
    median|dx| ~ 0.6745 * sqrt(2) * sigma. When the trace is UNDER-sampled the
    estimate inflates towards the level spread, which is the correct failure
    mode: the decoder genuinely cannot tell signal from noise there.
    """
    if x.shape[0] < 3:
        return 1.0
    d = np.abs(np.diff(x))
    s = 1.4826 * np.median(d) / np.sqrt(2.0)
    return float(np.clip(s, 1e-3, 3.0))


def oracle_calibration(xn: np.ndarray, clean: np.ndarray):
    """Exact per-read calibration from the (simulator-only) clean signal.

    Regresses the normalised trace on the true level sequence:
        xn ~ a * clean + b + residual
    and returns (sigma, scale, shift) = (std(residual), a, b). The residual
    carries the white noise, the pink noise AND the baseline drift, so this is
    the true effective noise the decoder faces -- it idealises only the
    CALIBRATION (gain/offset/scale), not the physics.

    Both a AND b matter: median/MAD normalisation leaves a per-read offset
    (the k-mers a read actually visits do not average to the table mean), and
    at high SNR an uncorrected offset of a few percent is several sigma and
    drives the decoder into spurious skip/back paths.

    Used as the default in the sweeps so that a 1-2% gain-calibration error
    cannot masquerade as a registry limit; the cost of blind calibration is
    measured separately and reported.
    """
    n = min(xn.shape[0], clean.shape[0])
    x, c = xn[:n].astype(np.float64), clean[:n].astype(np.float64)
    cc = c - c.mean()
    denom = float(cc @ cc)
    if denom < 1e-12:
        return float(x.std() + 1e-6), 1.0, float(x.mean())
    a = float(cc @ (x - x.mean())) / denom
    b = float(x.mean() - a * c.mean())
    resid = x - (a * c + b)
    return max(float(resid.std()), 1e-6), max(a, 1e-3), b


_QP = np.linspace(0.02, 0.98, 97)
_ZG = None


def _model_quantiles(lv, sigma):
    """Quantiles of the model marginal  level + N(0, sigma)  at unit scale."""
    global _ZG
    if _ZG is None:
        from scipy.stats import norm
        _ZG = norm.ppf(np.linspace(0.5 / 25, 1 - 0.5 / 25, 25))
    samp = (lv[:, None] + sigma * _ZG[None, :]).ravel()
    return np.quantile(samp, _QP)


def prepare(x: np.ndarray, lv=None, sigma_known=None, scale_known=None,
            shift_known=None):
    """Calibrate a raw trace against the level model.

    Median/MAD alone is not enough: at high SNR a few-percent scale error is
    several sigma and wrecks the decode (it shows up as runaway insertions).
    So the scale/offset are fitted by matching the trace's empirical quantiles
    to the quantiles of the model marginal (level table + noise) -- robust to
    the non-Gaussian shape of the k-mer level distribution and to which k-mers
    a given read happens to visit.

    Returns (xn, sigma, scale) with the offset already removed from xn, so the
    model levels are simply lv*scale and the emission sigma is `sigma`.
    """
    xn = normalise_trace(x)
    sig = estimate_sigma(xn) if sigma_known is None else float(sigma_known)
    sig = float(np.clip(sig, 1e-3, 0.995))
    if scale_known is not None:
        return xn - (shift_known or 0.0), sig, float(scale_known)
    if lv is None:
        return xn, sig, np.sqrt(max(1e-4, 1.0 - sig ** 2))
    # sigma is in units of the *normalised* trace; the model quantiles must use
    # sigma/scale, so iterate a few times from the MAD-based starting guess.
    # Fit BOTH scale and offset (see oracle_calibration for why offset matters).
    scale = np.sqrt(max(1e-4, 1.0 - sig ** 2))
    emp = np.quantile(xn, _QP)
    shift = 0.0
    for _ in range(4):
        mq = _model_quantiles(lv, sig / max(scale, 1e-3))
        mq_c = mq - mq.mean()
        denom = float(mq_c @ mq_c)
        if denom < 1e-12:
            break
        new = float(mq_c @ (emp - emp.mean())) / denom
        if not np.isfinite(new) or new <= 1e-4:
            break
        scale = 0.5 * scale + 0.5 * new
        shift = float(emp.mean() - scale * mq.mean())
    return xn - shift, sig, float(scale)


# ----------------------------- sequence prior (RO3) -----------------------------
def markov_prior(seqs, order: int, alpha: float = 0.5) -> np.ndarray:
    """Order-`order` Markov model over ACGT from real genomes.
    Returns log P(next | context) of shape (4**order, 4)."""
    n_ctx = 4 ** order
    counts = np.full((n_ctx, 4), alpha, dtype=np.float64)
    for s in seqs:
        c = np.asarray(s, dtype=np.int64)
        if c.shape[0] <= order:
            continue
        ctx = np.zeros(c.shape[0] - order, dtype=np.int64)
        for j in range(order):
            ctx = ctx * 4 + c[j: c.shape[0] - order + j]
        nxt = c[order:]
        np.add.at(counts, (ctx, nxt), 1.0)
    p = counts / counts.sum(axis=1, keepdims=True)
    return np.log(p)


def uniform_prior(order: int) -> np.ndarray:
    return np.full((4 ** order, 4), np.log(0.25))


# ----------------------------- threshold decoder -----------------------------
def decode_threshold(x, spb, w, lv, sigma_known=None, scale_known=None,
                     shift_known=None, read_pos=None):
    """Fixed-rate segmentation + nearest-level k-mer lookup.

    This is the decoder that must REGISTER: it assumes a known constant
    translocation rate and chops the trace at 1/spb intervals. The base read
    out of the matched k-mer is the one at the pore's most sensitive window
    position (`read_pos`, default = argmax of the constriction profile), not
    the newest base -- taking the newest base would handicap the straw man for
    no physical reason.
    """
    xn, sig, scale = prepare(x, lv, sigma_known, scale_known, shift_known)
    mu = lv * scale
    if read_pos is None:
        from .levels import constriction_profile
        read_pos = int(np.argmax(constriction_profile(w)))
    shift = 2 * (w - 1 - read_pos)
    if spb >= 1.0:
        seg = int(max(1, round(spb)))
        n = (xn.shape[0] // seg) * seg
        if n < seg:
            return np.zeros(0, dtype=np.int8)
        m = xn[:n].reshape(-1, seg).mean(axis=1)
        k = np.abs(m[:, None] - mu[None, :]).argmin(axis=1)
        return ((k >> shift) & 3).astype(np.int8)
    # under-sampled: each sample stands for 1/spb bases
    rep = int(max(1, round(1.0 / spb)))
    k = np.abs(xn[:, None] - mu[None, :]).argmin(axis=1)
    return np.repeat(((k >> shift) & 3), rep).astype(np.int8)


# --------------------------------- HMM ---------------------------------
class KmerHMM:
    """HMM over 4**w k-mer states with stay/step/skip/back transitions."""

    def __init__(self, w, lv, q_step=0.90, q_skip=0.05, q_back=0.05,
                 log_prior=None):
        self.w = w
        self.S = 4 ** w
        self.S1 = 4 ** (w - 1)
        self.S2 = 4 ** (w - 2) if w >= 2 else None
        self.lv = np.asarray(lv, dtype=np.float64)
        tot = q_step + q_skip + q_back
        self.q_step, self.q_skip, self.q_back = q_step / tot, q_skip / tot, q_back / tot
        if log_prior is None:
            log_prior = uniform_prior(w - 1) if w >= 2 else uniform_prior(0)
        self.log_prior = log_prior
        # per-state additive log prior for a step transition into state s'
        s = np.arange(self.S)
        if w >= 2:
            ctx = s >> 2
            nxt = s & 3
            self.lp_step = log_prior[ctx, nxt]
        else:
            self.lp_step = log_prior[np.zeros(self.S, dtype=np.int64), s & 3]
        # skip: two bases enter; second base uses the same order-(w-1) prior,
        # first base uses the marginal (documented approximation)
        marg = np.exp(log_prior).mean(axis=0)
        marg = np.log(marg / marg.sum())
        self.lp_skip = self.lp_step + marg[(s >> 2) & 3]

    def _emissions(self, x, sigma, scale):
        mu = self.lv * scale
        return -0.5 * ((x[:, None] - mu[None, :]) / sigma) ** 2

    def _trans_consts(self, p_move):
        p_move = float(np.clip(p_move, 1e-6, 0.999))
        return (np.log(1 - p_move),
                np.log(p_move) + np.log(self.q_step),
                np.log(p_move) + np.log(self.q_skip),
                np.log(p_move) + np.log(self.q_back))

    def viterbi(self, x, p_move, sigma, scale, chunk=4096):
        S, S1, S2, w = self.S, self.S1, self.S2, self.w
        T = x.shape[0]
        l_self, l_step, l_skip, l_back = self._trans_consts(p_move)
        delta = np.full(S, -np.log(S))
        bp = np.empty((T, S), dtype=np.int32)
        bt = np.empty((T, S), dtype=np.int8)
        mu = self.lv * scale
        inv2s2 = 1.0 / (2.0 * sigma ** 2)
        for t0 in range(0, T, chunk):
            xs = x[t0:t0 + chunk]
            E = -((xs[:, None] - mu[None, :]) ** 2) * inv2s2
            for i in range(xs.shape[0]):
                t = t0 + i
                # self
                best = delta + l_self
                pred = np.arange(S, dtype=np.int32)
                typ = np.zeros(S, dtype=np.int8)
                # step
                blk = delta.reshape(4, S1)
                am = blk.argmax(axis=0)
                mx = blk[am, np.arange(S1)]
                v = np.repeat(mx, 4) + l_step + self.lp_step
                p = np.repeat(am.astype(np.int32) * S1 + np.arange(S1, dtype=np.int32), 4)
                upd = v > best
                best = np.where(upd, v, best); pred = np.where(upd, p, pred)
                typ = np.where(upd, np.int8(1), typ)
                # skip
                if w >= 2:
                    blk2 = delta.reshape(16, S2) if w >= 2 and S2 else None
                    if blk2 is not None:
                        am2 = blk2.argmax(axis=0)
                        mx2 = blk2[am2, np.arange(S2)]
                        v = np.repeat(mx2, 16) + l_skip + self.lp_skip
                        p = np.repeat(am2.astype(np.int32) * S2 + np.arange(S2, dtype=np.int32), 16)
                        upd = v > best
                        best = np.where(upd, v, best); pred = np.where(upd, p, pred)
                        typ = np.where(upd, np.int8(2), typ)
                # back
                blkb = delta.reshape(S1, 4)
                amb = blkb.argmax(axis=1)
                mxb = blkb[np.arange(S1), amb]
                v = np.tile(mxb, 4) + l_back
                p = np.tile((np.arange(S1, dtype=np.int32) * 4 + amb.astype(np.int32)), 4)
                upd = v > best
                best = np.where(upd, v, best); pred = np.where(upd, p, pred)
                typ = np.where(upd, np.int8(3), typ)

                delta = best + E[i]
                delta -= delta.max()
                bp[t] = pred
                bt[t] = typ
        # traceback
        s = int(np.argmax(delta))
        states = np.empty(T, dtype=np.int32)
        types = np.empty(T, dtype=np.int8)
        for t in range(T - 1, -1, -1):
            states[t] = s
            types[t] = bt[t, s]
            s = int(bp[t, s])
        return states, types

    def path_to_seq(self, states, types):
        w = self.w
        s0 = int(states[0])
        seq = [(s0 >> (2 * (w - 1 - j))) & 3 for j in range(w)]
        for t in range(1, states.shape[0]):
            ty = types[t]
            s = int(states[t])
            if ty == 1:
                seq.append(s & 3)
            elif ty == 2:
                seq.append((s >> 2) & 3)
                seq.append(s & 3)
            elif ty == 3:
                if len(seq) > w:
                    seq.pop()
        return np.array(seq, dtype=np.int8)

    def posterior_decode(self, x, p_move, sigma, scale):
        """Forward-backward, then per-sample MAP state, collapsed.

        This is the explicit 'marginalise over alignment' decoder: the state
        posterior integrates over every possible number of advanced bases.
        """
        S, S1, S2, w = self.S, self.S1, self.S2, self.w
        T = x.shape[0]
        l_self, l_step, l_skip, l_back = self._trans_consts(p_move)
        mu = self.lv * scale
        inv2s2 = 1.0 / (2.0 * sigma ** 2)

        def emit(t):
            return -((x[t] - mu) ** 2) * inv2s2

        def spread(a):
            """log-sum over all transitions: returns log sum_s a[s] P(s->s')."""
            out = a + l_self
            blk = a.reshape(4, S1)
            m = _lse(blk, axis=0)
            out = _lse2(out, np.repeat(m, 4) + l_step + self.lp_step)
            if w >= 2 and S2:
                blk2 = a.reshape(16, S2)
                m2 = _lse(blk2, axis=0)
                out = _lse2(out, np.repeat(m2, 16) + l_skip + self.lp_skip)
            blkb = a.reshape(S1, 4)
            mb = _lse(blkb, axis=1)
            out = _lse2(out, np.tile(mb, 4) + l_back)
            return out

        def spread_rev(a):
            """log sum_s' P(s->s') a[s'] -- transpose direction."""
            out = a + l_self
            b = a + l_step + self.lp_step
            m = _lse(b.reshape(S1, 4), axis=1)          # over the 4 successors
            out = _lse2(out, np.tile(m, 4))
            if w >= 2 and S2:
                b2 = a + l_skip + self.lp_skip
                m2 = _lse(b2.reshape(S2, 16), axis=1)
                out = _lse2(out, np.tile(m2, 16))
            bb = a + l_back
            mb = _lse(bb.reshape(4, S1), axis=0)
            out = _lse2(out, np.repeat(mb, 4))
            return out

        alpha = np.empty((T, S)); beta = np.empty((T, S))
        a = np.full(S, -np.log(S)) + emit(0)
        a -= a.max(); alpha[0] = a
        for t in range(1, T):
            a = spread(a) + emit(t)
            a -= a.max()
            alpha[t] = a
        b = np.zeros(S); beta[T - 1] = b
        for t in range(T - 2, -1, -1):
            b = spread_rev(b + emit(t + 1))
            b -= b.max()
            beta[t] = b
        post = alpha + beta
        best = post.argmax(axis=1)
        s0 = int(best[0])
        seq = [(s0 >> (2 * (w - 1 - j))) & 3 for j in range(w)]
        prev = s0
        for t in range(1, T):
            s = int(best[t])
            if s == prev:
                continue
            # state changed: emit the newest base of the new k-mer. A two-base
            # jump (skip) emits both; anything wilder is collapsed to one base.
            if (s >> 4) == (prev & (S2 - 1)) if (w >= 2 and S2) else False:
                seq.append((s >> 2) & 3)
            seq.append(s & 3)
            prev = s
        return np.array(seq, dtype=np.int8), post


def _lse(a, axis):
    m = a.max(axis=axis, keepdims=True)
    out = m + np.log(np.exp(a - m).sum(axis=axis, keepdims=True))
    return np.squeeze(out, axis=axis)


def _lse2(a, b):
    m = np.maximum(a, b)
    return m + np.log(np.exp(a - m) + np.exp(b - m))


def decode_hmm(x, spb, w, lv, log_prior=None, sigma_known=None,
               scale_known=None, shift_known=None, q_step=0.90, q_skip=0.05,
               q_back=0.05, posterior=False):
    """Convenience wrapper: calibrate, build HMM, Viterbi (or posterior)."""
    xn, sig, scale = prepare(x, lv, sigma_known, scale_known, shift_known)
    hmm = KmerHMM(w, lv, q_step, q_skip, q_back, log_prior)
    p_move = 1.0 / max(spb, 1.0001)
    if posterior:
        seq, _ = hmm.posterior_decode(xn, p_move, sig, scale)
        return seq
    states, types = hmm.viterbi(xn, p_move, sig, scale)
    return hmm.path_to_seq(states, types)
