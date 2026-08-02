"""SESSION 8 -- PART D': decoders that attack the SNR >= 14 contour directly.

The contour was measured with an iid-Gaussian emission model reading
1/f-dominated data through a decoder with no clock model. Part V showed the
second of those is the binding one. Both are attacked here.

  D2(a)  spectral whitening front end
  D2(b)  AR / noise-aware emissions       <- the theoretically correct fix for 1/f
  D2(c)  wavelet denoising / matched filtering
  D2(d)  larger w
  D2(e)  joint velocity estimation (clock recovery) inside the decoder

(a) and (b) are the same operation done at different places, and that is not a
coincidence: for an AR(p) noise model the exact emission likelihood of a k-mer
HMM, ASSUMING the state is constant across the AR window, is an iid Gaussian on
the AR innovations of the trace with the level template scaled by (1 - sum a_k).
So `ar_whiten` implements both, and the only approximation is at state
transitions, which are a 1/spb fraction of samples.

(e) is implemented the way a real nanopore pipeline does it: detect events
(change points) first, pool each event, then run a DURATION-AWARE Viterbi over
events in which the number of bases a given event advanced is a hidden variable
inferred jointly from the event length. That is joint velocity estimation.
"""
from __future__ import annotations

import numpy as np

from .decoders import KmerHMM


# ===========================================================================
# D2(a)/(b)  AR whitening == noise-aware emissions
# ===========================================================================
def ar_fit(resid: np.ndarray, p: int = 4) -> np.ndarray:
    """Yule-Walker AR(p) coefficients of a residual series (Levinson-Durbin)."""
    r = np.asarray(resid, dtype=np.float64)
    r = r - r.mean()
    n = r.shape[0]
    if n < 4 * p + 8 or p < 1:
        return np.zeros(max(p, 0))
    ac = np.correlate(r, r, mode="full")[n - 1: n + p] / n
    if ac[0] <= 0:
        return np.zeros(p)
    ac = ac / ac[0]
    a = np.zeros(p)
    e = 1.0
    for k in range(p):
        acc = ac[k + 1] - float(a[:k] @ ac[k:0:-1]) if k else ac[1]
        kref = acc / max(e, 1e-12)
        kref = float(np.clip(kref, -0.995, 0.995))
        a_new = a.copy()
        a_new[k] = kref
        if k:
            a_new[:k] = a[:k] - kref * a[:k][::-1]
        a = a_new
        e *= (1.0 - kref ** 2)
        if e <= 1e-12:
            break
    # Guard: the whitening gain on a CONSTANT level is (1 - sum a_k). As that
    # approaches zero the filter annihilates the very thing being measured and
    # the emission model blows up. Cap the total at 0.9 so the comparison in
    # D2 measures the method rather than a numerical accident.
    s = float(a.sum())
    if s > 0.9:
        a = a * (0.9 / s)
    return a


def ar_whiten(x: np.ndarray, a: np.ndarray):
    """Apply the AR innovation filter  d_t = x_t - sum_k a_k x_{t-k}.

    Returns (d, gain) where `gain` = 1 - sum a_k is the factor by which a
    CONSTANT level is attenuated -- the level template must be multiplied by it
    for the emission model to stay calibrated.
    """
    a = np.asarray(a, dtype=np.float64)
    p = a.shape[0]
    x = np.asarray(x, dtype=np.float64)
    if p == 0:
        return x, 1.0
    d = x.copy()
    for k in range(1, p + 1):
        d[k:] -= a[k - 1] * x[:-k]
    d[:p] = x[:p] * (1.0 - a.sum())        # avoid an edge transient
    return d, float(1.0 - a.sum())


def decode_ar_hmm(x, spb, w, lv, a, sigma, scale, log_prior=None,
                  q_step=0.90, q_skip=0.05, q_back=0.05, posterior=False):
    """iid-Gaussian k-mer HMM run on the AR innovations of the trace.

    `sigma` must be the innovation sd, not the raw residual sd.
    """
    d, gain = ar_whiten(x, a)
    hmm = KmerHMM(w, lv, q_step, q_skip, q_back, log_prior)
    p_move = 1.0 / max(spb, 1.0001)
    if posterior:
        seq, _ = hmm.posterior_decode(d, p_move, max(sigma, 1e-6), scale * gain)
        return seq
    states, types = hmm.viterbi(d, p_move, max(sigma, 1e-6), scale * gain)
    return hmm.path_to_seq(states, types)


# ===========================================================================
# D2(e)  JOINT VELOCITY ESTIMATION, version 1: ERLANG DWELL DURATIONS
#
# The session-6/7 HMM gives every k-mer a GEOMETRIC dwell distribution, whose
# mode is one sample. That is not a modelling detail -- it is the whole bug.
# A geometric prior assigns its highest probability to the shortest possible
# dwell, so the decoder is free to merge two real dwells (a deletion) or split
# one (an insertion) at almost no cost, and Part V measured the result: 27% of
# bases deleted.
#
# Replacing each k-mer state with R sub-states in series makes the dwell
# ERLANG(R, p) distributed: mean R/p, CV 1/sqrt(R). With R = 4 the CV is 0.5,
# close to the ~0.6 of a real enzyme ratchet, and the mode moves off zero.
# This is joint velocity estimation in its cheapest correct form: the decoder
# now has a model of how long a base takes, and infers the base boundary
# jointly with the base identity.
#
# Cost: the state space grows from 4^w to R*4^w. Everything else is unchanged.
# ===========================================================================
class ErlangKmerHMM:
    """k-mer HMM with Erlang(R) dwell durations instead of geometric."""

    def __init__(self, w, lv, R=4, q_step=0.955, q_skip=0.033, q_back=0.012,
                 log_prior=None):
        self.w = w
        self.R = int(max(1, R))
        self.S = 4 ** w
        self.S1 = 4 ** (w - 1)
        self.S2 = 4 ** (w - 2) if w >= 2 else None
        self.lv = np.asarray(lv, dtype=np.float64)
        tot = q_step + q_skip + q_back
        self.q_step, self.q_skip, self.q_back = (q_step / tot, q_skip / tot,
                                                 q_back / tot)
        base = KmerHMM(w, lv, q_step, q_skip, q_back, log_prior)
        self.lp_step = base.lp_step
        self.lp_skip = base.lp_skip

    def viterbi(self, x, spb, sigma, scale):
        S, S1, S2, R, w = self.S, self.S1, self.S2, self.R, self.w
        T = x.shape[0]
        # p = per-sample sub-state advance probability; mean dwell = R/p = spb
        p = float(np.clip(R / max(spb, 1.0001), 1e-6, 0.999))
        l_stay, l_adv = np.log(1.0 - p), np.log(p)
        l_step = l_adv + np.log(self.q_step)
        l_skip = l_adv + np.log(self.q_skip)
        l_back = l_adv + np.log(self.q_back)
        mu = self.lv * scale
        inv2s2 = 1.0 / (2.0 * sigma ** 2)

        N = S * R
        delta = np.full((S, R), -np.log(N))
        bp = np.empty((T, N), dtype=np.int32)
        bt = np.empty((T, N), dtype=np.int8)
        idx1 = np.arange(S1, dtype=np.int32)
        ar_s = np.arange(S, dtype=np.int32)

        for t in range(T):
            E = -((x[t] - mu) ** 2) * inv2s2            # (S,)
            best = np.empty((S, R))
            pred = np.empty((S, R), dtype=np.int32)
            typ = np.zeros((S, R), dtype=np.int8)

            # stay in the same sub-state
            best[:] = delta + l_stay
            pred[:] = (ar_s[:, None] * R + np.arange(R)[None, :])
            # advance to the next sub-state within the same k-mer
            if R > 1:
                v = delta[:, :-1] + l_adv
                upd = v > best[:, 1:]
                best[:, 1:] = np.where(upd, v, best[:, 1:])
                pred[:, 1:] = np.where(upd,
                                       ar_s[:, None] * R + np.arange(R - 1)[None, :],
                                       pred[:, 1:])
                typ[:, 1:] = np.where(upd, np.int8(1), typ[:, 1:])

            # leave the k-mer: only from the LAST sub-state
            src = delta[:, R - 1]                         # (S,)
            new0 = best[:, 0].copy()
            pred0 = pred[:, 0].copy()
            typ0 = typ[:, 0].copy()
            # step
            blk = src.reshape(4, S1)
            am = blk.argmax(axis=0)
            v = np.repeat(blk[am, idx1], 4) + l_step + self.lp_step
            pr = np.repeat(am.astype(np.int32) * S1 + idx1, 4) * R + (R - 1)
            upd = v > new0
            new0 = np.where(upd, v, new0); pred0 = np.where(upd, pr, pred0)
            typ0 = np.where(upd, np.int8(2), typ0)
            # skip
            if S2:
                blk2 = src.reshape(16, S2)
                am2 = blk2.argmax(axis=0)
                idx2 = np.arange(S2, dtype=np.int32)
                v = np.repeat(blk2[am2, idx2], 16) + l_skip + self.lp_skip
                pr = np.repeat(am2.astype(np.int32) * S2 + idx2, 16) * R + (R - 1)
                upd = v > new0
                new0 = np.where(upd, v, new0); pred0 = np.where(upd, pr, pred0)
                typ0 = np.where(upd, np.int8(3), typ0)
            # back
            blkb = src.reshape(S1, 4)
            amb = blkb.argmax(axis=1)
            v = np.tile(blkb[idx1, amb], 4) + l_back
            pr = np.tile(idx1 * 4 + amb.astype(np.int32), 4) * R + (R - 1)
            upd = v > new0
            new0 = np.where(upd, v, new0); pred0 = np.where(upd, pr, pred0)
            typ0 = np.where(upd, np.int8(4), typ0)

            best[:, 0] = new0; pred[:, 0] = pred0; typ[:, 0] = typ0

            delta = best + E[:, None]
            delta -= delta.max()
            bp[t] = pred.reshape(-1)
            bt[t] = typ.reshape(-1)

        s = int(np.argmax(delta))
        states = np.empty(T, dtype=np.int64)
        types = np.empty(T, dtype=np.int8)
        for t in range(T - 1, -1, -1):
            states[t] = s
            types[t] = bt[t, s]
            s = int(bp[t, s])
        return states // R, types

    def path_to_seq(self, kstates, types):
        w = self.w
        s0 = int(kstates[0])
        seq = [(s0 >> (2 * (w - 1 - j))) & 3 for j in range(w)]
        for t in range(1, kstates.shape[0]):
            ty = int(types[t])
            s = int(kstates[t])
            if ty == 2:
                seq.append(s & 3)
            elif ty == 3:
                seq.append((s >> 2) & 3)
                seq.append(s & 3)
            elif ty == 4:
                if len(seq) > w:
                    seq.pop()
        return np.array(seq, dtype=np.int8)


def decode_erlang(x, spb, w, lv, sigma, scale, R=4, a=None,
                  q_step=0.955, q_skip=0.033, q_back=0.012, log_prior=None):
    """D2(e). Optionally AR-whitens first (D2(b)) -- the two compose."""
    xx = np.asarray(x, dtype=np.float64)
    gain = 1.0
    if a is not None and len(a):
        xx, gain = ar_whiten(xx, a)
    h = ErlangKmerHMM(w, lv, R, q_step, q_skip, q_back, log_prior)
    ks, ty = h.viterbi(xx, spb, max(sigma, 1e-6), scale * gain)
    return h.path_to_seq(ks, ty)


# ===========================================================================
# D2(c)  wavelet denoising (Haar, soft threshold) -- a cheap matched filter
# ===========================================================================
def haar_denoise(x: np.ndarray, levels: int = 3, k: float = 1.0):
    """Undecimated-lite Haar soft thresholding. Keeps level steps, kills the
    high-frequency noise that survives block-averaging."""
    x = np.asarray(x, dtype=np.float64)
    n = x.shape[0]
    m = 1 << int(np.ceil(np.log2(max(n, 2))))
    y = np.concatenate([x, np.full(m - n, x[-1] if n else 0.0)])
    details = []
    cur = y
    for _ in range(levels):
        if cur.shape[0] < 2:
            break
        a = (cur[0::2] + cur[1::2]) / np.sqrt(2.0)
        dd = (cur[0::2] - cur[1::2]) / np.sqrt(2.0)
        details.append(dd)
        cur = a
    for i, dd in enumerate(details):
        sd = 1.4826 * np.median(np.abs(dd - np.median(dd))) + 1e-12
        t = k * sd * np.sqrt(2.0 * np.log(max(dd.shape[0], 2)))
        details[i] = np.sign(dd) * np.maximum(np.abs(dd) - t, 0.0)
    for dd in reversed(details):
        up = np.empty(dd.shape[0] * 2)
        up[0::2] = (cur + dd) / np.sqrt(2.0)
        up[1::2] = (cur - dd) / np.sqrt(2.0)
        cur = up
    return cur[:n]


# ===========================================================================
# D2(e)  JOINT VELOCITY ESTIMATION -- event detection + duration-aware Viterbi
# ===========================================================================
def detect_events(x: np.ndarray, spb: float, thresh: float = 1.6,
                  min_w: int = 2):
    """Sliding-window t-statistic change-point detector (classic nanopore
    event detection). Returns segment boundaries as an index array."""
    x = np.asarray(x, dtype=np.float64)
    n = x.shape[0]
    W = int(np.clip(round(spb / 3.0), min_w, max(min_w, n // 4)))
    if n < 4 * W + 4:
        return np.array([0, n], dtype=np.int64)
    cs = np.concatenate([[0.0], np.cumsum(x)])
    cs2 = np.concatenate([[0.0], np.cumsum(x * x)])

    def block(i0, i1):
        cnt = (i1 - i0).astype(np.float64)
        s = cs[i1] - cs[i0]
        s2 = cs2[i1] - cs2[i0]
        m = s / cnt
        v = np.maximum(s2 / cnt - m * m, 1e-12)
        return m, v

    i = np.arange(W, n - W, dtype=np.int64)
    mL, vL = block(i - W, i)
    mR, vR = block(i, i + W)
    t = np.abs(mR - mL) / np.sqrt((vL + vR) / W + 1e-12)

    # non-maximum suppression over a window of W, above threshold
    cand = np.flatnonzero(t > thresh)
    bounds = []
    last = -10 ** 9
    order = cand[np.argsort(-t[cand])] if cand.size else np.array([], int)
    picked = np.zeros(t.shape[0], dtype=bool)
    for c in order:
        lo, hi = max(0, c - W), min(t.shape[0], c + W + 1)
        if picked[lo:hi].any():
            continue
        picked[c] = True
    bounds = np.flatnonzero(picked) + W
    return np.unique(np.concatenate([[0], bounds, [n]])).astype(np.int64)


def pool_events(x: np.ndarray, bounds: np.ndarray):
    cs = np.concatenate([[0.0], np.cumsum(np.asarray(x, dtype=np.float64))])
    s, e = bounds[:-1], bounds[1:]
    cnt = (e - s).astype(np.float64)
    return (cs[e] - cs[s]) / np.maximum(cnt, 1.0), cnt


def _log_gamma_pdf(n, shape, scale):
    from scipy.special import gammaln
    n = np.maximum(np.asarray(n, dtype=np.float64), 1e-6)
    return ((shape - 1.0) * np.log(n) - n / scale
            - gammaln(shape) - shape * np.log(scale))


def noise_acf(resid: np.ndarray, max_lag: int = 64) -> np.ndarray:
    """Normalised autocorrelation rho_1..rho_K of the noise residual."""
    r = np.asarray(resid, dtype=np.float64)
    r = r - r.mean()
    n = r.shape[0]
    K = int(min(max_lag, max(n // 4, 1)))
    if n < 8 or K < 1:
        return np.zeros(0)
    ac = np.correlate(r, r, mode="full")[n - 1: n + K]
    if ac[0] <= 0:
        return np.zeros(0)
    return ac[1:] / ac[0]


def pooled_sd(sigma: float, cnt: np.ndarray, rho: np.ndarray) -> np.ndarray:
    """sd of the MEAN of n CORRELATED samples.

    var(mean of n) = sigma^2/n * (1 + 2 sum_{k<n} (1 - k/n) rho_k).

    For white noise this is sigma/sqrt(n); for 1/f-dominated noise the sum is
    large and positive, so pooling helps far less than sqrt(n) -- which is
    precisely why an iid-Gaussian emission model is over-confident on pink data
    and why the SNR requirement it produced was inflated. The sum is truncated
    at len(rho) lags [ASSUMED adequate for the corner frequencies swept here].
    """
    cnt = np.asarray(cnt, dtype=np.float64)
    if rho.shape[0] == 0:
        return sigma / np.sqrt(np.maximum(cnt, 1.0))
    K = rho.shape[0]
    k = np.arange(1, K + 1, dtype=np.float64)
    wgt = np.clip(1.0 - k[None, :] / np.maximum(cnt[:, None], 1.0), 0.0, None)
    vif = 1.0 + 2.0 * (wgt * rho[None, :]).sum(axis=1)
    vif = np.maximum(vif, 0.05)
    return sigma * np.sqrt(vif / np.maximum(cnt, 1.0))


def duration_viterbi(y, cnt, w, lv, sigma, scale, spb, dwell_cv=0.6,
                     pi=(0.05, 0.80, 0.12, 0.03), max_delta=3,
                     log_prior=None, sd=None):
    """Viterbi over EVENTS where the number of bases advanced is hidden and
    inferred jointly from the event duration. This is the clock recovery.

    y[i], cnt[i]  pooled level and sample count of event i
    spb           nominal samples per base (the velocity prior)
    dwell_cv      ASSUMED dwell CV -- sets how sharply duration constrains delta
    pi            prior over delta = 0,1,2,3 bases advanced per event
    """
    S = 4 ** w
    S1 = 4 ** (w - 1)
    S2 = 4 ** (w - 2) if w >= 2 else None
    mu = np.asarray(lv, dtype=np.float64) * scale
    M = y.shape[0]
    if M < 2:
        return np.zeros(0, dtype=np.int8)

    k = 1.0 / max(dwell_cv, 0.05) ** 2
    theta = max(spb, 1e-3) / k
    lp = np.log(np.asarray(pi, dtype=np.float64) / np.sum(pi))
    # log P(duration | delta) for each event and each delta
    LD = np.empty((M, max_delta + 1))
    for d in range(max_delta + 1):
        LD[:, d] = _log_gamma_pdf(cnt, max(d, 0.5) * k, theta) + lp[min(d, 3)]
    LD -= LD.max(axis=1, keepdims=True)

    if sd is None:
        sd = sigma / np.sqrt(np.maximum(cnt, 1.0))
    inv2s2 = 1.0 / (2.0 * np.maximum(np.asarray(sd, float), 1e-9) ** 2)

    delta = -np.log(S) - ((y[0] - mu) ** 2) * inv2s2[0]
    bp = np.empty((M, S), dtype=np.int32)
    bt = np.empty((M, S), dtype=np.int8)
    idx1 = np.arange(S1, dtype=np.int32)
    for i in range(1, M):
        # delta = 0 : same k-mer (over-segmentation)
        best = delta + LD[i, 0]
        pred = np.arange(S, dtype=np.int32)
        typ = np.zeros(S, dtype=np.int8)
        # delta = 1 : step
        blk = delta.reshape(4, S1)
        am = blk.argmax(axis=0)
        v = np.repeat(blk[am, idx1], 4) + LD[i, 1]
        p = np.repeat(am.astype(np.int32) * S1 + idx1, 4)
        upd = v > best
        best = np.where(upd, v, best); pred = np.where(upd, p, pred)
        typ = np.where(upd, np.int8(1), typ)
        # delta = 2 : skip
        if S2:
            blk2 = delta.reshape(16, S2)
            am2 = blk2.argmax(axis=0)
            idx2 = np.arange(S2, dtype=np.int32)
            v = np.repeat(blk2[am2, idx2], 16) + LD[i, 2]
            p = np.repeat(am2.astype(np.int32) * S2 + idx2, 16)
            upd = v > best
            best = np.where(upd, v, best); pred = np.where(upd, p, pred)
            typ = np.where(upd, np.int8(2), typ)
        # delta = 3 : double skip (w >= 3 only)
        if max_delta >= 3 and w >= 3:
            S3 = 4 ** (w - 3)
            blk3 = delta.reshape(64, S3)
            am3 = blk3.argmax(axis=0)
            idx3 = np.arange(S3, dtype=np.int32)
            v = np.repeat(blk3[am3, idx3], 64) + LD[i, 3]
            p = np.repeat(am3.astype(np.int32) * S3 + idx3, 64)
            upd = v > best
            best = np.where(upd, v, best); pred = np.where(upd, p, pred)
            typ = np.where(upd, np.int8(3), typ)

        delta = best - ((y[i] - mu) ** 2) * inv2s2[i]
        delta -= delta.max()
        bp[i] = pred
        bt[i] = typ

    s = int(np.argmax(delta))
    states = np.empty(M, dtype=np.int64)
    types = np.empty(M, dtype=np.int8)
    for i in range(M - 1, -1, -1):
        states[i] = s
        types[i] = bt[i, s] if i > 0 else 0
        if i > 0:
            s = int(bp[i, s])

    s0 = int(states[0])
    seq = [(s0 >> (2 * (w - 1 - j))) & 3 for j in range(w)]
    for i in range(1, M):
        d = int(types[i])
        s = int(states[i])
        if d == 1:
            seq.append(s & 3)
        elif d == 2:
            seq.append((s >> 2) & 3)
            seq.append(s & 3)
        elif d == 3:
            seq.append((s >> 4) & 3)
            seq.append((s >> 2) & 3)
            seq.append(s & 3)
    return np.array(seq, dtype=np.int8)


def prep_stats(r, oracle=True, ar_p=8, max_lag=64):
    """Per-read quantities the D' decoders need: normalised trace, calibration,
    AR coefficients and noise autocorrelation.

    `oracle=True` fits the noise model to the true residual, which is the same
    idealisation `oracle_calibration` already makes everywhere in this project
    (it idealises PARAMETER ESTIMATION, not the physics). `oracle=False` fits
    the noise model to the residual of a first-pass HMM decode instead, which
    uses nothing the decoder does not have.
    """
    xn = np.asarray(r["xn"], dtype=np.float64) - float(r["shift_cal"])
    sc, sg, spb = float(r["scale_cal"]), float(r["sigma_cal"]), float(r["spb_dec"])
    if oracle:
        cl = np.asarray(r["clean_dec"], dtype=np.float64)[:xn.shape[0]]
        resid = xn[:cl.shape[0]] - sc * cl
    else:
        resid = xn - np.median(xn)
    a = ar_fit(resid, ar_p)
    rho = noise_acf(resid, max_lag)
    innov_sd = float(np.std(ar_whiten(resid, a)[0])) if len(a) else sg
    return {"xn": xn, "scale": sc, "sigma": sg, "spb": spb,
            "a": a, "rho": rho, "innov_sd": max(innov_sd, 1e-6)}


def decode_variant(r, cfg, lv, kind, st=None, log_prior=None):
    """Dispatch one of the Part D' decoder variants on a prepared read."""
    from .evaluate import decode as decode6
    st = st or prep_stats(r)
    xn, sc, sg, spb = st["xn"], st["scale"], st["sigma"], st["spb"]
    w = cfg.w
    if kind == "hmm":                       # session 6/7 baseline, verbatim
        return decode6(r, cfg, lv, "hmm", log_prior)
    if kind == "hmm_tuned":                 # transition priors matched: FREE
        h = KmerHMM(w, lv, 0.969, 0.030, 0.001, log_prior)
        s, t = h.viterbi(xn, 1.0 / max(spb, 1.0001), sg, sc)
        return h.path_to_seq(s, t)
    if kind == "erlang":                    # D2(e) duration model
        return decode_erlang(xn, spb, w, lv, sg, sc, R=3, q_step=0.969,
                             q_skip=0.030, q_back=0.001, log_prior=log_prior)
    if kind == "erlang4":
        return decode_erlang(xn, spb, w, lv, sg, sc, R=4, q_step=0.969,
                             q_skip=0.030, q_back=0.001, log_prior=log_prior)
    if kind == "whiten":                    # D2(a)/(b) AR whitening
        d, g = ar_whiten(xn, st["a"])
        h = KmerHMM(w, lv, 0.969, 0.030, 0.001, log_prior)
        s, t = h.viterbi(d, 1.0 / max(spb, 1.0001), st["innov_sd"], sc * g)
        return h.path_to_seq(s, t)
    if kind == "denoise":                   # D2(c) wavelet soft threshold
        d = haar_denoise(xn, levels=2, k=0.8)
        sg2 = max(sg * 0.8, 1e-6)
        h = KmerHMM(w, lv, 0.969, 0.030, 0.001, log_prior)
        s, t = h.viterbi(d, 1.0 / max(spb, 1.0001), sg2, sc)
        return h.path_to_seq(s, t)
    if kind == "events":                    # D2(e) hard segmentation
        return decode_events(xn, spb, w, lv, sg, sc, thresh=3.0, rho=st["rho"])
    raise ValueError(kind)


def decode_events(x, spb, w, lv, sigma, scale, dwell_cv=0.6, thresh=1.6,
                  rho=None, log_prior=None, denoise=False, return_events=False):
    """Full D2(e) pipeline.

    Event detection runs on the RAW normalised trace, not on the whitened one:
    whitening turns level steps into impulses and destroys exactly the
    statistic the change-point detector uses. The noise correlation is instead
    handled where it belongs -- in the emission variance of the pooled event,
    via `pooled_sd`. That is D2(b) applied at the event level rather than the
    sample level, and it is the correct pairing.
    """
    xx = np.asarray(x, dtype=np.float64)
    if denoise:
        xx = haar_denoise(xx, levels=2, k=0.8)
    b = detect_events(xx, spb, thresh)
    y, cnt = pool_events(xx, b)
    sd = pooled_sd(sigma, cnt, rho if rho is not None else np.zeros(0))
    seq = duration_viterbi(y, cnt, w, lv, sigma, scale, spb,
                           dwell_cv=dwell_cv, log_prior=log_prior, sd=sd)
    if return_events:
        return seq, b, y, cnt, sd
    return seq
