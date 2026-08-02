"""Q2.4 -- HIGH-PASS-TOLERANT DECODING: track the drifting baseline as a
latent state instead of assuming a fixed level.

The session 6/7/8 HMM emits N(level[k] * scale, sigma) with a level table
pinned to an absolute, per-read-calibrated zero. Under 1/f noise that zero is
not constant: the baseline wanders on the timescale of the read, and every
wander of order the k-mer level spread is read by the decoder as a level
change, i.e. as a state transition. That is the mechanism behind the insertion
blow-up session 7 measured (ins rate 0.062 -> 0.319 when the 1/f band was
opened up).

Session 8's Part D2 tried to fix this by FILTERING (AR whitening, wavelet
denoising, median detrending) and every variant lost, for the reason D2
identified: the signal is a DC level, so any high-pass that removes the drift
removes the signal with it.

The remaining option is the one D2 did not try: do not filter, INFER. Make the
baseline an explicit latent variable and marginalise/maximise over it jointly
with the sequence. Then a slow common-mode excursion is explained by the
baseline state -- which costs a transition penalty proportional to how fast it
moved -- rather than by a spurious k-mer transition. The signal is untouched
because nothing is subtracted from the trace; the model simply has somewhere
else to put the drift.

IMPLEMENTATION: joint Viterbi over the product state (k-mer, baseline bin).

  states     4**w k-mers  x  B baseline bins spanning +/- `span` * sigma_level
  emission   N(lv[k]*scale + b_level[j], sigma)
  transition (k-mer transition, as in KmerHMM) x (baseline random walk)
             baseline moves at most one bin per sample, with
                 log P(stay) = log(1 - 2p_b),  log P(+-1 bin) = log(p_b)
             p_b is set from the EXPECTED drift rate: over one sample the
             1/f baseline moves by roughly sigma_drift * sqrt(dt / tau), so
             p_b is derived from the channel rather than tuned. A decoder that
             had to be tuned per operating point would not be a fair
             comparison against the tuned HMM.

COST: B times the state space, so B times the compute and B times the memory
for the backpointers. B = 9 is used by default, which is ~9x the tuned HMM --
real but affordable. The baseline grid is the approximation being made, and it
is the honest one to make: a Kalman filter would be exact for a GAUSSIAN
baseline but the k-mer state is discrete, so the joint posterior is a mixture
with 4**w components per step and there is no exact finite-dimensional filter.
A Rao-Blackwellised particle filter is the other option; a discrete grid is
deterministic, seed-independent and cheaper, so it is what is used, and the
grid resolution is swept to show the answer is not a discretisation artefact.

The comparison is against `hmm_tuned` on the IDENTICAL simulated read, so the
only difference is the decoder.
"""
from __future__ import annotations

import numpy as np

from src.reg.decoders import KmerHMM


def baseline_grid(n_bins: int, span: float):
    """Symmetric baseline offsets, in units of the (unit-spread) level table."""
    n_bins = max(int(n_bins), 1)
    if n_bins == 1:
        return np.zeros(1)
    return np.linspace(-span, span, n_bins)


def decode_baseline_hmm(x, spb, w, lv, sigma, scale, log_prior=None,
                        q_step=0.969, q_skip=0.030, q_back=0.001,
                        n_bins=9, span=1.5, p_bin=None, drift_rate=None,
                        return_baseline=False):
    """Joint Viterbi over (k-mer, baseline bin).

    x        normalised trace, offset already removed
    spb      samples per base of `x`
    sigma    per-sample emission sd, in normalised units
    scale    level-table scale
    n_bins   baseline grid size, B
    span     grid half-width in level-table units
    p_bin    per-sample probability of moving one baseline bin. If None it is
             DERIVED from `drift_rate` (the rms baseline movement per sample in
             level units), which the caller takes from the channel -- so this
             decoder has no free parameter fitted to the answer.
    """
    x = np.asarray(x, dtype=np.float64)
    T = x.shape[0]
    S = 4 ** w
    B = max(int(n_bins), 1)
    if T == 0:
        return np.zeros(0, dtype=np.int8)
    if B == 1:                       # degenerates exactly to the tuned HMM
        h = KmerHMM(w, lv, q_step, q_skip, q_back, log_prior)
        s, t = h.viterbi(x, 1.0 / max(spb, 1.0001), sigma, scale)
        return h.path_to_seq(s, t)

    b_off = baseline_grid(B, span)
    dbin = float(b_off[1] - b_off[0])
    if p_bin is None:
        if drift_rate is None:
            drift_rate = 0.02 * dbin      # near-static fallback; flagged below
        # random walk matched in variance: per sample var = drift_rate**2,
        # a +-1-bin walk with probability p each way has var = 2 p dbin**2
        p_bin = float(np.clip(drift_rate ** 2 / (2.0 * dbin ** 2), 1e-6, 0.30))
    l_stay_b = np.log(max(1.0 - 2.0 * p_bin, 1e-9))
    l_move_b = np.log(max(p_bin, 1e-12))

    h = KmerHMM(w, lv, q_step, q_skip, q_back, log_prior)
    S1, S2 = h.S1, h.S2
    p_move = float(np.clip(1.0 / max(spb, 1.0001), 1e-6, 0.999))
    l_self = np.log(1 - p_move)
    l_step = np.log(p_move) + np.log(h.q_step)
    l_skip = np.log(p_move) + np.log(h.q_skip)
    l_back = np.log(p_move) + np.log(h.q_back)
    mu = np.asarray(lv, dtype=np.float64) * scale        # (S,)
    inv2s2 = 1.0 / (2.0 * max(sigma, 1e-9) ** 2)

    # delta[b, s]
    delta = np.full((B, S), -np.log(S * B))
    bp_s = np.empty((T, B, S), dtype=np.int32)     # predecessor k-mer state
    bp_b = np.empty((T, B, S), dtype=np.int8)      # predecessor baseline bin
    bt = np.empty((T, B, S), dtype=np.int8)        # transition type

    idxS = np.arange(S, dtype=np.int32)
    for t in range(T):
        # ---- baseline random walk: max over the 3 reachable predecessors ----
        cand = np.empty((3, B, S))
        cand[0] = delta + l_stay_b
        cand[1] = np.full((B, S), -np.inf)
        cand[1][1:] = delta[:-1] + l_move_b        # came from bin below
        cand[2] = np.full((B, S), -np.inf)
        cand[2][:-1] = delta[1:] + l_move_b        # came from bin above
        which = cand.argmax(axis=0)
        d_after_b = np.take_along_axis(cand, which[None], axis=0)[0]
        from_bin = (np.arange(B, dtype=np.int8)[:, None]
                    + np.array([0, -1, 1], dtype=np.int8)[which])

        # ---- k-mer transition, applied per baseline bin (vectorised over B) --
        best = d_after_b + l_self
        pred = np.broadcast_to(idxS, (B, S)).copy()
        typ = np.zeros((B, S), dtype=np.int8)

        blk = d_after_b.reshape(B, 4, S1)
        am = blk.argmax(axis=1)                                   # (B, S1)
        mx = np.take_along_axis(blk, am[:, None, :], axis=1)[:, 0]
        v = np.repeat(mx, 4, axis=1) + l_step + h.lp_step[None, :]
        p = np.repeat(am.astype(np.int32) * S1
                      + np.arange(S1, dtype=np.int32)[None, :], 4, axis=1)
        upd = v > best
        best = np.where(upd, v, best); pred = np.where(upd, p, pred)
        typ = np.where(upd, np.int8(1), typ)

        if w >= 2 and S2:
            blk2 = d_after_b.reshape(B, 16, S2)
            am2 = blk2.argmax(axis=1)
            mx2 = np.take_along_axis(blk2, am2[:, None, :], axis=1)[:, 0]
            v = np.repeat(mx2, 16, axis=1) + l_skip + h.lp_skip[None, :]
            p = np.repeat(am2.astype(np.int32) * S2
                          + np.arange(S2, dtype=np.int32)[None, :], 16, axis=1)
            upd = v > best
            best = np.where(upd, v, best); pred = np.where(upd, p, pred)
            typ = np.where(upd, np.int8(2), typ)

        blkb = d_after_b.reshape(B, S1, 4)
        amb = blkb.argmax(axis=2)
        mxb = np.take_along_axis(blkb, amb[:, :, None], axis=2)[:, :, 0]
        v = np.tile(mxb, (1, 4)) + l_back
        p = np.tile(np.arange(S1, dtype=np.int32)[None, :] * 4
                    + amb.astype(np.int32), (1, 4))
        upd = v > best
        best = np.where(upd, v, best); pred = np.where(upd, p, pred)
        typ = np.where(upd, np.int8(3), typ)

        # ---- emission: level + baseline offset ----
        E = -((x[t] - (mu[None, :] + b_off[:, None])) ** 2) * inv2s2
        delta = best + E
        delta -= delta.max()

        bp_s[t] = pred
        bp_b[t] = np.take_along_axis(from_bin, pred, axis=1)
        bt[t] = typ

    # ---- traceback over the product state ----
    flat = int(np.argmax(delta))
    b, s = divmod(flat, S)
    states = np.empty(T, dtype=np.int32)
    types = np.empty(T, dtype=np.int8)
    bins = np.empty(T, dtype=np.int16)
    for t in range(T - 1, -1, -1):
        states[t] = s
        types[t] = bt[t, b, s]
        bins[t] = b
        s2 = int(bp_s[t, b, s]); b2 = int(bp_b[t, b, s])
        s, b = s2, int(np.clip(b2, 0, B - 1))

    seq = h.path_to_seq(states, types)
    if return_baseline:
        return seq, b_off[bins]
    return seq


def drift_rate_from_cfg(cfg, spb_dec: float, n_bases: int = 200) -> float:
    """Per-sample rms baseline movement, in LEVEL-SPREAD units, implied by the
    channel -- so the decoder's random-walk rate is derived, not fitted.

    Two contributions, both already in the simulator:
      * the OU baseline: sigma = cfg.drift_sigma level units, correlation time
        cfg.drift_tau seconds -> per-sample rms step
        sigma * sqrt(2 * dt / tau) for dt << tau.
      * the 1/f noise itself, whose in-band power below ~1/(10 dwell) behaves
        as a slow common-mode wander. Charged as the noise power below a
        decade under the per-base rate, converted to level units.
    """
    dt = 1.0 / max(cfg.f_sample / max(1.0, cfg.samples_per_base() / spb_dec),
                   1e-9)
    ou = cfg.drift_sigma * np.sqrt(min(1.0, 2.0 * dt / max(cfg.drift_tau, 1e-9)))
    f_lo, _ = cfg.band(n_bases)
    f_slow = max(cfg.v_bases / 10.0, f_lo * 1.001)
    psd = cfg.psd()
    slow_pA = np.sqrt(max(psd.var_in_band(f_lo, f_slow), 0.0))
    slow_lv = slow_pA / max(cfg.sigma_level(), 1e-12)
    # convert an in-band rms wander into a per-sample step of a random walk
    # that would accumulate that much over one correlation time 1/f_slow
    n_steps = max(1.0, 1.0 / (f_slow * max(dt, 1e-12)))
    slow_step = slow_lv / np.sqrt(n_steps)
    return float(np.sqrt(ou ** 2 + slow_step ** 2))
