"""SESSION 8 -- decoder ceilings used to decompose the Part V accuracy gap.

Three decoders, all reading the SAME simulated trace, differing only in how
much they are told:

  hmm            session 6/7's iid-Gaussian k-mer HMM. Knows nothing about the
                 true trajectory; must infer the clock from the data.
  oracle_clock   PERFECT CLOCK RECOVERY. Told exactly when the k-mer changed
                 and by how many bases (+1 step, +2 skip, -1 back, 0 stay), but
                 NOT which k-mer. Pools the samples inside each dwell and runs a
                 Viterbi whose transition structure is pinned by the true moves.
                 This is the ceiling any amount of clock-recovery work can reach
                 with this level table and this noise.
  genie         PERFECT CLOCK AND PERFECT CONTEXT. Told the true previous w-1
                 bases at every position and asked only for the newest base,
                 from the pooled observation. This is the ceiling of the LEVEL
                 TABLE ITSELF at the effective per-base SNR: no decoder, however
                 good, can beat it without using a sequence prior.

The gap  hmm -> oracle_clock  is decoder headroom attributable to timing.
The gap  oracle_clock -> genie  is headroom attributable to context/search.
The gap  genie -> 1.0  is the level table's own ambiguity (physics, not code).
"""
from __future__ import annotations

import numpy as np

from .align import error_profile


# ---------------------------------------------------------------- segmentation
def segments_from_pos(pos_of_sample: np.ndarray, factor: int = 1):
    """Contiguous runs of constant position -> (starts, ends, positions).

    `factor` is the block-average decimation factor applied to the trace; the
    position of a decimated sample is taken from the block centre.
    """
    p = np.asarray(pos_of_sample)
    if factor > 1:
        n = (p.shape[0] // factor) * factor
        if n < factor:
            factor = 1
        else:
            p = p[:n].reshape(-1, factor)[:, factor // 2]
    if p.shape[0] == 0:
        return np.array([], int), np.array([], int), np.array([], int)
    chg = np.flatnonzero(np.diff(p) != 0) + 1
    starts = np.concatenate([[0], chg])
    ends = np.concatenate([chg, [p.shape[0]]])
    return starts, ends, p[starts]


def pool_segments(xn: np.ndarray, starts, ends):
    """Per-dwell mean and sample count."""
    n = xn.shape[0]
    starts = np.clip(starts, 0, n)
    ends = np.clip(ends, 0, n)
    keep = ends > starts
    starts, ends = starts[keep], ends[keep]
    cs = np.concatenate([[0.0], np.cumsum(xn.astype(np.float64))])
    cnt = (ends - starts).astype(np.float64)
    mean = (cs[ends] - cs[starts]) / np.maximum(cnt, 1.0)
    return mean, cnt, keep


# ------------------------------------------------------- oracle-clock Viterbi
def oracle_clock_decode(y, cnt, deltas, w, lv, sigma, scale):
    """Viterbi over 4**w k-mer states with the MOVE SEQUENCE known.

    y[i]      pooled observation for dwell i (normalised trace units)
    cnt[i]    number of raw samples pooled -> emission sd = sigma / sqrt(cnt)
    deltas[i] bases advanced entering dwell i (i >= 1): 0, 1, 2 or -1
    """
    S = 4 ** w
    S1 = 4 ** (w - 1)
    S2 = 4 ** (w - 2) if w >= 2 else None
    mu = np.asarray(lv, dtype=np.float64) * scale
    M = y.shape[0]
    if M == 0:
        return np.zeros(0, dtype=np.int8)

    sd = sigma / np.sqrt(np.maximum(cnt, 1.0))
    inv2s2 = 1.0 / (2.0 * np.maximum(sd, 1e-9) ** 2)

    delta = -np.log(S) - ((y[0] - mu) ** 2) * inv2s2[0]
    bp = np.empty((M, S), dtype=np.int32)
    for i in range(1, M):
        d = int(deltas[i])
        if d == 0:
            best = delta.copy()
            pred = np.arange(S, dtype=np.int32)
        elif d == 1:
            blk = delta.reshape(4, S1)
            am = blk.argmax(axis=0)
            mx = blk[am, np.arange(S1)]
            best = np.repeat(mx, 4)
            pred = np.repeat(am.astype(np.int32) * S1
                             + np.arange(S1, dtype=np.int32), 4)
        elif d >= 2 and S2:
            blk2 = delta.reshape(16, S2)
            am2 = blk2.argmax(axis=0)
            mx2 = blk2[am2, np.arange(S2)]
            best = np.repeat(mx2, 16)
            pred = np.repeat(am2.astype(np.int32) * S2
                             + np.arange(S2, dtype=np.int32), 16)
        else:                                   # d == -1 (back)
            blkb = delta.reshape(S1, 4)
            amb = blkb.argmax(axis=1)
            mxb = blkb[np.arange(S1), amb]
            best = np.tile(mxb, 4)
            pred = np.tile(np.arange(S1, dtype=np.int32) * 4
                           + amb.astype(np.int32), 4)
        delta = best - ((y[i] - mu) ** 2) * inv2s2[i]
        delta -= delta.max()
        bp[i] = pred

    s = int(np.argmax(delta))
    states = np.empty(M, dtype=np.int64)
    for i in range(M - 1, -1, -1):
        states[i] = s
        s = int(bp[i, s]) if i > 0 else s

    s0 = int(states[0])
    seq = [(s0 >> (2 * (w - 1 - j))) & 3 for j in range(w)]
    for i in range(1, M):
        d = int(deltas[i])
        s = int(states[i])
        if d == 1:
            seq.append(s & 3)
        elif d >= 2:
            seq.append((s >> 2) & 3)
            seq.append(s & 3)
        elif d == -1:
            if len(seq) > w:
                seq.pop()
    return np.array(seq, dtype=np.int8)


# ------------------------------------------------------------- genie ceiling
def genie_decode(y, cnt, k_true, w, lv, scale, sigma):
    """Newest base only, with the true (w-1)-base context given.

    Returns (n_correct, n_scored). Not an alignment -- a per-position hit rate,
    so it is compared against `acc` as an upper bound, which is fair because a
    genie decoder makes no insertions or deletions by construction.
    """
    mu = np.asarray(lv, dtype=np.float64) * scale
    k = np.asarray(k_true, dtype=np.int64)
    ctx = (k >> 2) << 2                       # true w-1 context, newest slot 0
    cand = ctx[:, None] + np.arange(4)[None, :]
    d = np.abs(y[:, None] - mu[cand])
    call = d.argmin(axis=1)
    truth = (k & 3)
    return int((call == truth).sum()), int(k.shape[0])


# --------------------------------------------------------------- driver glue
def eval_ceilings(r, cfg, lv, truth):
    """Run oracle_clock + genie on one prepared read `r`.

    `r` must come from evaluate7.simulate_and_prepare7 (return_path=True) and
    still carry `pos_of_sample` / `k_of_sample`.
    """
    factor = int(r.get("dec_factor", 1))
    xn = np.asarray(r["xn"], dtype=np.float64) - float(r["shift_cal"])
    starts, ends, positions = segments_from_pos(r["pos_of_sample"], factor)
    y, cnt, keep = pool_segments(xn, starts, ends)
    positions = positions[keep]
    if y.shape[0] < 2:
        return {"acc_oracle_clock": 0.0, "acc_genie": 0.0, "n_dwells": 0}

    deltas = np.concatenate([[0], np.diff(positions)])
    deltas = np.clip(deltas, -1, 2)

    sigma = float(r["sigma_cal"])
    scale = float(r["scale_cal"])
    call = oracle_clock_decode(y, cnt, deltas, cfg.w, lv, sigma, scale)
    acc_oc = error_profile(truth, call)["acc"]

    kmap = np.asarray(r["k_of_sample"])
    if factor > 1:
        n = (kmap.shape[0] // factor) * factor
        kmap = kmap[:n].reshape(-1, factor)[:, factor // 2]
    k_true = kmap[np.clip(starts[keep], 0, kmap.shape[0] - 1)]
    hit, tot = genie_decode(y, cnt, k_true, cfg.w, lv, scale, sigma)

    return {"acc_oracle_clock": float(acc_oc),
            "acc_genie": float(hit / max(tot, 1)),
            "n_dwells": int(y.shape[0]),
            "mean_dwell_samples": float(cnt.mean())}
