"""Q2.3 -- DC-FREE LINE CODING FOR DESIGNED TEMPLATES.

For barcode reading you control the sequence, which changes the problem. Base
calling has to recover an arbitrary DC-valued signal; barcode reading only has
to distinguish M known templates. So the payload can be placed at frequencies
where 1/f is weak, exactly as a line code does on a copper link: Manchester,
8b/10b and their relatives exist because transformer- and capacitor-coupled
channels cannot pass DC either.

CONSTRUCTION. The quantity that must be DC-balanced is NOT the base
composition, it is the k-mer LEVEL TRACE -- what the pore actually reports. So
a candidate barcode is scored by the imbalance of its level trace over blocks
of length `block`:

    imbalance(s) = mean_over_blocks( | mean(level trace in block) | )

and the code is built by rejection sampling against that score, with a
mutual-separation constraint so the M chosen barcodes stay distinguishable
from each other. `block` is the design knob that is optimised against the noise
PSD: short blocks push the payload to high frequency (good against 1/f, bad
against white, since less energy per symbol), long blocks do the reverse. The
optimum block length is therefore a real prediction of the noise model and is
swept, not assumed.

CONTROL. The same M, the same length, the same everything, but drawn
UNCONSTRAINED. If DC-free coding does nothing, the two curves lie on top of
each other -- and that is a perfectly good result to report.

TWO DECODERS, both reported:
  edit   HMM base call, then nearest template by edit distance. This is what
         a real pipeline does and it is robust to the large timing jitter of a
         braked motor.
  match  high-pass the trace, then correlate against each template's expected
         level trace at several time scalings. This is the decoder the line
         code is FOR: it never estimates a DC level, so 1/f below the block
         rate cannot reach it. It is fragile to timing jitter, which is the
         honest cost of using it.
"""
from __future__ import annotations

import numpy as np

from src.reg.levels import kmer_index, level_table


def level_trace(bases: np.ndarray, w: int, lv: np.ndarray) -> np.ndarray:
    """The per-base k-mer level sequence a template would produce."""
    k = kmer_index(np.asarray(bases, dtype=np.int8), w)
    return np.asarray(lv, dtype=np.float64)[k]


def dc_imbalance(bases, w, lv, block: int) -> float:
    t = level_trace(bases, w, lv)
    if t.shape[0] < block or block < 1:
        return float(abs(t.mean())) if t.shape[0] else 0.0
    n = (t.shape[0] // block) * block
    return float(np.abs(t[:n].reshape(-1, block).mean(axis=1)).mean())


def hamming_min(cand: np.ndarray, chosen) -> int:
    if not chosen:
        return len(cand)
    return int(min((cand != c).sum() for c in chosen))


def build_code(n_codes: int, length: int, w: int, lv, block: int, rng,
               dc_free: bool = True, n_candidates: int = 4000,
               min_sep_frac: float = 0.35):
    """Return (codes, stats). `dc_free=False` builds the unconstrained control.

    Both arms use the SAME candidate pool size and the SAME mutual-separation
    constraint, so the only difference between them is whether the DC score is
    used to rank. That keeps the comparison about the line code and not about
    how hard each arm searched.
    """
    cands = rng.integers(0, 4, size=(int(n_candidates), int(length))
                         ).astype(np.int8)
    if dc_free:
        score = np.array([dc_imbalance(c, w, lv, block) for c in cands])
        order = np.argsort(score)
    else:
        order = rng.permutation(cands.shape[0])
    min_sep = max(1, int(min_sep_frac * length))
    chosen, chosen_score = [], []
    for i in order:
        c = cands[i]
        if hamming_min(c, chosen) < min_sep:
            continue
        chosen.append(c)
        chosen_score.append(dc_imbalance(c, w, lv, block))
        if len(chosen) >= n_codes:
            break
    # If the separation constraint starves the pool, relax it once and record
    # that we did -- silently returning fewer codes would corrupt the gate.
    relaxed = False
    if len(chosen) < n_codes:
        relaxed = True
        for i in order:
            c = cands[i]
            if any((c == d).all() for d in chosen):
                continue
            chosen.append(c)
            chosen_score.append(dc_imbalance(c, w, lv, block))
            if len(chosen) >= n_codes:
                break
    codes = np.array(chosen[:n_codes], dtype=np.int8)
    seps = []
    for a in range(codes.shape[0]):
        for b in range(a + 1, codes.shape[0]):
            seps.append(int((codes[a] != codes[b]).sum()))
    stats = {
        "n_codes": int(codes.shape[0]),
        "length": int(length),
        "block": int(block),
        "dc_free": bool(dc_free),
        "mean_dc_imbalance": float(np.mean(chosen_score[:n_codes])),
        "min_separation": int(min(seps)) if seps else 0,
        "mean_separation": float(np.mean(seps)) if seps else 0.0,
        "separation_relaxed": relaxed,
    }
    return codes, stats


# --------------------------------------------------------------- decoders
def _edit_distance(a, b, cap=None):
    """Levenshtein with a band; `cap` short-circuits hopeless comparisons."""
    a = np.asarray(a, dtype=np.int8); b = np.asarray(b, dtype=np.int8)
    n, m = a.shape[0], b.shape[0]
    if n == 0:
        return m
    if m == 0:
        return n
    prev = np.arange(m + 1, dtype=np.int32)
    cur = np.empty(m + 1, dtype=np.int32)
    for i in range(1, n + 1):
        cur[0] = i
        ai = a[i - 1]
        # vectorised inner recurrence is not possible (cur[j] depends on
        # cur[j-1]); the arrays are short (<= a few hundred) so this is fine.
        for j in range(1, m + 1):
            sub = prev[j - 1] + (ai != b[j - 1])
            cur[j] = min(sub, prev[j] + 1, cur[j - 1] + 1)
        prev, cur = cur, prev
        if cap is not None and prev.min() > cap:
            return int(cap + 1)
    return int(prev[m])


def call_by_edit(call, codes):
    """Nearest template by edit distance, batched over all M codes at once.

    The DP recurrence is sequential in j (cur[j] needs cur[j-1]) but embarrassingly
    parallel across codes, so the code axis is vectorised and only the two short
    loops remain. That is ~M times faster than calling `_edit_distance` in a
    Python loop, which matters because Q2.3 needs thousands of trials to bound an
    error rate below 1e-3.
    """
    a = np.asarray(call, dtype=np.int16)
    C = np.asarray(codes, dtype=np.int16)
    M, L = C.shape
    n = a.shape[0]
    if n == 0:
        return 0, [L] * M
    prev = np.tile(np.arange(L + 1, dtype=np.int32), (M, 1))
    cur = np.empty_like(prev)
    for i in range(1, n + 1):
        cur[:, 0] = i
        neq = (C != a[i - 1]).astype(np.int32)        # (M, L)
        for j in range(1, L + 1):
            v = prev[:, j - 1] + neq[:, j - 1]
            np.minimum(v, prev[:, j] + 1, out=v)
            np.minimum(v, cur[:, j - 1] + 1, out=v)
            cur[:, j] = v
        prev, cur = cur, prev
    d = prev[:, L]
    return int(np.argmin(d)), d.tolist()


def highpass(x: np.ndarray, block: int) -> np.ndarray:
    """Block-mean removal -- the matched filter's front end. This is the ONLY
    place a high-pass is applied in this project, and it is legitimate here
    precisely because the line code guarantees the payload survives it."""
    x = np.asarray(x, dtype=np.float64)
    n = x.shape[0]
    b = max(int(block), 1)
    if b <= 1 or n < 2 * b:
        return x - x.mean()
    k = np.ones(b) / b
    m = np.convolve(x, k, mode="same")
    return x - m


def call_by_match(xn, spb, codes, w, lv, block, scales=(0.8, 0.9, 1.0, 1.1, 1.25)):
    """Correlate the high-passed trace against each template's level trace.

    Templates are stretched to `spb` samples per base and tried at several time
    scalings, because a braked motor's rate is only nominal. No DC level is
    ever estimated, which is the point.
    """
    y = highpass(xn, int(max(1, round(block * spb))))
    ny = np.linalg.norm(y) + 1e-12
    best_i, best_r = 0, -np.inf
    allr = []
    for i, c in enumerate(codes):
        t = level_trace(c, w, lv)
        r_best = -np.inf
        for s in scales:
            reps = max(1, int(round(spb * s)))
            tt = np.repeat(t, reps)
            tt = highpass(tt, int(max(1, round(block * spb))))
            if tt.shape[0] < 8:
                continue
            # normalised cross-correlation, best lag
            cc = np.correlate(y, tt, mode="valid")
            if cc.shape[0] == 0:
                cc = np.correlate(tt, y, mode="valid")
                if cc.shape[0] == 0:
                    continue
            r = float(cc.max() / (ny * (np.linalg.norm(tt) + 1e-12)))
            r_best = max(r_best, r)
        allr.append(r_best)
        if r_best > best_r:
            best_r, best_i = r_best, i
    return best_i, allr
