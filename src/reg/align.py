"""Alignment, error profiling and consensus.

Base-level accuracy is measured by global (Needleman-Wunsch) alignment of the
called sequence against ground truth, which is the only honest way to score a
decoder that can insert and delete. Substitutions / insertions / deletions are
reported separately, as the spec requires.
"""
from __future__ import annotations

import numpy as np

# minimap2-like DNA scoring. Affine gaps matter here: with a cheap linear gap
# penalty a GARBAGE call aligns to truth at ~42% identity by gap-hopping, which
# is high enough to swamp real signal. Affine gaps (open 5, extend 1) drop that
# random-sequence floor to ~0.3 and are the standard basecalling convention.
MATCH, MISMATCH = 2.0, -3.0
GAP_OPEN, GAP_EXTEND = -5.0, -1.0
NEG_INF = -1e9


def nw_align(a: np.ndarray, b: np.ndarray):
    """Global affine-gap alignment of two int8 code arrays. Returns (ops, stats).

    ops: list of ('M'|'X'|'I'|'D', i, j) with i indexing a (truth) and j b (call)
         'I' = insertion in the CALL (extra base), 'D' = deletion (missing base)
    Row-vectorised Gotoh; fine for the read lengths used here (<= ~2000).
    """
    n, m = a.shape[0], b.shape[0]
    if n == 0 or m == 0:
        return [], {"n_truth": n, "n_call": m, "match": 0,
                    "sub": 0, "ins": m, "dele": n}
    # M = match state, D = gap in call (consume truth), I = gap in truth
    M = np.full((n + 1, m + 1), NEG_INF, dtype=np.float32)
    D = np.full((n + 1, m + 1), NEG_INF, dtype=np.float32)
    I = np.full((n + 1, m + 1), NEG_INF, dtype=np.float32)
    pM = np.zeros((n + 1, m + 1), dtype=np.int8)   # 0 M, 1 D, 2 I
    pD = np.zeros((n + 1, m + 1), dtype=np.int8)   # 0 from M, 1 from D
    pI = np.zeros((n + 1, m + 1), dtype=np.int8)   # 0 from M, 1 from I
    M[0, 0] = 0.0
    for j in range(1, m + 1):
        I[0, j] = GAP_OPEN + GAP_EXTEND * (j - 1)
        pI[0, j] = 1 if j > 1 else 0
    for i in range(1, n + 1):
        D[i, 0] = GAP_OPEN + GAP_EXTEND * (i - 1)
        pD[i, 0] = 1 if i > 1 else 0
    for i in range(1, n + 1):
        sub = np.where(a[i - 1] == b, MATCH, MISMATCH).astype(np.float32)
        prevM, prevD, prevI = M[i - 1], D[i - 1], I[i - 1]
        best_prev = np.maximum(np.maximum(prevM, prevD), prevI)
        M[i, 1:] = best_prev[:-1] + sub
        pM[i, 1:] = np.where(prevD[:-1] >= np.maximum(prevM[:-1], prevI[:-1]), 1,
                             np.where(prevI[:-1] > prevM[:-1], 2, 0))
        openD = prevM + GAP_OPEN
        extD = prevD + GAP_EXTEND
        D[i] = np.maximum(openD, extD)
        pD[i] = (extD > openD).astype(np.int8)
        # I has a left dependency -> scan
        Mi, Ii, pIi = M[i], I[i], pI[i]
        run = NEG_INF
        runp = 0
        for j in range(1, m + 1):
            o = Mi[j - 1] + GAP_OPEN
            e = run + GAP_EXTEND
            if e > o:
                run = e; runp = 1
            else:
                run = o; runp = 0
            Ii[j] = run
            pIi[j] = runp
    # traceback
    i, j = n, m
    state = int(np.argmax([M[n, m], D[n, m], I[n, m]]))
    ops = []
    while i > 0 or j > 0:
        if state == 0:
            ops.append(("M" if a[i - 1] == b[j - 1] else "X", i - 1, j - 1))
            state = int(pM[i, j]); i -= 1; j -= 1
        elif state == 1:
            ops.append(("D", i - 1, -1))
            state = 1 if pD[i, j] == 1 else 0
            i -= 1
        else:
            ops.append(("I", -1, j - 1))
            state = 2 if pI[i, j] == 1 else 0
            j -= 1
        if i == 0 and j > 0:
            state = 2
        elif j == 0 and i > 0:
            state = 1
    ops.reverse()
    stats = {"n_truth": n, "n_call": m,
             "match": sum(1 for o in ops if o[0] == "M"),
             "sub": sum(1 for o in ops if o[0] == "X"),
             "ins": sum(1 for o in ops if o[0] == "I"),
             "dele": sum(1 for o in ops if o[0] == "D")}
    return ops, stats


def error_profile(truth: np.ndarray, call: np.ndarray) -> dict:
    """Per-base error rates, normalised by TRUTH length.

    BASE ACCURACY is defined the standard way,
        acc = 1 - (substitutions + insertions + deletions) / len(truth)
    so that insertions are charged for. Scoring a call against a RANDOM
    sequence of the same length under this definition gives ~0.33 (and less
    than zero for an over-long call), versus ~0.59 for the naive
    matches/len(truth); every reported number carries its own such control.
    """
    ops, st = nw_align(truth, call)
    n = max(1, st["n_truth"])
    err = (st["sub"] + st["ins"] + st["dele"]) / n
    return {
        "acc": 1.0 - err,
        "err": err,
        "match_frac": st["match"] / n,
        "sub_rate": st["sub"] / n,
        "ins_rate": st["ins"] / n,
        "del_rate": st["dele"] / n,
        "n_truth": st["n_truth"], "n_call": st["n_call"],
        "identity": st["match"] / max(1, st["match"] + st["sub"] + st["ins"] + st["dele"]),
    }


def error_profile_ops(truth, call):
    ops, st = nw_align(truth, call)
    n = max(1, st["n_truth"])
    prof = {"acc": 1.0 - (st["sub"] + st["ins"] + st["dele"]) / n,
            "match_frac": st["match"] / n, "sub_rate": st["sub"] / n,
            "ins_rate": st["ins"] / n, "del_rate": st["dele"] / n}
    return ops, prof


# ------------------------------- consensus -------------------------------
def consensus(reads, draft_idx=None, rounds: int = 3) -> np.ndarray:
    """Majority-vote consensus of several called sequences of the SAME molecule.

    Draft-and-align (racon-like, no ground truth anywhere), then ITERATE: each
    round's consensus becomes the next round's draft. Iteration is essential --
    a single round inherits the draft's own indels, and with reads at ~20%
    error a one-round consensus plateaus far below what majority voting should
    deliver (verified against an independent-error control).

    The draft is the median-length read, and insertion slots are voted by "did
    this read insert anything here", taking the modal inserted base, rather
    than requiring reads to agree on the exact inserted tuple -- exact-tuple
    agreement fragments the vote and silently suppresses real insertions.
    """
    reads = [np.asarray(r, dtype=np.int8) for r in reads if len(r) > 0]
    if not reads:
        return np.zeros(0, dtype=np.int8)
    if len(reads) == 1:
        return reads[0]
    if draft_idx is None:
        draft_idx = int(np.argsort([len(r) for r in reads])[len(reads) // 2])
    draft = reads[draft_idx]
    for _ in range(max(1, rounds)):
        new = _consensus_round(draft, reads)
        if new.shape[0] == 0:
            break
        if new.shape[0] == draft.shape[0] and np.array_equal(new, draft):
            break
        draft = new
    return draft


def _consensus_round(draft, reads) -> np.ndarray:
    L = draft.shape[0]
    votes = np.zeros((L, 5), dtype=np.int32)          # A C G T gap
    ins_any = np.zeros(L + 1, dtype=np.int32)         # reads inserting here
    ins_base = [dict() for _ in range(L + 1)]         # modal inserted base
    ins_len = [dict() for _ in range(L + 1)]          # modal insert length
    for r in reads:
        ops, _ = nw_align(draft, r)
        pending = []
        last_col = 0

        def _flush(col, pending):
            if not pending:
                return
            ins_any[col] += 1
            b = int(pending[0])
            ins_base[col][b] = ins_base[col].get(b, 0) + 1
            n_ins = len(pending)
            ins_len[col][n_ins] = ins_len[col].get(n_ins, 0) + 1

        for op, i, j in ops:
            if op in ("M", "X"):
                votes[i, int(r[j])] += 1
                _flush(i, pending); pending = []
                last_col = i + 1
            elif op == "D":
                votes[i, 4] += 1
                _flush(i, pending); pending = []
                last_col = i + 1
            else:  # I
                pending.append(int(r[j]))
        _flush(last_col, pending)

    n = len(reads)
    out = []
    for i in range(L + 1):
        if i < L + 1 and ins_any[i] > n / 2 and ins_base[i]:
            b = max(ins_base[i].items(), key=lambda kv: kv[1])[0]
            k = max(ins_len[i].items(), key=lambda kv: kv[1])[0]
            out.extend([b] * int(k))
        if i < L:
            win = int(np.argmax(votes[i]))
            if win != 4:
                out.append(win)
    return np.array(out, dtype=np.int8)


# --------------------------- homopolymer helpers ---------------------------
def homopolymer_runs(codes: np.ndarray):
    """Return (start, length, base) arrays for maximal runs."""
    c = np.asarray(codes)
    if c.shape[0] == 0:
        return np.zeros(0, int), np.zeros(0, int), np.zeros(0, int)
    change = np.flatnonzero(np.diff(c)) + 1
    starts = np.concatenate([[0], change])
    ends = np.concatenate([change, [c.shape[0]]])
    return starts, (ends - starts), c[starts]


def run_length_calls(truth, call, min_len=2, max_len=12):
    """Match truth homopolymer runs to the called run length via alignment.

    Returns dict run_length -> list of called lengths.
    """
    ops, _ = nw_align(truth, call)
    # map truth index -> aligned call indices
    t2c = {}
    for op, i, j in ops:
        if op in ("M", "X"):
            t2c[i] = j
    starts, lens, bases = homopolymer_runs(truth)
    out = {}
    for s, L, b in zip(starts, lens, bases):
        if L < min_len or L > max_len:
            continue
        # find call span covering the run
        js = [t2c[i] for i in range(s, s + L) if i in t2c]
        if not js:
            continue
        j0, j1 = min(js), max(js)
        # extend across identical called bases at the boundaries
        while j0 - 1 >= 0 and call[j0 - 1] == b:
            j0 -= 1
        while j1 + 1 < call.shape[0] and call[j1 + 1] == b:
            j1 += 1
        called_len = int(np.sum(call[j0:j1 + 1] == b))
        out.setdefault(int(L), []).append(called_len)
    return out
