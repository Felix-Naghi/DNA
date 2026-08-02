"""The session-13 EIGHTH-BRIEF worker cell for the tasks that DO NOT need base
resolution: composition profiling and DESIGNED-BARCODE reading.

WHY THIS EXISTS. Q54 killed de-novo base resolution on the solid-state pore.
The device is not thereby worthless: sessions 1-5 found coarse screening robust
at 20-30% symbol error, and a barcode you DESIGNED is a detection problem
against a known codebook rather than a sequencing problem. Neither capability
can be read off a per-base accuracy curve, because neither is per-base:

  * COMPOSITION. GC fraction and k-mer profile error are properties of the
    whole consensus. A basecaller that confuses C with T at random damages
    per-base accuracy without moving GC at all; one that is BIASED toward A
    destroys GC while leaving per-base accuracy alone. Only measuring it
    answers it.

  * DESIGNED BARCODES. With a codebook you control, reading is nearest-codeword
    decoding under an edit channel. The relevant number is the identification
    error rate at a given codebook size, not the per-base error rate -- and
    minimum edit distance is a free parameter you buy with barcode length.

Both are measured end-to-end through the SAME pore, the same simulator and the
same decoder as every other item; only the scoring changes.

THE PICKLE TRAP. Not in `q13items.PARTS`, never reloaded -- see `cell38._init38`.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from src.s13.cell59 import _build59, workers_for_w  # noqa: F401
from src.s13.common13 import log
from src.s13.part_q34 import (FRAG_LEN, OFF_SALT, SHOT_HI, SHOT_LO, SPAN_HI,
                              SPAN_LO, TARGET, _event_seed)

BASES = "ACGT"
# fixed flanks so every construct has the same context around the barcode and
# the decoder always has w bases of lead-in. CHOSEN, and identical across the
# whole codebook, so they cannot carry codeword information.
ADAPTER5 = np.array([0, 2, 1, 3, 0, 1, 3, 2, 0, 2, 1, 3], dtype=np.int8)
ADAPTER3 = np.array([3, 1, 2, 0, 3, 2, 0, 1, 3, 1, 2, 0], dtype=np.int8)


# ---------------------------------------------------------------------------
# codebook design
# ---------------------------------------------------------------------------
def _ok_word(w, max_hp=2, gc_lo=0.4, gc_hi=0.6):
    gc = float(np.mean((w == 1) | (w == 2)))
    if not (gc_lo <= gc <= gc_hi):
        return False
    run = 1
    for i in range(1, w.shape[0]):
        run = run + 1 if w[i] == w[i - 1] else 1
        if run > max_hp:
            return False
    return True


def _lev_all(query, mat):
    """Levenshtein distance from `query` to every row of `mat`, vectorised
    across rows. Rows are equal-length codewords; the query is not."""
    n, L = mat.shape
    prev = np.tile(np.arange(L + 1, dtype=np.int32), (n, 1))
    cur = np.empty_like(prev)
    for i, q in enumerate(np.asarray(query, dtype=np.int8)):
        cur[:, 0] = i + 1
        cost = (mat != q).astype(np.int32)
        for j in range(L):
            np.minimum(cur[:, j] + 1, prev[:, j + 1] + 1, out=cur[:, j + 1])
            np.minimum(cur[:, j + 1], prev[:, j] + cost[:, j],
                       out=cur[:, j + 1])
        prev, cur = cur, prev
    return prev[:, L]


def codebook(n_target, length=24, min_dist=6, seed=560001, max_tries=200000):
    """A greedy codebook: `n_target` words of `length` bases, pairwise
    Levenshtein distance >= `min_dist`, no homopolymer above 2, GC in [0.4, 0.6].

    Greedy, so the size achieved is a LOWER BOUND on what exists at that
    distance -- reported as such, never as a capacity.
    """
    rng = np.random.default_rng(int(seed))
    words = np.zeros((0, int(length)), dtype=np.int8)
    tries = 0
    while words.shape[0] < int(n_target) and tries < int(max_tries):
        tries += 1
        w = rng.integers(0, 4, int(length)).astype(np.int8)
        if not _ok_word(w):
            continue
        if words.shape[0] and int(_lev_all(w, words).min()) < int(min_dist):
            continue
        words = np.vstack([words, w[None, :]])
    return words, {"n_requested": int(n_target), "n_achieved": words.shape[0],
                   "length": int(length), "min_dist": int(min_dist),
                   "tries": tries, "seed": int(seed),
                   "greedy_is_a_lower_bound": True}


def gv_bound(length, min_dist, q=4):
    """A Gilbert-Varshamov-style LOWER bound on codebook size at edit distance
    `min_dist`, using the Hamming-ball volume as a (loose) proxy for the edit
    ball. Reported as an order-of-magnitude sanity check on the greedy search,
    never as the answer."""
    from math import comb
    vol = sum(comb(length, i) * (q - 1) ** i for i in range(min_dist))
    return float(q ** length / max(vol, 1.0))


# ---------------------------------------------------------------------------
# the cells
# ---------------------------------------------------------------------------
def _cell56_barcode(job):
    """Read one designed construct `c` times; decode against the codebook.

    Returns per-read identification outcomes AND the depth-vote outcome, so the
    free-coverage question is answered on the same cells.
    """
    t0 = time.time()
    from src.reg.align import error_profile
    from src.s12.coh2 import _mt, map_spec
    from src.s13.cell38 import _one_event
    cw = np.asarray(job["codebook"], dtype=np.int8)
    idx = int(job["word"])
    c = int(job["c"])
    draw = int(job["draw"])
    pore, dg = _build59(dict(job.get("pore") or {}))
    lv = _mt(pore.w, dict(map_spec("s10", draw, 0.55)))
    cfg = pore.as_channel7()
    construct = np.concatenate([ADAPTER5, cw[idx], ADAPTER3]).astype(np.int8)
    full = np.concatenate([np.tile(ADAPTER5, (2,)), cw,
                           np.tile(ADAPTER3, (2,))], axis=None)  # noqa: F841
    calls_all = []
    per_read = []
    for ev in range(c):
        calls, _posts, _st, _su = _one_event(
            construct, pore, lv, cfg, _event_seed(7, draw, idx, ev))
        calls_all.append(np.asarray(calls, dtype=np.int8))
        per_read.append(float(error_profile(construct, calls)["acc"]))

    # nearest-codeword decoding of each read against the FULL codebook, using
    # the whole construct so the flanks anchor the alignment
    cons_mat = np.stack([np.concatenate([ADAPTER5, w, ADAPTER3])
                         for w in cw]).astype(np.int8)
    votes = []
    margins = []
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
            "n_codewords": int(cw.shape[0]),
            "length": int(cw.shape[1]),
            "single_read_id_correct": float((votes == idx).mean()),
            "single_read_base_acc": float(np.mean(per_read)),
            "vote_correct": float(0.0 if tied else (top == idx)),
            "vote_tied": bool(tied),
            "mean_margin": float(np.mean(margins)),
            "secs": time.time() - t0}


def _cell56_profile(job):
    """Read a genome region `c` times and score COMPOSITION, not identity."""
    t0 = time.time()
    from src.reg.align import error_profile
    from src.reg.s8_partB import soft_consensus
    from src.s12.coh2 import _mt, map_spec
    from src.s13.cell38 import _one_event
    from src.s13.part_q34 import regions
    c = int(job["c"])
    pool, draw, site = int(job["pool"]), int(job["draw"]), int(job["site"])
    pore, dg = _build59(dict(job.get("pore") or {}))
    lv = _mt(pore.w, dict(map_spec("s10", draw, 0.55)))
    cfg = pore.as_channel7()
    region = np.asarray(regions(pool)[site], dtype=np.int8)
    target = region[TARGET]
    orng = np.random.default_rng(int(90_000_000 + 1009 * pool + 31 * draw
                                     + 7 * site + OFF_SALT["span"]))
    reads, singles = [], []
    for ev in range(c):
        off = int(orng.integers(SPAN_LO, SPAN_HI + 1))
        bases = region[off:off + FRAG_LEN]
        calls, posts, _st, _su = _one_event(bases, pore, lv, cfg,
                                            _event_seed(pool, draw, site, ev))
        reads.append((calls, posts))
        singles.append(float(error_profile(bases, calls)["acc"]))
    cons = np.asarray(soft_consensus([r[0] for r in reads],
                                     [r[1] for r in reads]), dtype=np.int8)

    def gc(x):
        x = np.asarray(x)
        return float(np.mean((x == 1) | (x == 2))) if x.size else float("nan")

    def kprof(x, k=3):
        x = np.asarray(x, dtype=np.int64)
        if x.size < k:
            return np.zeros(4 ** k)
        idx = np.zeros(x.size - k + 1, dtype=np.int64)
        for j in range(k):
            idx = (idx << 2) | x[j:x.size - k + 1 + j]
        v = np.bincount(idx, minlength=4 ** k).astype(float)
        return v / max(v.sum(), 1.0)

    pt, pc = kprof(target), kprof(cons)
    denom = float(np.linalg.norm(pt) * np.linalg.norm(pc))
    return {"tag": job.get("tag", ""), "c": c, "pool": pool, "draw": draw,
            "site": site,
            "gc_target": gc(target), "gc_consensus": gc(cons),
            "gc_abs_error": abs(gc(cons) - gc(target)),
            "gc_signed_error": float(gc(cons) - gc(target)),
            "kmer3_cosine": (float(np.dot(pt, pc) / denom) if denom > 0
                             else float("nan")),
            "kmer3_l1": float(np.abs(pt - pc).sum()),
            "len_ratio": float(cons.shape[0] / max(target.shape[0], 1)),
            "single_read_acc": float(np.mean(singles)),
            "s_b_channel": float(dg.get("s_b", np.nan)),
            "secs": time.time() - t0}


def _init56(pool_ids):
    from src.s13.part_q34 import _init34
    _init34(pool_ids)


def _run(fn, jobs, label, n_workers=None):
    if not jobs:
        return []
    pool_ids = sorted({int(j.get("pool", 0)) for j in jobs})
    if n_workers is None:
        n_workers = workers_for_w(int((jobs[0].get("pore") or {}).get("w")
                                      or 4))
    t0 = time.time()
    rows = []
    log(f"    [{label}] {len(jobs)} cells / {n_workers} workers")
    with Pool(int(n_workers), initializer=_init56,
              initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(fn, jobs, 1)):
            rows.append(r)
            step = max(1, len(jobs) // 4)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                    f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


def run_barcode(jobs, label="", n_workers=None):
    return _run(_cell56_barcode, jobs, label, n_workers)


def run_profile(jobs, label="", n_workers=None):
    return _run(_cell56_profile, jobs, label, n_workers)


def jobs_barcode(tag, pore_spec, cw, words, c=1, draws=range(8)):
    return [dict(tag=tag, pore=dict(pore_spec), codebook=cw.tolist(),
                 word=int(i), c=int(c), draw=int(d), pool=0)
            for i in words for d in draws]


def jobs_profile(tag, pore_spec, c=1, pools=range(8), draws=range(8),
                 sites=range(4)):
    return [dict(tag=tag, pore=dict(pore_spec), c=int(c), pool=int(p),
                 draw=int(d), site=int(s))
            for p in pools for d in draws for s in sites]


if __name__ == "__main__":
    cw, info = codebook(16, 24, 6)
    print(info, "GV bound:", gv_bound(24, 6))
    r = run_barcode(jobs_barcode("smoke", dict(boost=0.4), cw, range(2), c=3,
                                 draws=[0]), "smoke")
    print(r)
