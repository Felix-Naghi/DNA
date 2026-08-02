"""Deterministic molecule pools for session 11.

WHY THIS FILE EXISTS. `src/reg/s8_grid.py:134` builds every molecule pool as

    rng = np.random.default_rng(SEED + abs(hash(seed_tag)) % 10 ** 6)

with `seed_tag` a Python STRING ("s8", "s10", ...). `hash(str)` is salted by
PYTHONHASHSEED, which CPython randomises per process unless it is pinned.
So the 128-molecule pool that every session-8/9/10 accuracy number was measured
on is a different random draw in every process. Sessions 8-10 are therefore
reproducible only WITHIN one process, never across runs, even though every one
of them declares a fixed seed. Nothing in `src/reg/` is modified here (report10
imported sessions 6-9 as a library and ran them unchanged; that must stay
true), so session 11 builds its own pools from the same primitives with an
INTEGER seed, for which `hash(int) == int` and the draw is fixed.

MEASURED consequence, quantified in P1e/P1f: the pool-to-pool spread of the
C5b headline is of the same order as its reported read-level sem, and the
reported 0.9124 is one draw from that distribution.
"""
from __future__ import annotations

import hashlib

import numpy as np

from src.reg.common import load_genomes
from src.reg.evaluate import read_sampler

POOL_SEED_BASE = 1337000
_CACHE = {}
_SEQS = None


def _seqs():
    global _SEQS
    if _SEQS is None:
        _, _SEQS = load_genomes()
    return _SEQS


def pool(pool_id: int = 0, n: int = 128, read_len: int = 200):
    """A molecule pool that is byte-identical in every process, forever."""
    key = (int(pool_id), int(n), int(read_len))
    if key not in _CACHE:
        rng = np.random.default_rng(POOL_SEED_BASE + int(pool_id))
        _CACHE[key] = read_sampler(_seqs(), n, read_len, rng)
    return _CACHE[key]


def pool_digest(pool_id: int = 0, n: int = 128, read_len: int = 200) -> str:
    r = pool(pool_id, n, read_len)
    return hashlib.md5(np.concatenate(
        [np.asarray(x, dtype=np.int8) for x in r]).tobytes()).hexdigest()


if __name__ == "__main__":
    import sys
    which = sys.argv[1] if len(sys.argv) > 1 else "s11"
    if which == "s11":
        print(pool_digest(0))
    else:
        # the session-8/9/10 path, for the P1e demonstration
        from src.reg.s8_grid import build_reads8
        r, _ = build_reads8(128, 200, which)
        print(hashlib.md5(np.concatenate(
            [np.asarray(x, dtype=np.int8) for x in r]).tobytes()).hexdigest())
