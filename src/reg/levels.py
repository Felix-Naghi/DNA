"""k-mer -> current-level tables (the pore's transfer function).

Three level functions, per the session spec:
  (a) 'sw'     SW-count: level = number of Strong (G/C) bases in the window.
  (b) 'swpos'  position-weighted SW: same but weighted by constriction profile.
  (c) 'full4'  FULL 4-letter lookup over 4**w k-mers.   <- mandatory this session

full4 construction (documented choice, all parameters exposed):

    level(kmer) = sum_j  g_j * c[base_j]      (additive, position-weighted)
                + rho * eps(kmer)             (idiosyncratic non-additive term)

  g_j : constriction sensitivity profile, a Gaussian bump over the w window
        positions (the pore does not read all w bases equally -- MspA-like,
        1-2 bases dominate). Normalised to sum 1.
  c   : per-base contribution. Default values
            A = +1.00, G = +0.60, C = -0.80, T = -0.90
        chosen so that the C/T separation is ~5% of the A..T span. If the span
        is mapped onto a realistic ~60 pA k-mer level range, C/T sit ~3 pA
        apart -- matching the "C/T are the confusable pair, ~3 pA" claim
        carried into this session from prior work. Purine/pyrimidine is the
        dominant axis, exactly as in real pore models.
  rho : weight of the sequence-idiosyncratic (non-additive) component. Real
        k-mer models are strongly non-additive; rho is swept as a sensitivity.

The table is standardised to zero mean / unit std ACROSS K-MERS, so that
`snr` in the channel means (level spread across k-mers) / (noise sigma) and is
directly comparable between level functions and window sizes.
"""
from __future__ import annotations

import numpy as np

from .common import SEED

# per-base contribution (see module docstring)
BASE_C = {"A": 1.00, "C": -0.80, "G": 0.60, "T": -0.90}
C_VEC = np.array([BASE_C[b] for b in "ACGT"], dtype=np.float64)

# SW map: G,C -> 1 (Strong), A,T -> 0 (Weak)  in ACGT index order
SW_VEC = np.array([0, 1, 1, 0], dtype=np.float64)


def constriction_profile(w: int, center_frac: float = 0.5, width: float = 0.9) -> np.ndarray:
    """Gaussian sensitivity over the w window positions, normalised to sum 1."""
    j = np.arange(w, dtype=np.float64)
    c = center_frac * (w - 1)
    g = np.exp(-0.5 * ((j - c) / max(width, 1e-6)) ** 2)
    return g / g.sum()


def kmer_bases(w: int) -> np.ndarray:
    """(4**w, w) int8 array: row i = the base codes of k-mer index i,
    with position 0 = oldest base, position w-1 = newest."""
    n = 4 ** w
    idx = np.arange(n, dtype=np.int64)
    out = np.empty((n, w), dtype=np.int8)
    for j in range(w):
        shift = 2 * (w - 1 - j)
        out[:, j] = (idx >> shift) & 3
    return out


def level_table(w: int, kind: str = "full4", rho: float = 0.55,
                center_frac: float = 0.5, width: float = 0.9,
                seed: int = SEED) -> np.ndarray:
    """Return float64 array of length 4**w, standardised to mean 0 / std 1."""
    kb = kmer_bases(w)
    g = constriction_profile(w, center_frac, width)
    if kind == "sw":
        lv = SW_VEC[kb].sum(axis=1)
    elif kind == "swpos":
        lv = (SW_VEC[kb] * g).sum(axis=1)
    elif kind == "full4":
        add = (C_VEC[kb] * g).sum(axis=1)
        add = (add - add.mean()) / (add.std() + 1e-12)
        eps = np.random.default_rng(seed + 991 * w).normal(0, 1, 4 ** w)
        lv = np.sqrt(max(1e-12, 1 - rho ** 2)) * add + rho * eps
    else:
        raise ValueError(f"unknown level kind {kind!r}")
    lv = np.asarray(lv, dtype=np.float64)
    s = lv.std()
    return (lv - lv.mean()) / (s if s > 1e-12 else 1.0)


def kmer_index(codes: np.ndarray, w: int) -> np.ndarray:
    """Rolling k-mer index. Returns length len(codes)-w+1 int64 array;
    element i corresponds to the window ending at base i+w-1."""
    c = codes.astype(np.int64)
    n = c.shape[0]
    if n < w:
        return np.zeros(0, dtype=np.int64)
    idx = c[: n - w + 1].copy()
    for j in range(1, w):
        idx = idx * 4 + c[j: n - w + 1 + j]
    return idx


# ------------------------- discriminability (Part 7a) -------------------------
def dprime_matrix(lv: np.ndarray, sigma: float) -> np.ndarray:
    """Pairwise d' = |mu_i - mu_j| / sigma for a level table."""
    return np.abs(lv[:, None] - lv[None, :]) / sigma


def separable_fraction(lv: np.ndarray, sigma: float, dmin: float = 2.0) -> dict:
    """How much of a level table is resolvable at d' > dmin.

    Reports two complementary measures:
      pair_frac      fraction of all k-mer PAIRS separated at d' > dmin
      n_clusters     number of level clusters when k-mers closer than
                     dmin*sigma are merged (single-linkage on the 1-D level
                     axis) -- i.e. the effective number of DISTINGUISHABLE
                     levels, which is the quantity that bounds base resolution.
      isolated_frac  fraction of k-mers whose nearest neighbour is > dmin*sigma
                     away (individually resolvable k-mers)
    """
    n = lv.shape[0]
    order = np.sort(lv)
    gaps = np.diff(order)
    thr = dmin * sigma
    n_clusters = int(1 + (gaps > thr).sum())
    # nearest-neighbour distance for each k-mer
    nn = np.full(n, np.inf)
    nn[:-1] = np.minimum(nn[:-1], gaps)
    nn[1:] = np.minimum(nn[1:], gaps)
    isolated = float((nn > thr).mean())
    # fraction of pairs separated: computed from the sorted array by counting
    # pairs closer than thr with a two-pointer scan (O(n log n) not O(n^2))
    close = 0
    j = 0
    for i in range(n):
        while order[j] < order[i] - thr:
            j += 1
        close += i - j
    total_pairs = n * (n - 1) // 2
    pair_frac = 1.0 - close / total_pairs if total_pairs else 1.0
    return {"n_kmers": n, "n_clusters": n_clusters, "pair_frac_sep": pair_frac,
            "isolated_frac": isolated, "dmin": dmin, "sigma": sigma}
