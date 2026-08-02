"""k-mer frequency vectorization under an arbitrary alphabet projection."""
import numpy as np

# byte-value -> ACGT index; everything else invalid (-1)
_ACGT = np.full(256, -1, dtype=np.int64)
for i, b in enumerate("ACGT"):
    _ACGT[ord(b)] = i


def encode(seq, base_map):
    """seq: ACGT string. base_map: length-4 list, ACGT-index -> symbol code.
    Returns int64 array of symbol codes (invalid bases dropped)."""
    arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    acgt = _ACGT[arr]
    acgt = acgt[acgt >= 0]                 # drop N and other non-ACGT
    return np.asarray(base_map, dtype=np.int64)[acgt]


def kmer_freq(codes, k, base):
    """Normalized k-mer frequency vector of length base**k."""
    n = codes.shape[0]
    if n < k:
        return np.zeros(base ** k, dtype=np.float32)
    idx = codes[: n - k + 1].copy()
    for j in range(1, k):
        idx = idx * base + codes[j : n - k + 1 + j]
    counts = np.bincount(idx, minlength=base ** k).astype(np.float32)
    s = counts.sum()
    return counts / s if s > 0 else counts


def freq_matrix(codes_list, k, base):
    """Stack kmer_freq over a list of code arrays -> (n_genomes, base**k) float32."""
    m = np.empty((len(codes_list), base ** k), dtype=np.float32)
    for i, c in enumerate(codes_list):
        m[i] = kmer_freq(c, k, base)
    return m
