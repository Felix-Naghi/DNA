"""Shared plumbing for the obelisk x Reader work (PLAN_xreader.md). Read-only on the obelisk repo."""
from __future__ import annotations
import numpy as np
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OBELISK = Path(r"C:\Users\adria\Documents\obelisk")
RESXR = ROOT / "results" / "xr"
RESXR.mkdir(parents=True, exist_ok=True)
WIN = 150
SW = {"G": 1, "C": 1, "A": 0, "T": 0, "U": 0}
W_GRID = (1, 3, 5, 10)
SIGMA_GRID = (0.5, 1.0, 2.0)
E_GRID = (0.0, 0.1)
OP = (5, 1.0, 0.1)          # gated operating point (CHOSEN, registered blind)
EPS = 0.01                  # CHOSEN
CAT_SEED = 20261128


def read_fasta(path, limit=None, names=None):
    out, name, buf = {}, None, []
    with open(path, encoding="utf8") as f:
        for ln in f:
            ln = ln.strip()
            if ln.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf)
                    if limit and len(out) >= limit:
                        return out
                name, buf = ln[1:], []
            elif ln:
                buf.append(ln.upper())
    if name is not None:
        out[name] = "".join(buf)
    return out


def to_bits(seq):
    """SW bits, or None if any non-ACGTU symbol."""
    try:
        return np.fromiter((SW[c] for c in seq), dtype=np.int8, count=len(seq))
    except KeyError:
        return None


def oww():
    g = read_fasta(OBELISK / "OWW_genomes.fasta")
    d = {}
    for k, v in g.items():
        d[k.split()[0]] = v
    return d       # 'OWW-1': seq, 'OWW-2': seq


def run_mean(bits, w):
    """Trailing running mean, valid mode, along last axis."""
    c = np.cumsum(np.pad(bits.astype(np.float64), [(0, 0)] * (bits.ndim - 1) + [(1, 0)]), axis=-1)
    return (c[..., w:] - c[..., :-w]) / w


def windows(bits, offs):
    L = len(bits)
    idx = (np.asarray(offs)[:, None] + np.arange(WIN)[None, :]) % L
    return bits[idx]


def templates(bits, offs, w):
    """Noiseless smoothed traces, forward orientation; shape (n, WIN-w+1)."""
    return run_mean(windows(bits, offs), w)


def gen_reads(rng, win_bits, orient, w, sigma, e):
    """win_bits (n,WIN) sense-frame bits; orient +1/-1 (-1 = read reversed)."""
    b = win_bits.copy()
    rev = orient < 0
    b[rev] = b[rev][:, ::-1]
    if e > 0:
        b = b ^ (rng.random(b.shape) < e).astype(b.dtype)
    x = run_mean(b, w)
    return x + sigma * rng.standard_normal(x.shape)


def auc_eer(pos, neg):
    pos, neg = np.asarray(pos), np.asarray(neg)
    allv = np.concatenate([pos, neg])
    order = np.argsort(allv, kind="mergesort")
    ranks = np.empty(len(allv))
    sv = allv[order]
    # average ranks for ties
    uniq, inv, cnt = np.unique(sv, return_inverse=True, return_counts=True)
    csum = np.cumsum(cnt)
    avg = csum - (cnt - 1) / 2.0
    ranks[order] = avg[inv]
    auc = (ranks[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))
    # EER: threshold t, accept if score >= t
    thr = np.concatenate([[-np.inf], np.sort(allv), [np.inf]])
    ps, ns = np.sort(pos), np.sort(neg)
    frr = np.searchsorted(ps, thr, side="left") / len(ps)          # pos below thr
    far = 1 - np.searchsorted(ns, thr, side="left") / len(ns)      # neg >= thr
    i = np.argmin(np.abs(frr - far))
    return float(auc), float((frr[i] + far[i]) / 2)


def boot_ci(pos, neg, rng, B=200):
    a, e = [], []
    for _ in range(B):
        p = pos[rng.integers(0, len(pos), len(pos))]
        n = neg[rng.integers(0, len(neg), len(neg))]
        x, y = auc_eer(p, n)
        a.append(x); e.append(y)
    return [float(v) for v in np.percentile(a, [2.5, 97.5])], [float(v) for v in np.percentile(e, [2.5, 97.5])]


def circ_dist(a, b, L):
    d = np.abs(a - b) % L
    return np.minimum(d, L - d)
