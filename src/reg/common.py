"""Shared utilities for the registry / base-resolution session (report6).

Seed policy: SEED = 1337 everywhere. Every stochastic routine takes an explicit
numpy Generator derived from SEED so that any part can be re-run standalone and
reproduce the same numbers.
"""
from __future__ import annotations

import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

SEED = 1337

ROOT = Path(__file__).resolve().parent.parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
PLOTS6 = ROOT / "plots6"
CKPT = RESULTS / "ckpt6"
for _d in (RESULTS, PLOTS6, CKPT):
    _d.mkdir(parents=True, exist_ok=True)

GENOMES_FASTA = DATA / "genomes.fasta"
LABELS_CSV = DATA / "labels.csv"

BASES = "ACGT"
_ACGT = np.full(256, -1, dtype=np.int8)
for _i, _b in enumerate(BASES):
    _ACGT[ord(_b)] = _i


def log(msg=""):
    print(msg, flush=True)


def stable_hash(obj, mod: int = 2 ** 31) -> int:
    """Process-stable replacement for `abs(hash(x))`.

    SESSION 12 REPAIR. CPython salts `hash()` of str/bytes (and of any tuple
    containing them) with PYTHONHASHSEED, which is randomised per process
    unless pinned. Every RNG in this tree that was seeded from `abs(hash(tag))`
    therefore drew a DIFFERENT stream in every process, silently, while its
    docstring promised reproducibility. blake2b of the repr is stable across
    processes, machines and Python versions.

    The numeric value differs from the old (random) one, so results computed
    before this repair are not reproduced by it -- they were not reproducible
    by anything. See report12 Part 1 and results/s12/determinism.json.
    """
    import hashlib
    d = hashlib.blake2b(repr(obj).encode("utf-8"), digest_size=8).digest()
    return int.from_bytes(d, "big") % int(mod)


def rng_for(*tag) -> np.random.Generator:
    """Deterministic generator from SEED plus a hashable tag."""
    return np.random.default_rng(SEED + stable_hash(tuple(tag)))


def seq_to_codes(seq: str) -> np.ndarray:
    """ACGT string -> int8 codes 0..3, non-ACGT dropped."""
    arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    c = _ACGT[arr]
    return c[c >= 0].astype(np.int8)


def codes_to_seq(codes) -> str:
    return "".join(BASES[int(c)] for c in codes)


def load_genomes(max_n=None):
    """Read the cached FASTA. Returns (ids, list[int8 code arrays])."""
    if not GENOMES_FASTA.exists():
        raise SystemExit(f"MISSING DATA: {GENOMES_FASTA} not found. STOPPING.")
    ids, seqs, cur, buf = [], [], None, []
    with open(GENOMES_FASTA, "r") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs.append(seq_to_codes("".join(buf)))
                    if max_n and len(seqs) >= max_n:
                        return ids, seqs
                cur = line[1:].strip().split()[0]
                ids.append(cur)
                buf = []
            else:
                buf.append(line.strip().upper())
    if cur is not None:
        seqs.append(seq_to_codes("".join(buf)))
    return ids, seqs


def load_labels():
    """accession,family,length -> (ids, families)."""
    import csv
    ids, fams = [], []
    with open(LABELS_CSV, newline="") as fh:
        for row in csv.DictReader(fh):
            ids.append(row["accession"])
            fams.append(row["family"])
    return ids, fams


def env_info() -> dict:
    import sklearn
    import scipy
    info = {
        "seed": SEED,
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "sklearn": sklearn.__version__,
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    try:
        import torch
        info["torch"] = torch.__version__
        info["torch_cuda_available"] = bool(torch.cuda.is_available())
        if torch.cuda.is_available():
            info["gpu"] = torch.cuda.get_device_name(0)
            info["gpu_capability"] = list(torch.cuda.get_device_capability(0))
    except Exception as e:  # noqa: BLE001
        info["torch"] = f"MISSING ({e})"
    return info


def save_ckpt(name: str, obj) -> Path:
    p = CKPT / f"{name}.json"
    p.write_text(json.dumps(obj, indent=1, default=_jsonable))
    return p


def load_ckpt(name: str):
    p = CKPT / f"{name}.json"
    if p.exists():
        return json.loads(p.read_text())
    return None


def _jsonable(o):
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    raise TypeError(f"not jsonable: {type(o)}")
