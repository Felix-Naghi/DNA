"""Session-8 paths, seed policy and environment capture.

Reuses SEED = 1337 and the session-6/7 data loaders verbatim. Only the OUTPUT
locations are new, so report.md-report6.md, data/ and the existing metrics
files are never touched.
"""
from __future__ import annotations

import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

from .common import SEED, ROOT, DATA, RESULTS, GENOMES_FASTA, LABELS_CSV  # noqa: F401
from .common import load_genomes, load_labels, seq_to_codes, codes_to_seq, log  # noqa: F401

PLOTS8 = ROOT / "plots8"
CKPT8 = RESULTS / "ckpt8"
METRICS8 = RESULTS / "metrics8.json"
for _d in (PLOTS8, CKPT8):
    _d.mkdir(parents=True, exist_ok=True)


def env_info8(require_gpu: bool = False) -> dict:
    info = {
        "seed": SEED,
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    for mod in ("scipy", "sklearn", "matplotlib"):
        try:
            m = __import__(mod)
            info[mod] = m.__version__
        except Exception as e:  # noqa: BLE001
            info[mod] = f"MISSING ({e})"
    try:
        import torch
        info["torch"] = torch.__version__
        info["torch_cuda_available"] = bool(torch.cuda.is_available())
        if torch.cuda.is_available():
            info["gpu"] = torch.cuda.get_device_name(0)
            info["gpu_capability"] = list(torch.cuda.get_device_capability(0))
            info["gpu_mem_GB"] = round(
                torch.cuda.get_device_properties(0).total_memory / 2 ** 30, 2)
        elif require_gpu:
            raise RuntimeError("CUDA NOT AVAILABLE -- this part requires a GPU")
    except Exception as e:  # noqa: BLE001
        info["torch"] = f"MISSING ({e})"
        if require_gpu:
            raise
    return info


def save_ckpt8(name: str, obj) -> Path:
    p = CKPT8 / f"{name}.json"
    p.write_text(json.dumps(obj, indent=1, default=_jsonable))
    return p


def load_ckpt8(name: str):
    p = CKPT8 / f"{name}.json"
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
    if isinstance(o, (set, tuple)):
        return list(o)
    raise TypeError(f"not jsonable: {type(o)}")


def tab(rows, cols, widths=None, fmt=None):
    """Minimal fixed-width table printer for terse per-part reporting."""
    widths = widths or [max(len(str(c)), 10) for c in cols]
    fmt = fmt or {}
    head = "  ".join(str(c).ljust(w) for c, w in zip(cols, widths))
    out = [head, "-" * len(head)]
    for r in rows:
        cells = []
        for c, w in zip(cols, widths):
            v = r.get(c, "")
            f = fmt.get(c)
            s = (f % v) if (f and v != "" and v is not None) else str(v)
            cells.append(s.ljust(w))
        out.append("  ".join(cells))
    return "\n".join(out)
