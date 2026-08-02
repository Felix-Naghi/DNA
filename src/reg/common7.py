"""Session-7 paths, seed policy and environment capture.

Reuses session 6's SEED (1337) and data loaders verbatim; only the OUTPUT
locations are new, so reports 1-6, data/ and the existing metrics files are
never touched.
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

PLOTS7 = ROOT / "plots7"
CKPT7 = RESULTS / "ckpt7"
METRICS7 = RESULTS / "metrics7.json"
for _d in (PLOTS7, CKPT7):
    _d.mkdir(parents=True, exist_ok=True)


def env_info7() -> dict:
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
        else:
            raise RuntimeError("CUDA NOT AVAILABLE -- session 7 requires GPU")
    except Exception as e:  # noqa: BLE001
        info["torch"] = f"MISSING ({e})"
    return info


def save_ckpt7(name: str, obj) -> Path:
    p = CKPT7 / f"{name}.json"
    p.write_text(json.dumps(obj, indent=1, default=_jsonable))
    return p


def load_ckpt7(name: str):
    p = CKPT7 / f"{name}.json"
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
