"""Paths, durable append-only logging, and state for the overnight run.

Durability contract (from the run prompt):
  results/auto/findings.jsonl   APPEND-ONLY, one line per experiment
  results/auto/errors.jsonl     APPEND-ONLY, one line per exception
  results/auto/blocked.jsonl    APPEND-ONLY, one line per undecidable fork
  results/auto/state.json       the queue with per-item status; rewritten
                                atomically after every state change
  results/auto/res/<id>.json    the full result of one experiment, written
                                IMMEDIATELY on completion, never batched

Every writer here is crash-safe: JSONL appends are opened, written, flushed and
fsync'd per line; state.json is written to a temp file and os.replace'd, which
is atomic on Windows and POSIX alike.
"""
from __future__ import annotations

import json
import os
import sys
import time
import traceback
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
AUTO = ROOT / "results" / "auto"
RES = AUTO / "res"
PLOTS9 = ROOT / "plots9"
LOGS = ROOT / "logs"
for _d in (AUTO, RES, PLOTS9, LOGS):
    _d.mkdir(parents=True, exist_ok=True)

FINDINGS = AUTO / "findings.jsonl"
ERRORS = AUTO / "errors.jsonl"
BLOCKED = AUTO / "blocked.jsonl"
STATE = AUTO / "state.json"

SEED = 1337


def jsonable(o):
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        v = float(o)
        return v if np.isfinite(v) else None
    if isinstance(o, float):
        return o if np.isfinite(o) else None
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    if isinstance(o, (set, tuple)):
        return list(o)
    return str(o)


def sanitise(o):
    """Recursively replace non-finite floats with None.

    `json.dumps(allow_nan=False)` raises on inf/nan BEFORE the `default=` hook
    is consulted, because those are ordinary floats and not unknown types. A
    single inf (an infinite $/decade for a route that does not lower the corner
    is a legitimate value) would otherwise take down the append and lose the
    finding, so it is scrubbed here rather than guarded at every call site.
    """
    if isinstance(o, dict):
        return {k: sanitise(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set)):
        return [sanitise(v) for v in o]
    if isinstance(o, np.ndarray):
        return sanitise(o.tolist())
    if isinstance(o, (float, np.floating)):
        v = float(o)
        return v if np.isfinite(v) else None
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def _dump(obj) -> str:
    return json.dumps(sanitise(obj), default=jsonable, allow_nan=False)


def log(msg: str) -> None:
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)


def append_jsonl(path: Path, obj: dict) -> None:
    with open(path, "a", encoding="utf-8") as fh:
        fh.write(_dump(obj) + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def write_json_atomic(path: Path, obj) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(sanitise(obj), indent=1, default=jsonable,
                            allow_nan=False))
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def read_json(path: Path):
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:  # noqa: BLE001  -- a half-written file is not fatal
        return None


def read_jsonl(path: Path):
    out = []
    if not path.exists():
        return out
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            out.append(json.loads(line))
        except Exception:  # noqa: BLE001
            continue
    return out


def save_result(exp_id: str, obj) -> Path:
    p = RES / f"{exp_id}.json"
    write_json_atomic(p, obj)
    return p


def load_result(exp_id: str):
    return read_json(RES / f"{exp_id}.json")


def log_error(exp_id: str, exc: BaseException, where: str = "") -> None:
    append_jsonl(ERRORS, {
        "id": exp_id, "where": where, "t": time.strftime("%Y-%m-%d %H:%M:%S"),
        "type": type(exc).__name__, "msg": str(exc),
        "traceback": traceback.format_exc()[-4000:],
    })


def log_blocked(exp_id: str, question: str, why: str) -> None:
    append_jsonl(BLOCKED, {
        "id": exp_id, "t": time.strftime("%Y-%m-%d %H:%M:%S"),
        "question": question, "why_undecidable": why})


def env_info() -> dict:
    info = {
        "seed": SEED,
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "cpu_count": os.cpu_count(),
        "started": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    for mod in ("scipy", "matplotlib"):
        try:
            info[mod] = __import__(mod).__version__
        except Exception as e:  # noqa: BLE001
            info[mod] = f"MISSING ({e})"
    try:
        import torch
        info["torch"] = torch.__version__
        info["cuda"] = bool(torch.cuda.is_available())
    except Exception as e:  # noqa: BLE001
        info["torch"] = f"MISSING ({e})"
    return info


def wilson(k: int, n: int, z: float = 1.96):
    """Wilson score interval -- used for barcode error rates where the point
    estimate can legitimately be 0 and a normal interval would be nonsense."""
    if n <= 0:
        return (0.0, 1.0)
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (float(max(0.0, (c - h) / d)), float(min(1.0, (c + h) / d)))
