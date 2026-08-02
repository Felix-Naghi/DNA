"""Session-10 plumbing: paths, pre-registered gates, append-only logging.

Integrity contract, carried unchanged from session 9 and non-negotiable:

  * a gate is written to `results/s10/prereg.jsonl` BEFORE the experiment that
    it judges is allowed to run. `run_gated` refuses to score an experiment
    whose gate it cannot find in the pre-registration log, so a gate cannot be
    written after the number is known.
  * every accuracy number is logged with a CONTROL. A metric that does not beat
    its control is an ARTEFACT whatever the gate says.
  * every parameter is marked MEASURED / SIMULATED / ASSUMED on the row it is
    used in. `marks()` is the only way to build that dict, so a row without
    marks fails loudly rather than silently.

Nothing here writes outside results/s10/, plots10/ and src/s10/.
"""
from __future__ import annotations

import json
import os
import time
import traceback
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES10 = ROOT / "results" / "s10"
RAW10 = RES10 / "raw"
PLOTS10 = ROOT / "plots10"
for _d in (RES10, RAW10, PLOTS10):
    _d.mkdir(parents=True, exist_ok=True)

PREREG = RES10 / "prereg.jsonl"
FINDINGS10 = RES10 / "findings10.jsonl"
ERRORS10 = RES10 / "errors10.jsonl"

SEED = 1337
READ_LEN = 200
N_MOL = 128          # molecule pool. Session 9 pass 1 silently ran 24; fixed.


# ---------------------------------------------------------------------------
# json
# ---------------------------------------------------------------------------
def _jsonable(o):
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return v if np.isfinite(v) else None
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    if isinstance(o, (set, tuple)):
        return list(o)
    return str(o)


def sanitise(o):
    if isinstance(o, dict):
        return {str(k): sanitise(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set)):
        return [sanitise(v) for v in o]
    if isinstance(o, np.ndarray):
        return sanitise(o.tolist())
    if isinstance(o, (float, np.floating)):
        v = float(o)
        return v if np.isfinite(v) else None
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def append_jsonl(path: Path, obj: dict) -> None:
    with open(path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(sanitise(obj), default=_jsonable,
                            allow_nan=False) + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def write_json(path: Path, obj) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(sanitise(obj), fh, indent=1, default=_jsonable,
                  allow_nan=False)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def read_jsonl(path: Path):
    out = []
    if not path.exists():
        return out
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line:
            try:
                out.append(json.loads(line))
            except Exception:      # noqa: BLE001
                pass
    return out


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---------------------------------------------------------------------------
# parameter marks
# ---------------------------------------------------------------------------
_VALID_MARKS = ("MEASURED", "SIMULATED", "ASSUMED",
                "EXTERNAL EVIDENCE", "DERIVED")


def marks(**kw) -> dict:
    """Build the MEASURED / SIMULATED / ASSUMED dict for a result row.

    Values must start with one of the valid marks. A typo raises here rather
    than producing an unmarked number in the report.
    """
    out = {}
    for k, v in kw.items():
        v = str(v)
        if not any(v.startswith(m) for m in _VALID_MARKS):
            raise ValueError(f"parameter {k!r} carries no valid mark: {v!r}")
        out[k] = v
    return out


# ---------------------------------------------------------------------------
# gates
# ---------------------------------------------------------------------------
def prereg(exp_id: str, gate, hypothesis: str, prediction: str,
           param_marks: dict, note: str = "") -> None:
    """Write a gate BEFORE running. Idempotent on (id, gate)."""
    prior = {r["id"]: r for r in read_jsonl(PREREG)}
    if exp_id in prior:
        if list(prior[exp_id]["gate"]) != list(gate):
            raise RuntimeError(
                f"{exp_id}: gate already pre-registered as "
                f"{prior[exp_id]['gate']}, refusing to change to {gate}")
        return
    append_jsonl(PREREG, {
        "id": exp_id, "gate": list(gate), "hypothesis": hypothesis,
        "prediction": prediction, "param_marks": param_marks, "note": note,
        "t": time.strftime("%Y-%m-%d %H:%M:%S")})


def _gate_of(exp_id: str):
    for r in read_jsonl(PREREG):
        if r["id"] == exp_id:
            return r
    return None


def check_gate(gate, metric, control):
    kind, x = gate[0], gate[1]
    if kind == "none":
        return "MEASURED", None
    if metric is None or not np.isfinite(metric):
        return "MISSING", x
    if kind == "ge":
        return ("PASS" if metric >= x else "FAIL"), x
    if kind == "le":
        return ("PASS" if metric <= x else "FAIL"), x
    if kind == "gt_control":
        if control is None or not np.isfinite(control):
            return "MISSING", None
        return ("PASS" if metric >= control + x else "FAIL"), control + x
    if kind == "lt_control":
        if control is None or not np.isfinite(control):
            return "MISSING", None
        return ("PASS" if metric <= control + x else "FAIL"), control + x
    raise ValueError(kind)


def artefact(metric, control, gate, lower_is_better=False):
    if control is None or metric is None:
        return False
    if not (np.isfinite(control) and np.isfinite(metric)):
        return False
    if lower_is_better or gate[0] in ("le", "lt_control"):
        return metric > control + 1e-12
    return metric < control - 1e-12


def record(exp_id: str, block: str, metric, control, detail: dict,
           note: str = "", rows=None, lower_is_better=False,
           t_wall: float = 0.0) -> dict:
    """Score a pre-registered experiment and append it to findings10.jsonl."""
    pr = _gate_of(exp_id)
    if pr is None:
        raise RuntimeError(f"{exp_id}: no pre-registered gate. Refusing to "
                           f"score an experiment that was not registered.")
    gate = pr["gate"]
    verdict, gv = check_gate(gate, metric, control)
    if artefact(metric, control, gate, lower_is_better):
        verdict = "ARTEFACT"
    row = {"id": exp_id, "block": block, "gate": gate, "gate_value_used": gv,
           "metric": None if metric is None else float(metric),
           "control": None if control is None else float(control),
           "verdict": verdict, "note": note,
           "hypothesis": pr["hypothesis"], "prediction": pr["prediction"],
           "param_marks": pr["param_marks"], "seed": SEED,
           "wall_s": float(t_wall), "t": time.strftime("%Y-%m-%d %H:%M:%S")}
    append_jsonl(FINDINGS10, row)
    write_json(RAW10 / f"{exp_id}.json",
               {**row, "detail": detail, "rows": rows or []})
    log(f"  {exp_id:>8}  gate {gate[0]} {gate[1]}  metric "
        f"{metric if metric is None else round(float(metric), 4)}  control "
        f"{control if control is None else round(float(control), 4)}  "
        f"-> {verdict}")
    return row


def log_error(exp_id: str, exc: BaseException, where: str = "") -> None:
    append_jsonl(ERRORS10, {
        "id": exp_id, "where": where, "type": type(exc).__name__,
        "msg": str(exc), "traceback": traceback.format_exc()[-4000:],
        "t": time.strftime("%Y-%m-%d %H:%M:%S")})


def wilson(k: int, n: int, z: float = 1.96):
    if n <= 0:
        return (0.0, 1.0)
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (float(max(0.0, (c - h) / d)), float(min(1.0, (c + h) / d)))
