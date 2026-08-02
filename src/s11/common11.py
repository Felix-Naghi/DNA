"""Session-11 plumbing. Same integrity contract as sessions 9 and 10.

  * a gate goes into `results/s11/prereg.jsonl` BEFORE the experiment it judges
    is allowed to run. `record` refuses to score an unregistered experiment.
  * every accuracy number carries a CONTROL on its row.
  * every parameter carries MEASURED / SIMULATED / ASSUMED / EXTERNAL EVIDENCE.

Nothing here writes outside results/s11/, plots11/ and src/s11/. The session-10
json helpers are imported rather than copied so the two logs cannot drift in
format.
"""
from __future__ import annotations

import time
import traceback
from pathlib import Path

import numpy as np

from src.s10.common10 import (_jsonable, append_jsonl, check_gate, log,  # noqa
                              marks, read_jsonl, sanitise, wilson, write_json)

ROOT = Path(__file__).resolve().parents[2]
RES11 = ROOT / "results" / "s11"
RAW11 = RES11 / "raw"
PLOTS11 = ROOT / "plots11"
for _d in (RES11, RAW11, PLOTS11):
    _d.mkdir(parents=True, exist_ok=True)

PREREG = RES11 / "prereg.jsonl"
FINDINGS = RES11 / "findings11.jsonl"
ERRORS = RES11 / "errors11.jsonl"

SEED = 1337
READ_LEN = 200
N_MOL = 128

# Seeds never used by sessions 9 (11/23/47) or 10 (1337, 1337+j for small j).
FRESH_SEEDS = [60013, 70241, 80809]

BASE_RISE_NM = 0.34          # rise per base in dsDNA/ssDNA in a pore, EXTERNAL


def prereg(exp_id: str, gate, hypothesis: str, prediction: str,
           param_marks: dict, note: str = "") -> None:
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
           t_wall: float = 0.0, no_artefact_check: bool = False) -> dict:
    """Score a pre-registered experiment; append to findings11.jsonl.

    `no_artefact_check` is for rows where the control is deliberately an
    ablated arm that MUST score lower (so metric < control would be the
    finding, not an artefact flag). It is stated on the row when used.
    """
    pr = _gate_of(exp_id)
    if pr is None:
        raise RuntimeError(f"{exp_id}: no pre-registered gate. Refusing to "
                           f"score an experiment that was not registered.")
    gate = pr["gate"]
    verdict, gv = check_gate(gate, metric, control)
    if not no_artefact_check and artefact(metric, control, gate,
                                         lower_is_better):
        verdict = "ARTEFACT"
    row = {"id": exp_id, "block": block, "gate": gate, "gate_value_used": gv,
           "metric": None if metric is None else float(metric),
           "control": None if control is None else float(control),
           "verdict": verdict, "note": note,
           "artefact_check": not no_artefact_check,
           "hypothesis": pr["hypothesis"], "prediction": pr["prediction"],
           "param_marks": pr["param_marks"], "seed": SEED,
           "wall_s": float(t_wall), "t": time.strftime("%Y-%m-%d %H:%M:%S")}
    append_jsonl(FINDINGS, row)
    write_json(RAW11 / f"{exp_id}.json",
               {**row, "detail": detail, "rows": rows or []})
    log(f"  {exp_id:>8}  gate {gate[0]} {gate[1]}  metric "
        f"{metric if metric is None else round(float(metric), 4)}  control "
        f"{control if control is None else round(float(control), 4)}  "
        f"-> {verdict}")
    return row


def log_error(exp_id: str, exc: BaseException, where: str = "") -> None:
    append_jsonl(ERRORS, {
        "id": exp_id, "where": where, "type": type(exc).__name__,
        "msg": str(exc), "traceback": traceback.format_exc()[-4000:],
        "t": time.strftime("%Y-%m-%d %H:%M:%S")})


S11_MARKS = marks(
    accuracy="SIMULATED (end-to-end simulate-and-decode, no surrogate)",
    decoder="SIMULATED (session 8 tuned HMM, imported unchanged)",
    mult_frac="ASSUMED (held at 1.0 -- the literature's own case)",
    s_b_x3_enhancement="ASSUMED (report10's single most load-bearing number)",
    alpha_H="EXTERNAL EVIDENCE (Smeets PNAS 2008, 1.1e-4)",
    C_star="ASSUMED (0.37 M blockade/enhancement crossover)",
    base_rise="EXTERNAL EVIDENCE (0.34 nm per base)",
    membrane_thickness="EXTERNAL EVIDENCE (CBD literature: ~10 nm SiN)",
    effective_sensing_length="ASSUMED (this session's new axis)",
)
