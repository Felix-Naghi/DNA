"""Session-13 plumbing. The sessions 9-12 integrity contract, unchanged, with
its output redirected to results/s13 so session 12's findings stay immutable.

  * a gate goes into `results/s13/prereg13.jsonl` BEFORE the experiment runs
  * every accuracy number carries a CONTROL on its row
  * every parameter carries MEASURED / SIMULATED / ASSUMED / EXTERNAL EVIDENCE
  * `record` refuses to score any gate unless tests/determinism.py has passed
    on the CURRENT source tree (imported from session 12 -- one harness, one
    verdict, and it re-runs itself whenever any .py under src/ or tests/ is
    newer than its last run, which editing src/s13 guarantees)

Nothing here writes outside results/s13/, plots13/, src/s13/ and tests/.
"""
from __future__ import annotations

import time
import traceback
from pathlib import Path

import numpy as np

from src.s10.common10 import (_jsonable, append_jsonl, check_gate, log,  # noqa
                              marks, read_jsonl, sanitise, wilson, write_json)
from src.s12.common12 import determinism_ok, require_determinism  # noqa

ROOT = Path(__file__).resolve().parents[2]
RES13 = ROOT / "results" / "s13"
RAW13 = RES13 / "raw"
PLOTS13 = ROOT / "plots13"
for _d in (RES13, RAW13, PLOTS13):
    _d.mkdir(parents=True, exist_ok=True)

PREREG = RES13 / "prereg13.jsonl"
FINDINGS = RES13 / "findings13.jsonl"
ERRORS = RES13 / "errors13.jsonl"

SEED = 1337
N_MOL = 128
N_POOLS = 8
POOL_IDS = list(range(N_POOLS))
FRESH_SEEDS = [60013, 70241, 80809]

# The four variance components the session must quote on every headline.
# MEASURED in sessions 11-12 and re-measured here as S1.
SD_POOL = 0.0034
SD_SEED = 0.0014
SD_DRAW = 0.0031
SD_CORPUS = 0.0054
COMBINED_SD = float(np.sqrt(SD_POOL ** 2 + SD_SEED ** 2
                            + SD_DRAW ** 2 + SD_CORPUS ** 2))   # 0.00723


# ---------------------------------------------------------------------------
# gates
# ---------------------------------------------------------------------------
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
           t_wall: float = 0.0, no_artefact_check: bool = False,
           sd_pool: float = None, sd_seed: float = None,
           sd_draw: float = None, sd_corpus: float = None,
           n_pools: int = None) -> dict:
    """Score a pre-registered experiment; append to findings13.jsonl."""
    require_determinism()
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
           "sd_pool": None if sd_pool is None else float(sd_pool),
           "sd_seed": None if sd_seed is None else float(sd_seed),
           "sd_draw": None if sd_draw is None else float(sd_draw),
           "sd_corpus": None if sd_corpus is None else float(sd_corpus),
           "combined_sd": COMBINED_SD,
           "n_pools": n_pools,
           "verdict": verdict, "note": note,
           "artefact_check": not no_artefact_check,
           "determinism_harness": "PASS",
           "hypothesis": pr["hypothesis"], "prediction": pr["prediction"],
           "param_marks": pr["param_marks"], "seed": SEED,
           "wall_s": float(t_wall), "t": time.strftime("%Y-%m-%d %H:%M:%S")}
    append_jsonl(FINDINGS, row)
    write_json(RAW13 / f"{exp_id}.json",
               {**row, "detail": detail, "rows": rows or []})
    extra = "" if sd_pool is None else f"  sd_pool {sd_pool:.4f}"
    log(f"  {exp_id:>8}  gate {gate[0]} {gate[1]}  metric "
        f"{metric if metric is None else round(float(metric), 4)}  control "
        f"{control if control is None else round(float(control), 4)}"
        f"{extra}  -> {verdict}")
    return row


def log_error(exp_id: str, exc: BaseException, where: str = "") -> None:
    append_jsonl(ERRORS, {
        "id": exp_id, "where": where, "type": type(exc).__name__,
        "msg": str(exc), "traceback": traceback.format_exc()[-4000:],
        "t": time.strftime("%Y-%m-%d %H:%M:%S")})


# ---------------------------------------------------------------------------
def verdict_vs_gate(mean: float, sem: float, gate: float = 0.90) -> str:
    """The session's standing rule: within +-2 sem of a gate is UNRESOLVED."""
    m = float(mean) - float(gate)
    if m >= 2 * sem:
        return "CLEARS"
    if m <= -2 * sem:
        return "FAILS"
    return "UNRESOLVED"


def checkpoint(name: str, obj) -> None:
    """Anything over 5 minutes writes one of these so a crash costs a step,
    not the item."""
    write_json(RES13 / "ckpt" / f"{name}.json", obj)


(RES13 / "ckpt").mkdir(parents=True, exist_ok=True)


S13_MARKS = marks(
    blockade="MEASURED (Lee et al., Sci Rep 4:7448 (2014): dI_B/I_0 = 29.5+-5.7% "
             "at 20 nm, 25.4+-4.5% at 10 nm, 25.3+-3.3% at 5 nm SiN, 40 nt "
             "ssDNA, ~2.5 nm pores. Session-13 anchor: mean 0.25, sd 0.045)",
    effective_sensing_length="MEASURED ANCHOR (Lee et al.: 2.4 nm effective "
                             "from a 5 nm physical SiN membrane, estimated "
                             "from the ionic current; ratio 0.48)",
    base_discrimination="EXTERNAL EVIDENCE (Lee et al.: a 1.5 nm pore in 5 nm "
                        "SiN DISCRIMINATED poly-A40 from poly-T40 ssDNA)",
    rms_noise="EXTERNAL EVIDENCE (Lee et al.: sub-10 pA ionic-current RMS on a "
              "quartz substrate)",
    accuracy="SIMULATED (end-to-end simulate-and-decode, no surrogate)",
    decoder="SIMULATED (session 8 tuned HMM, imported unchanged)",
    molecule_pool="SIMULATED (real genome reads; integer-seeded, reproducible)",
    mult_frac="ASSUMED (swept; the literature argues for 1.0)",
    s_b_x3_enhancement="ASSUMED (report10's load-bearing number; 68 code sites, "
                       "0 derivations -- session-12 Q12a)",
    alpha_H="EXTERNAL EVIDENCE (Smeets PNAS 2008, 1.1e-4)",
    C_star="ASSUMED (0.37 M blockade/enhancement crossover)",
    base_rise="EXTERNAL EVIDENCE (0.34 nm per base)",
    membrane_thickness="EXTERNAL EVIDENCE (CBD literature: ~10 nm SiN; the "
                       "published rig used 5 nm)",
    pool_variance="MEASURED (report11 P1f; re-measured session 13)",
)
