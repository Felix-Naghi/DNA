"""Session-12 plumbing. Sessions 9-11 integrity contract, plus one new clause.

  * a gate goes into `results/s12/prereg.jsonl` BEFORE the experiment it judges
    is allowed to run.
  * every accuracy number carries a CONTROL on its row.
  * every parameter carries MEASURED / SIMULATED / ASSUMED / EXTERNAL EVIDENCE.
  * NEW (Part 1c): `record` refuses to score ANY gate unless the determinism
    harness has passed on the CURRENT source tree. The verdict is invalidated
    automatically whenever any .py under src/ or tests/ is newer than the
    harness run, so an edit cannot silently un-fix reproducibility.

Nothing here writes outside results/s12/, plots12/, src/s12/ and tests/.
"""
from __future__ import annotations

import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np

from src.s10.common10 import (_jsonable, append_jsonl, check_gate, log,  # noqa
                              marks, read_jsonl, sanitise, wilson, write_json)

ROOT = Path(__file__).resolve().parents[2]
RES12 = ROOT / "results" / "s12"
RAW12 = RES12 / "raw"
PLOTS12 = ROOT / "plots12"
for _d in (RES12, RAW12, PLOTS12):
    _d.mkdir(parents=True, exist_ok=True)

PREREG = RES12 / "prereg.jsonl"
FINDINGS = RES12 / "findings12.jsonl"
ERRORS = RES12 / "errors12.jsonl"
DET = RES12 / "determinism.json"

SEED = 1337
READ_LEN = 200
N_MOL = 128
N_POOLS = 8                       # every headline gate is averaged over these
POOL_IDS = list(range(N_POOLS))
FRESH_SEEDS = [60013, 70241, 80809]

_DET_OK = None


# ---------------------------------------------------------------------------
# Part 1c -- the harness gate
# ---------------------------------------------------------------------------
def _newest_source_mtime() -> float:
    t = 0.0
    for d in (ROOT / "src", ROOT / "tests"):
        for f in d.rglob("*.py"):
            if "__pycache__" in str(f):
                continue
            t = max(t, f.stat().st_mtime)
    return t


def determinism_ok(force: bool = False) -> bool:
    """True only if tests/determinism.py passed on THIS source tree."""
    global _DET_OK
    if _DET_OK is not None and not force:
        return _DET_OK
    stale = (not DET.exists()
             or DET.stat().st_mtime < _newest_source_mtime())
    if stale or force:
        log("  determinism harness: source changed, re-running ...")
        p = subprocess.run([sys.executable, "-m", "tests.determinism"],
                           capture_output=True, text=True, cwd=str(ROOT))
        for line in p.stdout.strip().splitlines():
            log("  " + line)
        if p.returncode != 0:
            log("  " + p.stderr[-1500:])
    import json
    try:
        _DET_OK = json.loads(DET.read_text(encoding="utf-8"))["verdict"] == \
            "PASS"
    except Exception:                                        # noqa: BLE001
        _DET_OK = False
    return _DET_OK


def require_determinism() -> None:
    if not determinism_ok():
        raise RuntimeError(
            "DETERMINISM HARNESS FAILED (results/s12/determinism.json). "
            "Refusing to score a gate: a number that cannot be reproduced is "
            "not a result. Fix tests/determinism.py's failing assertion first.")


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
           n_pools: int = None) -> dict:
    """Score a pre-registered experiment; append to findings12.jsonl.

    `sd_pool` / `sd_seed` / `n_pools` are first-class on the row this session:
    report11 P1f measured pool variance at 2.4x seed variance, so a metric
    quoted without its pool sd cannot be compared with anything.
    """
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
           "n_pools": n_pools,
           "verdict": verdict, "note": note,
           "artefact_check": not no_artefact_check,
           "determinism_harness": "PASS",
           "hypothesis": pr["hypothesis"], "prediction": pr["prediction"],
           "param_marks": pr["param_marks"], "seed": SEED,
           "wall_s": float(t_wall), "t": time.strftime("%Y-%m-%d %H:%M:%S")}
    append_jsonl(FINDINGS, row)
    write_json(RAW12 / f"{exp_id}.json",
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
# pool-averaged measurement -- the session-12 default
# ---------------------------------------------------------------------------
def pool_mean(job_kw: dict, n_reads: int, pool_ids=None, seed: int = SEED,
              label: str = ""):
    """Run one configuration over several fixed molecule pools.

    Returns (mean, sd_over_pools, sem, rows). Every headline number this
    session comes through here, because report11 P1f showed a single pool
    understates the uncertainty by ~2x.
    """
    from src.s10.runner import run
    from src.s11.reads11 import pool
    pool_ids = POOL_IDS if pool_ids is None else list(pool_ids)
    accs, ctrls, rows = [], [], []
    for pid in pool_ids:
        r = run([dict(tag=f"{label}|p{pid}", route="none", n_reads=n_reads,
                      seed=seed, **job_kw)], pool(pid), label, quiet=True)[0]
        accs.append(r["acc"])
        ctrls.append(r["acc_shuffled_control"])
        rows.append({"pool": pid, "acc": r["acc"], "sem_reads": r["acc_sem"],
                     "ctrl": r["acc_shuffled_control"],
                     "physical": r["diag"]["physical"],
                     "headroom": r["diag"]["level_headroom"]})
    m = float(np.mean(accs))
    sd = float(np.std(accs, ddof=1)) if len(accs) > 1 else 0.0
    return m, sd, sd / max(np.sqrt(len(accs)), 1.0), float(np.mean(ctrls)), rows


S12_MARKS = marks(
    accuracy="SIMULATED (end-to-end simulate-and-decode, no surrogate)",
    decoder="SIMULATED (session 8 tuned HMM, imported unchanged)",
    molecule_pool="SIMULATED (real genome reads; pool now integer-seeded and "
                  "reproducible -- see tests/determinism.py)",
    mult_frac="ASSUMED (swept; the literature argues for 1.0)",
    s_b_x3_enhancement="ASSUMED (report10's stated load-bearing number)",
    alpha_H="EXTERNAL EVIDENCE (Smeets PNAS 2008, 1.1e-4)",
    C_star="ASSUMED (0.37 M blockade/enhancement crossover)",
    base_rise="EXTERNAL EVIDENCE (0.34 nm per base)",
    membrane_thickness="EXTERNAL EVIDENCE (CBD literature: ~10 nm SiN)",
    effective_sensing_length="ASSUMED (constriction-profile derived)",
    pool_variance="MEASURED (report11 P1f; re-measured this session)",
)
