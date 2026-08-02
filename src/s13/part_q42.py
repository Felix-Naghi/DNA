"""Q42 -- FORMALISE THE Q30 REDUNDANCY AND STOP SPENDING ON IT.

Q35 has run. Its numbers, on disk:

  Q35C  oracle retention ratio 0.4364 +- 0.0080 against a pre-registered 0.5
        -> FAILS. The oracle's gain collapses from +0.155 at N = 1 to +0.068
        at N = 5, so the estimation programme and the re-read ladder capture
        the SAME gain rather than stacking.
  Q35B  the 2x2 is already measured: iid N=1 0.8353, iid N=5 0.9240, best
        estimator N=1 0.9904, N=5 0.9917 -- and the best arm at BOTH N is
        `emw_oracle`, which is an upper bound and not achievable.
  Q30E  the realisable estimator gained -0.0018 +- (sd_pool 0.0054) against a
        +0.03 gate -> FAILS.

This block does not re-measure any of that. It formalises the verdict, states
the 2x2 plainly INCLUDING the fact that its winning cell is an oracle, and
records the deprioritisation so that no later session re-spends the ~24 h the
Q30 estimator search costs without first re-opening the retention question.

  Q42A  the verdict: REDUNDANT WITH COVERAGE for the live spec, with the
        oracle headroom kept on record as an OPEN PROBLEM. Redundant-with-
        coverage is NOT physically closed and the two must not be confused.
  Q42B  the 2x2, stated plainly, with the oracle caveat on the winning cell.
  Q42C  the stop rule: no further estimator families unless retention rises
        above 0.5, and the exact measurement that would reverse it.

WHY THIS IS A SEPARATE ITEM FROM Q35. Q35 answered the question. Q42 is the
DECISION that follows from the answer, and decisions have to be written down
separately from measurements or they get re-litigated. Session 13 has already
re-run one block that had already run (the fourth brief asked to promote Q19,
which was complete).

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

from src.s13.common13 import (FINDINGS, RAW13, S13_MARKS, log, prereg,
                              read_jsonl, record)

RETENTION_GATE = 0.5
Q30_ITEMS = ("Q30A", "Q30B", "Q30C", "Q30D", "Q30E", "Q30F")


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _fin():
    return {r["id"]: r for r in read_jsonl(FINDINGS)}


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q42A", ("none", None),
           "Q35C measured an oracle retention ratio of 0.44 against a "
           "pre-registered 0.5. The prediction is that the retention stays "
           "below 0.5 at full budget, so the estimation programme is REDUNDANT "
           "WITH COVERAGE for the live spec -- and that this is NOT the same "
           "statement as the headroom being physically closed.",
           "read Q35A-D at whatever budget they reached and state the verdict. "
           "DELIVERABLE: the retention ratio with its sem and its 2-sem "
           "verdict, the deprioritisation decision, and an explicit OPEN "
           "PROBLEM entry for the oracle headroom that survives the "
           "deprioritisation. metric = the measured retention ratio; control = "
           "the pre-registered 0.5. No gate here -- Q35C already carries it, "
           "and re-gating the same number under a new id would be scoring one "
           "measurement twice.", S13_MARKS,
           note="A DECISION item, not a measurement. It reads Q35 and does not "
                "re-run it. NO `needs`: if Q35 had not run, the honest output "
                "is 'NOT RUN, so no deprioritisation is justified', which a "
                "deferral could not say.")
    prereg("Q42B", ("none", None),
           "The 2x2 {iid, best estimator} x {N=1, 5x coverage} decides whether "
           "the best combined configuration beats coverage alone. The "
           "prediction is that it DOES on the raw numbers and that the finding "
           "is nonetheless not usable, because the winning cell is an ORACLE "
           "arm and the realisable estimator (Q30E) gained nothing.",
           "state the four cells with their sems, the margin of the best "
           "combined configuration over coverage alone, and -- on the same row "
           "-- whether the winning arm is oracle-bound. DELIVERABLE: the 2x2 "
           "and one plain sentence. metric = the margin of the best combined "
           "configuration over iid at N=5; control = 0. No gate.", S13_MARKS,
           note="The caveat is the deliverable. A 2x2 whose winner is an "
                "oracle is a statement about headroom, not about a "
                "configuration anyone can build, and reporting the margin "
                "without that sentence would be the tenth fault.")
    prereg("Q42C", ("none", None),
           "Without a written stop rule the Q30 estimator search will be "
           "re-proposed. The prediction is that the retention measured in Q35C "
           "is below 0.5 and the stop rule therefore binds.",
           "state the stop rule, the exact measurement that would reverse it, "
           "and the queue position Q30's remaining items are moved to. "
           "DELIVERABLE: the rule, in one paragraph, with its reversal "
           "condition. metric = 1 if the stop rule binds, 0 if it does not; "
           "control = 0. No gate.", S13_MARKS,
           note="A DECISION item.")


# ---------------------------------------------------------------------------
def q42a():
    t0 = time.time()
    c = _raw("Q35C") or {}
    a = _raw("Q35A") or {}
    F = _fin()
    ret = c.get("oracle_retention_ratio")
    sem = c.get("sem_ratio")
    ran = "Q35C" in F
    if not ran:
        verdict = "NOT RUN -- no deprioritisation is justified"
        redundant = None
    else:
        redundant = bool(ret is not None and ret + 2 * (sem or 0.0)
                         < RETENTION_GATE)
        verdict = ("REDUNDANT WITH COVERAGE for the live spec"
                   if redundant else
                   ("NOT REDUNDANT -- retention clears the gate"
                    if ret is not None and ret - 2 * (sem or 0.0)
                    >= RETENTION_GATE else "UNRESOLVED within +-2 sem"))
    detail = {
        "q35c_present": ran,
        "retention_ratio": ret, "sem": sem, "gate": RETENTION_GATE,
        "verdict_2sem": c.get("verdict_2sem"),
        "oracle_gain_N1": c.get("oracle_gain_N1"),
        "oracle_gain_N5": c.get("oracle_gain_N5"),
        "reread_gain_N1_to_N5_iid": c.get("reread_gain_N1_to_N5_iid"),
        "em_retention": c.get("em_retention"),
        "decision": verdict,
        "deprioritisation": (
            "Q30's remaining estimator items move to the TAIL of the queue. "
            "They are not cancelled: they remain worth scoring as an "
            "emission-model result. They are simply not a lever for the live "
            "spec, because the spec already runs at 5x coverage, which is "
            "where the gain has collapsed."
            if redundant else
            "NO deprioritisation -- the retention does not clear the "
            "threshold for it."),
        "OPEN_PROBLEM": {
            "title": "the oracle headroom at N = 1",
            "size": c.get("oracle_gain_N1"),
            "status": "OPEN, and it survives this deprioritisation intact",
            "why_it_stays_open": "redundant-with-coverage is a statement about "
                                 "the live CONFIGURATION, not about the "
                                 "physics. The oracle's +0.155 at N = 1 is a "
                                 "real statement about the emission model: "
                                 "something knowable about the trace is not "
                                 "being used. A device that could not afford "
                                 "coverage would still want it, and a better "
                                 "emission model might raise the whole ladder "
                                 "rather than just its bottom rung.",
            "what_would_close_it": "an estimator that reaches within 0.03 of "
                                   "the oracle on HELD-OUT data (Q30E's gate) "
                                   "-- or a proof that the oracle's advantage "
                                   "is information the trace does not contain, "
                                   "which would make the headroom an artefact "
                                   "of the oracle's construction rather than a "
                                   "gap.",
            "distinction": "REDUNDANT WITH COVERAGE is not RESOLVED NEGATIVE. "
                           "Conflating the two is how a live open problem gets "
                           "quietly closed by a scheduling decision.",
        },
        "q35a_ladder": a.get("N_ladder"),
    }
    detail["reading"] = (
        f"retention {ret if ret is None else round(ret, 4)} +- "
        f"{sem if sem is None else round(sem, 4)} against a pre-registered "
        f"{RETENTION_GATE} -> {verdict}. The oracle's gain falls from "
        f"{c.get('oracle_gain_N1')} at N=1 to {c.get('oracle_gain_N5')} at "
        f"N=5, against a re-read gain of "
        f"{c.get('reread_gain_N1_to_N5_iid')} over the same interval: the two "
        f"capture the same thing. The oracle headroom stays on the books as an "
        f"OPEN PROBLEM -- redundant with coverage is not physically closed.")
    record("Q42A", "Q42", None if ret is None else float(ret),
           RETENTION_GATE, detail, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def q42b():
    t0 = time.time()
    b = _raw("Q35B") or {}
    e = _raw("Q30E") or {}
    cells = b.get("cells") or {}
    sems = b.get("sems") or {}
    oracle_bound = b.get("best_arm_is_oracle_bound") or {}
    grid = []
    for est in ("iid", "best_estimator"):
        for n, lbl in (("N1", "N = 1"), ("N5", "5x coverage")):
            k = f"{est}_{n}"
            grid.append({
                "estimator": ("iid (no estimation)" if est == "iid"
                              else b.get(f"best_arm_at_{n}") or "best"),
                "depth": lbl, "acc": cells.get(k), "sem": sems.get(k),
                "oracle_bound": (None if est == "iid"
                                 else bool(oracle_bound.get(
                                     "1" if n == "N1" else "5")))})
    margin = b.get("margin_best_combined_over_iid_at_N5")
    beats = b.get("best_combined_beats_N5_alone_by_2sem")
    realisable = e.get("paired_gain_mean")
    detail = {
        "grid": grid, "cells": cells, "sems": sems,
        "margin_best_over_coverage_alone": margin,
        "sem_of_margin": b.get("sem_of_margin"),
        "beats_by_2sem": beats,
        "winning_arm_at_N5": b.get("best_arm_at_N5"),
        "winning_arm_is_oracle": bool(oracle_bound.get("5")),
        "realisable_estimator_gain_Q30E": realisable,
        "realisable_gate": e.get("gate"),
        "realisable_verdict": e.get("verdict_2sem"),
        "plain_statement": (
            "ON THE RAW NUMBERS the best combined configuration beats coverage "
            "alone. IT IS NOT USABLE. The winning arm at 5x coverage is "
            f"{b.get('best_arm_at_N5')}, which is ORACLE-BOUND -- it is handed "
            "the true parameter -- and the best REALISABLE estimator the Q30 "
            f"search found gained {realisable} against a +0.03 gate, i.e. "
            "nothing. The honest 2x2 therefore has three real cells and one "
            "upper bound, and the answer to 'does the best combined "
            "configuration beat coverage alone' is: only the unattainable one "
            "does."),
    }
    detail["reading"] = (
        f"iid N=1 {cells.get('iid_N1')}, iid 5x {cells.get('iid_N5')}, best "
        f"estimator N=1 {cells.get('best_estimator_N1')}, best estimator 5x "
        f"{cells.get('best_estimator_N5')}. Margin over coverage alone "
        f"{margin} (beats by 2 sem: {beats}) -- but the winning arm is the "
        f"ORACLE, and the realisable estimator gained {realisable}. Only the "
        f"unattainable configuration beats coverage alone.")
    record("Q42B", "Q42", None if margin is None else float(margin), 0.0,
           detail, rows=grid, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def q42c():
    t0 = time.time()
    a = _raw("Q42A") or {}
    F = _fin()
    binds = bool(a.get("decision", "").startswith("REDUNDANT"))
    done = [i for i in Q30_ITEMS if i in F]
    detail = {
        "stop_rule": (
            "DO NOT run further estimator families for the live spec unless "
            "the oracle retention ratio at 5x coverage rises above 0.5. The "
            "oracle bounds every estimator -- Q35C's arm reproduces Q24G's "
            "oracle to 1.3e-15 with s_hat = truth, and no estimator beats a "
            "perfect s_hat -- so a retention below 0.5 is a statement about "
            "the whole programme's value for the spec, not about one "
            "construction."),
        "binds_now": binds,
        "retention_measured": a.get("retention_ratio"),
        "gate": RETENTION_GATE,
        "reversal_condition": (
            "re-measure the oracle retention ratio at the coverage the spec "
            "actually runs at, at full budget and with the draw/pool spreads "
            "separate. If it clears 0.5 by more than 2 sem, the stop rule is "
            "void and the estimator search is back on the critical path. Any "
            "change to the spec's coverage ALSO voids it, because the "
            "retention is measured AT a coverage and does not transfer."),
        "second_reversal_condition": (
            "if a future spec cannot afford coverage -- a sample-limited "
            "application, per Q41D -- the whole calculation changes: at N = 1 "
            "the oracle headroom is +0.155 and the estimation programme is the "
            "largest single lever available. The stop rule is conditional on "
            "the 5x-coverage spec, and that condition must be restated "
            "whenever it is cited."),
        "q30_items_already_scored": done,
        "queue_position": ("TAIL -- after every fifth-brief item and after the "
                           "Q27 hardening. Not cancelled."
                           if binds else "unchanged"),
        "what_is_NOT_stopped": [
            "Q30E's gate as an emission-model result -- it stands on its own "
            "and has already been scored",
            "the OPEN PROBLEM entry for the oracle headroom (Q42A)",
            "any work that changes the EMISSION MODEL rather than the "
            "estimator, because that could raise the whole ladder instead of "
            "its bottom rung",
        ],
    }
    detail["reading"] = (
        f"stop rule {'BINDS' if binds else 'does not bind'} at a measured "
        f"retention of {a.get('retention_ratio')} against {RETENTION_GATE}. "
        f"Q30's queue position: {detail['queue_position']}. The rule is void "
        f"the moment either the retention clears 0.5 or the spec stops running "
        f"at 5x coverage.")
    record("Q42C", "Q42", 1.0 if binds else 0.0, 0.0, detail,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q42A", what="the Q30 redundancy verdict, with the oracle "
                             "headroom kept OPEN",
             fn=q42a, register=register, max_reads=0, est_s=60,
             gates=["Q42A"]),
        dict(id="Q42B", what="the 2x2 {iid, best estimator} x {N=1, 5x}, with "
                             "the oracle caveat",
             fn=q42b, register=register, max_reads=0, est_s=60,
             gates=["Q42B"]),
        dict(id="Q42C", what="the stop rule and its reversal condition",
             fn=q42c, register=register, max_reads=0, est_s=60,
             gates=["Q42C"], needs=["Q42A"]),
    ]
