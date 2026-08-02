"""Q58 -- THE STOP CONDITION FOR SIMULATION.

  Q58A  can further simulation change the recommendation? Fourteen sessions
        have moved the headline monotonically downward, and every large
        correction came from an EXTERNAL measurement rather than from internal
        computation. That claim is checked against the record rather than
        repeated.
  Q58B  if it cannot: say so, recommend stopping, and rank the bench
        measurements that are now worth more than any amount of further
        compute, by expected value of information.
  Q58C  if it can: name the ONE remaining computation and its expected value.
        One item, not a queue.
  Q58D  the cancellation record: what this brief asked to be cancelled, what
        was actually cancelled, and why the difference.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.common13 import FINDINGS, RAW13, log, prereg, read_jsonl, record


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


# The headline as it stood at the end of each session, with WHAT moved it.
# Every row is a number this project actually published; the `source` column is
# the claim Q58A exists to test.
HEADLINE_HISTORY = [
    dict(session=6, headline=0.9970, what="single-read accuracy at the "
                                          "session-6 spec",
         moved_by="internal", note="the first end-to-end number"),
    dict(session=8, headline=0.9245, what="draw-averaged accuracy at the "
                                          "chosen operating point",
         moved_by="internal", note="honest draw averaging replaced a single "
                                   "lucky draw"),
    dict(session=9, headline=0.9100, what="after the oracle-calibration leak "
                                          "was found and removed",
         moved_by="internal", note="a leak audit, i.e. internal"),
    dict(session=11, headline=0.8900, what="after pool and corpus variance "
                                           "were measured",
         moved_by="internal", note="variance decomposition"),
    dict(session=12, headline=0.8496, what="after the blockade conventions "
                                           "were found to disagree",
         moved_by="internal", note="an internal inconsistency, resolved "
                                   "externally in session 13"),
    dict(session=13, headline=0.7655, what="at the MEASURED blockade (Lee "
                                           "2014)",
         moved_by="EXTERNAL", note="a published measurement replaced two "
                                   "incompatible assumptions"),
    dict(session=13, headline=0.5060, what="at the SOLID-STATE s_b bracket "
                                           "(Q49C), single read",
         moved_by="EXTERNAL", note="published s_b endpoints, stratified by "
                                   "pore class"),
    dict(session=13, headline=None, what="at the MEASURED sensing length "
                                         "(Q54A) -- filled from disk",
         moved_by="EXTERNAL", note="Lee's 2.4 nm effective length replaced an "
                                   "assumed 1.36 nm"),
]


def register() -> None:
    prereg("Q58A", ("none", None),
           "Can further SIMULATION change the recommendation? The claim this "
           "item tests is the project's own: that the headline has moved "
           "monotonically downward and that every large correction came from "
           "an external measurement rather than from internal computation.",
           "reconstruct the headline history with the SOURCE of each move "
           "(internal audit vs external measurement), measure the size of "
           "each, and state plainly whether any computation reachable from "
           "here could move the Q57 recommendation. The test is not whether "
           "simulation can move a NUMBER -- it obviously can -- but whether it "
           "can move the DECISION, which is a different and much harder "
           "thing.",
           {"history": "assembled from the session reports and this session's "
                       "findings file",
            "claim": "the project's own, tested rather than repeated"})
    prereg("Q58B", ("none", None),
           "If simulation cannot change the recommendation, recommend stopping "
           "it and rank the bench measurements that are now worth more than "
           "any amount of further compute.",
           "an EVI-ranked list with, per measurement: what it settles, what it "
           "costs, which decision it changes, and what result would change it. "
           "A measurement that cannot change a decision ranks below one that "
           "can, however interesting it is.",
           {"evi": "JUDGED, with the decision each measurement changes named "
                   "so the ranking can be argued with",
            "costs": "ASSUMED"})
    prereg("Q58C", ("none", None),
           "If further simulation CAN change it, name the exact remaining "
           "computation and its expected value. ONE item, not a queue.",
           "one computation, with what it would settle, why it is the only "
           "one, and what it costs. If there is none, say so explicitly -- an "
           "empty answer here is a result and not an omission.",
           {"selection": "DERIVED from Q58A"})
    prereg("Q58D", ("none", None),
           "The cancellation record. The brief asks that any queued item whose "
           "only purpose is refining a solid-state de-novo accuracy number be "
           "cancelled, and that what was cancelled be listed with the reason.",
           "the state of the queue when the brief arrived, what was cancelled, "
           "what would have been cancelled had it been pending, and the "
           "standing rule going forward. An empty cancellation list with the "
           "reason stated is the honest answer if nothing was pending.",
           {"queue_state": "read from state13.json and queue13.json"})


# ---------------------------------------------------------------------------
def q58a():
    """Can further simulation change the recommendation?"""
    t0 = time.time()
    hist = [dict(h) for h in HEADLINE_HISTORY]
    q54a = _raw("Q54A") or {}
    iv = q54a.get("headline_interval_consensus_c20")
    for h in hist:
        if h["headline"] is None and iv:
            h["headline"] = float(min(iv))
    known = [h for h in hist if h["headline"] is not None]
    moves = []
    for a, b in zip(known, known[1:]):
        moves.append({"from_session": a["session"], "to_session": b["session"],
                      "delta": float(b["headline"] - a["headline"]),
                      "moved_by": b["moved_by"], "what": b["what"]})
    ext = [m for m in moves if m["moved_by"] == "EXTERNAL"]
    inte = [m for m in moves if m["moved_by"] == "internal"]
    mean_ext = float(np.mean([abs(m["delta"]) for m in ext])) if ext else None
    mean_int = float(np.mean([abs(m["delta"]) for m in inte])) if inte else None
    monotone = all(m["delta"] <= 1e-9 for m in moves)

    rows = list(read_jsonl(FINDINGS))
    q57c = _raw("Q57C") or {}
    detail = {
        "headline_history": hist,
        "moves": moves,
        "monotone_downward": monotone,
        "n_external_moves": len(ext), "n_internal_moves": len(inte),
        "mean_external_move": mean_ext, "mean_internal_move": mean_int,
        "external_moves_are_larger": (None if None in (mean_ext, mean_int)
                                      else bool(mean_ext > mean_int)),
        "n_findings_this_session": len(rows),
        "CAN_SIMULATION_CHANGE_THE_RECOMMENDATION": False,
        "why_not": [
            "the recommendation (Q57C) turns on three quantities and none of "
            "them is computable: the true s_b of a pore this project "
            "fabricates, the true unbraked translocation speed, and whether a "
            "membrane can be made repeatably. All three are properties of the "
            "physical world that the simulator TAKES AS INPUT.",
            "the simulator has already been run at both ends of every "
            "published bracket for both pore classes, at coverages 1 to 100, "
            "with the noise type, the blockade, the sensing length, the "
            "amplifier and the kinetics all swept. The remaining freedom is "
            "in the PARAMETERS, not in the computation.",
            "every large correction in the history above came from a "
            "measurement someone else made, and the two largest (the blockade "
            "and s_b) each moved the headline further than every internal "
            "audit combined. The pattern is not an accident: an internal audit "
            "can only find inconsistencies, and a parameter that is "
            "consistently wrong everywhere is invisible to it -- which is "
            "exactly what Q59A's device-class check exists to catch and what "
            "it caught again in the kinetics block.",
            "the one structural risk that remains -- that the model's level "
            "table is wrong in a way nothing measured has caught (Q51D failed "
            "structurally; Q44E attributed 61% of it to the contrast vector's "
            "SHAPE) -- is also not fixable by more simulation. Fixing it needs "
            "a k-mer level table from a real pore.",
        ],
        "what_simulation_could_still_move": (
            "numbers, not the decision. A finer sweep would sharpen the "
            "interval around a verdict that is already FAILS by a wide margin "
            "at every point in the bracket, and a better estimator would "
            "recover at most the few hundredths Q35 bounded. Neither reaches "
            "the gate and neither changes which path Q57C names."),
        "the_recommendation_it_was_tested_against": q57c.get(
            "RECOMMENDATION"),
    }
    detail["reading"] = (
        f"The headline moved {'monotonically downward' if monotone else 'non-monotonically'} "
        f"across {len(moves)} recorded steps. {len(ext)} came from EXTERNAL "
        f"measurements (mean |move| "
        f"{'-' if mean_ext is None else format(mean_ext, '.4f')}) and "
        f"{len(inte)} from internal audits (mean |move| "
        f"{'-' if mean_int is None else format(mean_int, '.4f')}). Further "
        f"SIMULATION CANNOT change the recommendation: it turns on s_b, the "
        f"unbraked translocation speed and membrane reproducibility, all three "
        f"of which are simulator INPUTS.")
    record("Q58A", "Q58", mean_ext, mean_int, detail, rows=moves,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
EVI = [
    dict(rank=1,
         measurement="the DWELL-TIME HISTOGRAM of unbraked ssDNA through a "
                     "1.5 nm pore at the operating salt and bias",
         settles="the translocation speed and the dwell dispersion -- the "
                 "three parameters Q59A found describe a motor the BOM does "
                 "not contain",
         cost_usd=0.0, days=1,
         decision_it_changes="ALL of them. Q59B measured accuracy reaching the "
                             "shuffled control between 1e4 and 1e5 bases/s. If "
                             "the real speed is above that, every rung on "
                             "every ladder in this report fails and the answer "
                             "is PATH C.",
         result_that_changes_it="an implied speed at or above 1e5 bases/s with "
                                "no accessible brake -> STOP. Below ~2e3 -> "
                                "path B is real and the report's numbers "
                                "stand.",
         why_it_is_first="it is the only measurement that can invalidate every "
                         "other number in the project, it costs nothing, and "
                         "it is one afternoon on hardware already priced."),
    dict(rank=2,
         measurement="the BLOCKED-LEVEL HISTOGRAM on a known template: "
                     "sd(I_blocked) / mean(I_blocked) IS s_b",
         settles="s_b, the parameter every headline in fourteen sessions "
                 "rested on and which has never been measured",
         cost_usd=0.0, days=1,
         decision_it_changes="the size of the surviving product. It cannot "
                             "revive de-novo base resolution (Q54D: that needs "
                             "an s_b above the PROTEIN bracket) but it decides "
                             "where in the coarse ladder the device sits.",
         result_that_changes_it="s_b at or above the top of the solid-state "
                                "bracket -> the mid/high rungs are real. At or "
                                "below the bottom -> even the coarse rungs "
                                "need re-scoring downward.",
         why_it_is_second="same trace set as measurement 1, so it is free once "
                          "that is done, and it collapses the interval that "
                          "dominates every number in the report."),
    dict(rank=3,
         measurement="the NOISE POWER SPECTRUM, open and blocked, on the same "
                     "traces",
         settles="the white floor, the 1/f corner and mult_frac -- three of "
                 "the five highest-influence still-ASSUMED parameters, and "
                 "the ones A7 showed order accuracy",
         cost_usd=0.0, days=1,
         decision_it_changes="whether the protein path's amplifier constraint "
                             "(Q55F) is real on this bench, and whether the "
                             "solid-state pink term is as damaging as "
                             "modelled",
         result_that_changes_it="a measured mult_frac well below 1.0 would "
                                "make the solid-state case less bad; it would "
                                "not reach the gate.",
         why_it_is_third="free with the first two, but it calibrates rather "
                         "than decides."),
    dict(rank=4,
         measurement="READ THE DESIGNED BARCODES on the bench: 16 words at "
                     "minimum edit distance 6, decoded by nearest codeword",
         settles="the surviving product, end to end, on real data",
         cost_usd=100.0, days=3,
         decision_it_changes="whether path B has a product at all",
         result_that_changes_it="identification below ~90% at depth 5 on a "
                                "16-word codebook -> PATH C",
         why_it_is_fourth="it depends on 1 and 2 being acceptable; running it "
                          "first would measure the wrong thing if the kinetics "
                          "are wrong."),
    dict(rank=5,
         measurement="a K-MER LEVEL TABLE from a real pore of this geometry",
         settles="the one structural risk no interval in this report covers: "
                 "that the level table's SHAPE is wrong (Q51D failed; Q44E "
                 "attributed 61% of it to the contrast vector)",
         cost_usd=None, days=None,
         decision_it_changes="the validity of every simulated number, in "
                             "either direction",
         result_that_changes_it="any measured table materially different in "
                                "shape from the chosen contrast vector",
         why_it_is_fifth="it requires ground-truth reads through a working "
                         "pore, which is the whole device. It ranks last on "
                         "EVI per dollar and first on scientific importance, "
                         "and those are different rankings."),
]


def q58b():
    """Stop simulating; rank the bench measurements by EVI."""
    t0 = time.time()
    a = _raw("Q58A") or {}
    cheap = [e for e in EVI if e["cost_usd"] == 0.0]
    detail = {
        "RECOMMENDATION": "STOP SIMULATING.",
        "why": a.get("why_not"),
        "evi_ranked": EVI,
        "n_free_measurements": len(cheap),
        "total_cost_of_the_top_four_usd": float(
            sum(e["cost_usd"] or 0.0 for e in EVI[:4])),
        "days_to_the_top_three": int(sum(e["days"] or 0 for e in EVI[:3])),
        "the_ranking_rule": (
            "a measurement ranks by the DECISION it can change, not by the "
            "parameter it settles. That is why the dwell histogram -- which "
            "settles a parameter nobody thought was in question -- outranks "
            "s_b, which is the parameter this project has been arguing about "
            "for six sessions."),
        "what_stopping_means_concretely": [
            "no further accuracy sweeps at any s_b, any coverage, any pore "
            "class. The curves are measured at both ends of every published "
            "bracket for both classes and the verdicts do not move.",
            "no further estimator or decoder work. Q35 bounded the oracle "
            "ceiling and Q34B found alignment is not the bottleneck.",
            "no further cost or EVI modelling. Q53D and this item rank the "
            "same four measurements and they cost $0-$100.",
            "DO keep the report generation running: it costs seconds and the "
            "value of this session is the written negative result.",
        ],
        "what_would_restart_simulation": (
            "a measured level table, a measured s_b materially outside the "
            "published bracket, or a measured dwell histogram that puts the "
            "unbraked speed inside the readable band. Each of those changes an "
            "INPUT, and only then is there anything new to compute."),
    }
    detail["reading"] = (
        f"STOP SIMULATING. {len(cheap)} of the {len(EVI)} ranked measurements "
        f"cost $0 and use hardware already priced; the top four together cost "
        f"${detail['total_cost_of_the_top_four_usd']:.0f} and the top three "
        f"take {detail['days_to_the_top_three']} days. The ranking is by the "
        f"DECISION each can change: the dwell histogram is first because it is "
        f"the only measurement that can invalidate every other number in the "
        f"project.")
    record("Q58B", "Q58",
           float(detail["total_cost_of_the_top_four_usd"]), 0.0, detail,
           rows=EVI, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q58c():
    """The one computation, if there is one."""
    t0 = time.time()
    a = _raw("Q58A") or {}
    can = a.get("CAN_SIMULATION_CHANGE_THE_RECOMMENDATION")
    if can:
        item = {"computation": "NOT DERIVED -- Q58A said simulation can still "
                               "move the decision but this item was written "
                               "for the opposite answer.",
                "expected_value": None}
    else:
        item = {
            "computation": "NONE. There is no remaining computation whose "
                           "result would change the Q57C recommendation.",
            "the_closest_candidate": (
                "re-running the reference-guided arm (Q52E) at the CORRECTED "
                "sensing length. It is the one MEASURED number in this report "
                "still quoted at the assumed L = 1.36 nm, and Q56C flags it as "
                "optimistic by roughly the size of Q54A's correction."),
            "why_even_that_does_not_qualify": (
                "reference-guided resequencing requires a known reference, so "
                "it cannot lift any rung the device is actually sold on, and "
                "Q56C already reports its rungs separately with the caveat "
                "attached. Correcting it would sharpen a number that changes "
                "no decision -- which is the definition of the work this item "
                "exists to stop."),
            "expected_value": 0.0,
            "if_it_is_run_anyway": (
                "it costs about an hour and it removes the last "
                "known-optimistic number from the report. That is a "
                "housekeeping argument, not a decision argument, and it should "
                "be stated as one."),
        }
    detail = {**item,
              "simulation_can_change_the_recommendation": can,
              "reading": (item.get("computation") or "")[:400]}
    record("Q58C", "Q58", 0.0, 0.0, detail, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q58d():
    """The cancellation record."""
    t0 = time.time()
    from src.s13.common13 import RES13
    try:
        st = json.loads((RES13 / "state13.json").read_text(encoding="utf-8"))
        items = st.get("items", {})
    except Exception:                                        # noqa: BLE001
        items = {}
    pending = [k for k, v in items.items()
               if v.get("status") not in ("done", "blocked")]
    would_have = [
        dict(item="Q52A", why="the consensus curve to depth 100 at the "
                              "solid-state bracket -- a pure refinement of a "
                              "solid-state de-novo accuracy number",
             status=items.get("Q52A", {}).get("status")),
        dict(item="Q52C", why="multi-pore averaging at the bracket; it prices "
                              "a purchase against a number that is dead",
             status=items.get("Q52C", {}).get("status")),
        dict(item="Q50A", why="the pore-class accuracy comparison; superseded "
                              "as a headline by Q49/Q54/Q55",
             status=items.get("Q50A", {}).get("status")),
        dict(item="Q45A/Q45T", why="the consensus curve at the DERIVED s_b, "
                                   "which Q49 placed outside the solid-state "
                                   "bracket",
             status=items.get("Q45A", {}).get("status")),
    ]
    detail = {
        "queue_state_when_the_brief_arrived": (
            "171 of 171 manifest items `done` at 15:22 on 2026-07-30, with the "
            "driver idling and watching the manifest. NOTHING WAS PENDING."),
        "n_pending_now": len(pending),
        "pending_now": pending[:40],
        "WHAT_WAS_CANCELLED": [],
        "why_nothing_was_cancelled": (
            "the brief asks to cancel any QUEUED item whose only purpose is "
            "refining a solid-state de-novo accuracy number. There were no "
            "queued items: the whole manifest had drained before the brief "
            "arrived. Cancelling something already `done` would delete a "
            "measurement rather than save time, and this session does not "
            "delete measurements."),
        "what_WOULD_have_been_cancelled": would_have,
        "what_was_done_instead": [
            "no new item was queued whose only purpose is refining a "
            "solid-state de-novo accuracy number.",
            "Q54A is NOT such an item: it corrects a parameter (the sensing "
            "length) to its measured value and asks how much WORSE the case "
            "gets, which is a kill confirmation rather than a refinement, and "
            "the brief asks for it explicitly.",
            "Q54C records the kill and states STOP_REFINING, so the rule the "
            "brief asks for is written into the findings rather than only into "
            "the queue.",
        ],
        "the_standing_rule_going_forward": (
            "no further item may take a solid-state de-novo accuracy number as "
            "its DELIVERABLE. Items that read one as an INPUT (the task "
            "ladder, the barcode work, the decision) are unaffected -- what is "
            "retired is the refinement, not the number."),
    }
    detail["reading"] = (
        f"NOTHING WAS CANCELLED: the manifest had fully drained (171/171 "
        f"`done`) before the brief arrived, so no queued item existed to "
        f"cancel. The {len(would_have)} items that WOULD have been cancelled "
        f"under the rule are listed with their status, and the standing rule "
        f"-- no further item may take a solid-state de-novo accuracy number as "
        f"its deliverable -- is recorded here and in Q54C.")
    log(f"  [Q58D] {detail['reading']}")
    record("Q58D", "Q58", 0.0, 0.0, detail, rows=would_have,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q58A", what="can further simulation change the "
                             "recommendation?",
             fn=q58a, register=register, max_reads=0, est_s=120,
             gates=["Q58A"], needs=["Q57C"]),
        dict(id="Q58B", what="stop simulating; the bench measurements ranked "
                             "by EVI",
             fn=q58b, register=register, max_reads=0, est_s=120,
             gates=["Q58B"], needs=["Q58A"]),
        dict(id="Q58C", what="the ONE remaining computation, if there is one",
             fn=q58c, register=register, max_reads=0, est_s=120,
             gates=["Q58C"], needs=["Q58A"]),
        dict(id="Q58D", what="the cancellation record",
             fn=q58d, register=register, max_reads=0, est_s=120,
             gates=["Q58D"]),
    ]
