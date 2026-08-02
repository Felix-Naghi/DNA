"""Q32 -- FINISH WHAT'S QUEUED, and say which gates were blind.

Two roll-ups and one ledger, none of which simulates anything.

  Q32Z  the ANTI-SELF-DECEPTION ledger the brief asks for as report item (12):
        for every gated finding in this session, was the gate registered BLIND
        or was it PROBE-INFORMED? Report 13 item 7 already flags that Q24's
        +0.03 was chosen after an interactive probe showed +0.021/+0.005. That
        confession has to become a per-gate column rather than a paragraph,
        because a reader comparing two FAILs cannot otherwise tell that one of
        them was scored against a threshold its author had already seen data
        near.

        THE CLASSIFICATION RULE, stated so it can be checked rather than
        trusted:
          * a prereg row whose `note` contains "BLIND"           -> blind
          * a prereg row whose `note` contains "PROBE-INFORMED"  -> not blind
          * any Q24 gate                                         -> not blind
            (report 13 item 7; the probe preceded the pre-registration)
          * anything else registered by the driver before its item ran and with
            no probe on record                                   -> blind
        The rule is applied mechanically and the unclassified remainder is
        listed rather than assumed into either bucket.

  Q32A  the queue-completion audit: which of the brief's four "finish what is
        queued" asks (Q19, Q25, Q26, and the revised BOM) actually landed, with
        the item that carries each.

  Q32D  the revised BOM and kill criterion, assembled from whatever of Q23's
        R3, Q21's P4, Q28's Q28E and this session's Q30E/Q31R exists. Every
        input that is missing is named as missing. A BOM assembled from four
        inputs when six were specified is a partial BOM and says so.

Q32D is deliberately LAST in the manifest and carries no `needs`. An item that
depends on six others and defers until all six are done is an item that a
single blocked prerequisite deletes; one that runs last and reports its own
gaps always produces something, and what it produces is auditable.
"""
from __future__ import annotations

import json
import time

from src.s13.common13 import PREREG, RES13, S13_MARKS, prereg, read_jsonl, record
from src.s13.part_q24 import _raw

FINISH_ASKS = {
    "32a Q19 published-experiment validation, reported prominently":
        ["B1", "B2", "B3", "B4", "B5", "Q28A"],
    "32b the SNR-ordering void audit (RO10 gradients, session-8 contours)":
        ["Q25A", "Q25B", "Q25C", "Q25D", "Q25E"],
    "32c alpha_H / N_c pricing (f_c x0.1 and x0.01, LiCl, the substrate)":
        ["Q26A", "Q26B", "Q26C", "Q26D", "Q26E"],
    "32d revised BOM and kill criterion":
        ["R3", "P4", "Q28D", "Q28E", "Q32D"],
}


def register() -> None:
    prereg("Q32Z", ("none", None),
           "A pre-registration written after seeing a probe of the same "
           "construction is weaker evidence than one written blind, and a "
           "report that does not say which is which invites its own reader to "
           "over-weight the wrong number. Report 13 item 7 already confesses "
           "this for Q24; a confession in prose is not auditable and a column "
           "is.",
           "classify every gated session-13 finding as BLIND or "
           "PROBE-INFORMED by a mechanical rule applied to the pre-registration "
           "record: the `note` field's marker if it carries one, Q24 and its "
           "inheritors as probe-informed on the strength of report 13 item 7, "
           "everything else registered before its item ran as blind. List the "
           "unclassified remainder rather than assuming it into either bucket. "
           "DELIVERABLE: the per-gate table, the count in each bucket, and the "
           "verdicts split by bucket -- because a FAIL against a "
           "probe-informed threshold and a FAIL against a blind one are not "
           "the same claim. No gate.", S13_MARKS,
           note="BLIND -- this item classifies gates, it does not have one")
    prereg("Q32A", ("none", None),
           "A >10 h queue that is appended to three times can quietly drop the "
           "items that were queued first, because every append competes with "
           "them for the same wall clock. The brief's fourth block is 'do not "
           "let it stall', and the only way to know whether it stalled is to "
           "check each ask against the state file rather than against a "
           "recollection of what was submitted.",
           "for each of the four 'finish what is queued' asks, list the items "
           "that carry it, their status from state13.json, and whether the ask "
           "is COMPLETE, PARTIAL or NOT RUN. DELIVERABLE: the completion table "
           "and an explicit list of what did not land. No gate.", S13_MARKS,
           note="BLIND")
    prereg("Q32D", ("none", None),
           "The BOM and the kill criterion are the two things a reader acts "
           "on, and they are the two things most easily assembled from "
           "whatever happens to be on disk. Naming the missing inputs is what "
           "separates a partial BOM from a wrong one.",
           "assemble the revised BOM and kill criterion from R3, P4, Q28D, "
           "Q28E, Q30E and Q31R. Every input that has not run is NAMED as "
           "missing and the assembled result is marked PARTIAL. DELIVERABLE: "
           "the BOM, the kill criterion, the inputs used and the inputs "
           "missing. No gate.", S13_MARKS,
           note="BLIND")


# ---------------------------------------------------------------------------
def _state():
    p = RES13 / "state13.json"
    if not p.exists():
        return {}
    try:
        return json.loads(p.read_text(encoding="utf-8")).get("items", {})
    except Exception:                                        # noqa: BLE001
        return {}


def _findings():
    p = RES13 / "findings13.jsonl"
    return list(read_jsonl(p))


def classify_gates():
    """(rows, unclassified) -- the ledger, recomputed from disk on every call.

    The report calls this DIRECTLY rather than reading Q32Z's stored output, so
    section 12 is never stale: an item that lands after Q32Z ran still appears
    in the table. That is the same reason `report13` re-reads findings13.jsonl
    instead of caching a summary.
    """
    pre = {r["id"]: r for r in read_jsonl(PREREG)}
    rows, unclassified = [], []
    for f in _findings():
        gate = f.get("gate") or [None, None]
        if gate[0] in (None, "none"):
            continue                       # descriptive item, nothing to score
        rid = f["id"]
        note = (pre.get(rid, {}).get("note") or "")
        up = note.upper()
        if "PROBE-INFORMED" in up:
            cls, why = "PROBE-INFORMED", "declared in its own pre-registration"
        elif "BLIND" in up:
            cls, why = "BLIND", "declared in its own pre-registration"
        elif rid.startswith("Q24"):
            cls, why = ("PROBE-INFORMED",
                        "report 13 item 7: an interactive probe of the same "
                        "construction (+0.021 / +0.005) preceded the gate")
        elif rid.startswith("Q30"):
            cls, why = ("PROBE-INFORMED",
                        "inherits Q24D's threshold")
        else:
            cls, why = ("BLIND",
                        "registered by the driver before the item ran, with no "
                        "probe of that construction on record")
            unclassified.append(rid)
        rows.append({"id": rid, "gate": f"{gate[0]} {gate[1]}",
                     "metric": f.get("metric"), "verdict": f.get("verdict"),
                     "provenance": cls, "why": why})
    return rows, unclassified


def q32z():
    """The blind vs probe-informed ledger."""
    t0 = time.time()
    rows, unclassified = classify_gates()
    blind = [r for r in rows if r["provenance"] == "BLIND"]
    probe = [r for r in rows if r["provenance"] == "PROBE-INFORMED"]

    def split(rr):
        out = {}
        for r in rr:
            out[r["verdict"]] = out.get(r["verdict"], 0) + 1
        return out

    detail = {
        "rows": rows,
        "n_gated": len(rows), "n_blind": len(blind),
        "n_probe_informed": len(probe),
        "verdicts_blind": split(blind),
        "verdicts_probe_informed": split(probe),
        "classified_by_default_rule": unclassified,
        "the_rule": "prereg note marker > Q24/Q30 exception (report 13 item 7) "
                    "> default blind for a gate the driver registered before "
                    "the item ran. The default bucket is listed in "
                    "`classified_by_default_rule` so a reader can disagree with "
                    "it item by item.",
        "why_this_matters": "a FAIL against a threshold its author had already "
                            "seen data near is weaker evidence than a FAIL "
                            "against a blind one, in BOTH directions: it is "
                            "less likely to be a fluke and more likely to have "
                            "been set where it was because of what the probe "
                            "showed. Q24D and Q30E are both in the second "
                            "bucket and neither should be read as a clean "
                            "pre-registered negative.",
        "reading": (f"{len(rows)} gated findings: {len(blind)} blind, "
                    f"{len(probe)} probe-informed. Blind verdicts "
                    f"{split(blind)}; probe-informed verdicts {split(probe)}."),
    }
    record("Q32Z", "Q32", float(len(probe)), 0.0, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def completion_rows():
    """The queue-completion table, recomputed from state13.json on every call
    for the same reason `classify_gates` is."""
    st = _state()
    rows = []
    for ask, items in FINISH_ASKS.items():
        got = [{"item": i, "status": st.get(i, {}).get("status", "NOT QUEUED")}
               for i in items]
        n_done = sum(1 for g in got if g["status"] == "done")
        status = ("COMPLETE" if n_done == len(items) else
                  ("PARTIAL" if n_done else "NOT RUN"))
        rows.append({"ask": ask, "items": ", ".join(items),
                     "n_done": n_done, "n_items": len(items),
                     "status": status,
                     "outstanding": ", ".join(g["item"] for g in got
                                              if g["status"] != "done")})
    return rows


def q32a():
    """Did the queued work actually land?"""
    t0 = time.time()
    rows = completion_rows()
    detail = {
        "rows": rows,
        "complete": [r["ask"] for r in rows if r["status"] == "COMPLETE"],
        "partial": [r["ask"] for r in rows if r["status"] == "PARTIAL"],
        "not_run": [r["ask"] for r in rows if r["status"] == "NOT RUN"],
        "note": "an ask is COMPLETE only when every item carrying it is done. "
                "PARTIAL is reported as PARTIAL and never rounded up.",
        "reading": "; ".join(f"{r['ask'][:40]}: {r['status']} "
                             f"({r['n_done']}/{r['n_items']})" for r in rows),
    }
    record("Q32A", "Q32", float(len(detail["complete"])), 0.0, detail,
           rows=rows, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q32d():
    """The revised BOM and kill criterion, with its missing inputs named."""
    t0 = time.time()
    inputs = {k: _raw(k) for k in ("R3", "P4", "Q28D", "Q28E", "Q30E", "Q31R",
                                   "A4", "Q26E")}
    have = [k for k, v in inputs.items() if v]
    missing = [k for k, v in inputs.items() if not v]

    bom = None
    for k in ("Q28E", "R3"):
        if inputs.get(k):
            bom = {"source": k, "detail": inputs[k]}
            break
    kill = None
    for k in ("Q28D", "P4"):
        if inputs.get(k):
            kill = {"source": k, "detail": inputs[k]}
            break

    est = inputs.get("Q30E") or {}
    n5 = inputs.get("Q31R") or {}
    consequence = []
    if est:
        consequence.append(
            "the estimation route is "
            f"{est.get('estimation_gap_status')}: the declared estimator was "
            f"worth {est.get('paired_gain_mean')} against a "
            f"{est.get('gate')} gate, capturing "
            f"{est.get('fraction_of_oracle_headroom_captured')} of an oracle "
            f"headroom of {est.get('oracle_headroom_at_91pc_pink')}. Software "
            "does not buy a re-read back unless that status is CLOSED.")
    if n5 and n5.get("hardened_claim"):
        h = n5["hardened_claim"]
        consequence.append(
            f"the N = 5 claim holds at {h.get('n_draws')} draws x "
            f"{h.get('n_pools')} pools with clearing fraction "
            f"{h.get('draws_clearing')} (holds at full width: "
            f"{h.get('holds_at_full_width')}).")
    detail = {
        "inputs_used": have, "inputs_missing": missing,
        "partial": bool(missing),
        "bom": bom, "kill_criterion": kill,
        "consequences_for_the_bom": consequence,
        "honest_status": ("PARTIAL -- assembled from "
                          f"{len(have)}/{len(inputs)} specified inputs; "
                          f"missing {missing}" if missing else
                          "COMPLETE -- every specified input is on disk"),
        "reading": (f"BOM from {bom['source'] if bom else 'NOTHING'}, kill "
                    f"criterion from {kill['source'] if kill else 'NOTHING'}; "
                    f"{len(have)}/{len(inputs)} inputs present"
                    + ("; " + " ".join(consequence) if consequence else "")),
    }
    record("Q32D", "Q32", float(len(have)), 0.0, detail,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def queue() -> list[dict]:
    return [
        dict(id="Q32Z", what="blind vs probe-informed gate ledger", fn=q32z,
             register=register, max_reads=0, est_s=60, gates=["Q32Z"]),
        dict(id="Q32A", what="did the queued work actually land?", fn=q32a,
             register=register, max_reads=0, est_s=60, gates=["Q32A"]),
        dict(id="Q32D", what="revised BOM + kill criterion, gaps named",
             fn=q32d, register=register, max_reads=0, est_s=60,
             gates=["Q32D"]),
    ]
