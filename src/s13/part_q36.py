"""Q36 -- CLOSE THE OPEN AUDITS.

  Q36A  Y2's w = 3 cost probe, RE-RUN under verified quiet. The number on disk
        does not exist: `Y2.detail.cost_probes` is a single entry reading
        {"w": 3, "contention_damaged": true, "attempts_used": 3, "note": "no
        quiet probe obtainable; the sweep top is set from the conservative
        default instead"}. Y2 therefore truncated its exact window sweep at
        w = 3 on a DEFAULT rather than on a measurement, and reported
        `truncated_by_cost: true` with one length clearing on the mean out of
        eight. If the machine is in fact fast enough for w = 4 or w = 5, Y2's
        window conclusion was decided by a failed probe.

  Q36R  THE OPEN-AUDIT LEDGER. One row per open audit -- Y2's cost numbers,
        Q25 (the snr() ordering void), Q26 (alpha_H / N_c pricing), Q27 (the
        N = 5 hardening), Q30E (the estimation gate) -- with what is on disk,
        what is missing, and what the missing part would decide. It carries NO
        `needs`, deliberately: this is the Q32 pattern, where a roll-up that
        depends on its subjects cannot report that its subjects did not run. A
        ledger that says "Q25 NOT RUN" is the audit answer at the time it ran.

        The ledger in report13.md's section 19 is the AUTHORITATIVE one, because
        it is regenerated from findings13.jsonl after every item and is never
        more than one item stale. This queued copy is a scored snapshot of it.

WHY Q36B-Q36E ARE NOT SEPARATE ITEMS HERE. The brief asks for Q25, Q26 and Q27
to be COMPLETED, not audited -- and they are already queued as part_q25,
part_q26 and part_q27, which run in this session's manifest immediately after
this module's block. Re-implementing them here would duplicate ~40 h of queued
work under new ids and would give two answers to each question. Q36R names them
and tracks their state instead; the work itself is where it already was.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.common13 import (FINDINGS, RAW13, S13_MARKS, checkpoint, log,
                              prereg, read_jsonl, record)

# Y2's own constants, imported rather than retyped.
from src.s13.part_q20 import (BUDGET_S_PER_READ, W_EXACT_MAX, W_START,
                              cost_probe)

PROBE_ATTEMPTS = 8             # Y2 used 3 and got none; this waits longer
PROBE_BACKOFF_NOTE = ("cost_probe sleeps 20 s between discarded attempts, so 8 "
                      "attempts is up to ~3 minutes of waiting for a quiet "
                      "machine rather than Y2's ~1 minute")

# The open audits this module tracks: id -> (what it decides, the finding ids
# that would close it).
AUDITS = {
    "Y2_cost": ("whether Y2's exact window sweep was truncated at w = 3 by a "
                "real cost limit or by a failed probe",
                ["Q36A"]),
    "Q25": ("whether any scalar (snr(), price gradient, SNR contour) ORDERS "
            "accuracy, and every historical ranking that used snr() re-derived "
            "or voided",
            ["Q25A", "Q25B", "Q25C", "Q25D", "Q25E"]),
    "Q26": ("alpha_H / N_c priced, the cheapest route to f_c x0.1 and x0.01, "
            "LiCl re-optimised against accuracy, and which noise term the "
            "anchor paper's insulating substrate actually attacks -- parasitic "
            "capacitance is a DIFFERENT term from Hooge 1/f",
            ["Q26A", "Q26B", "Q26C", "Q26D", "Q26E"]),
    "Q27": ("the N = 5 claim hardened: 24 draws x 16 pools, OAT +-50%, a "
            "2000-draw Latin hypercube, the 0.16 blockade tail, and the re-read "
            "mechanism",
            ["Q27A", "Q27B", "Q27C", "Q27D", "Q27E", "Q27F"]),
    "Q30E": ("whether ANY estimator reaches +0.03 of the oracle headroom on "
             "held-out data. A FAIL here is OPEN PROBLEM, never "
             "resolved-negative",
             ["Q30E"]),
}


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _findings():
    out = {}
    for r in read_jsonl(FINDINGS):
        out[r["id"]] = r
    return out


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q36A", ("none", None),
           "Y2's cost probe was CONTENTION-DAMAGED on all three attempts, so "
           "its exact window sweep stopped at w = 3 on a conservative default "
           "rather than on a measured cost. The prediction is that a quiet "
           "probe finds the machine FASTER than the default assumed, so w = 4 "
           "and possibly w = 5 are affordable inside the 4.0 s/read budget -- "
           "which would mean Y2's window conclusion (one length clearing on the "
           "mean, `truncated_by_cost: true`) was decided by a failed "
           "measurement and understates the affordable window.",
           "re-run `part_q20.cost_probe` at w = 3 upward to W_EXACT_MAX with 8 "
           "attempts instead of 3, discarding any probe taken with an outsider "
           "python alive exactly as Y2 does, under the driver's single-writer "
           "lock. DELIVERABLE: seconds per read at each w with the attempt count "
           "and the contention verdict on each; the largest w inside the 4.0 "
           "s/read budget; an explicit statement of whether Y2's w = 3 "
           "truncation was justified; and, if it was not, the number of window "
           "rows Y2 never measured. metric = the largest affordable w; control = "
           "the w = 3 Y2 assumed. No gate -- the numbers are the record.",
           S13_MARKS,
           note="BLIND -- registered before the first probe. This item measures "
                "the MACHINE, so it is the one item in the session whose result "
                "is a property of the host and not of the model, and it is "
                "worthless if taken under contention. That is why it discards "
                "rather than averages.")
    prereg("Q36R", ("none", None),
           "The session's open audits are individually tracked but have never "
           "been listed in one place with what each would decide, so it is "
           "possible for an audit to stay open for several sessions without "
           "anyone noticing it is load-bearing. The prediction is that at least "
           "two of the five are still open at the time this runs.",
           "one row per open audit -- Y2's cost numbers, Q25, Q26, Q27, Q30E -- "
           "reading findings13.jsonl for the finding ids that would close each "
           "one. DELIVERABLE: per audit, the ids done, the ids missing, the "
           "verdicts of those done, what the missing part would decide, and "
           "whether the audit is CLOSED / PARTIAL / NOT RUN. metric = the "
           "fraction of tracked finding ids present; control = the fraction "
           "present at the start of the session (0 for every id in this list "
           "except Y2's, which is present but damaged). NO `needs`: a roll-up "
           "that defers on its own subjects cannot report that its subjects did "
           "not run. No gate.", S13_MARKS,
           note="BLIND. The authoritative ledger is report13.md section 19, "
                "which is regenerated after every item; this is a scored "
                "snapshot of the same computation.")


# ---------------------------------------------------------------------------
def q36a():
    """Y2's w = 3 cost probe, re-run under verified quiet."""
    t0 = time.time()
    probes, spr_by_w = [], {}
    w_max_affordable = None
    for w in range(W_START, W_EXACT_MAX + 1):
        spr, info = cost_probe(w, attempts=PROBE_ATTEMPTS)
        info = dict(info)
        info["attempts_allowed"] = PROBE_ATTEMPTS
        probes.append(info)
        if spr is None:
            log(f"    [Q36A] w={w} STILL contention-damaged after "
                f"{PROBE_ATTEMPTS} attempts")
            break
        spr_by_w[w] = float(spr)
        log(f"    [Q36A] w={w}: {spr:.4f} s/read (budget "
            f"{BUDGET_S_PER_READ})")
        if spr > BUDGET_S_PER_READ:
            log(f"    [Q36A] w={w} exceeds the budget -- affordable sweep "
                f"stops at w={w-1}")
            break
        w_max_affordable = w
    checkpoint("Q36A_probes", probes)

    y2 = _raw("Y2") or {}
    y2_w = y2.get("w_exact_max_affordable")
    any_quiet = any(not p.get("contention_damaged") for p in probes)
    justified = (None if w_max_affordable is None or y2_w is None
                 else bool(int(w_max_affordable) <= int(y2_w)))
    detail = {
        "probes": probes, "secs_per_read_by_w": spr_by_w,
        "budget_s_per_read": BUDGET_S_PER_READ,
        "w_start": W_START, "w_exact_max_tried": W_EXACT_MAX,
        "attempts_allowed": PROBE_ATTEMPTS, "backoff_note": PROBE_BACKOFF_NOTE,
        "any_quiet_probe_obtained": any_quiet,
        "largest_affordable_w": w_max_affordable,
        "y2_assumed_w_exact_max_affordable": y2_w,
        "y2_truncated_by_cost": y2.get("truncated_by_cost"),
        "y2_cost_probe_on_disk": y2.get("cost_probes"),
        "y2_truncation_justified": justified,
        "extra_w_values_y2_never_measured": (
            [] if w_max_affordable is None or y2_w is None
            else list(range(int(y2_w) + 1, int(w_max_affordable) + 1))),
        "what_this_does_not_do": "it does not re-run Y2's ACCURACY rows at the "
                                 "newly affordable windows. It establishes the "
                                 "cost numbers the brief asked for and states "
                                 "how many window rows are missing; measuring "
                                 "them is part_q20's sweep, re-run with this "
                                 "ceiling.",
    }
    if not any_quiet:
        detail["reading"] = (
            f"STILL CONTENTION-DAMAGED after {PROBE_ATTEMPTS} attempts: no "
            f"quiet probe was obtainable, so Y2's w=3 cost number still does "
            f"not exist and its window truncation remains undecided. This is a "
            f"property of the host machine, not of the model.")
    else:
        detail["reading"] = (
            f"quiet probe obtained: "
            + ", ".join(f"w={w} {s:.3f} s/read" for w, s in spr_by_w.items())
            + f" against a {BUDGET_S_PER_READ} s/read budget. Largest "
            f"affordable w = {w_max_affordable}; Y2 assumed {y2_w}. Y2's "
            f"truncation was "
            + ("JUSTIFIED" if justified else
               f"NOT justified -- it never measured w in "
               f"{detail['extra_w_values_y2_never_measured']}"))
    record("Q36A", "Q36",
           None if w_max_affordable is None else float(w_max_affordable),
           None if y2_w is None else float(y2_w), detail,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q36r():
    """The open-audit ledger."""
    t0 = time.time()
    fs = _findings()
    rows, n_have, n_want = [], 0, 0
    for aid, (decides, ids) in AUDITS.items():
        have = [i for i in ids if i in fs]
        miss = [i for i in ids if i not in fs]
        n_have += len(have)
        n_want += len(ids)
        verdicts = {i: fs[i].get("verdict") for i in have}
        state = ("CLOSED" if not miss else
                 ("PARTIAL" if have else "NOT RUN"))
        # Y2's cost audit is a special case: the id is present on disk but the
        # NUMBER inside it is damaged, so "present" is not "closed".
        note = ""
        if aid == "Y2_cost":
            y2 = _raw("Y2") or {}
            cp = (y2.get("cost_probes") or [{}])
            damaged = bool(cp and cp[0].get("contention_damaged"))
            if damaged and "Q36A" not in fs:
                state = "NOT RUN"
                note = ("Y2 itself is done, but its cost probe is "
                        "CONTENTION-DAMAGED, so the number does not exist. "
                        "Present-on-disk is not closed.")
            elif "Q36A" in fs:
                q = _raw("Q36A") or {}
                note = (f"re-run: quiet probe obtained="
                        f"{q.get('any_quiet_probe_obtained')}, largest "
                        f"affordable w={q.get('largest_affordable_w')}, Y2 "
                        f"truncation justified={q.get('y2_truncation_justified')}")
        rows.append({"audit": aid, "state": state, "decides": decides,
                     "ids_tracked": ids, "ids_done": have, "ids_missing": miss,
                     "verdicts": verdicts, "note": note,
                     "frac_done": len(have) / max(1, len(ids))})
    open_audits = [r["audit"] for r in rows if r["state"] != "CLOSED"]
    detail = {
        "rows": rows, "n_ids_present": n_have, "n_ids_tracked": n_want,
        "frac_present": n_have / max(1, n_want),
        "open_audits": open_audits, "n_open": len(open_audits),
        "authoritative_copy": "report13.md section 19, regenerated after every "
                              "item",
        "no_needs_because": "a roll-up that defers on its own subjects cannot "
                            "report that its subjects did not run. This is the "
                            "Q32 pattern and it is deliberate.",
        "reading": "; ".join(
            f"{r['audit']} {r['state']} ({len(r['ids_done'])}/"
            f"{len(r['ids_tracked'])})" for r in rows),
    }
    record("Q36R", "Q36", float(detail["frac_present"]), 0.0, detail,
           rows=rows, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q36A", what="Y2's w=3 cost probe, re-run under quiet",
             fn=q36a, register=register, max_reads=8, est_s=1800,
             gates=["Q36A"]),
        dict(id="Q36R", what="the open-audit ledger", fn=q36r,
             register=register, max_reads=0, est_s=60, gates=["Q36R"]),
    ]
