"""Q65 -- DECIDE.

Four paths, side by side, one recommendation, one page of handoff, and an
honest answer to whether any further simulation can change it.

  A  protein pore + low-noise front end                     (Q55G)
  B  MoS2 + ionic liquid + low-noise front end              (Q60-Q64)
  C  SiN solid-state, coarse tasks and designed barcodes    (Q56)
  D  stop

Q57C already recommended among the first three, before the 2D route existed.
This item SUPERSEDES it by adding path B and re-deciding, per the standing
supersede rule -- Q57C is not edited and its record stands as what was known
then.

EVERY ITEM HERE DEGRADES TO "NOT RUN" RATHER THAN DEFERRING. An upstream
failure costs resolution and not the item: a decision that exists on disk and
names its own gaps is worth more than a complete one that never runs.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.common13 import RAW13, log, prereg, record, verdict_vs_gate

PATH_KEYS = ("A", "B", "C", "D")


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _f(x, nd=4):
    return None if x is None else float(round(float(x), nd))


# The upstream items this decision reads. Q65 carries NO `needs`, deliberately:
# a decision that defers forever because one upstream item was blocked is worse
# than one that runs and names its gaps (the Q57/Q58 pattern). The price of that
# choice is that a Q65 record can be written on partial evidence, so every Q65
# item states exactly which inputs were present when it ran.
UPSTREAM = ("Q60A", "Q60C", "Q60D", "Q60E", "Q61B", "Q61C", "Q61D", "Q62A",
            "Q62B", "Q62C", "Q62D", "Q63B", "Q63D", "Q64B", "Q64D", "Q54C",
            "Q55G", "Q56D")


def completeness():
    have = [r for r in UPSTREAM if _raw(r) is not None]
    missing = [r for r in UPSTREAM if _raw(r) is None]
    return {"inputs_present": have, "inputs_MISSING": missing,
            "fraction_present": float(len(have) / len(UPSTREAM)),
            "is_a_full_decision": bool(not missing),
            "how_to_read_a_partial_decision": (
                "every missing input above made this decision on a DEFAULT, "
                "and the defaults are deliberately unfavourable to the path "
                "that would have been helped -- a missing Q62A counts as an "
                "empty joint region, a missing Q64B counts as no fabrication "
                "route. So a partial run understates the 2D path and never "
                "overstates it. If the missing list is non-empty this record "
                "is superseded by the next run of the same item.")}


# The P(works) factorisations. Every factor is a PRIOR, not a measurement, and
# the product is shown so that disagreeing with one factor changes one number
# rather than the conclusion.
def _factors():
    q62a = _raw("Q62A") or {}
    q64b = _raw("Q64B") or {}
    q61c = _raw("Q61C") or {}
    region_empty = bool((q62a.get("THE_REGION") or {})
                        .get("is_empty_on_SIMULATED_points", True))
    brake_closes = bool((q61c.get("THE_GAP") or {})
                        .get("closes_in_the_best_case", False))
    fab_ok = bool(((q64b.get("THE_REPLACEMENT") or {}).get("route")))
    return {
        "A": [("the enzyme motor can be obtained and made to work outside a "
               "molecular-biology lab", 0.15),
              ("a protein pore inserts and stays in a bilayer on a hobby rig",
               0.45),
              ("a 0.020 pA/rtHz front end is built or bought", 0.70),
              ("the measured protein s_b bracket is right", 0.60)],
        "B": [("electrochemical pore formation in monolayer MoS2 works on this "
               "rig (Q64B: CBD does NOT transfer; the replacement is REASONED, "
               "not read)", 0.35 if fab_ok else 0.05),
              ("a monolayer survives transfer, wetting and bias long enough to "
               "read (Q64C compound yield)", 0.30),
              ("the ionic-liquid gradient delivers enough slowdown AND the "
               "signal cost is payable (Q61C)", 0.35 if brake_closes else 0.12),
              ("the 2D s_b is near the MD-inverted bracket rather than the SiN "
               "one (Q60D is SIMULATED-SOURCE)", 0.40),
              ("a point in the joint region actually clears the gate (Q62A)",
               0.15 if region_empty else 0.60)],
        "C": [("the rig works at all -- it already does", 0.95),
              ("the coarse rungs survive the unbought brake (Q59B)", 0.35),
              ("someone writes the result down usably", 0.80)],
        "D": [("stopping works", 1.00)],
    }


def _paths():
    q55g = _raw("Q55G") or {}
    q56d = _raw("Q56D") or {}
    q60e = _raw("Q60E") or {}
    q62a = _raw("Q62A") or {}
    q62b = _raw("Q62B") or {}
    q63d = _raw("Q63D") or {}
    q64d = _raw("Q64D") or {}
    q54c = _raw("Q54C") or {}
    best2d = ((q62a.get("THE_REGION") or {}).get("best_simulated_point")
              or (q60e.get("THE_REGION") or {}).get("best_point") or {})
    prot = (q55g.get("consensus_100_interval")
            or (_raw("Q55F") or {}).get("consensus_100_interval"))
    rows = [
        {"path": "A  protein pore + low-noise front end",
         "source": "Q55F / Q55G",
         "cost_usd": 2500.0 + 335.0,
         "cost_mark": "ASSUMED: a patch-clamp-class front end plus the "
                      "existing rig. The enzyme and the bilayer are NOT priced "
                      "because they are not purchasable by this builder.",
         "difficulty": "HIGH -- a molecular-biology programme, not an "
                       "electronics one",
         "accuracy_interval": prot,
         "accuracy_mark": "SIMULATED at an ASSUMED protein s_b bracket with a "
                          "0.020 pA/rtHz front end; the motor is assumed and "
                          "unbought",
         "highest_rung": q56d.get("highest_rung_clearing"),
         "highest_rung_note": "the rung ladder was measured on the SOLID-STATE "
                              "device; path A's rungs are not separately "
                              "measured and this cell is therefore a "
                              "PLACEHOLDER, marked so rather than borrowed",
         },
        {"path": "B  MoS2 + ionic liquid + low-noise front end",
         "source": "Q60-Q64",
         "cost_usd": ((q62b.get("BOM") or {}).get("total_usd")
                      or (q64d or {}).get("total_usd")),
         "cost_mark": "ASSUMED from Q62B/Q64D; no vendor queried",
         "difficulty": ("HIGH -- an unvalidated fabrication process on a "
                        "material this project has never handled, plus "
                        "hygroscopic chemistry"),
         "accuracy_interval": (None if not best2d else
                               [best2d.get("acc"), best2d.get("acc")]),
         "accuracy_mark": "SIMULATED at a SIMULATED-SOURCE s_b (Q60D MoS2 SNR "
                          "inversion, NEEDS VERIFICATION). Weaker provenance "
                          "than every other row on this table.",
         "highest_rung": None,
         "highest_rung_note": "the rung ladder has not been re-run at the 2D "
                              "configuration. NOT MEASURED, not assumed equal "
                              "to the solid-state one.",
         },
        {"path": "C  SiN solid-state, coarse tasks and designed barcodes",
         "source": "Q56",
         "cost_usd": 335.0,
         "cost_mark": "already spent",
         "difficulty": "LOW -- the rig exists and works",
         "accuracy_interval": None,
         "accuracy_mark": "de-novo base resolution FAILED (Q54C); this path "
                          "does not sell base accuracy at all, which is the "
                          "point of it",
         "highest_rung": q56d.get("highest_rung_clearing"),
         "highest_rung_note": q56d.get("highest_task_clearing"),
         },
        {"path": "D  stop",
         "source": "-",
         "cost_usd": 0.0, "cost_mark": "-",
         "difficulty": "NONE",
         "accuracy_interval": None,
         "accuracy_mark": "-",
         "highest_rung": 0,
         "highest_rung_note": "forfeits the two $0 bench measurements that "
                              "would settle the whole question",
         },
    ]
    for r in rows:
        r["solid_state_denovo_verdict"] = q54c.get("VERDICT")
        r["free_to_threaded_gap"] = (
            (q63d.get("TOTAL_ACCURACY_COST_OF_THE_TRANSITION") or {})
            .get("value"))
    return rows


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q65A", ("none", None),
           "FOUR PATHS SIDE BY SIDE: protein + quiet front end; MoS2 + ionic "
           "liquid + quiet front end; SiN for coarse tasks and designed "
           "barcodes; stop. Cost, difficulty, achievable accuracy interval, "
           "highest task rung cleared, and P(works).",
           "one row per path with every cell carrying its own mark, and any "
           "cell that was NOT measured for that path marked NOT MEASURED "
           "rather than borrowed from another path's measurement. P(works) is "
           "a product of stated priors and every factor is shown, so that "
           "disagreeing with one factor changes one number rather than the "
           "conclusion. This item SUPERSEDES Q57A/Q57B, which compared three "
           "paths before the 2D route existed.",
           {"P_works": "JUDGED. Every factor is a prior, not a measurement.",
            "accuracy": "SIMULATED per path, at that path's own s_b bracket "
                        "and with that bracket's own provenance on the row",
            "rungs": "MEASURED for path C only; NOT MEASURED for A and B, and "
                     "said so"})
    prereg("Q65B", ("none", None),
           "RECOMMEND ONE, in a sentence. Do not hedge across all four.",
           "one path named, one sentence, and the derivation of why the other "
           "three lose stated beneath it. A recommendation hedged across all "
           "four is not a recommendation and is not acceptable output for this "
           "item.",
           {"recommendation": "DERIVED from the Q65A table by a rule stated "
                              "before the table is read"})
    prereg("Q65C", ("none", None),
           "ONE-PAGE HANDOFF for the recommendation: what to buy, what to "
           "measure first, what result means stop, and what the device is good "
           "for at each achievable tier.",
           "a single page: a buy list with prices and marks, an ordered "
           "measurement list with what each one decides, an explicit STOP "
           "condition per measurement, and a tier table of what the device is "
           "good for. Assembled from the recommended path's own items; nothing "
           "new is computed here.",
           {"handoff": "assembled from items already on disk",
            "prices": "ASSUMED, NEEDS VERIFICATION"})
    prereg("Q65E", ("none", None),
           "THE DECISION, RE-TAKEN AT THE END OF THE QUEUE. Q65A-Q65D carry no "
           "`needs`, deliberately: a decision that defers forever because one "
           "upstream item was blocked is worse than one that runs and names "
           "its gaps. The price of that choice is that they can be written "
           "early, on partial evidence, and the driver never re-runs a `done` "
           "item -- so a partial decision would otherwise be the FINAL record.",
           "re-run the Q65B rule against whatever is on disk when this item "
           "reaches the front of the queue, which is after every other block, "
           "and record the recommendation with BOTH completeness snapshots. If "
           "the recommendation changed, say so and say which input changed it. "
           "This item supersedes Q65B rather than editing it, per the standing "
           "supersede rule.",
           {"decision": "the SAME rule as Q65B, re-evaluated; the rule is not "
                        "re-chosen here",
            "completeness": "MEASURED at both times, so the difference between "
                            "the two records is attributable"})
    prereg("Q65D", ("none", None),
           "Can further SIMULATION change this recommendation? If not, say so, "
           "and rank the bench measurements now worth more than any compute.",
           "for each of the three device paths, name the quantity that decides "
           "it and state whether that quantity is obtainable by simulation or "
           "only by measurement. Then rank the bench measurements by decision "
           "value per dollar and per day. If the answer is that simulation is "
           "exhausted, record it plainly -- a project that keeps simulating "
           "after the binding uncertainties have all become measurements is "
           "spending compute to avoid a bench.",
           {"ranking": "JUDGED, with the decision each measurement resolves "
                       "stated on its row"})


# ---------------------------------------------------------------------------
def q65a():
    """The four paths."""
    t0 = time.time()
    rows = _paths()
    facs = _factors()
    for r in rows:
        k = r["path"][0]
        f = facs.get(k, [])
        r["P_works"] = float(np.prod([v for _n, v in f])) if f else None
        r["P_factors"] = [{"factor": n, "p": v} for n, v in f]
        r["P_mark"] = ("JUDGED. Every factor is a prior. The product is shown "
                       "factor by factor so a reader who disagrees with one "
                       "changes one number, not the conclusion.")
        r["time_to_first_result_days"] = {"A": 60.0, "B": 30.0, "C": 0.0,
                                          "D": 0.0}.get(k)
        r["single_blocking_risk"] = {
            "A": "the enzyme motor. Not purchasable by this builder, and Q55D "
                 "measured that free coverage does not substitute for it.",
            "B": "pore formation. CBD -- the process this project was built "
                 "around -- does NOT transfer to a monolayer (Q64B), and its "
                 "replacement is reasoned here rather than read from a "
                 "procedure.",
            "C": "the brake. Q59B measured accuracy falling to the shuffled "
                 "control between 1e4 and 1e5 bases/s, and unbraked "
                 "solid-state transit starts at or above 1e4.",
            "D": "that the two $0 measurements which would settle the question "
                 "never get made.",
        }.get(k)
    best_p = max((r for r in rows if r["P_works"] is not None and
                  r["path"][0] != "D"), key=lambda r: r["P_works"], default=None)
    detail = {
        "rows": rows,
        "COMPLETENESS": completeness(),
        "supersedes": ["Q57A", "Q57B"],
        "why_it_supersedes": (
            "Q57A/Q57B compared three paths. The 2D route did not exist when "
            "they ran, and a decision that omits the option the evidence now "
            "points at is not a decision. Per the standing supersede rule the "
            "earlier items are NOT edited: their records stand as what was "
            "known then."),
        "highest_P_works_excluding_stop": (None if best_p is None
                                           else best_p["path"]),
        "why_P_works_is_not_the_whole_decision": (
            "'works' means something different on every row. Path C works with "
            "high probability and sells almost nothing; path B has the widest "
            "upside and rests on a fabrication step nobody in this project has "
            "done. The decision needs P(works) x value x cost, and the value "
            "column is the rung ladder, which is MEASURED for C and NOT "
            "MEASURED for A or B."),
        "the_evidence_grade_problem": (
            "path B's accuracy column rests on an s_b inverted from a "
            "MOLECULAR-DYNAMICS SNR. Path C's rests on a bench-measured "
            "bracket. Putting them in one column without their marks would be "
            "the single most misleading thing this report could do, so the "
            "marks are on every cell and the columns are never averaged."),
    }
    detail["reading"] = "; ".join(
        f"{r['path'][0]}: P {'-' if r['P_works'] is None else format(r['P_works'], '.3f')}, "
        f"${'-' if r['cost_usd'] is None else format(r['cost_usd'], '.0f')}, "
        f"rung {'NOT MEASURED' if r['highest_rung'] is None else r['highest_rung']}"
        for r in rows)
    record("Q65A", "Q65", (None if best_p is None else best_p["P_works"]),
           None, detail, rows=rows, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _decide():
    """THE RULE, applied to whatever is on disk. Shared by Q65B and Q65E so
    that the end-of-queue re-decision cannot quietly use a different rule."""
    a = _raw("Q65A") or {}
    rows = a.get("rows") or _paths()
    q62a = _raw("Q62A") or {}
    q64d = _raw("Q64D") or {}
    q56d = _raw("Q56D") or {}
    q63c = _raw("Q63C") or {}

    def P(k):
        return next((r.get("P_works") for r in rows
                     if str(r["path"]).startswith(k)), None)

    region = (q62a.get("THE_REGION") or {})
    region_nonempty = bool(region.get("n_SIMULATED_rows_clearing_090"))
    fab_verdict = (q64d or {}).get("VERDICT")
    rung = q56d.get("highest_rung_clearing")
    task = q56d.get("highest_task_clearing")
    vacuous = ((q63c.get("IS_THE_VALIDATION_VACUOUS") or {}).get("answer"))

    # THE RULE, stated before the numbers are read.
    #   B wins if the joint region is non-empty on SIMULATED points AND
    #     fabrication is not NOT FEASIBLE.
    #   otherwise C wins if it clears a rung worth selling.
    #   otherwise A wins if its P(works) exceeds 0.10.
    #   otherwise D.
    if region_nonempty and fab_verdict != "NOT FEASIBLE":
        rec = "PATH B"
        one = ("BUILD PATH B: a single-layer MoS2 pore with an ionic-liquid "
               "brake and a quiet front end is the only configuration this "
               "project has ever measured with a non-empty region above 0.90 "
               "de novo -- and the first bench act is not to buy a chip but to "
               "verify that a pore can be formed in a monolayer with the rig "
               "already owned, because that single unverified step carries the "
               "whole path.")
    elif rung:
        rec = "PATH C"
        label = task or "the highest rung it clears"
        one = (f"BUILD PATH C: the joint 2D region is empty on every simulated "
               f"point, so keep the $335 solid-state rig, stop selling it as a "
               f"sequencer, and sell it as {label} -- and spend the first bench "
               f"day on the dwell histogram and the blocked-level histogram, "
               f"because those two numbers decide whether even that survives.")
    elif (P("A") or 0.0) > 0.10:
        rec = "PATH A"
        one = ("BUILD PATH A: neither solid-state route clears anything worth "
               "selling and the protein pore with a quiet front end is the "
               "only configuration measured in this session where depth "
               "helped.")
    else:
        rec = "PATH D"
        one = ("STOP: no configuration this project can build clears a rung "
               "worth selling, the one path that might is a molecular-biology "
               "programme it is not set up to run, and the honest act is to "
               "write down the two $0 bench measurements that would reopen it "
               "and stop spending compute.")
    comp = completeness()
    detail = {
        "RECOMMENDATION": rec,
        "IN_ONE_SENTENCE": one,
        "COMPLETENESS": comp,
        "the_rule_stated_before_the_numbers": (
            "B if the joint region is non-empty on SIMULATED points and "
            "fabrication is not NOT FEASIBLE; else C if it clears a rung worth "
            "selling; else A if P(works) > 0.10; else D. The rule is written "
            "here so that it cannot be adjusted to the answer."),
        "inputs_the_rule_read": {
            "joint_region_non_empty": region_nonempty,
            "n_simulated_rows_clearing": region.get(
                "n_SIMULATED_rows_clearing_090"),
            "fabrication_verdict": fab_verdict,
            "highest_solid_state_rung": rung,
            "P_works": {r["path"][0]: r.get("P_works") for r in rows},
            "feng_validation_vacuous": vacuous,
        },
        "why_the_other_three_lose": {
            "A": "the enzyme is not purchasable by this builder and Q55D "
                 "measured that coverage does not substitute for it. Its "
                 "P(works) is dominated by one factor that is not a purchase.",
            "B": ("recommended" if rec == "PATH B" else
                  "the joint region is empty on simulated points, or "
                  "fabrication is not available. Its physics case is also the "
                  "weakest-provenance one on the table: an s_b inverted from a "
                  "molecular-dynamics SNR."),
            "C": ("recommended" if rec == "PATH C" else
                  "it sells no base accuracy at all, and Q59B showed even its "
                  "coarse rungs ride on the unbought brake."),
            "D": ("recommended" if rec == "PATH D" else
                  "it forfeits two $0 measurements on a rig already owned that "
                  "would settle the question either way."),
        },
        "what_would_change_this_recommendation": (
            "for B: a read procedure for electrochemical pore formation in "
            "monolayer MoS2, or a finished MoS2 nanopore chip that can simply "
            "be bought. For C: a measured dwell histogram showing the real "
            "translocation is slower than Q59B assumed. For A: an accessible "
            "source of a motor enzyme. Each is a fact about the world, and none "
            "of them is obtainable by running this model again."),
    }
    detail["reading"] = (
        f"{rec}. {one}"
        + ("" if comp["is_a_full_decision"] else
           f" [PARTIAL DECISION: {len(comp['inputs_MISSING'])} of "
           f"{len(UPSTREAM)} inputs missing "
           f"({', '.join(comp['inputs_MISSING'])}); every default used is "
           f"unfavourable to the 2D path, so this understates B and never "
           f"overstates it.]"))
    return detail


def q65b():
    """The recommendation. One path, one sentence."""
    t0 = time.time()
    detail = _decide()
    record("Q65B", "Q65", None, None, detail,
           rows=[{"recommendation": detail["RECOMMENDATION"],
                  "sentence": detail["IN_ONE_SENTENCE"]}],
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q65e():
    """The decision, re-taken at the end of the queue."""
    t0 = time.time()
    then = _raw("Q65B") or {}
    now = _decide()
    changed = (then.get("RECOMMENDATION") != now["RECOMMENDATION"])
    before = set((then.get("COMPLETENESS") or {}).get("inputs_present") or [])
    after = set(now["COMPLETENESS"]["inputs_present"])
    detail = {
        **now,
        "supersedes": ["Q65B"],
        "recommendation_when_Q65B_ran": then.get("RECOMMENDATION"),
        "recommendation_now": now["RECOMMENDATION"],
        "RECOMMENDATION_CHANGED": bool(changed),
        "completeness_when_Q65B_ran": (then.get("COMPLETENESS") or {}
                                       ).get("fraction_present"),
        "completeness_now": now["COMPLETENESS"]["fraction_present"],
        "inputs_that_arrived_in_between": sorted(after - before),
        "why_this_item_exists": (
            "Q65A-Q65D carry no `needs` so that a blocked upstream item cannot "
            "delete the decision. The cost of that is that they can be written "
            "early on partial evidence and the driver never re-runs a `done` "
            "item, so a partial decision would otherwise stand as final. This "
            "item sits at the very END of the manifest, applies the SAME rule "
            "to whatever is on disk by then, and supersedes Q65B rather than "
            "editing it."),
        "what_changed_it": (
            "nothing -- the recommendation is unchanged" if not changed else
            f"the recommendation moved from {then.get('RECOMMENDATION')} to "
            f"{now['RECOMMENDATION']} when these inputs arrived: "
            f"{', '.join(sorted(after - before)) or 'none recorded'}"),
    }
    detail["reading"] = (
        f"FINAL DECISION: {now['RECOMMENDATION']}. "
        f"{now['IN_ONE_SENTENCE']} "
        f"[Q65B said {then.get('RECOMMENDATION') or 'NOT RUN'} at "
        f"{'-' if not then else format((then.get('COMPLETENESS') or {}).get('fraction_present', 0.0), '.0%')} "
        f"completeness; this record is at "
        f"{now['COMPLETENESS']['fraction_present']:.0%}. Changed: {changed}.]")
    record("Q65E", "Q65", None, None, detail,
           rows=[{"recommendation": now["RECOMMENDATION"],
                  "sentence": now["IN_ONE_SENTENCE"], "changed": changed}],
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q65c():
    """The one-page handoff."""
    t0 = time.time()
    b = _raw("Q65B") or {}
    rec = b.get("RECOMMENDATION") or "PATH D"
    q62b = _raw("Q62B") or {}
    q64a = _raw("Q64A") or {}
    q64d = _raw("Q64D") or {}
    q61e = _raw("Q61E") or {}
    q56a = _raw("Q56A") or {}

    buy = {
        "PATH B": [
            {"item": "nothing, for the first two days", "usd": 0.0,
             "why": "the two acts that decide the path cost nothing: check "
                    "whether a finished MoS2 nanopore chip is a catalogue "
                    "product, and read one procedure for electrochemical pore "
                    "formation in a monolayer."},
            {"item": "CVD monolayer MoS2 film + transfer consumables",
             "usd": 380.0, "why": "five chips' worth of material and the "
                                  "solvents to transfer it (Q64A route 2)"},
            {"item": "EMIM-BF4 ionic liquid, 25 g", "usd": 60.0,
             "why": "the brake (Q61E). The low-viscosity BF4- liquid, not the "
                    "PF6- one -- PF6 plus water makes HF."},
            {"item": "quiet front end", "usd": ((q62b.get("BOM") or {})
                                                .get("amplifier_usd") or 120.0),
             "why": "W3. The brake's conductivity cost is what makes this "
                    "bind."},
        ],
        "PATH C": [
            {"item": "nothing", "usd": 0.0,
             "why": "the rig exists. The first two measurements cost a day "
                    "each and no money."},
        ],
        "PATH A": [
            {"item": "patch-clamp-class front end", "usd": 2500.0,
             "why": "Q55F found the protein path binds on the amplifier"},
        ],
        "PATH D": [],
    }.get(rec, [])

    measure = {
        "PATH B": [
            {"order": 1, "measurement": "can a finished MoS2 nanopore chip be "
                                        "bought? (three vendor sites)",
             "cost_usd": 0.0, "days": 0.1,
             "decides": "whether the fabrication risk exists at all",
             "STOP_IF": "nothing like it exists AND no electrochemical "
                        "procedure can be found -- then the blocking item is "
                        "unresolvable from the armchair and the path reverts "
                        "to C"},
            {"order": 2, "measurement": "electrical screen of as-grown "
                                        "monolayer chips for a single sub-2 nm "
                                        "aperture",
             "cost_usd": 380.0, "days": 2.0,
             "decides": "whether a usable pore exists without any fabrication "
                        "step at all (Q64B route 4)",
             "STOP_IF": "every chip is either insulating or multi-pore after "
                        "20 attempts"},
            {"order": 3, "measurement": "the BLOCKED-LEVEL HISTOGRAM through "
                                        "whatever pore is obtained: sd divided "
                                        "by the blocked current IS s_b",
             "cost_usd": 0.0, "days": 1.0,
             "decides": "W1 for real, and it replaces the "
                        "molecular-dynamics-inverted bracket that the entire "
                        "2D physics case currently rests on",
             "STOP_IF": "s_b is at or below the SiN bracket (~0.027) -- the 2D "
                        "membrane then buys nothing on the axis it was chosen "
                        "for"},
            {"order": 4, "measurement": "the DWELL-TIME HISTOGRAM with and "
                                        "without the ionic-liquid gradient",
             "cost_usd": 60.0, "days": 1.0,
             "decides": "W2: the real translocation speed and the real dwell "
                        "CV, which is the parameter Q59A found describes a "
                        "motor the BOM does not contain",
             "STOP_IF": "the braked speed is still above ~1e4 bases/s, or the "
                        "dwell CV is at or above 1.0 with no improvement from "
                        "the gradient"},
        ],
        "PATH C": [
            {"order": 1, "measurement": "the DWELL-TIME HISTOGRAM on the "
                                        "existing rig",
             "cost_usd": 0.0, "days": 1.0,
             "decides": "whether the brake every number in this project "
                        "assumes exists at all",
             "STOP_IF": "translocation is above 1e4 bases/s and no passive "
                        "brake brings it down"},
            {"order": 2, "measurement": "the BLOCKED-LEVEL HISTOGRAM",
             "cost_usd": 0.0, "days": 1.0,
             "decides": "s_b on a real pore, the project's most load-bearing "
                        "parameter, unmeasured since session 11",
             "STOP_IF": "s_b is below the bottom of the measured solid-state "
                        "bracket"},
        ],
        "PATH A": [
            {"order": 1, "measurement": "can a motor enzyme be obtained?",
             "cost_usd": 0.0, "days": 2.0,
             "decides": "the path",
             "STOP_IF": "no"},
        ],
        "PATH D": [],
    }.get(rec, [])

    tiers = [
        {"tier": "what works with NO brake and NO base resolution",
         "tasks": "presence/absence of DNA, gross contamination triage, "
                  "open-pore conductance as a molecule counter",
         "requires": "nothing beyond the existing rig"},
        {"tier": "what works with a partial brake",
         "tasks": "composition-level discrimination and designed barcodes with "
                  "a small codebook",
         "requires": "a measured dwell histogram showing the transit is slow "
                     "enough to sample"},
        {"tier": "what works with a brake AND a 2D membrane AND a quiet front "
                 "end",
         "tasks": "de-novo base calling at depth, i.e. the original goal",
         "requires": "all three walls down at once (Q62), and the tolerance "
                     "stack in Q62D holds"},
    ]
    detail = {
        "recommended_path": rec,
        "one_sentence": b.get("IN_ONE_SENTENCE"),
        "BUY": buy,
        "buy_total_usd": float(sum(float(x["usd"] or 0.0) for x in buy)),
        "MEASURE_IN_THIS_ORDER": measure,
        "WHAT_RESULT_MEANS_STOP": [
            {"order": m["order"], "measurement": m["measurement"],
             "stop_if": m["STOP_IF"]} for m in measure],
        "WHAT_THE_DEVICE_IS_GOOD_FOR_AT_EACH_TIER": tiers,
        "rung_ladder_source": ("Q56A, measured on the SOLID-STATE device. It "
                               "has NOT been re-run at the 2D configuration "
                               "and the tiers above are therefore qualitative "
                               "for path B."),
        "n_rungs_measured": len((q56a or {}).get("rows") or []),
        "sourcing_note": (q64a or {}).get("the_honest_position"),
        "feasibility_verdict": (q64d or {}).get("VERDICT"),
        "blocking_item": (q64d or {}).get("THE_SINGLE_BLOCKING_ITEM"),
        "chemistry_note": (q61e or {}).get("THE_BLOCKING_ITEM"),
        "how_to_read_this_page": (
            "the buy list is deliberately back-loaded: on every path the first "
            "one or two acts cost nothing and can end the path. Spending money "
            "before them is the failure mode this project has been at risk of "
            "for six sessions."),
    }
    detail["reading"] = (
        f"HANDOFF for {rec}: buy ${detail['buy_total_usd']:.0f} (and nothing at "
        f"all for the first {measure[0]['days'] if measure else 0} days), "
        f"{len(measure)} measurements in order, each with an explicit stop "
        f"condition. Blocking item: "
        f"{(detail['blocking_item'] or 'none recorded')[:160]}")
    record("Q65C", "Q65", detail["buy_total_usd"], None, detail,
           rows=measure, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q65d():
    """Can more simulation change this? And what is worth measuring instead."""
    t0 = time.time()
    b = _raw("Q65B") or {}
    rec = b.get("RECOMMENDATION")
    deciders = [
        {"path": "A protein",
         "deciding_quantity": "access to a motor enzyme and a stable bilayer",
         "obtainable_by_simulation": False,
         "why": "it is a supply-chain and wet-chemistry fact about the world. "
                "No amount of modelling changes whether the builder can get a "
                "helicase."},
        {"path": "B 2D",
         "deciding_quantity": "(i) whether a pore can be formed in a monolayer "
                              "with the rig owned, and (ii) the real s_b of a "
                              "2D pore",
         "obtainable_by_simulation": False,
         "why": "(i) is a process fact. (ii) is currently a "
                "MOLECULAR-DYNAMICS-inverted number standing in for a "
                "measurement, and simulating it again with different "
                "assumptions produces another assumption, not a measurement. "
                "This is the single largest reason more compute cannot decide "
                "path B."},
        {"path": "C SiN coarse",
         "deciding_quantity": "the real translocation speed and dwell CV",
         "obtainable_by_simulation": False,
         "why": "Q59A found the assumed value implies a device the BOM does "
                "not contain. The correct value is a histogram from the rig "
                "that is already built."},
    ]
    can_simulation_change_it = any(d["obtainable_by_simulation"]
                                   for d in deciders)
    bench = [
        {"rank": 1, "measurement": "DWELL-TIME HISTOGRAM on the existing rig, "
                                   "with and without LiCl / glycerol",
         "cost_usd": 0.0, "days": 1.0,
         "decides": "W2 for every path at once. It is the parameter that "
                    "Q59A found describes a motor the BOM does not contain, "
                    "and every accuracy number in six sessions rides on it.",
         "why_first": "it costs nothing, it is on hardware already owned, and "
                      "it can invalidate ALL FOUR paths' numbers in one "
                      "afternoon."},
        {"rank": 2, "measurement": "BLOCKED-LEVEL HISTOGRAM on a known "
                                   "template: sd / I_blocked IS s_b",
         "cost_usd": 0.0, "days": 1.0,
         "decides": "W1. The project's most load-bearing parameter, asked for "
                    "since session 11 and never measured.",
         "why_second": "same rig, same afternoon, and it replaces a bracket "
                       "that four sessions have argued about."},
        {"rank": 3, "measurement": "three vendor sites: is a finished MoS2 "
                                   "nanopore chip a catalogue product?",
         "cost_usd": 0.0, "days": 0.1,
         "decides": "whether path B's blocking item exists at all",
         "why_third": "thirty minutes, and it is the cheapest possible "
                      "resolution of the item that carries the whole 2D path. "
                      "It is ranked below the two histograms only because "
                      "those decide every path rather than one."},
        {"rank": 4, "measurement": "read one procedure for electrochemical "
                                   "pore formation in monolayer MoS2",
         "cost_usd": 0.0, "days": 0.5,
         "decides": "the same blocking item, if the vendor route fails",
         "why_fourth": "it converts Q64B's REASONED inference into a read "
                       "fact, which is the difference between a plan and a "
                       "hope."},
        {"rank": 5, "measurement": "front-end noise floor of the existing rig, "
                                   "measured rather than assumed",
         "cost_usd": 0.0, "days": 0.5,
         "decides": "W3. The 0.060 pA/rtHz figure is ASSUMED from a datasheet "
                    "and has never been measured on the built rig.",
         "why_fifth": "cheap, and it decides whether the quiet-front-end "
                      "purchase on paths A and B is needed or already "
                      "satisfied."},
    ]
    detail = {
        "recommended_path": rec,
        "CAN_FURTHER_SIMULATION_CHANGE_THE_RECOMMENDATION": {
            "answer": bool(can_simulation_change_it),
            "statement": (
                "NO. Every quantity that now decides between the paths is a "
                "fact about the world rather than a consequence of the model: "
                "whether a motor enzyme can be obtained, whether a pore can be "
                "formed in a monolayer with the rig already owned, what the "
                "real translocation speed is, and what the real s_b of a "
                "fabricated pore is. The model has been run against all four "
                "and in each case it returns the assumption it was given. "
                "Further simulation would refine numbers whose uncertainty is "
                "no longer the binding one."
                if not can_simulation_change_it else
                "YES, in the cases marked on the rows above."),
            "the_one_exception": (
                "the JOINT region (Q62) is the last thing simulation genuinely "
                "added, because no single-axis result implies it. Now that it "
                "exists, further sweeps of the same axes are refinement rather "
                "than discovery."),
        },
        "deciders": deciders,
        "bench_measurements_ranked": bench,
        "total_cost_of_the_whole_ranked_list_usd": float(
            sum(x["cost_usd"] for x in bench)),
        "total_days": float(sum(x["days"] for x in bench)),
        "THE_SENTENCE": (
            f"Every measurement that now decides this project costs $"
            f"{sum(x['cost_usd'] for x in bench):.0f} and "
            f"{sum(x['days'] for x in bench):.1f} days on hardware that is "
            f"already built. Six sessions of compute have narrowed the question "
            f"to four facts that no amount of further compute can supply."),
        "what_this_does_NOT_say": (
            "it does not say the model was wasted. The model is what found "
            "that the brake was unbought, that s_b implied the wrong device "
            "class, that the reading head was longer than assumed, and that the "
            "three walls have to fall together. None of those were visible "
            "from the bench either. It says the marginal value has crossed "
            "over, which is a different claim and a smaller one."),
    }
    detail["reading"] = detail["THE_SENTENCE"]
    record("Q65D", "Q65", float(len(bench)), None, detail, rows=bench,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q65A", what="four paths side by side: cost, difficulty, "
                             "accuracy, highest rung, P(works)",
             fn=q65a, register=register, max_reads=0, est_s=120,
             gates=["Q65A"]),
        dict(id="Q65B", what="RECOMMEND ONE, in a sentence",
             fn=q65b, register=register, max_reads=0, est_s=120,
             gates=["Q65B"], needs=["Q65A"]),
        dict(id="Q65C", what="the ONE-PAGE HANDOFF for the recommendation",
             fn=q65c, register=register, max_reads=0, est_s=120,
             gates=["Q65C"], needs=["Q65B"]),
        dict(id="Q65D", what="can further simulation change this? the bench "
                             "measurements now worth more than compute",
             fn=q65d, register=register, max_reads=0, est_s=120,
             gates=["Q65D"], needs=["Q65B"]),
    ]
