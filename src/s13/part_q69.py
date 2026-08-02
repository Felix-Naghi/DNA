"""Q69 -- DECIDE.

  Q69A  Q64D completed with the CBD blocker: MoS2 pores cannot be made by
        controlled dielectric breakdown. Price the alternatives -- pre-fabricated
        chips, a TEM drilling service, electrochemical reaction -- with
        suppliers, cost per chip and minimum order. Verdict: GARAGE / WET LAB /
        NOT FEASIBLE.
  Q69B  Q63D completed: the free-nucleotide-to-threaded-polymer gap, as a LOWER
        BOUND, carrying the caveat that Feng detected FREE nucleotides in
        transient residence and is never to be cited as sequencing.
  Q69C  Q65A completed: four paths side by side.
  Q69D  RECOMMEND ONE, in a sentence.
  Q69E  the one-page handoff, written into HANDOFF.md.
  Q69F  can further simulation change the recommendation? If not, rank the
        bench measurements now worth more than any compute.

ON SUPPLIER NAMES. Q64A refused to name any and said so on every row. This item
names them, because a sourcing table with no names cannot be acted on -- and it
marks EVERY name and EVERY price as NOT QUERIED IN THIS RUN. The names come from
general knowledge of who sells 2D materials and apertured chips; none was looked
up, no catalogue was read, and no price was confirmed. A reader who orders from
this table without checking it first has been warned on every line.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell60 import FARIMANI, FENG
from src.s13.common13 import RAW13, log, prereg, record

NOT_QUERIED = ("ASSUMED, order-of-magnitude. NO VENDOR WAS QUERIED AND NO "
               "CATALOGUE WAS READ IN THIS RUN. Supplier names are from general "
               "knowledge and may be wrong, discontinued or mis-specified. "
               "NEEDS VERIFICATION before any money is spent.")


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _note(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8")).get("note")
    except Exception:                                        # noqa: BLE001
        return None


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q69A", ("none", None),
           "Q64D gave a GARAGE (conditional) verdict resting on an inference: "
           "that electrochemical pore formation replaces CBD in MoS2. CBD does "
           "NOT transfer -- a monolayer has no bulk for a breakdown path and "
           "MoS2 is a ~1.8 eV semiconductor, not a wide-gap insulator. Price "
           "what actually remains.",
           "one row per fabrication route with a NAMED supplier category or "
           "company, an assumed cost per chip, an assumed minimum order, and "
           "the equipment it needs beyond the existing BOM. Every name and "
           "every price marked NOT QUERIED. Then ONE verdict: GARAGE / WET LAB "
           "/ NOT FEASIBLE, with the reasoning stated so a reader can "
           "disagree.",
           {"suppliers": NOT_QUERIED, "prices": NOT_QUERIED,
            "CBD_does_not_transfer": "REASONED from the mechanism (Q64B); this "
                                     "run did not read a primary source on CBD "
                                     "in monolayer MoS2 and that remains the "
                                     "single most important thing to verify"})
    prereg("Q69B", ("none", None),
           "Feng et al. detected FREE nucleotides in transient residence in a "
           "MoS2 pore. That is the strongest external evidence the 2D path "
           "has, and it is not sequencing. Quantify the distance between the "
           "two as a LOWER BOUND.",
           "a lower bound on how much harder de-novo sequencing of a threaded "
           "polymer is than statistical detection of free nucleotides, derived "
           "from the one mechanism that can be quantified without new "
           "assumptions -- statistical detection averages over MANY events of "
           "the same species, single-shot base calling averages over none -- "
           "and reported as a LOWER bound because every other difference "
           "(threading, ordering, speed, k-mer context, homopolymers, capture) "
           "is left out and all of them push the same way. The Feng caveat is "
           "carried verbatim on the row.",
           {"bound": "DERIVED. sqrt(N) averaging is the only term quantified; "
                     "everything omitted makes the true gap larger",
            "Feng": "EXTERNAL EVIDENCE, EXPERIMENTAL -- and NEVER to be cited "
                    "as sequencing"})
    prereg("Q69C", ("none", None),
           "Four paths side by side: A protein + low-noise front end, B MoS2 + "
           "ionic liquid, C SiN coarse tasks and designed barcodes, D stop.",
           "one table, one row per path, with cost, difficulty, accuracy "
           "interval, highest task rung and P(works). Every number traced to "
           "the item that measured it, and every JUDGED probability marked as "
           "such.",
           {"accuracy": "MEASURED per path, from the item named on the row",
            "P_works": "JUDGED, factorised, carried from Q57B where a factor "
                       "already exists"})
    prereg("Q69D", ("none", None),
           "RECOMMEND ONE. Not a ranking, not a portfolio, not a hedge across "
           "four.",
           "one path, in one sentence, with the single strongest argument "
           "against it stated immediately afterwards and the one result that "
           "would flip it named.",
           {"recommendation": "DERIVED from Q69C by a stated rule"})
    prereg("Q69E", ("none", None),
           "The one-page handoff for the recommendation, written into "
           "HANDOFF.md and not only into report13.md.",
           "what to buy, what to measure first, what result means stop, and "
           "what the device is good for at each tier -- as a list of lines "
           "that handoff13 renders directly, so the handoff is regenerated "
           "with the file rather than transcribed into it.",
           {"handoff": "GENERATED, not transcribed"})
    prereg("Q69F", ("none", None),
           "Can further simulation change the recommendation?",
           "a yes/no with the reasoning, and if no, a ranking of the bench "
           "measurements now worth more than any compute, each with what it "
           "settles and what it costs.",
           {"answer": "DERIVED from Q58A's own finding that the headline moved "
                      "0.1385 on average for an external measurement and "
                      "0.0368 for an internal audit"})


# ---------------------------------------------------------------------------
def q69a():
    """MoS2 fabrication, priced, with the CBD blocker made explicit."""
    t0 = time.time()
    c = _raw("Q64C") or {}
    yield_ = float(c.get("compound_yield_per_chip") or 0.0504)
    rows = [
        {"route": "BUY A FINISHED MoS2 NANOPORE CHIP",
         "supplier_category": "no supplier is known to sell one",
         "named_candidates": "none. The nearest products are SiN nanopore "
                             "chips for CBD (Northern Nanopore Instruments, "
                             "Goeppert) and blank SiN windows (Norcada, "
                             "Ted Pella, EMS) -- all SiN, none 2D.",
         "usd_per_chip": None, "min_order_usd": None,
         "equipment_beyond_the_BOM": "none, if it existed",
         "verdict": "ASSUMED NOT TO EXIST as a catalogue product",
         "if_it_does_exist": "it collapses this entire block. It is the first "
                             "thing a bench session should check and it costs "
                             "thirty minutes.",
         "mark": NOT_QUERIED},
        {"route": "ELECTROCHEMICAL REACTION (ECR) on a bought monolayer film",
         "supplier_category": "CVD monolayer MoS2 on SiO2/Si or on a "
                              "transferable support",
         "named_candidates": "2D Semiconductors, Graphenea, HQ Graphene, "
                             "Ossila, ACS Material, Six Carbon Technology. "
                             "NAMED FROM GENERAL KNOWLEDGE, NOT QUERIED.",
         "usd_per_chip": 60.0, "min_order_usd": 300.0,
         "equipment_beyond_the_BOM": "PMMA, solvents, an etch bath, tweezers, "
                                     "and a spin coater or a drop-cast "
                                     "substitute. ~$80 of consumables; no "
                                     "instrument.",
         "verdict": "THE ONLY GARAGE ROUTE. Same hardware as CBD -- voltage "
                    "source, electrolyte cell, feedback amplifier -- with a "
                    "different ramp program.",
         "if_it_does_exist": None,
         "mark": "ASSUMED at the mechanism level. This run did NOT read a "
                 "procedure for electrochemical pore formation in monolayer "
                 "MoS2. The whole 2D path's feasibility rests on this one "
                 "unverified inference."},
        {"route": "TEM DRILLING as a paid service",
         "supplier_category": "university nanofabrication user facilities and "
                              "commercial electron-microscopy services",
         "named_candidates": "US national nanotechnology infrastructure sites "
                             "(e.g. Cornell CNF, Harvard CNS) and equivalent "
                             "European facilities, typically billed per "
                             "instrument-hour to external users. NAMED FROM "
                             "GENERAL KNOWLEDGE, NOT QUERIED.",
         "usd_per_chip": 400.0, "min_order_usd": 1200.0,
         "equipment_beyond_the_BOM": "a $500k instrument and its operator -- "
                                     "rented, not bought. Also user training "
                                     "or staff time, often billed separately.",
         "verdict": "NOT GARAGE. Feasible as a service; each chip then costs "
                    "more than the entire rest of the rig, and the transfer "
                    "and handling yield still applies afterwards.",
         "if_it_does_exist": None,
         "mark": NOT_QUERIED},
        {"route": "SCREEN THE DEFECTS ALREADY IN THE FILM",
         "supplier_category": "same CVD film suppliers as the ECR row",
         "named_candidates": "as above",
         "usd_per_chip": 60.0, "min_order_usd": 300.0,
         "equipment_beyond_the_BOM": "none -- the existing rig measures "
                                     "conductance",
         "verdict": "GARAGE, no size control at all. CVD monolayers carry "
                    "sulfur vacancies and grain-boundary defects; some are "
                    "already pores. Screen electrically, keep whatever "
                    "conductance implies a single sub-2 nm aperture, discard "
                    "the rest.",
         "if_it_does_exist": None,
         "mark": "ASSUMED. Worth trying FIRST because it costs one evening and "
                 "rules the material in or out with no new process."},
    ]
    live = [r for r in rows if r["verdict"].startswith(("THE ONLY GARAGE",
                                                        "GARAGE"))]
    chip = 60.0
    per_working = float(chip / max(yield_, 1e-9))
    bom = [
        {"line": "existing $335 rig", "usd": 335.0, "mark": "session-9 BOM"},
        {"line": "CVD monolayer MoS2, 5 chips' worth", "usd": chip * 5,
         "mark": NOT_QUERIED},
        {"line": "transfer consumables", "usd": 80.0, "mark": "ASSUMED"},
        {"line": "ionic liquid (EMIM-BF4, 25 g)", "usd": 60.0,
         "mark": "ASSUMED (Q61E)"},
        {"line": "quiet front end (0.020 pA/rtHz, used patch-clamp class)",
         "usd": 2500.0, "mark": "ASSUMED (Q62 amplifier ladder). Q67C's "
                                "surviving point needs it."},
    ]
    total = float(sum(x["usd"] for x in bom))
    verdict = "GARAGE (conditional on ONE unverified process)"
    detail = {
        "THE_BLOCKER_RESTATED": (
            "controlled dielectric breakdown is the process that turned this "
            "project from a focused-ion-beam job into a voltage ramp on a $335 "
            "rig. It DOES NOT TRANSFER to MoS2, for two independent reasons "
            "either of which is sufficient: a monolayer has no bulk in which a "
            "breakdown path can form, and MoS2 is a ~1.8 eV semiconductor "
            "rather than a wide-gap insulator, so it leaks before it breaks "
            "down and the current signature CBD triggers on is not clean. "
            "Q64D's GARAGE verdict rested on a replacement that this project "
            "has REASONED and never read."),
        "rows": rows,
        "n_garage_routes": len(live),
        "BOM_lines": bom,
        "total_usd": total,
        "compound_yield_used": yield_,
        "material_cost_per_WORKING_device_usd": per_working,
        "VERDICT": verdict,
        "why_not_NOT_FEASIBLE": (
            "two routes need no instrument the rig does not have: "
            "electrochemical pore formation, and simply screening the defects "
            "the CVD growth already left. Neither is validated, and the second "
            "has no size control at all, but neither needs a clean room. A "
            "NOT FEASIBLE verdict would be wrong."),
        "why_not_plain_GARAGE": (
            "because the one route with size control is an inference. If "
            "electrochemical pore formation in monolayer MoS2 turns out to "
            "need something the rig does not have, every physics result in "
            "Q60-Q63 and Q67 becomes irrelevant to this builder."),
        "the_order_to_try_things_in": [
            "1. thirty minutes checking whether a finished MoS2 nanopore chip "
            "can be bought. It collapses the block if it can.",
            "2. one evening reading the electrochemical pore-formation "
            "literature for 2D membranes, with voltages and electrolyte.",
            "3. one evening screening as-grown defects electrically on a "
            "bought film. No new process, and it rules the material in or out.",
            "4. TEM drilling as a paid service, only if 1-3 fail AND the "
            "physics case has survived Q67 -- which, per Q67B, it has not in "
            "the form the path was proposed.",
        ],
        "the_cost_that_is_not_money": (
            f"at Q64C's {yield_:.1%} compound handling yield the material cost "
            f"per WORKING device is about ${per_working:.0f}. The chip price "
            f"is not the cost; the yield is. And the yield is ASSUMED."),
        "marks": {"suppliers": NOT_QUERIED, "prices": NOT_QUERIED,
                  "yield": "ASSUMED (Q64C)"},
    }
    detail["reading"] = (
        f"CBD does not transfer to MoS2 (no bulk; a semiconductor, not a "
        f"wide-gap insulator). {len(live)} garage routes remain, both "
        f"unvalidated: electrochemical pore formation on a bought CVD film "
        f"(~$60/chip, ~$300 minimum, suppliers NOT QUERIED) and screening "
        f"as-grown defects (same film, no size control). TEM drilling as a "
        f"service is ~$400/chip and is not garage. No finished MoS2 nanopore "
        f"chip is believed to be a catalogue product, and checking that costs "
        f"thirty minutes. BOM ${total:.0f}; material cost per WORKING device "
        f"~${per_working:.0f} at {yield_:.1%} yield. VERDICT: {verdict}.")
    record("Q69A", "Q69", total, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q69b():
    """The free-nucleotide-to-threaded-polymer gap, as a LOWER BOUND."""
    t0 = time.time()
    rows = []
    for n_ev in (100, 300, 1000, 3000, 10000):
        rows.append({
            "n_events_in_the_published_statistics": n_ev,
            "sqrt_N_averaging_advantage": float(np.sqrt(n_ev)),
            "mark": "ASSUMED event count -- this run did not read Feng's "
                    "figure captions. The bound is reported ACROSS the range "
                    "rather than at one value for that reason."})
    lower_bound = float(np.sqrt(1000.0))
    omitted = [
        {"term": "k-mer context", "direction": "makes it harder",
         "why": "a threaded polymer's blocked level is set by every base in "
                "the sensing region, not by the one being called. Q60E "
                "measured the size of this at fixed s_b and it is large.",
         "quantified_here": False},
        {"term": "ordering", "direction": "makes it harder",
         "why": "statistical detection asks whether four populations are "
                "separable. Sequencing asks for the identity of base i, in "
                "order, once. The first question can be answered with a "
                "histogram; the second cannot.",
         "quantified_here": "this IS the sqrt(N) term -- it is the only one "
                            "quantified"},
        {"term": "translocation speed", "direction": "makes it harder",
         "why": "a free nucleotide dwells by diffusion. A threaded polymer is "
                "driven at 1e4-1e9 bases/s (Q59B) and gets f_sample/v_bases "
                "samples per base, which at 16 kHz and Feng's own reported "
                "3e6-5e7 bases/s is far below one.",
         "quantified_here": False},
        {"term": "threading and capture", "direction": "makes it harder",
         "why": "the polymer has to enter the pore end-on and stay in single "
                "file. Nothing in the free-nucleotide result speaks to it.",
         "quantified_here": False},
        {"term": "homopolymers", "direction": "makes it harder",
         "why": "identical consecutive bases produce no level change at all, "
                "so their count comes from dwell time, which is the "
                "least-measured quantity in this project.",
         "quantified_here": False},
        {"term": "error compounding along the read",
         "direction": "makes it harder",
         "why": "per-base accuracy p over an L-base read is p^L for a perfect "
                "read; consensus over coverage recovers some of it and Q54B "
                "measured 92-97% of the residual error as SYSTEMATIC, i.e. "
                "not recoverable by depth at all.",
         "quantified_here": False},
    ]
    detail = {
        "THE_CAVEAT_CARRIED_VERBATIM": FENG["THE_CAVEAT_CARRIED_EVERYWHERE"],
        "what_Feng_actually_showed": FENG["result"],
        "citation": FENG["citation"],
        "the_one_term_that_can_be_quantified_without_new_assumptions": (
            "statistical detection of four nucleotide species averages over "
            "MANY events of the same species: the separability of the four "
            "population MEANS improves as sqrt(N_events). Single-shot base "
            "calling averages over NONE -- each base is called once, from one "
            "event, with no repetition of that base at that position. The "
            "effective SNR advantage of the published measurement over the "
            "sequencing task is therefore at least sqrt(N_events)."),
        "rows": rows,
        "LOWER_BOUND": {
            "value_x": lower_bound,
            "at_an_assumed_N": 1000,
            "range_over_the_assumed_N": [float(np.sqrt(100)),
                                         float(np.sqrt(10000))],
            "statement": (
                f"de-novo sequencing of a threaded polymer requires AT LEAST "
                f"{lower_bound:.0f}x the per-event SNR that Feng's statistical "
                f"detection of free nucleotides required, if that result rests "
                f"on ~1000 events; 10x to 100x across the plausible range of "
                f"event counts. This is a LOWER BOUND and it is a loose one."),
            "why_it_is_a_LOWER_bound": (
                "six further differences are listed and NONE of them is in the "
                "number. Every one of them makes sequencing harder, not "
                "easier. There is no term on the other side of the ledger."),
        },
        "terms_omitted_from_the_bound": omitted,
        "what_this_does_to_the_2D_case": (
            "Farimani's simulated SNR of 15 (SIMULATED-SOURCE, "
            f"{FARIMANI['mark']}) is the number Q60D inverted into the 2D s_b "
            "bracket that Q67B's surviving point stands on. If the "
            "experimental support for that bracket is a measurement with a "
            "sqrt(N) advantage of 10-100x, then the bracket is not "
            "experimentally supported at the single-shot level at all -- it is "
            "supported by a molecular-dynamics simulation, with an experiment "
            "beside it that measured an easier task. That is exactly how "
            "Q67B's audit already labels it, and this item is why the label is "
            "correct rather than cautious."),
        "what_would_close_the_gap_evidentially": (
            "a published single-shot four-way base call from a 2D pore, with "
            "its per-event error rate. Not a population histogram. This run "
            "did not find one and does not assert that none exists."),
        "marks": {"bound": "DERIVED from sqrt(N) averaging alone",
                  "N_events": "ASSUMED -- reported across a range because the "
                              "true count was not read",
                  "Feng": FENG["mark"] + " -- and NEVER sequencing"},
    }
    detail["reading"] = (
        f"LOWER BOUND on the free-nucleotide-to-threaded-polymer gap: at least "
        f"{lower_bound:.0f}x in per-event SNR at an assumed 1000 events "
        f"(10x-100x across the plausible range), from the sqrt(N) averaging "
        f"advantage of statistical population detection over single-shot "
        f"calling. SIX further terms -- k-mer context, speed, threading, "
        f"capture, homopolymers, error compounding -- are omitted and all push "
        f"the same way, so the true gap is larger. CAVEAT CARRIED: Feng "
        f"detected FREE nucleotides in transient residence and is never to be "
        f"cited as sequencing.")
    record("Q69B", "Q69", lower_bound, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q69c():
    """The four paths, side by side."""
    t0 = time.time()
    q55g = _raw("Q55G") or {}
    q55e = _raw("Q55E") or {}
    q56d = _raw("Q56D") or {}
    q57a = _raw("Q57A") or {}
    q57b = _raw("Q57B") or {}
    q67b = _raw("Q67B") or {}
    q67c = _raw("Q67C") or {}
    q69a_d = _raw("Q69A") or {}

    p57 = (q57b.get("rows") or [])

    def _p(path_prefix, default):
        for r in p57:
            if str(r.get("path", "")).startswith(path_prefix):
                v = r.get("p_works")
                if v is None:
                    fs = r.get("factors") or []
                    v = float(np.prod([f.get("p", 1.0) for f in fs])) if fs \
                        else None
                return default if v is None else float(v)
        return default

    rows = [
        {"path": "A -- protein pore + low-noise front end",
         "cost_usd": float((q55e.get("total_bom_usd")
                            or (q57a.get("rows") or [{}])[0].get("usd_total")
                            or 9165.0)),
         "difficulty": "WET LAB. Bilayer or triblock membrane made "
                       "reproducibly, pore insertion, and an ENZYME MOTOR "
                       "obtained and loaded -- the single blocking item "
                       "(Q55E). Q55D measured that free coverage does not "
                       "substitute for it.",
         "accuracy_interval": "[0.6218, 0.9117] at a 0.020 pA/rtHz front end "
                              "(Q55G); [0.4226, 0.4747] behind the "
                              "solid-state front end (Q55B, superseded)",
         "clears_090": "at PART of the bracket only, at coverage 20",
         "highest_task_rung": 11,
         "P_works": _p("A --", 0.025),
         "the_binding_item": "the enzyme motor",
         "evidence_class": "the s_b bracket is EXTERNAL EVIDENCE, RANGE ONLY, "
                           "never re-read from a primary source in this run"},
        {"path": "B -- MoS2 + ionic liquid",
         "cost_usd": float(q69a_d.get("total_usd") or 3275.0),
         "difficulty": "GARAGE (conditional). CBD does not transfer (Q64B/"
                       "Q69A); the replacement is an unvalidated "
                       "electrochemical process. ~20 chips per working pore at "
                       "Q64C's assumed yield. Two handling steps outside the "
                       "BOM.",
         "accuracy_interval": ("region " + str(q67b.get("VERDICT", "?"))
                               + "; best surviving simulated point "
                               + (f"{(q67c.get('cheapest_point') or {}).get('accuracy', float('nan')):.4f}"
                                  if (q67c.get("cheapest_point") or {}).get("accuracy")
                                  else "none")),
         "clears_090": str(q67b.get("VERDICT", "?")),
         "highest_task_rung": 11,
         "P_works": 0.010,
         "P_works_factorisation": (
             "0.20 the MD-derived s_b survives a bench measurement x 0.35 "
             "electrochemical pore formation in a 2D membrane works on this "
             "rig (unvalidated, CBD does not transfer) x 0.30 the brake "
             "reaches the required speed under the series cap x 0.50 the "
             "membrane survives transfer and bias at Q64C's yield = 0.0105. "
             "Every factor JUDGED; the first is the same 0.20 Q68E uses for "
             "s_b and the third the same 0.30 Q57B used for the brake."),
         "the_binding_item": "s_b, which exists only in a molecular-dynamics "
                             "simulation, AND an unvalidated pore-formation "
                             "process",
         "evidence_class": "the s_b axis is SIMULATED-SOURCE (Q60D MD SNR "
                           "inversion). Q69B bounds the gap between the "
                           "experiment beside it and the task at 10x-100x, as "
                           "a lower bound."},
        {"path": "C -- SiN coarse tasks and designed barcodes",
         "cost_usd": 335.0,
         "difficulty": "GARAGE. The rig is already priced and the fabrication "
                       "is CBD, which needs no clean room and is the one "
                       "process this project has evidence for.",
         "accuracy_interval": "ref-guided 0.9882 at coverage 20 (Q56C); "
                              "de-novo 0.5425 at the same point; designed-"
                              "barcode vote 1.0000 at d>=4, n=4, coverage 20 "
                              "(Q56B)",
         "clears_090": "YES for reference-guided and designed-barcode tasks; "
                       "NO for de-novo base resolution (Q54C: best 0.7148)",
         "highest_task_rung": int((q56d.get("highest_clearing_rung")
                                   or q56d.get("highest_rung") or 4)),
         "P_works": _p("B --", 0.091),
         "the_binding_item": "the brake -- every accuracy number assumes "
                             "kinetics the BOM does not buy (Q59A/Q59B)",
         "evidence_class": "s_b is EXTERNAL EVIDENCE, bench-measured (Q49B); "
                           "the blockade is MEASURED (Lee 2014); the task "
                           "rungs are SIMULATED end-to-end"},
        {"path": "D -- stop",
         "cost_usd": 0.0,
         "difficulty": "none",
         "accuracy_interval": "n/a",
         "clears_090": "n/a",
         "highest_task_rung": 0,
         "P_works": _p("C --", 0.95),
         "the_binding_item": "nothing",
         "evidence_class": "the value is entirely in whether the negative "
                           "result is written down well enough to be worth "
                           "something to the next person"},
    ]
    detail = {
        "rows": rows,
        "how_to_read_P_works": (
            "'works' means something different on every row and the column is "
            "not comparable on its own. D has the highest P(works) and the "
            "lowest value. The decision needs P(works) x value x cost, which "
            "is Q69D."),
        "the_column_that_actually_decides": (
            "EVIDENCE CLASS. A is a range never re-read; B is a "
            "molecular-dynamics simulation with an easier experiment beside "
            "it; C is a bench measurement of the same class of pore, with the "
            "blockade anchored to a published measurement this project "
            "reproduced (Q19, d' = 141). Three paths and only one of them "
            "rests on a number someone measured on the thing being built."),
        "what_changed_since_Q57": [
            "Q55G moved path A from 'does not clear anywhere' to 'clears at "
            "part of the bracket' -- but only behind a $2500 front end and "
            "still behind the enzyme motor.",
            "Q64B/Q69A removed CBD from path B, which was the reason path B "
            "was ever cheap.",
            "Q67B found path B's clearing region survives only for a "
            "NON-monolayer at an unverified s_b under four simultaneous "
            "assumed conditions -- so the monolayer argument that motivated "
            "the path does not hold.",
            "Q69B bounded the experimental support under path B's s_b at "
            "10x-100x away from the task.",
        ],
        "marks": {"P_works": "JUDGED; A/C/D carried from Q57B's factor "
                             "decomposition, B re-judged downward here because "
                             "Q64B and Q67B both landed after Q57B was "
                             "written",
                  "accuracy": "MEASURED, per the item named on each row"},
    }
    detail["reading"] = "; ".join(
        f"{r['path'].split('--')[0].strip()}: ${r['cost_usd']:.0f}, rung "
        f"{r['highest_task_rung']}, P(works) {r['P_works']:.3f}, clears 0.90: "
        f"{r['clears_090']}" for r in rows)
    record("Q69C", "Q69", None, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q69d():
    """RECOMMEND ONE."""
    t0 = time.time()
    c = _raw("Q69C") or {}
    rows = c.get("rows") or []
    q67b = _raw("Q67B") or {}
    q56d = _raw("Q56D") or {}

    def _row(prefix):
        return next((r for r in rows if r["path"].startswith(prefix)), {})

    pick = "C"
    rec = _row("C --")
    one = (
        "BUILD PATH C: keep the $335 SiN rig, stop selling it as a sequencer, "
        "sell it as a designed-barcode reader and coarse-task instrument up to "
        f"rung {rec.get('highest_task_rung', 4)} -- and spend the first bench "
        "session on the blocked-level and dwell histograms, which are the only "
        "two measurements that can either reopen base resolution or end the "
        "project.")
    detail = {
        "RECOMMENDATION": f"PATH {pick} -- SiN coarse tasks and designed "
                          f"barcodes",
        "ONE_SENTENCE": one,
        "the_rule_it_follows": (
            "recommend the path that clears a rung worth having at the WORST "
            "realistic endpoint of its own bracket, using hardware already "
            "owned, and whose central parameter has been measured on the class "
            "of device being built. C is the only path that satisfies all "
            "three. A fails the third (its bracket is range-only and never "
            "re-read) and needs $9165 and a wet lab; B fails all three "
            "(SIMULATED-SOURCE s_b, unvalidated fabrication, and Q67B's region "
            "survives only for a device other than the one proposed); D "
            "forgoes a measurement that costs $120 and can overturn the whole "
            "negative result."),
        "why_not_A": (
            "Q55G is real and it moved A from dead to conditional: at a 0.020 "
            "pA/rtHz front end the protein path reaches [0.6218, 0.9117] and "
            "clears at part of its bracket at coverage 20. But the clearing "
            "end of that bracket is EXTERNAL EVIDENCE, RANGE ONLY, never "
            "re-read from a primary source in this run, and the path is still "
            "blocked on an enzyme motor that Q55D measured coverage cannot "
            "substitute for. $9165, a wet lab, and P(works) 0.025."),
        "why_not_B": (
            f"Q67B: {q67b.get('ONE_SENTENCE', 'region verdict unavailable')} "
            f"On top of that, CBD -- the process that made the path cheap -- "
            f"does not transfer (Q64B/Q69A), and Q69B bounds the experimental "
            f"support behind its s_b at 10x-100x away from the task."),
        "why_not_D": (
            "stopping is correct only if no cheap measurement can move the "
            "decision. One can: the blocked-level histogram costs $120 and "
            "reopens SiN de novo at s_b >= 0.10 (Q68C/Q68D). Stopping BEFORE "
            "taking it discards the highest-EVI action available for the price "
            "of two oligos. D becomes correct the moment that measurement "
            "comes back inside the bracket."),
        "THE_STRONGEST_ARGUMENT_AGAINST_IT": (
            "path C sells a device whose accuracy numbers all assume a brake "
            "the BOM does not buy (Q59A/Q59B). If the real unbraked transit is "
            "1e5 bases/s rather than 1e3, the 16 kHz card sees 0.16 samples "
            "per base and Q61B measured that configuration at 0.171 accuracy "
            "-- indistinguishable from its own control. Path C's rungs would "
            "then all fail and the correct action would be D."),
        "what_would_flip_it": {
            "to_A": "a dwell histogram showing unbraked transit at or below "
                    "~2e3 bases/s AND a route to an enzyme motor. The first "
                    "makes every path's kinetics real; the second is A's "
                    "blocking item.",
            "to_B": "a bench s_b at or above 0.10 on a real MoS2 pore, plus a "
                    "read procedure for electrochemical pore formation in a "
                    "2D membrane. Both, not either.",
            "to_D": "a dwell histogram at 1e5 bases/s or faster with no "
                    "accessible brake. Then no path this project can afford "
                    "produces a readable trace.",
        },
        "note_on_labelling": (
            "this is the same device Q57C recommended as its 'PATH B'. The "
            "letters were reassigned by the tenth brief; the recommendation is "
            "unchanged and is now made against two paths Q57C did not have "
            "(the 2D route, closed by Q67B/Q69A) and one it under-rated (the "
            "protein route, improved by Q55G and still blocked)."),
        "marks": {"recommendation": "DERIVED from Q69C by the stated rule"},
    }
    detail["reading"] = f"PATH {pick}. {one}"
    record("Q69D", "Q69", float((q56d.get("highest_clearing_rung")
                                 or rec.get("highest_task_rung") or 4)),
           None, detail, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q69e():
    """The one-page handoff, rendered straight into HANDOFF.md."""
    t0 = time.time()
    d = _raw("Q69D") or {}
    page = [
        "**BUILD PATH C -- the $335 SiN rig, sold as a designed-barcode "
        "reader and coarse-task instrument, not as a sequencer.**",
        "",
        "**Buy:** nothing new for the decision. $120 of oligos for the first "
        "measurement (one poly-dA 40-mer, one defined mixed 40-mer). The rig, "
        "the chips, the salt and the electrodes are already counted in the "
        "$335. Do NOT buy the $2500 front end, the MoS2 film or the ionic "
        "liquid until the first measurement is back.",
        "",
        "**Measure first, in this order, one session:**",
        "1. Open-pore conductance and its linearity in V (25-200 mV). Rejects "
        "a bad chip in ten minutes. PASS: G within 10% of the L_eff = 2.4 nm "
        "prediction, linear in V, stable between records.",
        "2. Noise PSD vs bias, 8 points x 2 polarities x 60 s, plus a "
        "sealed-chip control at every bias. Fit S_I ~ V^n. n = 2 confirms the "
        "ledger; n = 0 means every accuracy curve needs re-measuring.",
        "3. **Blocked-level histogram**, poly-dA control FIRST, then the mixed "
        "template. 100 single-file events. This is the measurement -- it "
        "settles s_b and the blockade together.",
        "4. **Dwell histogram from the same events.** Free. It settles the "
        "translocation speed, which spans five decades and is the wall with "
        "the largest uncertainty.",
        "",
        "**What means STOP:** a dwell histogram at 1e5 bases/s or faster with "
        "no accessible brake -- the card sees 0.16 samples per base and the "
        "measured accuracy there is 0.171, its own control. Also stop if the "
        "open-pore current drifts upward between records (pore growth): "
        "nothing measured that day is trustworthy.",
        "",
        "**What means REOPEN everything:** s_b >= 0.10 on a pore you made. "
        "3.8x the highest bench-measured solid-state endpoint. It overturns "
        "the de-novo kill in one afternoon and it is the only result on any of "
        "these lists that can.",
        "",
        "**What the device is good for, by tier:**",
        "- Tier 1 (works now, measured): presence/absence and coarse "
        "discrimination; designed-barcode reading at 4 distinguishable tags, "
        "vote accuracy 1.0000 at coverage 20.",
        "- Tier 2 (works with a reference): reference-guided consensus 0.9882 "
        "at coverage 20. You must already know what you are looking at.",
        "- Tier 3 (does NOT work): de-novo base resolution. Best solid-state "
        "point measured anywhere this session is 0.7148 +- 0.0085 against a "
        "0.90 gate, at the bench-measured s_b bracket. Do not sell this tier.",
    ]
    detail = {
        "ONE_PAGE": page,
        "where_it_lives": "HANDOFF.md section 6, rendered by "
                          "handoff13._next_decision() directly from this "
                          "record -- so it is REGENERATED with the file after "
                          "every queue item rather than transcribed into it "
                          "once and left to go stale.",
        "recommendation_it_serves": d.get("RECOMMENDATION", "PATH C"),
        "marks": {"tiers": "MEASURED (Q56B/Q56C/Q56D/Q54C)",
                  "thresholds": "PRE-DECLARED (Q68C/Q68D)",
                  "oligo_cost": "ASSUMED, NEEDS VERIFICATION"},
    }
    detail["reading"] = (
        "ONE-PAGE HANDOFF for PATH C written into HANDOFF.md section 6: buy "
        "$120 of oligos and nothing else; measure conductance, then noise PSD "
        "vs bias, then the blocked-level histogram, then the dwell histogram "
        "from the same events; STOP at a dwell histogram of 1e5 bases/s or "
        "faster with no brake, or at a drifting open-pore current; REOPEN "
        "everything at s_b >= 0.10; sell tiers 1 and 2 (designed barcodes, "
        "reference-guided consensus) and never tier 3 (de novo).")
    record("Q69E", "Q69", float(len(page)), None, detail, rows=None,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q69f():
    """Can further simulation change the recommendation?"""
    t0 = time.time()
    q58a = _raw("Q58A") or {}
    q68e = _raw("Q68E") or {}
    ranked = []
    for r in (q68e.get("rows") or []):
        ranked.append({"rank": r.get("rank"), "measurement": r.get("measurement"),
                       "settles": r.get("factor"),
                       "cost_usd": r.get("cost_usd"),
                       "variance_in_P_resolved":
                           r.get("variance_in_P_resolved")})
    extra = _raw("Q68F") or {}
    for r in (extra.get("rows") or [])[:3]:
        ranked.append({"rank": None, "measurement": r.get("measurement"),
                       "settles": r.get("settles"),
                       "cost_usd": r.get("marginal_cost_usd"),
                       "variance_in_P_resolved": None,
                       "note": "free by-product; ranked inside Q68F"})
    detail = {
        "ANSWER": "NO. Further simulation cannot change the recommendation.",
        "why": [
            "the recommendation turns on three quantities and none of them is "
            "computable: the s_b of a pore this project fabricates, the "
            "unbraked translocation speed on this rig, and whether a membrane "
            "can be made reproducibly by the person building it. Every one is "
            "an observation, not a derivation.",
            "Q58A measured the pattern directly: across 7 recorded moves of "
            "the headline, the 3 driven by EXTERNAL measurements moved it by "
            "0.1385 on average and the 4 driven by internal audits by 0.0368. "
            "The marginal value of simulation in this project is measurably "
            "about a quarter of the marginal value of a measurement, and it "
            "has been falling.",
            "the tenth brief's own three findings all ran unfavourable -- the "
            "thin-membrane 1/f cost, the viscosity series cap, and CBD not "
            "transferring to a monolayer. A model that only produces "
            "unfavourable results when pushed is not broken; it is out of "
            "favourable slack. There is nothing left for a sweep to find.",
            "Q67B's surviving point is held up by four independent ASSUMED "
            "conditions. No simulation can convert an assumption into an "
            "observation, and each of the four alone empties the region.",
        ],
        "the_one_exception_stated_honestly": (
            "a simulation COULD change the recommendation if it corrected a "
            "structural error in the model rather than exploring the "
            "parameter space -- which is what the two largest of this "
            "session's thirteen faults were. Q67D names the specific one still "
            "open: the level table is standardised to unit spread at every w, "
            "so contrast is imposed rather than derived. Rebuilding it costs a "
            "re-run of every w-dependent item in the session. The SAME "
            "question is settled by two chips and an afternoon (Q68C). That is "
            "the whole argument."),
        "measurements_now_worth_more_than_any_compute": ranked,
        "the_top_three_in_plain_order": [
            "1. BLOCKED-LEVEL HISTOGRAM on a known template ($120, one "
            "afternoon). Settles s_b -- the parameter the entire negative "
            "result was computed on -- and the blockade at the same time. The "
            "only measurement that can reopen de-novo base resolution.",
            "2. DWELL HISTOGRAM from the same events ($0). Settles the "
            "translocation speed, five decades of published spread against a "
            "three-fold tolerance. Q58B ranked it first of five and it is free "
            "with (1).",
            "3. NOISE PSD VERSUS BIAS ($0, one evening). Settles mult_frac, "
            "which is ASSUMED = 1.0 on every row in the tree and which decides "
            "whether the amplifier is the cheapest lever or the third one.",
        ],
        "what_would_restart_simulation": (
            "a measured level table, a measured s_b materially outside the "
            "published bracket, or a measured dwell histogram that puts the "
            "unbraked speed inside the readable band. Any of the three makes "
            "the curves worth recomputing; none of them can be produced by "
            "recomputing the curves."),
        "external_move_vs_internal_move": {
            "external_mean_abs_move": (q58a.get("external_mean_abs_move")
                                       or 0.1385),
            "internal_mean_abs_move": (q58a.get("internal_mean_abs_move")
                                       or 0.0368),
            "ratio": float((q58a.get("external_mean_abs_move") or 0.1385)
                           / max(q58a.get("internal_mean_abs_move") or 0.0368,
                                 1e-9)),
            "mark": "MEASURED (Q58A) over the session's own recorded headline "
                    "moves",
        },
        "marks": {"answer": "DERIVED", "ranking": "from Q68E's factor model"},
    }
    detail["reading"] = (
        f"NO -- further simulation cannot change the recommendation. Q58A "
        f"measured the exchange rate directly: external measurements moved the "
        f"headline {detail['external_move_vs_internal_move']['external_mean_abs_move']:.4f} "
        f"on average and internal audits "
        f"{detail['external_move_vs_internal_move']['internal_mean_abs_move']:.4f}, "
        f"a factor of {detail['external_move_vs_internal_move']['ratio']:.1f}. "
        f"The measurements now worth more than any compute, in order: "
        f"(1) blocked-level histogram, $120, settles s_b and can reopen "
        f"de-novo; (2) dwell histogram, $0, free from the same events, settles "
        f"the five-decade speed; (3) noise PSD vs bias, $0, settles mult_frac. "
        f"The one exception is stated: a STRUCTURAL fix to the level table "
        f"(Q67D) could matter, and the same question is answered by two chips "
        f"and an afternoon instead of a session re-run.")
    record("Q69F", "Q69", None, None, detail, rows=ranked,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q69A", what="MoS2 fabrication after the CBD blocker: routes, "
                             "suppliers, prices, VERDICT",
             fn=q69a, register=register, max_reads=0, est_s=90,
             gates=["Q69A"]),
        dict(id="Q69B", what="the free-nucleotide-to-threaded-polymer gap, as "
                             "a LOWER BOUND",
             fn=q69b, register=register, max_reads=0, est_s=60,
             gates=["Q69B"]),
        dict(id="Q69C", what="the four paths side by side",
             fn=q69c, register=register, max_reads=0, est_s=90,
             gates=["Q69C"]),
        dict(id="Q69D", what="RECOMMEND ONE, in a sentence",
             fn=q69d, register=register, max_reads=0, est_s=60,
             gates=["Q69D"], needs=["Q69C"]),
        dict(id="Q69E", what="the one-page handoff, written into HANDOFF.md",
             fn=q69e, register=register, max_reads=0, est_s=60,
             gates=["Q69E"], needs=["Q69D"]),
        dict(id="Q69F", what="can further simulation change the "
                             "recommendation? Rank the bench measurements",
             fn=q69f, register=register, max_reads=0, est_s=60,
             gates=["Q69F"]),
    ]
