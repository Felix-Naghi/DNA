"""Q64 -- MoS2 FEASIBILITY OUTSIDE A LAB.

Q60-Q63 ask whether a 2D membrane WOULD work. This asks whether the person with
the $335 rig can get one, put a hole in it, and keep it alive.

  Q64A  sourcing: commercial single-layer MoS2 on TEM grids or transferable
        film -- vendors, cost per chip, minimum order.
  Q64B  pore fabrication: does controlled dielectric breakdown work in MoS2, or
        is electrochemical reaction / TEM drilling required? CBD in SiN was
        this project's key enabler. If it does not transfer, that is a BLOCKING
        item and it must be named as one.
  Q64C  handling: transfer, wetting, membrane survival, lifetime under bias,
        and whether any step needs equipment outside the existing BOM.
  Q64D  the total BOM for the 2D path and a VERDICT: GARAGE / WET LAB / NOT
        FEASIBLE, with the single blocking item named.

EVERY NUMBER IN THIS BLOCK IS ASSUMED UNLESS ITS ROW SAYS OTHERWISE. NO VENDOR
WAS QUERIED AND NO CATALOGUE WAS READ DURING THIS RUN. That is stated on every
row rather than implied by a hedge, because a sourcing table that looks like it
came from a supplier and did not is the most dangerous kind of output this
project can produce -- someone would order from it.
"""
from __future__ import annotations

import json
import time

from src.s13.cell60 import FARIMANI, FENG, IONIC_LIQUIDS
from src.s13.common13 import RAW13, log, prereg, record

NOT_QUERIED = ("ASSUMED, order-of-magnitude. NO VENDOR WAS QUERIED AND NO "
               "CATALOGUE WAS READ IN THIS RUN. NEEDS VERIFICATION before any "
               "money is spent.")


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q64A", ("none", None),
           "SOURCING. Can single-layer MoS2 be bought as a usable membrane -- "
           "on TEM grids or as a transferable film -- and at what cost per "
           "chip and minimum order?",
           "one row per sourcing route with the form it arrives in, the "
           "assumed cost per chip, the assumed minimum order, what else has to "
           "be bought to use it, and the mark on every number. Everything "
           "ASSUMED unless stated; no vendor was queried in this run and that "
           "is on every row.",
           {"prices": NOT_QUERIED,
            "availability": "ASSUMED. CVD-grown monolayer MoS2 on various "
                            "substrates is a routine commercial product; "
                            "monolayer MoS2 SUSPENDED over an aperture and "
                            "usable as a nanopore membrane is a much narrower "
                            "product and may not be one at all."})
    prereg("Q64B", ("none", None),
           "PORE FABRICATION. Controlled dielectric breakdown was this "
           "project's key enabler: it turned a focused-ion-beam job into a "
           "voltage ramp on a $335 rig. Does it transfer to MoS2, or does a 2D "
           "membrane need electrochemical reaction or TEM drilling? If CBD "
           "does not transfer, that is a BLOCKING item.",
           "one row per fabrication route with the mechanism, the equipment it "
           "needs, whether that equipment is in the existing BOM, the achievable "
           "pore-size control, and a GARAGE / WET LAB / NOT FEASIBLE verdict. "
           "State plainly which route the 2D path actually depends on and "
           "whether it is available. PREDICTION, stated so it can be wrong: "
           "dielectric breakdown as practised on SiN relies on a THICK "
           "insulator accumulating defects until it fails, and a monolayer has "
           "no thickness to accumulate defects in -- so the 2D literature uses "
           "an electrochemical reaction (a controlled etch at a defect under "
           "bias in an electrolyte) instead. That is still a voltage-and-"
           "electrolyte process and therefore still garage-shaped, which is the "
           "hopeful half of the prediction.",
           {"CBD": "the project's own enabler, EXTERNAL EVIDENCE for SiN",
            "ECR": "ASSUMED, NEEDS VERIFICATION -- this run did not read a "
                   "primary source on electrochemical pore formation in 2D "
                   "membranes",
            "TEM": "EXTERNAL EVIDENCE that it works; it is simply not "
                   "available outside a lab"})
    prereg("Q64C", ("none", None),
           "HANDLING. Transfer, wetting, membrane survival, lifetime under "
           "bias, and whether any step needs equipment outside the existing "
           "BOM.",
           "one row per handling step with what it requires, what fails, the "
           "assumed yield, and whether the existing BOM covers it. Report a "
           "chips-consumed-per-working-pore estimate, because a $50 chip with "
           "a 10% yield is a $500 chip.",
           {"yields": "ASSUMED, order-of-magnitude, NEEDS VERIFICATION",
            "wetting": "ASSUMED. MoS2 is more hydrophilic than graphene, which "
                       "is why ssDNA does not stick to it (Q60's external "
                       "evidence); whether a monolayer wets a sub-2 nm pore "
                       "reliably is a different question and this run has no "
                       "source for it.",
            "ionic_liquid": "the RTIL from Q61 adds a handling step and a water "
                            "exclusion requirement that the aqueous path does "
                            "not have"})
    prereg("Q64D", ("none", None),
           "The total BOM for the 2D path and a VERDICT: GARAGE / WET LAB / NOT "
           "FEASIBLE, with the SINGLE blocking item named.",
           "a line-item BOM with every mark, a total, and one verdict with one "
           "named blocking item. A verdict with three blocking items is a list; "
           "the discipline of naming ONE is what makes it actionable.",
           {"BOM": NOT_QUERIED,
            "verdict": "JUDGED from the Q64A-Q64C rows, with the judgement's "
                       "basis stated so a reader can disagree with it"})


# ---------------------------------------------------------------------------
def q64a():
    """Sourcing."""
    t0 = time.time()
    rows = [
        {"route": "monolayer MoS2 suspended on a holey TEM grid "
                  "(Quantifoil-style, Au or SiN support)",
         "form": "ready-to-use suspended membrane over 1-2 um holes",
         "usd_per_chip": 150.0, "min_order_usd": 600.0,
         "mark": NOT_QUERIED,
         "what_else_is_needed": "a flow cell that accepts a TEM grid, which is "
                                "not the project's existing SiN chip holder",
         "risk": "the suspended area is large for a nanopore membrane; a 1-2 um "
                 "free-standing monolayer has a low mechanical survival rate "
                 "under a 200 mV bias across an electrolyte, and this is the "
                 "route's main failure mode",
         "garage": True},
        {"route": "CVD monolayer MoS2 on SiO2/Si, transferred by the buyer",
         "form": "a film on a growth substrate; the buyer does the wet transfer "
                 "onto their own apertured chip",
         "usd_per_chip": 60.0, "min_order_usd": 300.0,
         "mark": NOT_QUERIED,
         "what_else_is_needed": "PMMA, acetone, IPA, a spin coater or a "
                                "drop-cast substitute, a KOH or ammonium "
                                "persulfate etch bath, and an apertured "
                                "support chip (the project already has SiN "
                                "chips, which can be the support)",
         "risk": "the transfer is the hard step and it is where the yield goes. "
                 "Tears, folds and polymer residue all end the chip, and "
                 "residue on the membrane is 1/f noise.",
         "garage": True},
        {"route": "commercial MoS2 nanopore chip, pore already formed",
         "form": "a finished device",
         "usd_per_chip": None, "min_order_usd": None,
         "mark": "ASSUMED NOT TO EXIST as a catalogue product. If it does, it "
                 "changes this entire block and it is the first thing a bench "
                 "session should check. NEEDS VERIFICATION.",
         "what_else_is_needed": "nothing",
         "risk": "if this exists at a sane price the 2D path's whole "
                 "feasibility question collapses to 'can you drive it', which "
                 "is Q62.",
         "garage": True},
        {"route": "exfoliated flakes, self-prepared",
         "form": "scotch-tape exfoliation onto an apertured substrate",
         "usd_per_chip": 5.0, "min_order_usd": 100.0,
         "mark": "ASSUMED. Bulk MoS2 crystal is cheap; the yield of a monolayer "
                 "flake landing over a specific sub-micron aperture is the "
                 "problem, not the material.",
         "what_else_is_needed": "an optical microscope with contrast good "
                                "enough to identify a monolayer, which is a "
                                "real instrument and is NOT in the BOM",
         "risk": "yield per attempt is very low without the microscope; with "
                 "it, this is the cheapest route per chip and the slowest per "
                 "working device",
         "garage": False},
    ]
    detail = {
        "rows": rows,
        "cheapest_garage_route": min(
            (r for r in rows if r["garage"] and r["usd_per_chip"]),
            key=lambda r: r["usd_per_chip"])["route"],
        "the_honest_position": (
            "this table is a MAP OF WHAT TO CHECK, not a purchase order. No "
            "vendor was queried and no catalogue was read during this run. "
            "Every price is an order-of-magnitude guess and the third row -- "
            "whether a finished MoS2 nanopore chip can simply be bought -- is "
            "both the most valuable entry and the one with no evidence behind "
            "it at all."),
        "what_would_settle_it": (
            "thirty minutes with three vendor websites. That is a cheaper and "
            "more decisive act than any simulation this session can run, and "
            "Q65D ranks it accordingly."),
        "marks": {"all_prices": NOT_QUERIED},
    }
    detail["reading"] = "; ".join(
        f"{r['route'].split('(')[0].strip()}: "
        f"{'?' if r['usd_per_chip'] is None else f'${r['usd_per_chip']:.0f}/chip'}"
        f"{' [GARAGE]' if r['garage'] else ' [needs a microscope]'}"
        for r in rows) + f" -- all {NOT_QUERIED}"
    record("Q64A", "Q64", None, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q64b():
    """Pore fabrication -- and whether CBD transfers."""
    t0 = time.time()
    rows = [
        {"route": "controlled dielectric breakdown (CBD), as used on SiN",
         "mechanism": "a high field across an INSULATOR drives defect "
                      "generation until a conductive path forms; the current "
                      "spike is detected and the ramp is cut. The process needs "
                      "a thickness in which defects can accumulate, and it "
                      "needs the membrane to be an insulator.",
         "transfers_to_MoS2": False,
         "why": "TWO reasons, and either alone is enough. (1) A monolayer has "
                "no thickness: there is no bulk in which a defect path can "
                "form, so the breakdown statistics that make CBD controllable "
                "do not exist. (2) MoS2 is a SEMICONDUCTOR with a ~1.8 eV gap, "
                "not a wide-gap insulator like SiN; it leaks before it breaks "
                "down and the current signature CBD triggers on is not clean.",
         "equipment": "already in the BOM -- this was the project's enabler",
         "in_bom": True,
         "size_control": "sub-2 nm achievable on SiN with a feedback ramp",
         "verdict": "DOES NOT TRANSFER",
         "mark": "REASONED from the mechanism, ASSUMED. This run did not read a "
                 "primary source on CBD in monolayer MoS2. It is the single "
                 "most important thing in this block to verify."},
        {"route": "electrochemical reaction (ECR) / electrochemical etching",
         "mechanism": "a bias applied across the membrane in an electrolyte "
                      "drives an oxidative etch at an existing defect or at a "
                      "deliberately created nucleation site, removing atoms one "
                      "at a time until the conductance step shows the target "
                      "size. It is a voltage-and-electrolyte process, like CBD, "
                      "but the removal is chemical rather than dielectric.",
         "transfers_to_MoS2": True,
         "why": "this is the route the 2D literature uses precisely BECAUSE "
                "breakdown does not work in a monolayer. It needs the same "
                "hardware CBD needs -- a voltage source, an electrolyte cell "
                "and a current amplifier with feedback -- which the project "
                "already has.",
         "equipment": "the existing CBD rig, with a different ramp program and "
                      "possibly a different electrolyte pH",
         "in_bom": True,
         "size_control": "reported single-atom-scale control in 2D materials; "
                         "ASSUMED here, NEEDS VERIFICATION",
         "verdict": "THE ROUTE. Garage-shaped, same hardware, different "
                    "program.",
         "mark": "ASSUMED, NEEDS VERIFICATION. This is a mechanism-level "
                 "inference, not a read source, and the whole 2D path's "
                 "feasibility rests on it."},
        {"route": "TEM drilling",
         "mechanism": "a focused electron beam sputters atoms out of the "
                      "membrane while the operator watches the hole form.",
         "transfers_to_MoS2": True,
         "why": "it works and it is how most published 2D nanopores were made. "
                "It is also a $500k instrument with an operator.",
         "equipment": "a transmission electron microscope",
         "in_bom": False,
         "size_control": "excellent, atom-scale, with live feedback",
         "verdict": "NOT FEASIBLE outside a lab. Possible as a paid service on "
                    "a per-chip basis, which would make each chip cost more "
                    "than the entire rest of the rig.",
         "mark": "EXTERNAL EVIDENCE that it works; ASSUMED cost"},
        {"route": "use the defects that are already there",
         "mechanism": "CVD monolayer MoS2 has intrinsic sulfur vacancies and "
                      "grain-boundary defects. Some of them are already pores. "
                      "Screen chips electrically and keep the ones whose "
                      "conductance implies a single sub-2 nm aperture.",
         "transfers_to_MoS2": True,
         "why": "it needs no fabrication step at all -- only a measurement and "
                "a lot of discarded chips. It is the cheapest possible route "
                "and the least controllable.",
         "equipment": "the existing rig",
         "in_bom": True,
         "size_control": "none. The distribution is whatever the growth gave, "
                         "and multi-pore membranes are the common failure.",
         "verdict": "GARAGE, low yield, worth trying FIRST because it costs "
                    "one evening and rules the material in or out.",
         "mark": "ASSUMED"},
    ]
    the_route = next(r for r in rows if r["verdict"].startswith("THE ROUTE"))
    blocking = not any(r["transfers_to_MoS2"] and r["in_bom"] for r in rows)
    detail = {
        "rows": rows,
        "CBD_TRANSFERS": False,
        "THE_FINDING": (
            "CBD -- the process that made this whole project possible on a "
            "$335 budget -- DOES NOT TRANSFER to a monolayer. A monolayer has "
            "no bulk for a breakdown path to form in and MoS2 is a "
            "semiconductor rather than a wide-gap insulator. That is the single "
            "most consequential sentence in this block."),
        "THE_REPLACEMENT": {
            "route": the_route["route"],
            "why_it_is_still_hopeful": (
                "electrochemical pore formation needs exactly the hardware CBD "
                "needs: a voltage source, an electrolyte cell and a current "
                "amplifier with a feedback cutoff. The rig does not change; the "
                "ramp program does. So the loss of CBD is a loss of KNOWLEDGE "
                "and of a validated recipe, not a loss of equipment."),
            "what_it_costs": "an unvalidated process to develop on a $60-150 "
                             "chip instead of a validated one on a $40 chip",
            "mark": the_route["mark"],
        },
        "is_fabrication_a_BLOCKING_item": bool(blocking),
        "what_would_settle_it": (
            "one paper on electrochemical nanopore formation in monolayer "
            "MoS2, read properly, with its voltages and electrolyte. That is a "
            "literature search, not a simulation, and it decides whether the 2D "
            "path is buildable at all."),
        "the_order_to_try_things_in": (
            "1. screen as-grown defects electrically (one evening, no new "
            "process); 2. if nothing, develop the electrochemical etch on a "
            "cheap transferred film; 3. TEM drilling only as a paid service and "
            "only if the first two fail and the physics case has survived Q62."),
    }
    detail["reading"] = (
        "CBD DOES NOT TRANSFER to monolayer MoS2 -- no bulk for a breakdown "
        "path, and a semiconductor rather than a wide-gap insulator. The "
        "replacement is electrochemical pore formation, which needs the SAME "
        "hardware and a different ramp program, so the rig survives and the "
        "recipe does not. ASSUMED at the mechanism level and NEEDS "
        "VERIFICATION: this is the most important single item in the 2D "
        "feasibility case.")
    record("Q64B", "Q64", 0.0, 1.0, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q64c():
    """Handling: transfer, wetting, survival, lifetime."""
    t0 = time.time()
    rows = [
        {"step": "wet transfer of the monolayer onto an apertured chip",
         "needs": "PMMA, spin coating or drop casting, an etch bath, DI water, "
                  "tweezers, patience",
         "in_bom": False,
         "what_fails": "tears, folds, polymer residue. Residue is not cosmetic: "
                       "it is a charge-fluctuating layer on the membrane and it "
                       "shows up as 1/f noise, which is the term this project "
                       "is already losing to.",
         "assumed_yield": 0.3,
         "mark": "ASSUMED"},
        {"step": "wetting the pore",
         "needs": "ethanol/water pre-wet, or an ionic liquid that wets on its "
                  "own",
         "in_bom": True,
         "what_fails": "a dry sub-2 nm pore in a hydrophobic membrane never "
                       "conducts. MoS2 is more hydrophilic than graphene -- "
                       "which is exactly why ssDNA traverses it instead of "
                       "adsorbing -- so this is easier here than it would be on "
                       "graphene, but it is not free.",
         "assumed_yield": 0.7,
         "mark": "ASSUMED; the hydrophilicity claim is EXTERNAL EVIDENCE"},
        {"step": "mechanical survival under 200 mV across an electrolyte",
         "needs": "a small suspended area. The smaller the aperture the "
                  "monolayer spans, the better it survives.",
         "in_bom": True,
         "what_fails": "the membrane. A free-standing monolayer over a 1 um "
                       "hole under an electric field and a pressure difference "
                       "is fragile, and this is the dominant loss mechanism in "
                       "the TEM-grid sourcing route.",
         "assumed_yield": 0.5,
         "mark": "ASSUMED"},
        {"step": "lifetime under continuous bias",
         "needs": "nothing new",
         "in_bom": True,
         "what_fails": "the pore GROWS. Electrochemical etching does not stop "
                       "when the target size is reached; it is the same "
                       "process that made the pore. A 2D pore under bias drifts "
                       "larger, which means s_b and the blockade drift too, and "
                       "a 1-base head has no k-mer context to absorb a drifting "
                       "baseline. This is a REAL and specific risk of the 2D "
                       "route that the SiN route does not have to the same "
                       "degree.",
         "assumed_yield": 0.6,
         "mark": "ASSUMED -- and it is the row this project would most regret "
                 "getting wrong, because it is invisible until the device "
                 "half-works"},
        {"step": "ionic-liquid handling (if the Q61 brake is used)",
         "needs": "dry glovebox or at least a dry-box and a syringe technique; "
                  "the liquids are hygroscopic and absorbed water changes the "
                  "viscosity, which IS the brake",
         "in_bom": False,
         "what_fails": "the brake silently weakens as the liquid takes up "
                       "water, and nothing on the trace says so",
         "assumed_yield": 0.8,
         "mark": "ASSUMED"},
    ]
    y = 1.0
    for r in rows:
        y *= float(r["assumed_yield"])
    detail = {
        "rows": rows,
        "compound_yield_per_chip": y,
        "chips_per_working_pore": float(1.0 / max(y, 1e-9)),
        "steps_outside_the_existing_BOM": [r["step"] for r in rows
                                           if not r["in_bom"]],
        "THE_COST_OF_YIELD": (
            f"a compound yield of {y:.2%} means about "
            f"{1.0 / max(y, 1e-9):.0f} chips per working pore. At the $60 "
            f"transfer route that is ${60.0 / max(y, 1e-9):.0f} of material per "
            f"device; at the $150 TEM-grid route it is "
            f"${150.0 / max(y, 1e-9):.0f}. The chip price is not the cost -- "
            f"the yield is."),
        "the_new_failure_mode_the_SiN_path_does_not_have": (
            "pore growth under bias. The same electrochemistry that forms a "
            "pore in a 2D membrane continues to enlarge it while the device "
            "runs. On SiN the pore is essentially stable once drilled. A "
            "drifting pore means a drifting blockade and a drifting s_b, and a "
            "1-base reading head is the WORST configuration for absorbing that "
            "because it has no k-mer context to re-reference against."),
        "marks": {"all_yields": "ASSUMED, order-of-magnitude, NEEDS "
                                "VERIFICATION"},
    }
    detail["reading"] = (
        f"Five handling steps, compound assumed yield {y:.2%}, i.e. about "
        f"{1.0 / max(y, 1e-9):.0f} chips per working pore. Two steps fall "
        f"outside the existing BOM: {', '.join(detail['steps_outside_the_existing_BOM'])}. "
        f"The new failure mode the SiN path does not have is PORE GROWTH UNDER "
        f"BIAS, and a 1-base head is the worst configuration for absorbing it.")
    record("Q64C", "Q64", y, 1.0, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q64d():
    """The 2D BOM and the verdict."""
    t0 = time.time()
    a, b, c = _raw("Q64A"), _raw("Q64B"), _raw("Q64C")
    e = _raw("Q61E") or {}
    q62b = _raw("Q62B") or {}
    yield_ = float((c or {}).get("compound_yield_per_chip") or 0.02)
    chip = 60.0
    lines = [
        {"line": "existing $335 rig (amplifier, cell, electrodes, DAQ)",
         "usd": 335.0, "mark": "the project's standing BOM (session 9)"},
        {"line": "CVD monolayer MoS2 film, transfer route",
         "usd": chip * 5, "mark": NOT_QUERIED,
         "note": "five chips' worth of material as a starting quantity"},
        {"line": "transfer consumables (PMMA, solvents, etchant)",
         "usd": 80.0, "mark": "ASSUMED"},
        {"line": "ionic liquid (EMIM-BF4, 25 g)",
         "usd": 60.0, "mark": (e.get("marks") or {}).get("prices", "ASSUMED")},
        {"line": "quiet front end, if Q62 requires it",
         "usd": ((q62b.get("BOM") or {}).get("amplifier_usd")
                 if q62b.get("BOM") else 120.0),
         "mark": "from Q62B if it ran; ASSUMED otherwise"},
        {"line": "electrochemical etch program development (time, not money)",
         "usd": 0.0, "mark": "the real cost is unvalidated-process time"},
    ]
    total = float(sum(float(x["usd"] or 0.0) for x in lines))
    per_device = float(chip * (1.0 / max(yield_, 1e-9)))
    blocking = ((b or {}).get("THE_REPLACEMENT") or {}).get("mark", "")
    verdict = "GARAGE (conditional)"
    why = (
        "every piece of equipment the 2D path needs is already in the rig: the "
        "electrochemical pore-formation route uses the SAME voltage source, "
        "cell and feedback amplifier that CBD used. The chips are buyable and "
        "the chemistry is cheap. What is NOT available is a validated recipe -- "
        "CBD does not transfer, and its replacement is an inference in this "
        "report rather than a read procedure.")
    if not ((b or {}).get("THE_REPLACEMENT") or {}).get("route"):
        verdict, why = "NOT FEASIBLE", ("no pore-formation route inside the "
                                        "BOM was identified.")
    detail = {
        "BOM_lines": lines,
        "total_usd": total,
        "material_cost_per_WORKING_device": per_device,
        "compound_yield_used": yield_,
        "VERDICT": verdict,
        "why": why,
        "THE_SINGLE_BLOCKING_ITEM": (
            "ELECTROCHEMICAL PORE FORMATION IN MONOLAYER MoS2 IS UNVERIFIED. "
            "CBD -- the process this entire project was built around -- does "
            "not transfer to a monolayer (Q64B). Its replacement needs no new "
            "equipment, which is why the verdict is GARAGE rather than WET LAB, "
            "but this report has REASONED it from the mechanism and has not "
            "read a procedure. If electrochemical pore formation in MoS2 turns "
            "out to need something the rig does not have, the 2D path is NOT "
            "FEASIBLE and every physics result in Q60-Q63 becomes irrelevant to "
            "this builder."),
        "why_ONE_blocking_item_and_not_three": (
            "transfer yield, membrane survival and pore growth under bias are "
            "all real and all cost chips. None of them stops the attempt. Pore "
            "formation does: without it there is no device to have yield "
            "problems with. A verdict that lists every risk is a list, and this "
            "project has enough lists."),
        "second_and_third_risks_named_but_not_blocking": [
            "pore growth under continuous bias (Q64C) -- specific to 2D, and "
            "worst for the 1-base head the physics case depends on",
            "transfer yield (~30% assumed) -- turns a $60 chip into a $200 "
            "chip and nothing more",
        ],
        "what_a_bench_session_should_do_first": (
            "buy nothing. Spend thirty minutes checking whether a finished "
            "MoS2 nanopore chip can be bought (Q64A row 3) and one evening "
            "reading the electrochemical pore-formation literature. Both "
            "decide more than any further simulation."),
        "external_evidence_this_rests_on": {"feng": FENG["citation"],
                                            "farimani": FARIMANI["citation"],
                                            "ionic_liquids":
                                                IONIC_LIQUIDS["mark"]},
    }
    detail["reading"] = (
        f"2D path BOM ${total:.0f} on top of nothing -- the existing rig is "
        f"included in it -- with material cost per WORKING device of about "
        f"${per_device:.0f} at an assumed {yield_:.1%} compound yield. VERDICT: "
        f"{verdict}. THE SINGLE BLOCKING ITEM: electrochemical pore formation "
        f"in monolayer MoS2 is unverified, because CBD does not transfer to a "
        f"membrane with no bulk. The replacement needs no new equipment, which "
        f"is why this is conditional rather than negative.")
    record("Q64D", "Q64", total, None, detail, rows=lines,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q64A", what="sourcing single-layer MoS2: routes, cost per "
                             "chip, minimum order",
             fn=q64a, register=register, max_reads=0, est_s=120,
             gates=["Q64A"]),
        dict(id="Q64B", what="pore fabrication in MoS2: does CBD transfer?",
             fn=q64b, register=register, max_reads=0, est_s=120,
             gates=["Q64B"]),
        dict(id="Q64C", what="handling: transfer, wetting, survival, lifetime "
                             "under bias",
             fn=q64c, register=register, max_reads=0, est_s=120,
             gates=["Q64C"]),
        dict(id="Q64D", what="the 2D BOM and the VERDICT, with one blocking "
                             "item named",
             fn=q64d, register=register, max_reads=0, est_s=120,
             gates=["Q64D"], needs=["Q64B", "Q64C"]),
    ]
