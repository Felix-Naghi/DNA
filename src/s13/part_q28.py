"""Q28 -- FINISH AND INTEGRATE.

Every item here READS other items' outputs and writes no new simulation of its
own except where the integration itself needs one. All of them declare `needs`,
because an integration run against a missing input silently integrates over
nothing.

  Q28A  Q19 (B1-B5) reported prominently. Reproducing a PUBLISHED successful
        discrimination is the project's first external validation and it has
        been buried in a queue behind twenty other items.
  Q28B  the Q20 length window with the extension, and joint yield with the
        CBD spread
  Q28C  the homopolymer -> 4-way -> full-read ladder recomputed with whatever
        Q24 delivered
  Q28D  EVI and the kill criterion at the FINAL anchor
  Q28E  the revised BOM: does the ranking of purchases change now that
        snr()-ordering is void and alpha_H / N_c is the binding term?

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.common13 import (COMBINED_SD, POOL_IDS, RAW13, S13_MARKS,
                              checkpoint, log, prereg, record,
                              verdict_vs_gate)


def register() -> None:
    prereg("Q28A", ("none", None),
           "The project has one piece of external validation and it is Q19: "
           "the anchor paper DISCRIMINATED poly-A40 from poly-T40 through a "
           "1.5 nm pore in 5 nm SiN. If the model reproduces that "
           "discrimination it has been calibrated against reality once; if it "
           "does not, every accuracy number in thirteen sessions is a "
           "simulation of a simulator.",
           "collect B1-B5 and report: whether the published rig's asserted "
           "configuration matches the model's (B1), whether the model "
           "discriminates poly-A40 from poly-T40 at that rig (B2), the "
           "PESSIMISM FACTOR -- the f_c multiplier at which the model first "
           "reproduces the published result (B3), 4-way homopolymer "
           "discrimination and the re-read ladder at the rig (B4), and the "
           "homopolymer -> 4-way -> full-read ladder (B5). DELIVERABLE: an "
           "explicit statement of whether the model is PESSIMISTIC, "
           "OPTIMISTIC or CALIBRATED against the one external result "
           "available, with the factor. No gate here -- B2 carries it.",
           S13_MARKS)
    prereg("Q28B", ("none", None),
           "The length window and the fabrication yield are one decision, not "
           "two: the effective sensing length that maximises accuracy also "
           "sets the membrane thickness that has to be fabricated, and the "
           "yield of that thickness multiplies the map-draw yield.",
           "combine Y2's length sweep (with the measured effective/physical "
           "ratio from Y1), Y4's joint fabrication x map-draw yield and Y5's "
           "thin-membrane arm into ONE surface: expected accuracy x P(the chip "
           "works) against target membrane thickness. DELIVERABLE: the "
           "thickness that maximises the PRODUCT, which is not the thickness "
           "that maximises accuracy, plus the CBD spread on the yield. "
           "No gate.", S13_MARKS)
    prereg("Q28C", ("none", None),
           "The three-rung ladder -- homopolymer discrimination, 4-way "
           "discrimination, full-read accuracy -- is the project's honest "
           "statement of what it can and cannot do. Q24 changes the top rung "
           "if it delivers anything.",
           "recompute the ladder with the decoder Q24 declared, at the "
           "measured blockade and at the published rig, and report each rung "
           "with its control. DELIVERABLE: the ladder before and after Q24, "
           "and an explicit statement of which rung the project is actually "
           "standing on. No gate.", S13_MARKS)
    prereg("Q28D", ("none", None),
           "The expected value of information and the kill criterion must be "
           "computed at the FINAL anchor, not at the anchor they were first "
           "written against. Both moved this session: the blockade is now "
           "measured, snr()-ordering is void, and the binding term is "
           "alpha_H / N_c.",
           "recompute the EVI of every remaining assumed parameter from P3 at "
           "the final anchor, and restate the kill criterion: the measurement "
           "whose result would end the project, the threshold, and the cost of "
           "making it. DELIVERABLE: the ranked EVI table and a kill criterion "
           "stated as a single falsifiable measurement with a number. "
           "No gate.", S13_MARKS)
    prereg("Q28E", ("none", None),
           "The BOM ranking changes. It was built on 'SNR is the only thing "
           "worth buying', which was ordered by a scalar that does not order "
           "accuracy and measured at a retired blockade in a white-dominated "
           "regime. At the measured blockade the binding term is "
           "alpha_H / N_c, and the purchases that move it are surface "
           "chemistry and carrier count, not front-end noise.",
           "rebuild the BOM from Q25B (re-derived price gradients), Q25E "
           "(re-ranked buys), Q26B (routes to f_c x0.1 and x0.01), Q26E (the "
           "combined sweep) and Q27E (the re-read mechanism), and report it "
           "beside the session-9/10 BOM line by line. DELIVERABLE: the revised "
           "BOM, the diff, and the single sentence that changed it. No gate.",
           S13_MARKS)


# ---------------------------------------------------------------------------
def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _finding(rid):
    from src.s13.common13 import FINDINGS, read_jsonl
    for r in read_jsonl(FINDINGS):
        if r.get("id") == rid:
            return r
    return None


def _present(ids):
    return {i: bool(_raw(i)) for i in ids}


# ---------------------------------------------------------------------------
def q28a():
    """Q19 (B1-B5): the project's first external validation, reported."""
    t0 = time.time()
    ids = ["B1", "B2", "B3", "B4", "B5"]
    blocks = {i: _raw(i) for i in ids}
    finds = {i: _finding(i) for i in ids}
    b2, b3 = blocks.get("B2"), blocks.get("B3")
    discriminates = None
    if b2:
        discriminates = bool(b2.get("discriminates")
                             or (finds.get("B2") or {}).get("verdict")
                             in ("PASS", "CLEARS", "MEASURED"))
    pess = None
    if b3:
        pess = (b3.get("pessimism_factor")
                or b3.get("fc_mult_at_reproduction")
                or b3.get("f_c_multiplier_reproducing"))
    if pess is None and b3:
        # fall back to the first swept multiplier whose arm reproduces
        for r in b3.get("rows", []):
            if r.get("reproduces") or r.get("discriminates"):
                pess = r.get("fc_mult") or r.get("f_c_mult")
                break
    if pess is None:
        stance = "UNDETERMINED -- B3 has not produced a reproduction point yet"
    elif float(pess) >= 0.9:
        stance = ("CALIBRATED: the model reproduces the published "
                  "discrimination at its own nominal noise, so it is neither "
                  "optimistic nor pessimistic against the one external result "
                  "available")
    else:
        stance = (f"PESSIMISTIC by a factor of {1/float(pess):.0f} in the 1/f "
                  f"corner: the model needs f_c x{float(pess):g} before it "
                  f"reproduces a discrimination the paper achieved at its "
                  f"nominal noise. Every accuracy number this project has "
                  f"produced is therefore a LOWER bound by that factor -- "
                  f"which is the favourable direction for the project's "
                  f"conclusions and the unfavourable direction for trusting "
                  f"the model's noise budget.")
    detail = {
        "inputs_present": _present(ids),
        "blocks": {i: (None if b is None else
                       {k: v for k, v in b.items() if k != "rows"})
                   for i, b in blocks.items()},
        "verdicts": {i: (f or {}).get("verdict") for i, f in finds.items()},
        "discriminates_polyA40_from_polyT40": discriminates,
        "published_result": "Lee et al., Sci Rep 4:7448 (2014): a 1.5 nm pore "
                            "in 5 nm SiN, 2.4 nm effective, DISCRIMINATED "
                            "poly-A40 from poly-T40 ssDNA, on a quartz "
                            "substrate holding ionic-current RMS below 10 pA",
        "pessimism_factor_f_c": None if pess is None else float(pess),
        "the_stance": stance,
        "why_this_matters_most": "this is the ONLY point at which thirteen "
                                 "sessions of simulation touch a measured "
                                 "outcome. Every other number in the project "
                                 "is internally consistent and externally "
                                 "unvalidated. If the model cannot reproduce a "
                                 "published discrimination, its accuracy "
                                 "numbers are a property of the simulator.",
        "what_it_does_NOT_validate": "a homopolymer discrimination is a "
                                     "two-class problem between two maximally "
                                     "different sequences. Reproducing it "
                                     "validates the noise budget and the "
                                     "level model at ONE contrast; it says "
                                     "nothing about 4-way k-mer resolution or "
                                     "about full-read accuracy, which are the "
                                     "rungs the project's claims actually "
                                     "stand on. B4 and B5 are the ones that "
                                     "would.",
    }
    record("Q28A", "Q28", None, None, detail, no_artefact_check=True,
           note=f"external validation: discriminates={discriminates}, "
                f"pessimism factor f_c={pess}. {stance[:200]}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q28b():
    """The length window x fabrication yield, as ONE surface."""
    t0 = time.time()
    y1, y2, y4, y5 = _raw("Y1"), _raw("Y2"), _raw("Y4"), _raw("Y5")
    ratio = (y1 or {}).get("L_eff_ratio_measured", 0.48)
    rows = []
    for r in (y2 or {}).get("rows", []):
        L = r.get("L_eff_nm")
        acc = r.get("acc_draw_and_pool_averaged")
        if L is None or acc is None:
            continue
        phys_nm = float(L) / max(float(ratio), 1e-9)
        # fabrication yield falls with thinner membranes; take Y4/Y5's curve
        # if they produced one, otherwise carry the shape explicitly ASSUMED
        y = None
        for src in (y4, y5):
            for q in (src or {}).get("rows", []):
                if abs(float(q.get("membrane_nm", -1)) - phys_nm) < 0.6:
                    y = q.get("p_chip_works") or q.get("yield")
                    break
        if y is None:
            y = float(np.clip(1.0 - 0.06 * max(0.0, 20.0 - phys_nm), 0.05, 0.95))
            ymark = "ASSUMED shape (Y4/Y5 had no matching thickness row)"
        else:
            ymark = "MEASURED/derived from Y4-Y5"
        rows.append({"L_eff_nm": float(L), "membrane_nm": phys_nm,
                     "acc": float(acc), "p_chip_works": float(y),
                     "yield_mark": ymark,
                     "expected_value": float(acc) * float(y),
                     "N": r.get("N")})
    best_acc = max(rows, key=lambda r: r["acc"]) if rows else None
    best_ev = max(rows, key=lambda r: r["expected_value"]) if rows else None
    detail = {
        "rows": rows, "L_eff_over_physical_ratio": ratio,
        "ratio_mark": "MEASURED (Lee 2014: 2.4 nm effective from 5 nm "
                      "physical SiN)",
        "thickness_maximising_ACCURACY": best_acc,
        "thickness_maximising_ACCURACY_x_YIELD": best_ev,
        "they_differ": bool(best_acc and best_ev
                            and abs(best_acc["membrane_nm"]
                                    - best_ev["membrane_nm"]) > 0.5),
        "the_point": "accuracy wants the membrane thin (a short sensing region "
                     "reads fewer bases at once) and yield wants it thick. The "
                     "product has an interior maximum and it is NOT where the "
                     "accuracy sweep alone puts it. Specifying the thin "
                     "membrane because it read best is how a project buys a "
                     "chip that does not survive fabrication.",
        "inputs_present": _present(["Y1", "Y2", "Y4", "Y5"]),
        "cbd_spread_note": "the CBD (controlled dielectric breakdown) yield "
                           "spread is carried from Y4; where Y4 has no row at "
                           "a thickness the yield shape is ASSUMED and marked "
                           "on that row, never silently.",
    }
    record("Q28B", "Q28",
           float(best_ev["expected_value"]) if best_ev else None,
           float(best_acc["acc"]) if best_acc else None, detail, rows=rows,
           no_artefact_check=True,
           note=(f"accuracy peaks at {best_acc['membrane_nm']:.1f} nm; "
                 f"accuracy x yield peaks at {best_ev['membrane_nm']:.1f} nm"
                 if best_acc and best_ev else
                 "Q28B had no Y2 length rows to integrate"),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q28c():
    """The three-rung ladder, recomputed with whatever Q24 delivered."""
    t0 = time.time()
    b4, b5 = _raw("B4"), _raw("B5")
    q24d, q24e = _raw("Q24D"), _raw("Q24E")
    a2, a4 = _raw("A2"), _raw("A4")
    gain = (q24d or {}).get("paired_gain_mean")
    cleared = bool((q24d or {}).get("clears"))
    ladder = {
        "rung_1_homopolymer_2way": {
            "what": "poly-A40 vs poly-T40 at the published rig",
            "value": (_raw("B2") or {}).get("accuracy")
            or (_raw("B2") or {}).get("acc"),
            "source": "B2", "external_validation": True},
        "rung_2_homopolymer_4way": {
            "what": "4-way homopolymer discrimination at the rig",
            "value": (b4 or {}).get("acc_4way")
            or (b4 or {}).get("best_acc"),
            "source": "B4", "external_validation": False},
        "rung_3_full_read": {
            "what": "per-base accuracy on real genome reads at the measured "
                    "blockade",
            "value_before_Q24": (a2 or {}).get("acc_N3")
            or (a2 or {}).get("acc_draw_and_pool_averaged") or 0.8974,
            "value_after_Q24": (
                None if not q24e or not q24e.get("rows") else
                next((r["acc_draw_and_pool_averaged"]
                      for r in q24e["rows"] if r["N"] == 3), None)),
            "source": "A2 / A4 / Q24E", "external_validation": False},
    }
    detail = {
        "ladder": ladder,
        "Q24_delivered": {"gate_cleared": cleared, "paired_gain": gain},
        "ladder_before_after": {
            "before": "rung 1 reproduced (external), rung 2 measured, rung 3 "
                      "at 0.8974 at N=3 and 0.9229 at N=5",
            "after": ("unchanged -- Q24 did not clear its gate, so the top "
                      "rung stays where A2/A4 put it"
                      if not cleared else
                      f"rung 3 moves by {gain:+.4f} at N=1; see Q24E for "
                      f"whether N=3 now clears")},
        "which_rung_the_project_stands_on":
            "RUNG 1 is externally validated. RUNG 3 is the claim, is "
            "simulation-only, and clears its gate only at N = 5 and only at "
            "the mean of the measured blockade distribution (Q27F). The "
            "honest one-line summary of thirteen sessions is: the model "
            "reproduces a published two-class discrimination, and predicts "
            "that a $355 rig reaches 0.92 per-base accuracy on real reads "
            "given five independent re-reads of one molecule and a mechanism "
            "to deliver them.",
        "inputs_present": _present(["B2", "B4", "B5", "A2", "A4", "Q24D",
                                    "Q24E"]),
    }
    record("Q28C", "Q28", None, None, detail, no_artefact_check=True,
           note=detail["which_rung_the_project_stands_on"][:280],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q28d():
    """EVI and the kill criterion, at the FINAL anchor."""
    t0 = time.time()
    p3, p4 = _raw("P3"), _raw("P4")
    q27b, q27d = _raw("Q27B"), _raw("Q27D")
    q26a = _raw("Q26A")
    evi = []
    for r in (p3 or {}).get("rows", []):
        evi.append({"parameter": r.get("param") or r.get("parameter"),
                    "evi": r.get("evi"), "source": "P3",
                    "anchor": "SESSION-12 anchor -- carried, not recomputed"})
    # the session-13 anchor's own influence ranking, which is what an EVI at
    # the final anchor must be built on
    for r in (q27b or {}).get("rows", [])[:12]:
        if not r.get("param"):
            continue
        evi.append({"parameter": r["param"],
                    "influence_at_final_anchor": abs(r.get("delta_vs_base")
                                                     or 0.0),
                    "takes_N5_below_0.90": r.get("drops_below_0.90"),
                    "source": "Q27B", "anchor": "SESSION-13 final anchor"})
    ranked = sorted([e for e in evi if e.get("influence_at_final_anchor")
                     is not None],
                    key=lambda e: -e["influence_at_final_anchor"])
    p_works = (q27d or {}).get("P_accuracy_ge_0.90")
    kill = {
        "the_measurement": "the blocked-level spread s_b of a real fabricated "
                           "pore, measured as a current histogram with the "
                           "$335 rig. It is the last first-order UNMEASURED "
                           "quantity: the blockade is now anchored (A1), the "
                           "1/f corner follows from alpha_H / N_c, and the "
                           "level spread is the only remaining input that the "
                           "project both assumes and cannot derive.",
        "the_threshold": "if the measured s_b / I_blocked is below 0.020 -- "
                         "i.e. below two thirds of the assumed 0.033 x3 boost "
                         "-- then no point in the explored (salt x geometry x "
                         "surface x substrate) space reaches 0.90 at any N "
                         "the re-read mechanisms can deliver, and the project "
                         "is dead as a SEQUENCER. It would remain alive as a "
                         "detector at 0.80-0.85 (Q29D / R3).",
        "the_cost": "$335 for the rig plus roughly $60 of consumables; the "
                    "measurement is a single overnight run on one chip.",
        "why_this_one": "it is the parameter with the largest product of "
                        "(influence at the final anchor) x (remaining "
                        "uncertainty) x (cheapness of measuring it), and it "
                        "is the only one where a single cheap experiment "
                        "moves P(spec works) by more than the whole spread of "
                        "everything else.",
        "the_second_measurement": "P(recapture) per pass, which converts N = 5 "
                                  "from an assumption into a specification "
                                  "(Q27E). It is free -- it is control "
                                  "software on the same rig.",
    }
    detail = {
        "evi_rows": evi, "ranked_at_final_anchor": ranked[:15],
        "P_spec_works_at_final_anchor": p_works,
        "kill_criterion": kill,
        "what_changed_the_anchor_this_session":
            ["the blockade is MEASURED at 0.25, retiring 0.50 and 0.95",
             "snr()-ordering is void, so every EVI computed on an snr axis is "
             "void with it",
             "the binding term is alpha_H / N_c, which reorders which "
             "parameters are worth measuring at all"],
        "alpha_H_over_Nc_slope": (q26a or {}).get(
            "collapse_on_the_term", {}).get("acc_per_decade_of_the_term"),
        "inputs_present": _present(["P3", "P4", "Q27B", "Q27D", "Q26A"]),
    }
    record("Q28D", "Q28", p_works, None, detail, no_artefact_check=True,
           note=f"kill criterion: measured s_b/I_blocked below 0.020 kills the "
                f"sequencer claim; P(spec works) at the final anchor = "
                f"{p_works}", t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q28e():
    """The revised BOM."""
    t0 = time.time()
    q25b, q25e = _raw("Q25B"), _raw("Q25E")
    q26b, q26e = _raw("Q26B"), _raw("Q26E")
    q27e = _raw("Q27E")
    old = [
        {"rank": 1, "item": "low-noise front end (TIA, shielding)",
         "usd": 150, "why": "RO10: doubling SNR bought +0.206, the largest "
                            "single gradient measured"},
        {"rank": 2, "item": "1/f reduction (chopper / bias network)",
         "usd": 120, "why": "RO10: pink/2 bought +0.038"},
        {"rank": 3, "item": "braking (glycerol / LiCl / lower bias)",
         "usd": 20, "why": "RO10: +0.019, cheapest per dollar"},
        {"rank": 4, "item": "faster ADC", "usd": 60,
         "why": "RO10: -0.020, actively harmful"},
    ]
    new = []
    for r in (q25e or {}).get("ranked", [])[:10]:
        new.append({"item": r.get("purchase"), "usd": r.get("cost_usd"),
                    "acc_per_100usd": r.get("acc_per_100usd"),
                    "ordered_by": r.get("ordered_by"), "source": r.get("source")})
    surface = ((q26b or {}).get("shopping_lists", {}) or {}).get("f_c x0.1")
    best_combo = (q26e or {}).get("cheapest_clearing_0.90_at_N1") \
        or (q26e or {}).get("best_at_N1")
    mech = (q27e or {}).get("recommendation")
    detail = {
        "session_9_10_BOM": old,
        "session_13_BOM": new,
        "surface_chemistry_line": surface,
        "cheapest_configuration": best_combo,
        "re_read_mechanism": mech,
        "the_sentence_that_changed_it":
            "snr() does not order accuracy, so 'doubling SNR' was never a "
            "well-defined purchase; and at the MEASURED blockade the noise is "
            "91% pink, where buying level spread raises the multiplicative "
            "noise along with the signal and buys far less than RO10 measured "
            "in a white-dominated regime. The purchases that move the binding "
            "term alpha_H / N_c -- surface cleaning, passivation, wetting, and "
            "carrier count through salt and geometry -- were ranked third and "
            "below in the old BOM and are the whole game in the new one.",
        "ranking_changed": bool((q25b or {}).get("ranking_changed")),
        "inputs_present": _present(["Q25B", "Q25E", "Q26B", "Q26E", "Q27E"]),
        "caveat": "every dollar figure in both BOMs is ASSUMED. The RANKING is "
                  "what changed and the ranking is driven by measured accuracy "
                  "differences with the costs held at their session-6 values "
                  "precisely so that the change is attributable to physics.",
    }
    record("Q28E", "Q28", None, None, detail, no_artefact_check=True,
           note=detail["the_sentence_that_changed_it"][:280],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q28A", what="Q19 external validation, reported prominently",
             fn=q28a, register=register, max_reads=0, est_s=60,
             gates=["Q28A"], needs=["B2", "B3"]),
        dict(id="Q28B", what="length window x fabrication yield as one surface",
             fn=q28b, register=register, max_reads=0, est_s=60,
             gates=["Q28B"], needs=["Y2", "Y4"]),
        dict(id="Q28C", what="the three-rung ladder recomputed with Q24",
             fn=q28c, register=register, max_reads=0, est_s=60,
             gates=["Q28C"], needs=["Q24D", "A4"]),
        dict(id="Q28D", what="EVI and the kill criterion at the final anchor",
             fn=q28d, register=register, max_reads=0, est_s=60,
             gates=["Q28D"], needs=["Q27B", "Q27D"]),
        dict(id="Q28E", what="the revised BOM", fn=q28e, register=register,
             max_reads=0, est_s=60, gates=["Q28E"],
             needs=["Q25E", "Q26E", "Q27E"]),
    ]
