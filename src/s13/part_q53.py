"""Q53 -- CLOSE OUT.

  Q53A  the open-audit sweep: Q36 (Y2 w=3, the Q25 SNR-ordering void, the Q26
        alpha_H/N_c pricing), Q27 hardening, Q47 combined pessimism -- what is
        actually still open after seven briefs, read off disk rather than
        re-asserted
  Q53B  THE NUMBER TO QUOTE, superseding Q43F and Q48B: an INTERVAL over the
        STRATIFIED pore-class bracket, single-read and consensus, with all four
        variance components and the systematic ceiling. Never a point estimate.
  Q53C  P(useful device): the probability of clearing the highest Q52D rung
        that matters
  Q53D  the final BOM ranked by EVI, including the pore class if Q50 flips it
        and the second pore if Q52C favours it, plus every remaining
        CHOSEN-not-derived parameter ranked by influence
  Q53E  the kill criterion and the ONE-PAGE HANDOFF: $400 and a bench
        tomorrow -- what to buy, what to measure first, what result means stop,
        and what the device is good for at each achievable tier

EVERY ITEM DEGRADES TO "NOT RUN" rather than deferring, so an upstream failure
costs resolution and not the item.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import s_b_of
from src.s13.common13 import (COMBINED_SD, FINDINGS, RAW13, SD_CORPUS,
                              SD_DRAW, SD_POOL, SD_SEED, log, prereg, read_jsonl,
                              record)
from src.s13.part_q49 import ss_bracket

# The blocks the brief asks to close out, with the item that answers each.
OPEN_AUDIT = [
    ("Q36 -- Y2 at w = 3, and whether the cost probe truncated it",
     ["Q36A", "Q36R"]),
    ("Q25 -- the SNR-ordering void", ["Q25A", "Q25B", "Q25C", "Q25D", "Q25E"]),
    ("Q26 -- alpha_H / N_c pricing", ["Q26A", "Q26B", "Q26C", "Q26D", "Q26E"]),
    ("Q27 -- the N = 5 hardening", ["Q27A", "Q27B", "Q27C", "Q27D", "Q27E",
                                    "Q27F"]),
    ("Q47 -- combined model pessimism", ["Q47A", "Q47B", "Q47C"]),
]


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


def _iv(v, nd=4):
    if not v or not isinstance(v, (list, tuple)) or len(v) != 2:
        return "-"
    try:
        return f"[{float(v[0]):.{nd}f}, {float(v[1]):.{nd}f}]"
    except (TypeError, ValueError):
        return str(v)


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q53A", ("none", None),
           "Seven briefs have asked for the same blocks to be 'completed' and "
           "the fourth brief asked to promote an item that had already run. "
           "Audit what is ACTUALLY open by reading findings13.jsonl, not by "
           "re-asserting the list.",
           "per block: which item ids exist on disk, which are missing, what "
           "each one concluded in one line, and whether the block is CLOSED, "
           "PARTIAL or NOT RUN. An item that is on disk is not re-run, and "
           "saying so is the point of the audit.",
           {"source": "findings13.jsonl and results/s13/raw, read at run time"})
    prereg("Q53B", ("none", None),
           "THE NUMBER TO QUOTE, superseding Q43F (a point) and Q48B (an "
           "interval over a bracket that MIXED pore classes). Quote an "
           "interval over the STRATIFIED bracket for the device's own pore "
           "class, single-read and consensus, with all four variance "
           "components and the systematic ceiling. Never a point estimate.",
           "assembled from Q49C (the bracket accuracy), Q52A (the deep curve), "
           "Q52B (the ceiling) and S1 (the variance components). Every cell "
           "names the item it came from and degrades to NOT RUN. No gate: a "
           "headline scored against a threshold chosen by the same brief is "
           "not a headline.",
           {"interval": "the SOLID-STATE bracket (Q49B)",
            "variance": "sd_pool, sd_seed, sd_draw, sd_corpus MEASURED (S1)",
            "ceiling": "MEASURED and FITTED (Q52B)"})
    prereg("Q53C", ("none", None),
           "P(useful device): the probability of clearing the highest Q52D "
           "rung that matters, over the stratified bracket.",
           "the probability is computed over the two sources of variation the "
           "project can actually quantify -- WHERE IN THE BRACKET the true s_b "
           "sits (a flat prior over the log of the bracket, stated as a "
           "choice) and WHICH LEVEL-MAP DRAW the fabricated pore gets (the "
           "measured 8-draw distribution). It is NOT a probability that the "
           "model is right, and that limitation is stated on the number "
           "rather than in a footnote.",
           {"prior_over_s_b": "CHOSEN -- log-uniform over the solid-state "
                              "bracket. Named as a choice because it is one.",
            "draw_distribution": "MEASURED (8 draws)",
            "model_correctness": "NOT INCLUDED -- no probability here covers "
                                 "the chance that the model itself is wrong"})
    prereg("Q53D", ("none", None),
           "The final BOM ranked by EVI, including the pore class if Q50 flips "
           "it and the second pore if Q52C favours it, plus every remaining "
           "CHOSEN-not-derived parameter ranked by influence.",
           "one table, every row with a cost, what it buys, and the item that "
           "measured it. Rows whose measurement did not run are marked NOT RUN "
           "and kept in the table rather than dropped, because a dropped row "
           "reads as an absent requirement.",
           {"EVI": "ranked by (accuracy or decision value bought) / cost, "
                   "with the value MEASURED wherever an item measured it"})
    prereg("Q53E", ("none", None),
           "The kill criterion and the ONE-PAGE HANDOFF: $400 and a bench "
           "tomorrow.",
           "what to buy, what to measure FIRST, what result means STOP, and "
           "what the device is good for at each achievable tier. Written so "
           "that someone who has not read the other 33 report sections can act "
           "on it, and with every number carrying its item id.",
           {"handoff": "assembled from the session's own findings; every line "
                       "degrades to NOT RUN with the item named"})


# ---------------------------------------------------------------------------
def q53a():
    """What is actually still open."""
    t0 = time.time()
    F = _fin()
    blocks = []
    for name, ids in OPEN_AUDIT:
        present = [i for i in ids if i in F]
        missing = [i for i in ids if i not in F]
        blocks.append({
            "block": name,
            "items_on_disk": present,
            "items_missing": missing,
            "status": ("CLOSED" if not missing else
                       "PARTIAL" if present else "NOT RUN"),
            "one_line_each": {i: (F[i].get("note") or "")[:220]
                              for i in present},
            "verdicts": {i: F[i].get("verdict") for i in present},
        })
    closed = [b for b in blocks if b["status"] == "CLOSED"]
    detail = {
        "blocks": blocks,
        "n_closed": len(closed), "n_blocks": len(blocks),
        "n_findings_on_disk": len(F),
        "the_point_of_this_item": (
            "the fourth brief opened by promoting Q19 to the front of the "
            "queue on the grounds that thirteen sessions had produced zero "
            "external validation -- and Q19 had already run, hours earlier. "
            "The seventh brief asks to 'complete Q36, Q25, Q26, Q27 and Q47'. "
            "This item reads the disk and reports which of those are already "
            "closed, so that no queue time is spent re-running work that "
            "exists. Re-running a completed item is not conservative; it is "
            "the same mistake in the other direction."),
        "what_is_genuinely_still_open": [
            b["block"] for b in blocks if b["status"] != "CLOSED"],
    }
    detail["reading"] = (
        f"{len(closed)}/{len(blocks)} of the blocks the seventh brief asks to "
        f"complete are already CLOSED on disk: "
        + "; ".join(f"{b['block'][:40]} {b['status']}"
                    + (f" (missing {b['items_missing']})"
                       if b["items_missing"] else "")
                    for b in blocks))
    record("Q53A", "Q53", float(len(closed)), float(len(blocks)), detail,
           rows=blocks, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q53b():
    """THE NUMBER TO QUOTE."""
    t0 = time.time()
    F = _fin()
    q49a, q49c = _raw("Q49A") or {}, _raw("Q49C") or {}
    q52a, q52b = _raw("Q52A") or {}, _raw("Q52B") or {}
    q52c, q52d = _raw("Q52C") or {}, _raw("Q52D") or {}
    q52e, q51c = _raw("Q52E") or {}, _raw("Q51C") or {}
    (lo, hi), src = ss_bracket()

    def curve_span(c):
        v = [float(r["acc"]) for r in (q52a.get("rows") or [])
             if int(r.get("coverage", -1)) == c and r.get("acc") is not None]
        if not v:
            v = [float(r["acc"]) for r in (q49c.get("rows") or [])
                 if int(r.get("coverage", -1)) == c and r.get("acc")
                 is not None]
        return None if not v else [min(v), max(v)]

    single = None
    for src_rows in ((q52a.get("rows") or []), (q49c.get("rows") or [])):
        v = [float(r["single_read_acc"]) for r in src_rows
             if int(r.get("coverage", -1)) == 1
             and r.get("single_read_acc") is not None]
        if v:
            single = [min(v), max(v)]
            break

    ceilings = [(r.get("boost"), r.get("fitted_asymptote"),
                 r.get("asymptotic_error_floor"),
                 r.get("systematic_fraction_of_the_per_read_error"))
                for r in (q52b.get("rows") or [])]
    ceil_span = ([min(c[1] for c in ceilings if c[1] is not None),
                  max(c[1] for c in ceilings if c[1] is not None)]
                 if any(c[1] is not None for c in ceilings) else None)
    syst_span = ([min(c[3] for c in ceilings if c[3] is not None),
                  max(c[3] for c in ceilings if c[3] is not None)]
                 if any(c[3] is not None for c in ceilings) else None)

    detail = {
        "SUPERSEDES": {
            "Q43F": "0.7655 quoted as the closing number -- a POINT, at a "
                    "boost (0.9518) that Q49 has since placed ABOVE the "
                    "solid-state bracket, i.e. not supported by solid-state "
                    "evidence for a solid-state device.",
            "Q48B": "an interval, but over the four-way UNION of Q44D's "
                    "endpoints, which MIXED pore classes. Its upper endpoints "
                    "were protein-class evidence describing a solid-state "
                    "pore.",
            "the_live_claim": "0.9229, which was never supported at any "
                              "anchor.",
        },
        "the_pore_class": {
            "class": "SOLID-STATE (a 1.5 nm CBD pore in SiN at 4 M KCl)",
            "why_it_matters": q49a.get("THE_VERDICT"),
            "bracket_boost": [lo, hi], "bracket_s_b": [s_b_of(lo), s_b_of(hi)],
            "bracket_source": src,
        },
        "THE_HEADLINE": {
            "single_read_accuracy": single,
            "de_novo_consensus_at_coverage_1": curve_span(1),
            "de_novo_consensus_at_coverage_5": curve_span(5),
            "de_novo_consensus_at_coverage_20": curve_span(20),
            "de_novo_consensus_at_coverage_100": curve_span(100),
            "reference_guided_at_coverage_20": (
                None if not q52e else
                [min(float(r["acc"]) for r in q52e.get("rows") or []
                     if int(r.get("coverage", -1)) == 20) if any(
                         int(r.get("coverage", -1)) == 20
                         for r in q52e.get("rows") or []) else None,
                 max(float(r["acc"]) for r in q52e.get("rows") or []
                     if int(r.get("coverage", -1)) == 20) if any(
                         int(r.get("coverage", -1)) == 20
                         for r in q52e.get("rows") or []) else None]),
            "asymptotic_ceiling_no_depth_can_pass": ceil_span,
            "systematic_fraction_of_the_per_read_error": syst_span,
            "highest_task_rung_at_the_WORST_endpoint":
                ((q52d.get("THE_HEADLINE_RUNG") or {})
                 .get("at_the_WORST_endpoint")),
        },
        "the_four_variance_components": {
            "sd_pool": SD_POOL, "sd_seed": SD_SEED, "sd_draw": SD_DRAW,
            "sd_corpus": SD_CORPUS, "combined_sd": COMBINED_SD,
            "mark": "MEASURED (sessions 11-12, re-measured as S1)",
            "how_they_compare": f"the combined sampling sd is "
                                f"{COMBINED_SD:.5f}. The bracket width moves "
                                f"accuracy by far more than that, so the "
                                f"headline uncertainty is the PARAMETER and "
                                f"not the sampling -- by more than an order of "
                                f"magnitude.",
        },
        "what_is_still_NOT_in_this_interval": [
            "MODEL ERROR. Q51D's structural validation and Q40C before it both "
            "failed, and Q44E attributed 61% of that failure to the level "
            "table's SHAPE. Q51C measured whether shape is worth accuracy; "
            "whatever it found, no interval here covers the chance that the "
            "model is wrong in a way nothing measured has caught.",
            "The +1.21x noise pessimism (Q47), which is the one term with a "
            "KNOWN SIGN and makes real devices better than the model to that "
            "extent -- and only to that extent.",
            "Fabrication yield. Every number here assumes a pore that "
            "threads ssDNA at the modelled geometry.",
            "The brake. 1000 bases/s is an ASSUMED braked translocation in "
            "both pore classes and has never been bought or measured.",
        ],
        "how_to_quote_it": (
            "as an interval, with the pore class named, the coverage named, "
            "the arm (de novo or reference-guided) named, and the ceiling "
            "beside it. Any single number extracted from this block is a "
            "misquotation of it."),
        "items_not_run": [i for i in ("Q49A", "Q49C", "Q52A", "Q52B", "Q52D",
                                      "Q52E") if i not in F],
        "shape_correction_carried": (q51c.get("THE_CONSEQUENCE")
                                     if q51c else None),
        "multi_pore_note": (q52c.get("reading") if q52c else None),
    }
    h = detail["THE_HEADLINE"]
    detail["reading"] = (
        f"THE NUMBER TO QUOTE. Pore class SOLID-STATE; s_b bracket "
        f"[{s_b_of(lo):.4f}, {s_b_of(hi):.4f}] (boost [{lo:.3f}, {hi:.3f}], "
        f"{src}). Single-read accuracy {_iv(h['single_read_accuracy'])}. "
        f"De-novo consensus {_iv(h['de_novo_consensus_at_coverage_1'])} at "
        f"coverage 1, {_iv(h['de_novo_consensus_at_coverage_5'])} at 5, "
        f"{_iv(h['de_novo_consensus_at_coverage_20'])} at 20 and "
        f"{_iv(h['de_novo_consensus_at_coverage_100'])} at 100. "
        f"Reference-guided at coverage 20: "
        f"{_iv(h['reference_guided_at_coverage_20'])} -- a DIFFERENT product, "
        f"requiring a known reference. Asymptotic ceiling "
        f"{_iv(h['asymptotic_ceiling_no_depth_can_pass'])}; systematic "
        f"fraction of the per-read error "
        f"{_iv(h['systematic_fraction_of_the_per_read_error'], 3)}. Combined "
        f"sampling sd {COMBINED_SD:.5f} -- the uncertainty is the PARAMETER, "
        f"not the sampling. THIS SUPERSEDES Q43F's 0.7655 and Q48B's "
        f"mixed-class interval.")
    lo20 = (h["de_novo_consensus_at_coverage_20"] or [None, None])
    record("Q53B", "Q53", lo20[0], lo20[1], detail,
           rows=(q52a.get("rows") or q49c.get("rows") or []),
           no_artefact_check=True, note=detail["reading"],
           sd_pool=SD_POOL, sd_seed=SD_SEED, sd_draw=SD_DRAW,
           sd_corpus=SD_CORPUS, t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q53c():
    """P(useful device)."""
    t0 = time.time()
    q52d = _raw("Q52D") or {}
    q52a = _raw("Q52A") or {}
    (lo, hi), src = ss_bracket()
    per_ep = q52d.get("per_endpoint") or {}
    rung = ((q52d.get("THE_HEADLINE_RUNG") or {}).get("at_the_WORST_endpoint"))
    best_rung = ((q52d.get("THE_HEADLINE_RUNG") or {})
                 .get("at_the_BEST_endpoint_for_comparison"))

    # the rung that MATTERS: the highest one that clears anywhere in the
    # bracket, so P is the probability of getting a device that reaches it
    target = best_rung if best_rung is not None else rung
    req = None
    depth = None
    for ep in per_ep.values():
        for r in (ep.get("rows") or []):
            if r.get("rung") == target and r.get("required_acc"):
                req, depth = float(r["required_acc"]), int(r["required_depth"])
                break
    p_by_ep, cells = {}, []
    for key, ep in sorted(per_ep.items()):
        b = float(ep.get("boost") or 0.0)
        per_draw = None
        for r in (q52a.get("rows") or []):
            if (abs(float(r.get("boost", -1)) - b) < 1e-4
                    and depth is not None
                    and int(r.get("coverage", -1)) >= depth
                    and r.get("per_draw_acc")):
                per_draw = [float(x) for x in r["per_draw_acc"]]
                break
        if per_draw is None or req is None:
            p_by_ep[key] = None
            continue
        p = float(np.mean([x >= req for x in per_draw]))
        p_by_ep[key] = p
        cells += [(b, x) for x in per_draw]
    ps = [v for v in p_by_ep.values() if v is not None]
    p_overall = float(np.mean(ps)) if ps else None
    detail = {
        "the_rung_that_matters": {
            "rung": target,
            "required_accuracy": req, "required_depth": depth,
            "why_this_rung": "the highest rung that clears ANYWHERE in the "
                             "bracket. P is then the probability that a "
                             "fabricated device actually reaches it, which is "
                             "the question a buyer asks. The WORST-endpoint "
                             "rung (Q52D's headline) is what the device can be "
                             "SOLD as with no probability attached at all.",
            "worst_endpoint_rung": rung,
        },
        "P_by_bracket_endpoint": p_by_ep,
        "P_useful_device": p_overall,
        "n_draw_x_endpoint_cells": len(cells),
        "the_two_sources_of_variation_included": [
            "WHERE IN THE BRACKET the true s_b sits -- averaged over the "
            "measured endpoints with equal weight, which is a log-uniform "
            "prior over the bracket and is a CHOSEN prior, named as one.",
            "WHICH LEVEL-MAP DRAW the fabricated pore gets -- the measured "
            "8-draw distribution at the required depth. This is the "
            "fabrication lottery and it is the term coverage cannot buy out "
            "of unless multi-pore averaging works (Q52C).",
        ],
        "what_this_probability_does_NOT_cover": [
            "the chance the MODEL is wrong. Two external structural "
            "validations have failed (Q40C, Q51D) and 61% of that failure is "
            "scale-free shape. No number here prices that.",
            "fabrication yield -- whether a pore of the modelled geometry is "
            "produced at all.",
            "the brake: 1000 bases/s is assumed and unbought.",
            "8 draws is a small sample for a tail statement, so P is reported "
            "as k/8 per endpoint rather than as a smooth probability with a "
            "confidence interval it cannot support.",
        ],
        "bracket": [lo, hi], "bracket_source": src,
        "items_not_run": [i for i, d in (("Q52A", q52a), ("Q52D", q52d))
                          if not d],
    }
    detail["reading"] = (
        f"P(useful device) = "
        f"{'-' if p_overall is None else f'{p_overall:.2f}'} for the highest "
        f"rung that clears anywhere in the bracket (rung {target}, requiring "
        f"{'-' if req is None else f'{req:.3f}'} at depth {depth}), over the "
        f"fabrication lottery and a log-uniform prior on where in the "
        f"solid-state bracket the true s_b sits. Per endpoint: {p_by_ep}. This "
        f"is NOT a probability that the model is right -- two external "
        f"structural validations have failed and nothing here prices that.")
    record("Q53C", "Q53", p_overall, None, detail,
           rows=[{"endpoint": k, "P": v} for k, v in p_by_ep.items()],
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q53d():
    """The final BOM, ranked by EVI."""
    t0 = time.time()
    q48d = _raw("Q48D") or {}
    q50c, q50d = _raw("Q50C") or {}, _raw("Q50D") or {}
    q52c = _raw("Q52C") or {}
    q49e = _raw("Q49E") or {}
    q51c = _raw("Q51C") or {}
    gains = q52c.get("paired_gain_5_vs_1_per_endpoint") or {}
    g = [v for v in gains.values() if v is not None]
    second_pore = None if not g else float(max(g))

    bom = [
        {"rank": 1, "item": "MEASURE s_b ON ONE FABRICATED PORE",
         "cost_usd": 335,
         "what_it_buys": "collapses the entire solid-state bracket to a point. "
                         "The bracket is the single largest source of "
                         "uncertainty in every headline (Q53B), by more than "
                         "an order of magnitude over the sampling sd.",
         "how": "fabricate one pore, thread one homopolymer, histogram the "
                "blocked current, divide its sd by its mean. One afternoon.",
         "measured_by": "Q49B/Q49C (the width it would collapse)",
         "evi": "HIGHEST. It has been top of this ranking since session 11 and "
                "seven briefs have not bought it."},
        {"rank": 2, "item": "DOWNLOAD ONE PUBLISHED k-MER LEVEL TABLE",
         "cost_usd": 0,
         "what_it_buys": "the first real test of the level table's STRUCTURE, "
                         "which Q44E says is 61% of the validation failure and "
                         "which three homopolymers cannot test (Q51B).",
         "how": "rank-correlate a published table against coh2.map_table at "
                "w = 4-6 and report the worst-ordered k-mer classes. $0, no "
                "hardware, no bench.",
         "measured_by": "Q51B (which names it as the cheapest structural "
                        "validation available)",
         "evi": "INFINITE cost-normalised -- it costs nothing and has never "
                "been done in fourteen sessions."},
        {"rank": 3, "item": "A SECOND PORE (multi-pore averaging)",
         "cost_usd": 150,
         "what_it_buys": (f"a measured paired gain of "
                          f"{'-' if second_pore is None else f'{second_pore:+.4f}'} "
                          f"at fixed total coverage at the bracket -- it "
                          f"attacks the map-draw term, which is SYSTEMATIC "
                          f"within one pore and which no depth averages out."),
         "how": "read the same region through 2-5 pores at the same total "
                "coverage.",
         "measured_by": "Q52C (at the bracket) and Q45E (at the derived s_b)",
         "evi": ("HIGH -- and higher at the bracket than at the derived s_b, "
                 "if Q52C confirms the mechanism"
                 if q52c.get("does_the_gain_RISE_as_s_b_falls")
                 else "MEASURED; see Q52C for the direction")},
        {"rank": 4, "item": "COVERAGE (more independent molecules)",
         "cost_usd": 0,
         "what_it_buys": "everything up to the systematic ceiling, and "
                         "nothing past it. Q34D measured coverage "
                         "substituting for per-molecule re-reads at "
                         "-0.0017 +- 0.0018 -- free.",
         "how": "run longer.",
         "measured_by": "Q34D, Q52A, Q52B",
         "evi": "FREE, but bounded by the ceiling Q52B measures."},
        {"rank": 5, "item": "A KNOWN REFERENCE (resequencing mode)",
         "cost_usd": 0,
         "what_it_buys": "the largest single accuracy step available, but it "
                         "is a DIFFERENT PRODUCT -- it cannot discover novel "
                         "sequence and it biases toward the reference.",
         "how": "align to a reference and vote in reference coordinates.",
         "measured_by": "Q52E",
         "evi": "HIGH for the tasks it fits and ZERO for the tasks it does "
                "not. Never merged into a de-novo number."},
        {"rank": 6, "item": "SWITCH TO A PROTEIN PORE",
         "cost_usd": ((q50c.get("table") or [{}])[-1].get("cost_usd")
                      if q50c.get("table") else None),
         "what_it_buys": (q50d.get("THE_CORNER")
                          or "NOT RUN -- Q50 has not completed"),
         "how": "aHL or MspA in a lipid or triblock bilayer, with a motor "
                "enzyme.",
         "measured_by": "Q50A (accuracy), Q50B (feasibility), Q50D (the fork)",
         "evi": (q50d.get("what_the_project_should_do")
                 or "NOT RUN")},
        {"rank": 7, "item": "A QUIETER FRONT END / LOWER 1/f CORNER",
         "cost_usd": 200,
         "what_it_buys": "the model is already 1.21x NOISIER than the "
                         "published rig (Q47/B1), so this term is a model "
                         "pessimism rather than a purchase -- buying it moves "
                         "the model toward reality rather than the device "
                         "toward better.",
         "how": "quartz substrate, shorter leads, lower-capacitance head "
                "stage.",
         "measured_by": "Q47B",
         "evi": "LOW as a purchase, HIGH as a correction to the model."},
        {"rank": 8, "item": "A SMALLER OR THINNER PORE (geometry)",
         "cost_usd": 400,
         "what_it_buys": (q49e.get("THE_ANSWER")
                          or "NOT RUN -- Q49E has not completed"),
         "how": "pre-thinned SiN windows; CBD tuned to stop earlier.",
         "measured_by": "Q49D, Q49E",
         "evi": "LOW -- diameter is saturated and the model has already spent "
                "the thinning it never bought."},
    ]
    chosen = (q48d.get("remaining_chosen_parameters_ranked") or [])
    detail = {
        "bom": bom,
        "total_usd_for_the_top_three": sum(r["cost_usd"] for r in bom[:3]
                                           if isinstance(r["cost_usd"], int)),
        "pore_class_decision": {
            "corner": q50d.get("THE_CORNER"),
            "what_to_do": q50d.get("what_the_project_should_do"),
            "does_it_flip_the_BOM": bool(
                str(q50d.get("THE_CORNER", "")).startswith("protein wins and")),
        },
        "second_pore_gain_at_the_bracket": gains,
        "remaining_chosen_not_derived_parameters_ranked": chosen,
        "shape_parameter_note": (q51c.get("THE_CONSEQUENCE")
                                 if q51c else "Q51C NOT RUN"),
        "the_ranking_rule": (
            "EVI = (uncertainty or accuracy it removes) / cost, with the "
            "numerator MEASURED wherever an item measured it and named as "
            "NOT RUN where it did not. Rows are kept in the table when their "
            "measurement did not run, because a dropped row reads as an absent "
            "requirement."),
        "prior_bom": q48d.get("bom"),
    }
    detail["reading"] = (
        f"The top three are unchanged in kind and now sharper in reason: "
        f"(1) ${bom[0]['cost_usd']} to MEASURE s_b, which collapses the "
        f"bracket that dominates every headline; (2) $0 to download one "
        f"published k-mer table, the cheapest structural validation available "
        f"and never done; (3) ${bom[2]['cost_usd']} for a second pore, worth "
        f"{'-' if second_pore is None else f'{second_pore:+.4f}'} at the "
        f"bracket. The pore-class row resolves as: "
        f"{q50d.get('THE_CORNER') or 'NOT RUN'}.")
    record("Q53D", "Q53", None, None, detail, rows=bom,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q53e():
    """The kill criterion and the one-page handoff."""
    t0 = time.time()
    F = _fin()
    q53b, q53c = _raw("Q53B") or {}, _raw("Q53C") or {}
    q53d = _raw("Q53D") or {}
    q52d = _raw("Q52D") or {}
    q49a, q49e = _raw("Q49A") or {}, _raw("Q49E") or {}
    q50d = _raw("Q50D") or {}
    q51d = _raw("Q51D") or {}
    (lo, hi), src = ss_bracket()
    h = q53b.get("THE_HEADLINE") or {}

    NR = "NOT RUN"
    handoff = [
        ("WHAT THIS DEVICE IS",
         f"a solid-state CBD nanopore in SiN, 1.5 nm, 4 M KCl, read with a "
         f"tuned HMM and a de-novo soft consensus. Its binding parameter is "
         f"s_b, the k-mer level spread as a fraction of the blocked current. "
         f"The published solid-state evidence brackets s_b at "
         f"[{s_b_of(lo):.4f}, {s_b_of(hi):.4f}] and NOTHING in fourteen "
         f"sessions has measured it on a real pore."),
        ("THE HEADLINE, AS AN INTERVAL",
         q53b.get("reading") or NR),
        ("WHY IT IS AN INTERVAL AND NOT A NUMBER",
         q49a.get("THE_VERDICT") or NR),
        ("WHAT TO BUY, $400",
         "; ".join(f"${r['cost_usd']} {r['item']}"
                   for r in (q53d.get("bom") or [])[:3]) or NR),
        ("WHAT TO MEASURE FIRST",
         "s_b. Fabricate one pore, thread one homopolymer, histogram the "
         "blocked current, divide its sd by its mean. That single number "
         "collapses the interval that dominates every result here. It costs "
         "$335 and one afternoon and it has been top of the ranking since "
         "session 11."),
        ("WHAT TO DO WHILE THE PORE IS FABRICATING, $0",
         "download one published k-mer level table and rank-correlate it "
         "against `coh2.map_table` at w = 4-6. Two external structural "
         "validations have already failed and 61% of that failure is the "
         "level table's SHAPE, which three published homopolymers cannot "
         "test. This is the cheapest test the project has and it has never "
         "been run."),
        ("WHAT RESULT MEANS STOP",
         f"if the MEASURED s_b lands at or below "
         f"{s_b_of(lo):.4f} -- the bottom of the published bracket -- then "
         f"single-read accuracy is around "
         f"{_iv(h.get('single_read_accuracy'))} and de-novo consensus "
         f"plateaus at {_iv(h.get('asymptotic_ceiling_no_depth_can_pass'))}. "
         f"At that ceiling the device cannot do de-novo assembly or variant "
         f"calling at any depth, and the honest move is to stop building a "
         f"SEQUENCER and either (a) sell it as the highest rung that clears "
         f"-- rung "
         f"{(q52d.get('THE_HEADLINE_RUNG') or {}).get('at_the_WORST_endpoint')} "
         f"-- or (b) stop."),
        ("WHAT RESULT MEANS CONTINUE",
         f"if the measured s_b lands at or above the TOP of the bracket "
         f"({s_b_of(hi):.4f}), the consensus curve and the task ladder move up "
         f"to the best-endpoint column of Q52D and the device is worth "
         f"building out. Anything in between is the interval, and the interval "
         f"is the honest answer."),
        ("WHAT THE DEVICE IS GOOD FOR, PER TIER",
         "; ".join(
             f"{k}: highest clearing rung "
             f"{v.get('highest_rung_clearing')} ({v.get('highest_task_clearing') or 'nothing'})"
             for k, v in sorted((q52d.get("per_endpoint") or {}).items()))
         or NR),
        ("RESEQUENCING IS A DIFFERENT AND STRONGER PRODUCT",
         f"reference-guided at coverage 20 reaches "
         f"{_iv(h.get('reference_guided_at_coverage_20'))} against de-novo "
         f"{_iv(h.get('de_novo_consensus_at_coverage_20'))}. It REQUIRES a "
         f"known reference, cannot discover novel sequence, and biases toward "
         f"the reference. If the buyer has a reference, this is the product."),
        ("THE PORE-CLASS FORK",
         q50d.get("THE_CORNER", NR) + " -- "
         + str(q50d.get("what_the_project_should_do", ""))),
        ("IS THERE A CHEAP WAY OUT ON s_b",
         q49e.get("THE_ANSWER") or NR),
        ("THE VALIDATION STATUS",
         (q51d.get("reading") or NR)),
        ("P(USEFUL DEVICE)",
         q53c.get("reading") or NR),
        ("WHAT NO NUMBER HERE COVERS",
         "; ".join(q53b.get("what_is_still_NOT_in_this_interval") or []) or NR),
    ]
    degraded = [k for k, v in handoff if v == NR or str(v).startswith(NR)]
    kill = {
        "criterion": f"measured s_b <= {s_b_of(lo):.4f} on a real pore",
        "why_that_threshold": "it is the bottom of the bracket the published "
                              "solid-state evidence supports. Below it, the "
                              "device is outside its own evidence and the "
                              "ceiling forbids the tasks the project set out "
                              "to do.",
        "what_to_do_if_it_fires": "stop building a sequencer. Either sell the "
                                  "highest clearing rung honestly, or stop. Do "
                                  "NOT respond by re-tuning the decoder: Q52B "
                                  "measures how much of the error is "
                                  "SYSTEMATIC, and a decoder cannot remove it.",
        "second_criterion": "if the published k-mer table rank-correlates "
                            "poorly with `coh2.map_table`, the model's level "
                            "structure is wrong in a way no parameter fixes, "
                            "and every accuracy number here is on a different "
                            "footing than it looks. That is a $0 test and it "
                            "should be run BEFORE the $335 one.",
    }
    detail = {
        "handoff": [{"heading": k, "text": v} for k, v in handoff],
        "kill_criterion": kill,
        "degraded_lines": degraded,
        "n_findings_on_disk": len(F),
        "bracket": [lo, hi], "bracket_source": src,
        "supersedes": "Q48E and Q37E, both of which were written before s_b "
                      "was stratified by pore class and therefore quoted a "
                      "device at evidence from a different pore class.",
        "the_one_sentence_version": (
            f"This is a solid-state nanopore whose single most important "
            f"parameter has never been measured; the published evidence for "
            f"its own pore class brackets it over a range that spans "
            f"{_iv(h.get('de_novo_consensus_at_coverage_20'))} of consensus "
            f"accuracy at coverage 20, and $335 plus one afternoon would "
            f"replace that whole range with a number."),
    }
    detail["reading"] = detail["the_one_sentence_version"]
    record("Q53E", "Q53", float(len(handoff) - len(degraded)),
           float(len(handoff)), detail,
           rows=[{"heading": k, "text": str(v)[:300]} for k, v in handoff],
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q53A", what="what is ACTUALLY still open, read off disk",
             fn=q53a, register=register, max_reads=0, est_s=120,
             gates=["Q53A"]),
        dict(id="Q53B", what="THE NUMBER TO QUOTE: an interval over the "
                             "stratified pore-class bracket",
             fn=q53b, register=register, max_reads=0, est_s=180,
             gates=["Q53B"], needs=["Q49C"]),
        dict(id="Q53C", what="P(useful device) over the bracket and the "
                             "fabrication lottery",
             fn=q53c, register=register, max_reads=0, est_s=120,
             gates=["Q53C"], needs=["Q52D"]),
        dict(id="Q53D", what="the final BOM ranked by EVI",
             fn=q53d, register=register, max_reads=0, est_s=120,
             gates=["Q53D"], needs=["Q49E"]),
        dict(id="Q53E", what="the kill criterion and the ONE-PAGE HANDOFF",
             fn=q53e, register=register, max_reads=0, est_s=180,
             gates=["Q53E"], needs=["Q53B", "Q53D"]),
    ]
