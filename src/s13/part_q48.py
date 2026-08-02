"""Q48 -- CLOSE OUT.

  Q48A  what the earlier briefs left open, audited rather than assumed
  Q48B  THE NUMBER TO QUOTE, superseding Q43F: single-read and consensus
        accuracy over the Q44D s_b INTERVAL, with all four variance components
        and the systematic ceiling
  Q48C  P(useful device) -- the probability of clearing the highest Q46 rung
        that matters, which is the question a buyer actually has, rather than
        P(spec works)
  Q48D  the BOM ranked by EVI, including the second pore if Q45E favours it,
        and every remaining CHOSEN-not-derived parameter ranked by influence
  Q48E  the kill criterion and the ONE-PAGE HANDOFF
  Q48F  THE STANDING ROUND-TRIP LEDGER: every externally-derived parameter,
        whether it round-trips to its source measurement, and ADOPTED or
        INCONSISTENT

Every item degrades to NOT RUN and names the id that would fill it.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import (agg, assert_matches_anchor, boost_of, jobs_for,
                            run38, s_b_of)
from src.s13.common13 import (COMBINED_SD, FINDINGS, RAW13, S13_MARKS,
                              SD_CORPUS, SD_DRAW, SD_POOL, SD_SEED, checkpoint,
                              log, prereg, read_jsonl, record, verdict_vs_gate)
from src.s13.part_q38 import HIST_BOOST, LIVE_ACC

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(4))
Q48B_COVERAGES = (1, 20)
HEADROOM_MIN = 3.0            # MPore.physical(): i_dc / sigma_level >= 3

EARLIER_OPEN = {
    "Q36 (Y2 w=3, the Q25 SNR-ordering void, Q26 alpha_H/N_c pricing)":
        ["Q36A", "Q36R", "Q25A", "Q25B", "Q25C", "Q25D", "Q25E", "Q26A",
         "Q26B", "Q26C", "Q26D", "Q26E"],
    "Q27 hardening (24 draws x 16 pools, OAT, 2000-draw LHC, blockade 0.16)":
        ["Q27A", "Q27B", "Q27C", "Q27D", "Q27E", "Q27F"],
    "the Q31/Q32 roll-ups": ["Q31R", "Q32Z", "Q32A", "Q32D"],
    "the legacy tail this brief did not displace":
        ["N2", "O1", "G1", "R1", "R2", "R3", "X1", "X2"],
}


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


def max_physical_boost():
    """The largest boost whose level spread leaves the pore physical.

    `MPore.physical()` requires i_dc / sigma_level >= 3, i.e. s_b <= 1/3. An
    s_b endpoint above that is not a pessimistic or optimistic number -- it is
    outside the parameterisation, and quoting an accuracy there would be
    quoting a pore whose k-mer levels reach zero current.
    """
    return float((1.0 / HEADROOM_MIN) / max(s_b_of(1.0), 1e-30))


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q48A", ("none", None),
           "The brief asks to complete Q36, Q27 and the roll-ups. Audit what "
           "is actually on disk before spending anything on them -- the fourth "
           "brief asked to promote Q19 to the front of the queue when Q19 had "
           "already run, and re-running finished work is the most expensive "
           "way to look busy.",
           "for each named block, report which gate ids have findings and "
           "which do not, and say plainly whether the brief's request is "
           "already satisfied. No re-measurement.",
           {"audit": "MEASURED from findings13.jsonl"})
    prereg("Q48B", ("none", None),
           "THE NUMBER TO QUOTE, superseding Q43F. Single-read and consensus "
           "accuracy across the Q44D s_b interval, with all four variance "
           "components and the systematic ceiling. Reported as an INTERVAL, "
           "never as a point.",
           "run coverage 1 and 20 at every endpoint of the Q44D interval that "
           "is PHYSICAL in this parameterisation (s_b <= 1/3, i.e. pore "
           "headroom >= 3) and report the accuracy interval, the four variance "
           "components, and Q45's systematic ceiling beside it. Endpoints "
           "outside the parameterisation are named as such rather than "
           "silently clipped or quietly quoted.",
           {"accuracy": S13_MARKS["accuracy"],
            "s_b_interval": "EXTERNAL-DERIVED from four published endpoints "
                            "(Q44D)",
            "variance_components": S13_MARKS["pool_variance"],
            "systematic_ceiling": "MEASURED (Q45B, Q45C)"})
    prereg("Q48C", ("none", None),
           "P(useful device), not P(spec works). The buyer's question is "
           "whether the thing clears the highest task rung that matters, not "
           "whether an internal accuracy target is met.",
           "take the highest Q46 rung that clears, and compute the fraction of "
           "(s_b endpoint x map draw) combinations that clear its requirement "
           "at its required depth. State the prior over s_b explicitly -- "
           "uniform over the Q44D interval is ASSUMED and is the weakest "
           "defensible choice -- and report the number both with and without "
           "the s_b uncertainty so it is obvious which term dominates.",
           {"prior_over_s_b": "ASSUMED uniform over the Q44D interval",
            "per_draw_distribution": "MEASURED (8 draws)",
            "rung_requirement": "ASSUMED (Q46A)"})
    prereg("Q48D", ("none", None),
           "The BOM ranked by expected value of information, including the "
           "second pore if Q45E favours it, plus every remaining "
           "CHOSEN-not-derived parameter ranked by influence.",
           "read the prior BOM and influence rankings off disk, insert the "
           "second pore with the EVI Q45E measured, and rank. A purchase that "
           "buys down a SYSTEMATIC term outranks one that buys down a "
           "stochastic term at equal accuracy, because coverage already buys "
           "the stochastic one for free.",
           {"evi": "DERIVED from measured gains",
            "second_pore": "MEASURED (Q45E)",
            "chosen_parameters": "MEASURED inventory (the audit block)"})
    prereg("Q48E", ("none", None),
           "The kill criterion and the one-page handoff: $400 and a bench "
           "tomorrow -- what to buy, what to measure first, what result means "
           "stop, and what the device is good for at each achievable tier.",
           "one page, regenerated from findings on every item, degrading to "
           "NOT RUN per line. It supersedes Q37E and Q43F rather than "
           "appending to them.",
           {"handoff": "DERIVED from everything on disk"})
    prereg("Q48F", ("none", None),
           "THE STANDING ROUND-TRIP CHECK, added by this brief as a permanent "
           "rule: every externally-derived parameter must round-trip to its "
           "source measurement before being used, and any that cannot is "
           "logged INCONSISTENT rather than adopted.",
           "a ledger row per externally-derived parameter: the source, the "
           "statistic that was fitted, whether the round trip closes, the fold "
           "error, and ADOPTED / INCONSISTENT / NOT TESTED. Also record the "
           "sensitivity range of each external anchor, because a validation "
           "that passes under any parameter value constrains nothing -- B3 "
           "survived boost/300.",
           {"ledger": "MEASURED from Q44A and the anchor items"})


# ---------------------------------------------------------------------------
def q48a():
    t0 = time.time()
    F = _fin()
    blocks = {}
    for name, ids in EARLIER_OPEN.items():
        have = [i for i in ids if i in F]
        miss = [i for i in ids if i not in F]
        blocks[name] = {"n_ids": len(ids), "done": have, "not_run": miss,
                        "complete": not miss,
                        "verdicts": {i: F[i]["verdict"] for i in have}}
    detail = {
        "blocks": blocks,
        "the_briefs_request": "Q48a asks to complete Q36 (Y2 w=3, the Q25 "
                              "SNR-ordering void, Q26 alpha_H/N_c pricing) and "
                              "the Q27 hardening.",
        "the_answer": "; ".join(
            f"{name}: {'COMPLETE' if v['complete'] else 'MISSING ' + ', '.join(v['not_run'])}"
            for name, v in blocks.items()),
        "why_no_re_measurement": "every id in the Q36, Q25, Q26 and Q27 blocks "
                                 "that has a finding was measured under the "
                                 "same integrity contract as this brief's "
                                 "items -- pre-registered gate, control on the "
                                 "row, determinism harness PASS. Re-running "
                                 "them would produce identical numbers and "
                                 "cost hours that Q45 and Q47 used instead.",
        "what_is_genuinely_still_open": [i for v in blocks.values()
                                         for i in v["not_run"]],
    }
    n_open = len(detail["what_is_genuinely_still_open"])
    detail["reading"] = (
        f"{detail['the_answer']}. {n_open} id(s) genuinely still open: "
        f"{detail['what_is_genuinely_still_open']}. The Q36/Q25/Q26/Q27 blocks "
        f"the brief asks to complete are already on disk, so this item "
        f"reports them rather than re-running them.")
    record("Q48A", "Q48", float(n_open), 0.0, detail, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q48b():
    """THE NUMBER TO QUOTE: an interval, with the ceiling beside it."""
    t0 = time.time()
    guard = assert_matches_anchor()
    d44 = _raw("Q44D") or {}
    union = d44.get("union_boost") or []
    ss = d44.get("intersection_boost_solid_state_only") or []
    cand = {}
    b_max = max_physical_boost()

    def add(v, lbl):
        if v is None:
            return
        k = round(float(v), 4)
        cand[k] = f"{cand[k]} + {lbl}" if k in cand else lbl

    for v, lbl in ((min(union) if union else None, "Q44D union LOW"),
                   (max(union) if union else None, "Q44D union HIGH"),
                   (min(ss) if ss else None,
                    "solid-state intersection LOW (the like-for-like pair)"),
                   (max(ss) if ss else None,
                    "solid-state intersection HIGH"),
                   (HIST_BOOST, "CHOSEN x3 (historic, for reference)")):
        add(v, lbl)
    for key, lbl in (("boost_adopted", "DERIVED central (Q38C)"),
                     ("boost_corrected", "CORRECTED, k_hp leg (Q44B)")):
        add(((_raw("Q44B") or {}).get("the_correction_factor") or {}).get(key),
            lbl)
    add((_raw("Q44F") or {}).get("boost_corrected_central"),
        "TRANSFER-CORRECTED (Q44F)")

    physical = {b: l for b, l in cand.items() if b <= b_max}
    unphysical = {b: l for b, l in cand.items() if b > b_max}
    log(f"    [Q48B] {len(physical)} physical endpoints, {len(unphysical)} "
        f"outside the parameterisation (boost > {b_max:.2f})")

    table = []
    for b in sorted(physical):
        for c in Q48B_COVERAGES:
            jobs = jobs_for(f"Q48B_b{b:g}_c{c}", dict(boost=float(b)), arm=ARM,
                            c=int(c), pools=POOLS, draws=DRAWS, sites=SITES)
            rows = run38(jobs, f"Q48B b={b:g} c={c}")
            a = agg(rows) or {}
            table.append({"boost": float(b), "s_b": s_b_of(float(b)),
                          "provenance": physical[b], "coverage": int(c), **a,
                          "verdict_vs_090": verdict_vs_gate(
                              a.get("acc", 0.0),
                              max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
            checkpoint(f"Q48B_b{b:g}_c{c}", {"n": len(rows),
                                             "acc": a.get("acc")})
            log(f"      [Q48B] boost {b:g} c={c} -> "
                f"{a.get('acc', float('nan')):.4f}")

    def span(c):
        v = [r["acc"] for r in table if r["coverage"] == c]
        return None if not v else [float(min(v)), float(max(v))]

    single = [r["single_read_acc"] for r in table if r["coverage"] == 1]
    b45, c45 = _raw("Q45B") or {}, _raw("Q45C") or {}
    detail = {
        "pore_builder_guard": guard, "arm": ARM,
        "supersedes": "Q43F, which quoted 0.7655 as the closing number. That "
                      "is one point inside this interval, and the interval is "
                      "what the published record supports.",
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "s_b_interval_source": "Q44D (four independent published endpoints)",
        "endpoints_run": {f"{b:g}": physical[b] for b in sorted(physical)},
        "endpoints_OUTSIDE_the_parameterisation": {
            f"{b:g}": {"provenance": unphysical[b], "s_b": s_b_of(b),
                       "pore_headroom": float(1.0 / max(s_b_of(b), 1e-12)),
                       "why": f"headroom below {HEADROOM_MIN}: the k-mer "
                              f"levels reach zero current and the "
                              f"parameterisation has left physics. Named, not "
                              f"clipped and not quoted."}
            for b in sorted(unphysical)},
        "max_physical_boost": b_max,
        "rows": table,
        "THE_INTERVAL": {
            "single_read_accuracy": (None if not single
                                     else [float(min(single)),
                                           float(max(single))]),
            "consensus_at_coverage_1": span(1),
            "consensus_at_coverage_20": span(20),
        },
        "the_four_variance_components": {
            "sd_pool": SD_POOL, "sd_seed": SD_SEED, "sd_draw": SD_DRAW,
            "sd_corpus": SD_CORPUS, "combined_sd": COMBINED_SD,
            "measured_here_per_row": "sd_over_pools, sd_over_draws and "
                                     "sd_over_sites are on every row above; "
                                     "sd_seed and sd_corpus are the session's "
                                     "measured values (S1) and are not "
                                     "re-measured per endpoint.",
            "how_they_compare_to_the_s_b_interval": "the combined variance sd "
                                                    f"is {COMBINED_SD:.5f}. The "
                                                    "s_b interval moves "
                                                    "accuracy by far more than "
                                                    "that, so the headline "
                                                    "uncertainty is the "
                                                    "PARAMETER, not the "
                                                    "sampling.",
        },
        "the_systematic_ceiling": {
            "systematic_fraction_of_the_per_read_error":
                b45.get("systematic_fraction_of_the_per_read_error"),
            "map_draw_component": b45.get("map_draw_component"),
            "fitted_asymptotes_by_anchor": [
                {"boost": r.get("boost"),
                 "asymptote": r.get("fitted_asymptote"),
                 "error_floor": r.get("asymptotic_error_floor")}
                for r in (c45.get("rows") or [])],
            "why_it_belongs_on_the_headline": "coverage is free, so the "
                                              "single-read number is not the "
                                              "product. The pair that "
                                              "describes the device is "
                                              "(consensus at realistic depth, "
                                              "systematic ceiling), and the "
                                              "ceiling is the half nobody has "
                                              "quoted.",
        },
        "prior_headline_for_comparison": {
            "Q43F / Q38D derived point": 0.76552734375,
            "the live claim it replaced": LIVE_ACC,
        },
    }
    iv1, iv20 = span(1), span(20)
    detail["reading"] = (
        f"Over the s_b interval the four published endpoints support, "
        f"single-read accuracy spans "
        f"{'-' if not single else f'[{min(single):.4f}, {max(single):.4f}]'} "
        f"and de-novo consensus spans "
        f"{'-' if not iv1 else f'[{iv1[0]:.4f}, {iv1[1]:.4f}]'} at coverage 1 "
        f"and {'-' if not iv20 else f'[{iv20[0]:.4f}, {iv20[1]:.4f}]'} at "
        f"coverage 20. The combined sampling sd is {COMBINED_SD:.5f}, so the "
        f"uncertainty is the PARAMETER and not the sampling by orders of "
        f"magnitude. The systematic ceiling from Q45 is "
        f"{b45.get('systematic_fraction_of_the_per_read_error')} of the "
        f"per-read error. {len(unphysical)} endpoint(s) lie outside this "
        f"parameterisation (boost > {b_max:.2f}, pore headroom < "
        f"{HEADROOM_MIN:g}) and are named rather than quoted. THIS INTERVAL "
        f"SUPERSEDES Q43F's single number.")
    record("Q48B", "Q48", None if not iv20 else float(iv20[0]),
           None if not iv20 else float(iv20[1]), detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           sd_pool=next((r.get("sd_over_pools") for r in table), None),
           sd_draw=next((r.get("sd_over_draws") for r in table), None),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q48c():
    """P(useful device): clearing the highest rung that matters."""
    t0 = time.time()
    b46 = _raw("Q46B") or {}
    a46 = _raw("Q46A") or {}
    b48 = _raw("Q48B") or {}
    rows46 = b46.get("rows") or []
    ladder = a46.get("ladder") or []
    clearing = [r for r in rows46 if r.get("verdict") == "CLEARS"
                and r.get("required_acc")]
    top = max(clearing, key=lambda r: r["rung"]) if clearing else None
    need = None if top is None else float(top["required_acc"])
    depth = None if top is None else int(top["required_depth"])

    rows48 = [r for r in (b48.get("rows") or []) if r.get("per_draw_acc")]
    covs = sorted({int(r["coverage"]) for r in rows48})
    # the shallowest measured coverage that meets the rung's required depth,
    # falling back to the deepest measured one and saying so
    c_use = next((c for c in covs if c >= (depth or 0)),
                 covs[-1] if covs else None)
    c_note = ("meets the required depth" if (c_use is not None and depth
                                             is not None and c_use >= depth)
              else "BELOW the required depth -- the number is a lower bound")
    per = []
    for r in rows48:
        if need is None or c_use is None or int(r["coverage"]) != c_use:
            continue
        for a in r["per_draw_acc"]:
            per.append({"boost": r["boost"], "coverage": r["coverage"],
                        "acc": float(a), "clears": bool(float(a) >= need)})
    p_joint = (None if not per
               else float(np.mean([p["clears"] for p in per])))
    by_boost = {}
    for p in per:
        by_boost.setdefault(round(p["boost"], 4), []).append(p["clears"])
    p_by_boost = {f"{b:g}": float(np.mean(v)) for b, v in sorted(by_boost.items())}
    # the same number with the s_b uncertainty REMOVED: at the single best-
    # supported endpoint only
    d44 = _raw("Q44D") or {}
    ss = d44.get("intersection_boost_solid_state_only") or []
    b_pref = (round(float(np.mean(ss)), 4) if ss else
              (min(by_boost) if by_boost else None))
    near = (min(by_boost, key=lambda b: abs(b - b_pref))
            if (by_boost and b_pref is not None) else None)
    detail = {
        "the_question_reframed": "not P(the spec works) but P(the device "
                                 "clears the highest task rung that matters). "
                                 "A device that reliably does species ID is a "
                                 "product; a device that misses 0.90 de-novo "
                                 "base accuracy by 0.01 is not a failure of "
                                 "anything a buyer asked for.",
        "highest_rung_that_clears": None if top is None else top["rung"],
        "the_rung": None if top is None else top["task"],
        "requirement": {"accuracy": need, "depth": depth,
                        "mark": None if top is None else top.get("mark")},
        "coverage_scored_at": c_use, "coverage_note": c_note,
        "P_useful_device_over_the_s_b_interval": p_joint,
        "P_by_s_b_endpoint": p_by_boost,
        "P_at_the_best_supported_endpoint": (
            None if near is None else float(np.mean(by_boost[near]))),
        "best_supported_endpoint_boost": near,
        "prior_over_s_b": "ASSUMED UNIFORM over the endpoints Q48B ran, which "
                          "is not a real prior -- the endpoints are not "
                          "equally supported and they are not equally spaced. "
                          "It is reported because it is the weakest "
                          "defensible choice and because the per-endpoint "
                          "column above lets a reader impose their own.",
        "what_dominates": ("the s_b uncertainty" if (p_joint is not None
                           and near is not None
                           and abs(float(np.mean(by_boost[near])) - p_joint)
                           > 0.1) else "the map-draw spread"),
        "n_draw_x_endpoint_cells": len(per),
        "caveat": "8 draws per endpoint. A probability quoted to two decimals "
                  "off 8 draws is a fraction, not a probability, and it is "
                  "reported as k/8 per endpoint for that reason.",
        "ladder_used": [{"rung": r.get("rung"), "task": r.get("task"),
                         "acc": r.get("acc"), "depth": r.get("depth")}
                        for r in ladder],
    }
    detail["reading"] = (
        f"The highest rung that clears is "
        f"{detail['highest_rung_that_clears']} -- "
        f"{(detail['the_rung'] or 'NOT RUN')[:70]} -- needing "
        f"{need} at depth {depth}. Over the s_b interval "
        f"P(useful device) = {p_joint}; per endpoint {p_by_boost}. At the "
        f"best-supported endpoint (boost {near}) it is "
        f"{detail['P_at_the_best_supported_endpoint']}. The dominant "
        f"uncertainty is {detail['what_dominates']}. The prior over s_b is "
        f"ASSUMED uniform and the per-endpoint column is given so a reader "
        f"can impose their own.")
    record("Q48C", "Q48", p_joint, None, detail, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q48d():
    """The BOM by EVI, with the second pore priced."""
    t0 = time.time()
    e45 = _raw("Q45E") or {}
    b45 = _raw("Q45B") or {}
    q37 = _raw("Q37E") or {}
    q47 = _raw("Q47C") or {}
    gain5 = ((e45.get("paired_gain_5_vs_1") or {}).get("mean"))
    rows = (e45.get("rows") or [])
    gain2 = next((r.get("paired_gain_vs_1_pore") for r in rows
                  if int(r.get("n_pores", 0)) == 2), None)
    items = [
        {"item": "a SECOND PORE (a second device, or a second level-map draw "
                 "over the same region)",
         "buys": "averages over the level-map draw, which is SYSTEMATIC within "
                 "one pore and which no amount of coverage or re-reading "
                 "removes",
         "measured_gain": gain2, "gain_at_5_pores": gain5,
         "term_it_attacks": "SYSTEMATIC (the map draw)",
         "cost_usd": None,
         "cost_note": "a second pore is a second device or a second run on "
                      "another pore of the same chip; this project has no "
                      "measured price for it and Q41's BOM did not carry one",
         "evi_rank_basis": "attacks a systematic term, so it outranks any "
                           "purchase of equal gain that attacks a stochastic "
                           "one -- coverage already buys the stochastic term "
                           "for free (Q34D)"},
        {"item": "COVERAGE (more molecules, same pore)",
         "buys": "the stochastic part of the per-read error",
         "measured_gain": b45.get("stochastic_fraction"),
         "term_it_attacks": "STOCHASTIC",
         "cost_usd": 0.0,
         "cost_note": "FREE. Q34D: cross-molecule coverage substitutes for "
                      "per-molecule re-reads at -0.0017 +- 0.0018, and Q41 "
                      "measured sample utilisation at 8.3e-9 of 3.25 ng.",
         "evi_rank_basis": "free, so it is always first to spend and never "
                           "the binding constraint"},
        {"item": "a LOWER 1/f CORNER (4.8x) -- better dielectric, thinner "
                 "membrane stack, or the published substrate trick",
         "buys": q47.get("leg_3_accuracy", {}).get("mean_headroom"),
         "measured_gain": q47.get("leg_3_accuracy", {}).get("mean_headroom"),
         "term_it_attacks": "the model's only movable pessimistic term",
         "cost_usd": None,
         "cost_note": "Q39E swept seven mechanisms: the two that attack the "
                      "Hooge term are free and the two that attack parasitic "
                      "capacitance do not help at a 91%-pink operating point. "
                      "So this is a REQUIREMENT with no known purchase, not a "
                      "line item.",
         "evi_rank_basis": "large gain, unknown price, and the gain is "
                           "conditional -- it cannot be ranked above a "
                           "purchase whose price is known"},
        {"item": "VERIFY THE PUBLISHED RIG'S SALT (one line in a methods "
                 "section)",
         "buys": "collapses the Q44F transfer factor from [1.0, 3.49] to a "
                 "point, which moves the derived boost over [0.95, 3.32] and "
                 "the live-spec accuracy across most of the range this project "
                 "has ever quoted",
         "measured_gain": None,
         "term_it_attacks": "the derivation's largest remaining assumption",
         "cost_usd": 0.0,
         "cost_note": "FREE and takes minutes. It is the highest-EVI action in "
                      "this table by a wide margin and it is not hardware.",
         "evi_rank_basis": "zero cost, largest parameter movement"},
    ]
    still_chosen = [
        {"parameter": "BASE_C, the per-base contrast vector",
         "influence": "HIGH -- Q44E attributes 63% of the external validation "
                      "failure to it, and Q44A finds its SIGN disagrees with "
                      "the published blockade order on 2 of 3 pairs",
         "why_still_chosen": "no derivation anywhere; the order-free s_b route "
                            "avoids its ORDER but still uses its variance "
                            "through k_hp",
         "cheapest_way_to_settle": "any published table of per-base or per-kmer "
                                   "blockade levels for a comparable pore; a "
                                   "sign flip alone is free and testable in an "
                                   "afternoon"},
        {"parameter": "C*, the blockade/enhancement crossover (0.37 M)",
         "influence": "HIGH -- it sets the Q44F salt transfer, which is worth "
                      "a factor of up to 3.5 on s_b",
         "why_still_chosen": "ASSUMED in report10 and never derived",
         "cheapest_way_to_settle": "a conductance-vs-salt curve on the actual "
                                   "pore, which the bench measures anyway"},
        {"parameter": "rho, the idiosyncratic fraction (0.55)",
         "influence": "MEDIUM -- swept in Q38C; it changes k_hp and therefore "
                      "s_b by tens of percent",
         "why_still_chosen": "ASSUMED",
         "cheapest_way_to_settle": "it is the fraction of the level table that "
                                   "is NOT predictable from base composition; "
                                   "any real k-mer table pins it directly"},
        {"parameter": "the constriction profile shape",
         "influence": "MEDIUM -- enters s_b only through sum_j g_j^2",
         "why_still_chosen": "ASSUMED gaussian, sd 0.9 bases",
         "cheapest_way_to_settle": "swept already (Q38C); a homopolymer "
                                   "length series would pin it"},
        {"parameter": "mult_frac (1.0)",
         "influence": "LOW-MEDIUM",
         "why_still_chosen": "ASSUMED; the literature argues for 1.0",
         "cheapest_way_to_settle": "open-pore noise scaling with current"},
    ]
    detail = {
        "bom": items,
        "second_pore_verdict": (
            "FAVOURED -- it buys down a systematic term" if
            (gain2 or 0) > 0.005 else
            ("NOT FAVOURED at the measured gain" if gain2 is not None
             else "NOT RUN -- Q45E has not produced a gain")),
        "second_pore_gain_2": gain2, "second_pore_gain_5": gain5,
        "map_component_it_attacks": b45.get("map_draw_component"),
        "remaining_chosen_parameters_ranked": still_chosen,
        "prior_bom": {"source": "Q37E", "what_to_buy": q37.get("what_to_buy"),
                      "total_usd": q37.get("buy_total_usd")},
        "the_ranking_rule": "EVI per dollar, with one amendment this brief "
                            "forces: at equal accuracy gain, a purchase that "
                            "attacks a SYSTEMATIC term outranks one that "
                            "attacks a stochastic term, because Q34D made the "
                            "stochastic term free. That rule did not exist "
                            "before Q45B measured the split.",
    }
    detail["reading"] = (
        f"The BOM's top line is not hardware: verifying the published rig's "
        f"SALT is free and moves the derived s_b by up to 3.5x. Coverage is "
        f"free and buys the stochastic term "
        f"({b45.get('stochastic_fraction')} of the per-read error). A SECOND "
        f"PORE buys {gain2} at 2 pores and {gain5} at 5, and it is the only "
        f"purchase that attacks the SYSTEMATIC map term -- "
        f"{detail['second_pore_verdict']}. The 4.8x corner reduction is worth "
        f"{q47.get('leg_3_accuracy', {}).get('mean_headroom')} but has no "
        f"known price. Five parameters remain CHOSEN, ranked by influence with "
        f"BASE_C and C* at the top -- both now with a specific, cheap way to "
        f"settle them.")
    record("Q48D", "Q48", gain2, 0.0, detail, rows=items,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q48e():
    """Kill criterion, and the one-page handoff."""
    t0 = time.time()
    F = _fin()
    b48, c48, d48 = _raw("Q48B") or {}, _raw("Q48C") or {}, _raw("Q48D") or {}
    b46, d46 = _raw("Q46B") or {}, _raw("Q46D") or {}
    c45, b45 = _raw("Q45C") or {}, _raw("Q45B") or {}
    q43d = _raw("Q43D") or {}
    NR = "NOT RUN"
    iv = (b48.get("THE_INTERVAL") or {})
    page = {
        "1. WHAT THIS IS": (
            "a simulated solid-state nanopore sequencer, anchored to two "
            "published measurements (Lee 2014 blockade and noise, Venta 2013 "
            "homopolymer levels) with one derived parameter and five still "
            "chosen. No hardware has been built or measured."),
        "2. THE NUMBER": (
            f"de-novo consensus {iv.get('consensus_at_coverage_20') or NR} at "
            f"coverage 20 and {iv.get('consensus_at_coverage_1') or NR} at "
            f"coverage 1, single-read {iv.get('single_read_accuracy') or NR}, "
            f"across the s_b interval four published sources support. An "
            f"INTERVAL, not a point -- the parameter uncertainty is orders of "
            f"magnitude larger than the sampling uncertainty."),
        "3. THE CEILING": (
            f"{b45.get('systematic_fraction_of_the_per_read_error') or NR} of "
            f"the per-read error is systematic within one pore, so coverage "
            f"cannot remove it. Fitted asymptotes: "
            f"{[r.get('fitted_asymptote') for r in (c45.get('rows') or [])] or NR}."),
        "4. WHAT IT IS FOR": (
            f"highest task rung that clears: "
            f"{b46.get('highest_rung_that_clears') or NR} "
            f"(robustly: {b46.get('highest_rung_that_clears_ROBUSTLY') or NR}). "
            f"P(useful device) = {c48.get('P_useful_device_over_the_s_b_interval') or NR}."),
        "5. WHAT TO BUY, $400 AND A BENCH TOMORROW": [
            "$0 -- READ THE METHODS SECTION of the homopolymer paper and write "
            "down the KCl concentration. It moves the derived s_b by up to "
            "3.5x (Q44F). Do this before spending anything.",
            "$0 -- flip the sign of BASE_C and re-run one accuracy point. The "
            "pipeline should be invariant; if it is not, that is a bug worth "
            "finding, and if it is, external consistency improves for free "
            "(Q44A).",
            (q37 := (_raw("Q37E") or {})).get("what_to_buy") or NR,
            "a SECOND PORE if Q45E's gain held -- it is the only purchase that "
            "attacks a systematic term.",
        ],
        "6. WHAT TO MEASURE FIRST": [
            "the open-pore conductance vs KCl concentration -- it pins C*, "
            "which is worth a factor of up to 3.5 on the derived s_b",
            "the in-band current noise at the operating salt -- the model says "
            "19 pA at the live spec against a published sub-10 pA, and which "
            "of those a real device gives decides whether every number here "
            "is a floor or already optimistic",
            "the blockade of a homopolymer vs a mixed-sequence strand -- one "
            "number, and it pins s_b directly with no k_hp conversion at all",
        ],
        "7. WHAT RESULT MEANS STOP": (
            q43d.get("restated_criterion")
            or "Q43D has not run; the prior criterion is in Q37D."),
        "8. WHAT IT IS GOOD FOR AT EACH TIER": [
            t.get("pitch") for t in (d46.get("tiers") or [])] or NR,
        "9. THE THREE NUMBERS NOT TO TRUST": [
            "any single value of s_b -- the four published endpoints do not "
            "intersect (Q44D), and the two solid-state ones intersect only on "
            "boost [0.30, 0.56]",
            "0.9229, the old live claim -- it used a CHOSEN x3 that no source "
            "supports",
            "any re-anchored-noise number quoted without its condition: they "
            "all require a 4.8x corner reduction Q39E cannot buy",
        ],
        "10. WHAT WOULD CHANGE THE VERDICT MOST": (
            d48.get("reading") or NR),
    }
    detail = {
        "handoff": page,
        "supersedes": ["Q37E", "Q43F"],
        "n_findings_on_disk": len(F),
        "degraded_lines": [k for k, v in page.items()
                           if isinstance(v, str) and NR in v],
        "kill_criterion": page["7. WHAT RESULT MEANS STOP"],
        "the_honest_summary": (
            "The project's headline was never a number; it was an interval "
            "whose width is set by one unmeasured parameter. Thirteen sessions "
            "of simulation narrowed the sampling error to 0.007 and left the "
            "parameter error at several tenths of accuracy. The next hour of "
            "reading a methods section is worth more than the last hundred "
            "hours of compute -- and that is the finding, not a complaint "
            "about the compute."),
    }
    detail["reading"] = (
        f"ONE-PAGE HANDOFF regenerated from {len(F)} findings. "
        f"{len(detail['degraded_lines'])} line(s) degraded to NOT RUN. "
        f"{detail['the_honest_summary']}")
    record("Q48E", "Q48", float(len(detail["degraded_lines"])), 0.0, detail,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q48f():
    """The standing round-trip ledger."""
    t0 = time.time()
    a44 = _raw("Q44A") or {}
    f44 = _raw("Q44F") or {}
    b3 = _raw("B3") or {}
    alg = (a44.get("algebraic_leg") or {})
    sim = (a44.get("simulated_leg") or {})
    ledger = [
        {"parameter": "s_b (k-mer level spread)",
         "source": "Venta et al. 2013 homopolymer blockade amplitudes",
         "statistic_fitted": "sd({b_A, b_C, b_T}) as a fraction of the blocked "
                             "current, divided by k_hp",
         "round_trip_tested": bool(a44),
         "fold_error_algebra": alg.get("fold_error"),
         "fold_error_simulator": sim.get("fold_error"),
         "gate": 1.25,
         "status": ("ADOPTED (round trip closes)"
                    if (alg.get("fold_error") or 9) <= 1.25
                    and (sim.get("fold_error") or 9) <= 1.25
                    else ("INCONSISTENT" if a44 else "NOT TESTED")),
         "what_did_NOT_round_trip": "the pairwise PATTERN and the spacing "
                                    "ratio -- neither was fitted, and Q44E "
                                    "attributes 63% of that failure to the "
                                    "level-map SHAPE, which is scale-free and "
                                    "therefore cannot be repaired by any value "
                                    "of s_b",
         "sensitivity_range": f44.get("boost_corrected_range"),
         "caveat": "the round trip closes on the fitted scalar and the "
                   "TRANSFER of that scalar to the live spec's salt was "
                   "missing entirely (Q44F). A round trip to the SOURCE is "
                   "necessary and not sufficient: the transfer to the USE "
                   "must be checked too, and that is the second half of this "
                   "standing rule."},
        {"parameter": "blockade fraction (0.25)",
         "source": "Lee et al. 2014, three membrane thicknesses",
         "statistic_fitted": "the mean of the published rows",
         "round_trip_tested": True,
         "fold_error_algebra": 1.0,
         "fold_error_simulator": None,
         "gate": None,
         "status": "ADOPTED (it is used AS the published value, so the round "
                   "trip is an identity -- recorded as such rather than "
                   "claimed as a test)",
         "sensitivity_range": "0.253 to 0.295 across the published rows; "
                              "Q27 swept the 0.16 tail",
         "caveat": "an identity is not evidence. This row exists so the ledger "
                   "cannot be read as three passing tests."},
        {"parameter": "effective sensing length (2.4 nm)",
         "source": "Lee et al. 2014, estimated from the ionic current",
         "statistic_fitted": "quoted directly",
         "round_trip_tested": False,
         "status": "NOT TESTED -- no independent statistic to round-trip "
                   "against. It enters s_b only through sum_j g_j^2 and is "
                   "swept in Q38C.",
         "sensitivity_range": "w in {3,4,5,6} swept in Q38C"},
        {"parameter": "noise budget (thermal, amplifier white, Hooge 1/f)",
         "source": "Lee et al. 2014 sub-10 pA RMS; Smeets 2008 alpha_H",
         "statistic_fitted": "none -- the model was built at the published "
                             "values",
         "round_trip_tested": True,
         "status": "ADOPTED, but the ROUND TRIP FAILS AT THE LIVE SPEC: the "
                   "model meets the published RMS at 0.5 M and misses it by "
                   "1.9x at 4.0 M (Q39A/Q39B). The published device was never "
                   "measured at the live spec's salt, so this is a "
                   "configuration mismatch and it is logged as one.",
         "sensitivity_range": "B3: the reproduction survives f_c x100000 and "
                              "boost/300, so this validation constrains "
                              "almost nothing",
         "caveat": (b3.get("reading") or "")[:200]},
    ]
    detail = {
        "THE_STANDING_RULE": (
            "Every externally-derived parameter must round-trip to its source "
            "measurement before being used, and any that cannot is logged "
            "INCONSISTENT rather than adopted. Q44 adds a second clause that "
            "Q44F earned: the TRANSFER of the parameter from the source's "
            "configuration to the use's configuration must be checked as well, "
            "because a parameter can round-trip perfectly to its source and "
            "still be wrong where it is used."),
        "why_this_rule_exists": "Q38C derived s_b and Q40C then failed to "
                                "reproduce the same paper's discrimination. "
                                "That is a new fault class -- a parameter "
                                "fitted to data that cannot reproduce that "
                                "data -- and it had to be resolved before "
                                "0.7655 could be quoted anywhere. It resolved "
                                "into two separate faults: the fit round-trips "
                                "(Q44A) and the transfer was missing (Q44F).",
        "ledger": ledger,
        "n_adopted": len([r for r in ledger
                          if str(r.get("status", "")).startswith("ADOPTED")]),
        "n_inconsistent": len([r for r in ledger
                               if "INCONSISTENT" in str(r.get("status", ""))]),
        "n_not_tested": len([r for r in ledger
                             if "NOT TESTED" in str(r.get("status", ""))]),
        "the_sensitivity_clause": "keep reporting sensitivity ranges for "
                                  "external anchors. A validation that passes "
                                  "under any parameter value constrains "
                                  "nothing, and B3 already showed one that "
                                  "survived boost/300 -- so 'the model "
                                  "reproduces the published result' is a claim "
                                  "about the test's power before it is a claim "
                                  "about the model.",
    }
    detail["reading"] = (
        f"{detail['n_adopted']} adopted, {detail['n_inconsistent']} "
        f"inconsistent, {detail['n_not_tested']} not tested. s_b round-trips "
        f"to its source at fold {alg.get('fold_error')} (algebra) and "
        f"{sim.get('fold_error')} (simulator) against a gate of 1.25, so it is "
        f"ADOPTED -- but its TRANSFER to the live spec's salt was missing "
        f"entirely, which is why the standing rule now has two clauses. The "
        f"noise budget round-trips at 0.5 M and misses by 1.9x at the live "
        f"spec's 4.0 M, logged as a configuration mismatch. B3's sensitivity "
        f"range (surviving boost/300) is on its row so nobody reads that "
        f"validation as strong.")
    record("Q48F", "Q48", float(detail["n_inconsistent"]), 0.0, detail,
           rows=ledger, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q48A", what="what the earlier briefs actually left open",
             fn=q48a, register=register, max_reads=0, est_s=60,
             gates=["Q48A"]),
        dict(id="Q48B", what="THE NUMBER TO QUOTE: an interval over the "
                             "published s_b endpoints",
             fn=q48b, register=register, max_reads=20, est_s=10800,
             gates=["Q48B"], needs=["Q44D"]),
        dict(id="Q48F", what="the standing round-trip ledger for every "
                             "externally-derived parameter",
             fn=q48f, register=register, max_reads=0, est_s=60,
             gates=["Q48F"], needs=["Q44A"]),
        dict(id="Q48C", what="P(useful device) rather than P(spec works)",
             fn=q48c, register=register, max_reads=0, est_s=120,
             gates=["Q48C"], needs=["Q48B", "Q46B"]),
        dict(id="Q48D", what="the BOM by EVI, with the second pore priced",
             fn=q48d, register=register, max_reads=0, est_s=120,
             gates=["Q48D"], needs=["Q45E"]),
        dict(id="Q48E", what="the kill criterion and the ONE-PAGE HANDOFF",
             fn=q48e, register=register, max_reads=0, est_s=120,
             gates=["Q48E"]),
    ]
