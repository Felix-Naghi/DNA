"""Q43 -- CLOSE OUT AND HAND OFF.

  Q43A  the close-out ledger for Q36 (Y2's w=3 probe, Q25's SNR-ordering void,
        Q26's alpha_H/N_c pricing) and Q27 (the N=5 hardening). Reads their
        findings; does NOT re-run them, for the reason part_q36 already wrote
        down -- re-implementing queued work under new ids gives two answers to
        one question.
  Q43B  the cheapest configuration clearing 0.90, priced in sample and time,
        and P(spec works) as an INTERVAL from the draw distribution at the
        re-anchored noise (Q39C) and the derived s_b (Q38D).
  Q43C  the final BOM ranked by EVI, with every remaining CHOSEN-not-derived
        parameter listed as an external-check candidate, sorted by influence.
  Q43D  the kill criterion, UPDATED. Q37D already wrote one; Q38 changed the
        number it is stated in, so this restates it and says what moved.
  Q43E  the one-page handoff, UPDATED for the same reason.

WHAT CHANGED SINCE Q37, and it is the whole reason this block is not a copy:

  * s_b is no longer CHOSEN. Q38 derives it from published homopolymer levels
    at a boost-equivalent near 1.0 against the historic 3.0, and the derived
    INTERVAL straddles Q37D's own kill threshold. A kill criterion whose
    trigger the project's best current estimate might already have crossed has
    to be restated, loudly.
  * Q40 found a scale-free failure -- the model's per-base contrast vector does
    not reproduce the published spacing of three homopolymer levels, and no
    value of s_b, sensing length or blockade can fix it, because the ratio is
    invariant to all three. That is a defect no internal check could see and it
    belongs at the top of the handoff.
  * Q39 found the "model is pessimistic" correction to be a configuration
    mismatch rather than headroom, so nothing is recovered there.
  * Q41 reprices the device in sample and time and finds SAMPLE, not
    throughput, is the binding cost.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.common13 import (FINDINGS, RAW13, S13_MARKS, log, prereg,
                              read_jsonl, record, wilson)

Q36_IDS = ("Q36A", "Q36R")
Q27_IDS = ("Q27A", "Q27B", "Q27C", "Q27D", "Q27E", "Q27F")
Q25_IDS = ("Q25A", "Q25B", "Q25C", "Q25D", "Q25E")
Q26_IDS = ("Q26A", "Q26B", "Q26C", "Q26D", "Q26E")
GATE = 0.90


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


def _block(F, ids):
    have = [i for i in ids if i in F]
    return {"ids": list(ids), "done": have,
            "missing": [i for i in ids if i not in F],
            "verdicts": {i: F[i].get("verdict") for i in have},
            "state": ("CLOSED" if len(have) == len(ids)
                      else ("PARTIAL" if have else "NOT RUN"))}


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q43A", ("none", None),
           "The third and fourth briefs' open items (Q25, Q26, Q27, Q36) were "
           "queued rather than audited. The prediction is that most have now "
           "run and that the residue is small and nameable.",
           "one row per block -- Q36, Q27, Q25, Q26 -- with the ids done, the "
           "ids missing, the verdicts, and what each missing part would "
           "decide. DELIVERABLE: the close-out ledger. metric = the fraction "
           "of tracked ids present; control = the fraction present when the "
           "fifth brief arrived. No gate. NO `needs`, deliberately: a roll-up "
           "that defers on its subjects cannot report that its subjects did "
           "not run.", S13_MARKS,
           note="A LEDGER. It reads findings13.jsonl and re-runs nothing.")
    prereg("Q43B", ("none", None),
           "The cheapest configuration clearing 0.90 should now be statable in "
           "sample and time, and P(spec works) should be an interval rather "
           "than a point. The prediction is that at the DERIVED s_b the "
           "probability collapses relative to the chosen-x3 figure, because "
           "Q38 moves s_b down by about a factor of three.",
           "the cheapest configuration clearing 0.90 with its coverage, its "
           "sample mass and its wall-clock; and P(spec works) as a Wilson "
           "interval on the fraction of DRAWS clearing 0.90, computed "
           "separately at the chosen x3, at the derived s_b (Q38D) and at the "
           "re-anchored corner (Q39C). DELIVERABLE: three intervals, each "
           "labelled with the parameter setting it belongs to, and no single "
           "headline number. metric = P(spec works) at the derived s_b; "
           "control = the same at the chosen x3. No gate.", S13_MARKS,
           note="BLIND on the intervals. It degrades cell by cell to NOT RUN.")
    prereg("Q43C", ("none", None),
           "The BOM should now be short, because Q34D struck the exotic items "
           "and Q39E found no purchase that attacks the binding noise term. "
           "The prediction is that the highest-EVI remaining action is not a "
           "purchase at all but an EXTERNAL CHECK -- reading two more "
           "published numbers.",
           "the BOM ranked by expected value of information, and every "
           "remaining CHOSEN-not-derived-or-cited parameter listed as an "
           "external-check candidate sorted by Z2's influence ranking. "
           "DELIVERABLE: both tables, with the mark on every row. metric = the "
           "number of remaining CHOSEN parameters with above-noise influence; "
           "control = the number at the start of the session. No gate.",
           S13_MARKS, note="BLIND.")
    prereg("Q43D", ("none", None),
           "Q37D's kill criterion is stated in s_b, and Q38 has just replaced "
           "s_b with a derived interval. The prediction is that the derived "
           "interval STRADDLES the kill threshold -- i.e. the project's own "
           "best current estimate of its most load-bearing parameter may "
           "already have crossed the line it wrote for itself.",
           "restate the kill criterion against the derived s_b interval, say "
           "explicitly whether the interval straddles it, and give the "
           "cheapest and fastest bench route to the measurement that settles "
           "it. DELIVERABLE: the criterion, the straddle verdict, the route. "
           "metric = the fraction of the derived s_b interval that lies below "
           "the kill threshold; control = 0. No gate.", S13_MARKS,
           note="BLIND on the straddle fraction. Q37D is the prior and is "
                "cited rather than overwritten.")
    prereg("Q43E", ("none", None),
           "Someone should be able to pick this up tomorrow with $400 and a "
           "bench. The prediction is that the first measurement they should "
           "make is no longer the one Q37E named, because Q40 found a "
           "scale-free failure that costs nothing to check and would "
           "invalidate the level model outright.",
           "the one-page handoff: what to buy, what to measure FIRST, what "
           "result means stop, and what the device is good for at each "
           "achievable accuracy -- in sample-and-time terms. DELIVERABLE: the "
           "page, with every number carrying its mark and every gap marked NOT "
           "RUN. metric = the number of $0 external checks ranked above the "
           "first purchase; control = 0. No gate.", S13_MARKS,
           note="BLIND. Q37E is the prior; this states what changed and why.")
    prereg("Q43F", ("none", None),
           "Q43B and Q43E are readers and ran BEFORE Q38D and Q39F existed, so "
           "they rendered the closing numbers as NOT RUN. The prediction is "
           "that restating them from every source that now exists changes the "
           "headline materially -- specifically that the accuracy to quote is "
           "the derived-s_b one and not the 0.9229 the project has carried for "
           "thirteen sessions.",
           "restate the closing numbers under a NEW id, naming exactly which "
           "earlier findings it supersedes and why supersession was chosen "
           "over re-scoring an existing gate. DELIVERABLE: the closing "
           "statement, with every field degrading to NOT RUN individually. "
           "metric = the accuracy at the derived s_b; control = the accuracy "
           "at the chosen x3 in the same cells. No gate.", S13_MARKS,
           note="A RESTATEMENT, not a measurement -- it re-runs nothing. It "
                "exists because a one-item-per-pass queue can run a reader "
                "before its input, and this brief's headline item was BLOCKED "
                "by a bug at the moment the handoff was written.")


# ---------------------------------------------------------------------------
def q43a():
    t0 = time.time()
    F = _fin()
    blocks = {
        "Q36 (Y2 w=3 cost probe + the open-audit ledger)": _block(F, Q36_IDS),
        "Q27 (the N=5 hardening: 24x16, OAT, 2000-draw LHC, blockade 0.16)":
            _block(F, Q27_IDS),
        "Q25 (the snr() ordering void)": _block(F, Q25_IDS),
        "Q26 (alpha_H / N_c pricing and the substrate term)": _block(F, Q26_IDS),
    }
    n_have = sum(len(b["done"]) for b in blocks.values())
    n_want = sum(len(b["ids"]) for b in blocks.values())
    q36a = _raw("Q36A") or {}
    rows = []
    for name, b in blocks.items():
        rows.append({"block": name, "state": b["state"],
                     "done": ", ".join(b["done"]) or "-",
                     "missing": ", ".join(b["missing"]) or "-",
                     "verdicts": ", ".join(f"{k}:{v}" for k, v in
                                           b["verdicts"].items()) or "-"})
    detail = {
        "blocks": blocks, "rows": rows,
        "n_ids_present": n_have, "n_ids_tracked": n_want,
        "frac_present": n_have / max(1, n_want),
        "y2_cost_probe": {
            "any_quiet_probe": q36a.get("any_quiet_probe_obtained"),
            "largest_affordable_w": q36a.get("largest_affordable_w"),
            "y2_truncation_justified": q36a.get("y2_truncation_justified"),
            "window_rows_y2_never_measured": q36a.get(
                "extra_w_values_y2_never_measured"),
            "note": "if the truncation was NOT justified, Y2's window "
                    "conclusion was decided by a failed measurement and the "
                    "missing window rows are the residue.",
        },
        "residue": [b for n, b in blocks.items() if b["state"] != "CLOSED"],
        "what_this_does_not_do": "it does not re-run any of them. "
                                 "Re-implementing queued work under new ids "
                                 "gives two answers to one question, which is "
                                 "the argument part_q36 already made and it "
                                 "has not changed.",
    }
    detail["reading"] = "; ".join(
        f"{r['block'].split(' (')[0]} {r['state']}" for r in rows) + \
        f" -- {n_have}/{n_want} tracked ids present."
    record("Q43A", "Q43", float(detail["frac_present"]), 0.0, detail,
           rows=rows, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _p_spec(per_draw, gate=GATE):
    if not per_draw:
        return None
    a = np.asarray(per_draw, dtype=float)
    k, n = int((a >= gate).sum()), int(a.size)
    lo, hi = wilson(k, n)
    return {"n_draws": n, "n_clearing": k, "point": k / max(n, 1),
            "wilson_lo": float(lo), "wilson_hi": float(hi)}


def q43b():
    t0 = time.time()
    d38, d39 = _raw("Q38D") or {}, _raw("Q39C") or {}
    a41, b41, d41 = _raw("Q41A") or {}, _raw("Q41B") or {}, _raw("Q41D") or {}
    NR = "NOT RUN"
    ps = {}
    for row in (d38.get("rows") or []):
        lbl = (f"s_b boost {row['boost']:g}"
               + (" (HISTORIC CHOSEN x3)" if abs(row["boost"] - 3.0) < 1e-9
                  else ""))
        ps[lbl] = _p_spec(row.get("per_draw_acc"))
    for row in (d39.get("rows") or []):
        if int(row.get("coverage", 0)) == 5:
            ps[f"corner {row['corner']} @5x"] = _p_spec(row.get("per_draw_acc"))
    cov90 = (a41.get("coverage_needed_denovo") or {}).get("0.90")
    rows5 = [r for r in (b41.get("rows") or []) if r["genome"] == "5 kb insert"]
    cheapest_row = (min((r for r in (d41.get("rows") or [])),
                        key=lambda r: r["mass_ng"], default=None))
    cheapest = {
        "arm": "cross_span_denovo ($20 pore-and-salt arm, de novo)",
        "coverage": cov90 if cov90 is not None else NR,
        "hardware_usd": 20,
        "sample_ng": (None if cheapest_row is None
                      else cheapest_row["mass_ng"]),
        "sample_row": (None if cheapest_row is None else
                       f"{cheapest_row['genome']} at "
                       f"{cheapest_row['conc_nM']:g} nM in "
                       f"{cheapest_row['chamber_uL']:g} uL"),
        "wall_clock_h_5kb": (None if not rows5 else
                             [min(r["hours_to_coverage"] for r in rows5),
                              max(r["hours_to_coverage"] for r in rows5)]),
        "caveat": "the 0.90 coverage threshold is measured at the CHOSEN x3 "
                  "boost in Q34E. At the derived s_b it will be larger, and "
                  "Q38D's rows are the place to read how much larger. Quoting "
                  "this configuration without that sentence would be quoting a "
                  "cheapness that the derived parameter does not support.",
    }
    detail = {
        "p_spec_works": ps,
        "p_spec_definition": "the fraction of independent DRAWS whose "
                             "draw-averaged accuracy clears 0.90, with a "
                             "Wilson interval. It is a statement about "
                             "level-map and channel draws, NOT about whether "
                             "the physics is right -- Q40C is that statement, "
                             "and it FAILS.",
        "cheapest_configuration": cheapest,
        "why_no_single_headline": "three different parameter settings give "
                                  "three different probabilities and there is "
                                  "no basis for collapsing them: the chosen x3 "
                                  "has no derivation, the derived s_b is an "
                                  "interval, and the re-anchored corner is a "
                                  "requirement rather than a measurement. A "
                                  "single number here would be a choice "
                                  "disguised as a result.",
        "degraded": [k for k, v in ps.items() if v is None] or None,
    }
    dv = None
    for k, v in ps.items():
        if v and "HISTORIC" not in k and k.startswith("s_b boost"):
            dv = v if dv is None else dv
    hist = ps.get("s_b boost 3 (HISTORIC CHOSEN x3)")
    detail["reading"] = (
        "; ".join(f"{k}: P={v['point']:.2f} [{v['wilson_lo']:.2f}, "
                  f"{v['wilson_hi']:.2f}] on {v['n_draws']} draws"
                  for k, v in ps.items() if v) or
        "no P(spec works) cell has run yet") + (
        f" | cheapest config clearing 0.90: {cheapest['arm']} at coverage "
        f"{cheapest['coverage']}, "
        f"{cheapest['sample_ng'] if cheapest['sample_ng'] is None else round(cheapest['sample_ng'], 1)} ng, "
        f"{cheapest['wall_clock_h_5kb']} h for 5 kb.")
    record("Q43B", "Q43",
           None if dv is None else float(dv["point"]),
           None if hist is None else float(hist["point"]), detail,
           no_artefact_check=True, note=detail["reading"][:2000],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q43c():
    t0 = time.time()
    z2, p3 = _raw("Z2") or {}, _raw("P3") or {}
    e38, c38 = _raw("Q38E") or {}, _raw("Q38C") or {}
    e39 = _raw("Q39E") or {}
    a40 = _raw("Q40A") or {}
    z2rows = sorted((z2.get("rows") or []),
                    key=lambda r: -abs(float(r.get("max_abs_delta") or 0.0)))
    chosen = [r for r in z2rows if str(r.get("mark", "")).startswith("ASSUMED")]
    above_noise = [r for r in chosen if not r.get("inside_noise", True)]
    # s_b is no longer CHOSEN if Q38 has run
    sb_derived = bool(c38.get("central_order_free"))
    ext = []
    for r in chosen:
        ext.append({
            "parameter": r.get("parameter"), "field": r.get("field"),
            "max_abs_delta_acc": r.get("max_abs_delta"),
            "in_combined_sd": r.get("in_combined_sd"),
            "above_noise": (not r.get("inside_noise", True)),
            "code_sites": r.get("code_sites"),
            "settleable_on_bench_rig": r.get("settleable_on_bench_rig"),
            "mark": r.get("mark"),
            "external_check": "a published value for this parameter at a "
                              "comparable pore. $0 if it exists.",
        })
    bom = [
        {"action": "READ the 2025 four-homopolymer paper (ACS Nano, "
                   "doi 10.1021/acsnano.5c00823)",
         "usd": 0, "kind": "external check",
         "evi": "HIGHEST. It supplies poly(dG), the one homopolymer level Q38 "
                "is missing, which (a) completes the level-table subset and "
                "(b) turns Q40C's falsification of the per-base contrast "
                "vector into a REPLACEMENT vector rather than just a refutation.",
         "mark": "action"},
        {"action": "READ the MspA quadromer map (Laszlo et al. 2014) for the "
                   "SPREAD of its 256 levels as a fraction of blocked current",
         "usd": 0, "kind": "external check",
         "evi": "VERY HIGH. That single number IS s_b for that pore, with no "
                "k_hp conversion and no homopolymer-extreme correction. It is "
                "the only published object in the catalogue that is literally "
                "a level table.",
         "mark": "action"},
        {"action": "READ the salt and the measurement band behind Lee et al.'s "
                   "sub-10 pA RMS",
         "usd": 0, "kind": "external check",
         "evi": "HIGH. Q39B shows the whole 'the model is pessimistic' "
                "correction is a configuration mismatch; two numbers settle "
                "whether there is any headroom at all.",
         "mark": "action"},
        {"action": "solid-state nanopore chip, 1.5 nm in 5 nm SiN",
         "usd": 150, "kind": "purchase",
         "evi": "the only way to measure s_b on THIS project's pores rather "
                "than inferring it from someone else's.",
         "mark": "ASSUMED price"},
        {"action": "low-noise transimpedance amplifier / headstage",
         "usd": 180, "kind": "purchase",
         "evi": "needed to make any measurement at all; it does NOT attack the "
                "binding noise term (Q39E: that is Hooge 1/f and no purchase "
                "on the list touches it).",
         "mark": "ASSUMED price"},
        {"action": "salts + poly-A / poly-C / poly-G / poly-T oligos, "
                   "consumables",
         "usd": 70, "kind": "purchase",
         "evi": "the four homopolymers are what turn the bench into a "
                "measurement of the level table rather than a demo. Buying all "
                "FOUR, not two, is the change Q38/Q40 make to the shopping "
                "list.",
         "mark": "ASSUMED price"},
        {"action": "smaller cis chamber (Q41D)",
         "usd": 20, "kind": "purchase",
         "evi": "halving the chamber halves the sample requirement and changes "
                "nothing else. Highest sample-leverage item on the list and "
                "almost free.",
         "mark": "ASSUMED price"},
    ]
    struck = ["rolling circle amplification", "recapture", "shuttling"]
    detail = {
        "bom": bom,
        "bom_total_usd": sum(r["usd"] for r in bom),
        "struck_by_Q34D": struck,
        "no_purchase_attacks_the_binding_noise_term": (
            e39.get("the_headline")),
        "external_check_candidates": ext,
        "n_chosen_params": len(chosen),
        "n_chosen_above_noise": len(above_noise),
        "s_b_now_derived": sb_derived,
        "s_b_status": ("EXTERNAL-DERIVED as of Q38C -- it is no longer on the "
                       "CHOSEN list, and it was the largest entry on it"
                       if sb_derived else
                       "still CHOSEN; Q38C has not run"),
        "top_three_remaining_chosen": [r["parameter"] for r in ext[:3]],
        "evi_note": "the top three EVI actions cost $0 and are all reading. "
                    "That is the direct consequence of the standing rule that "
                    "the marginal value of internal simulation is falling and "
                    "the marginal value of external anchors is rising -- and "
                    "Q38 is the proof: it replaced the project's largest "
                    "chosen parameter for nothing.",
        "unread_targets": (a40.get("highest_value_unread")),
    }
    detail["reading"] = (
        f"BOM is ${detail['bom_total_usd']} with the three highest-EVI actions "
        f"at $0 (all of them reading a published number). "
        f"{detail['s_b_status']}. {len(above_noise)} remaining CHOSEN "
        f"parameters have above-noise influence; the top three are "
        f"{detail['top_three_remaining_chosen']}.")
    record("Q43C", "Q43", float(len(above_noise)), float(len(chosen)), detail,
           rows=bom, no_artefact_check=True, lower_is_better=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q43d():
    t0 = time.time()
    prior = (_raw("Q37D") or {}).get("kill_criterion") or {}
    if not prior:
        prior = ((_raw("P4") or {}).get("kill_criterion") or {})
    c38, d38 = _raw("Q38C") or {}, _raw("Q38D") or {}
    from src.s13.cell38 import s_b_of
    thr = 0.03           # Q37D's threshold, in s_b as a fraction of blocked
    iv_boost = c38.get("interval_boost_equiv_reported")
    central = (c38.get("central_order_free") or {}).get("boost_equiv")
    iv_sb = (None if not iv_boost
             else [s_b_of(float(iv_boost[0])), s_b_of(float(iv_boost[1]))])
    below = None
    if iv_sb:
        lo, hi = iv_sb
        below = float(np.clip((thr - lo) / max(hi - lo, 1e-12), 0.0, 1.0))
    straddles = bool(iv_sb and iv_sb[0] < thr < iv_sb[1])
    detail = {
        "prior_criterion_Q37D": prior,
        "threshold_s_b": thr,
        "derived_s_b_interval": iv_sb,
        "derived_s_b_central": (None if central is None
                                else s_b_of(float(central))),
        "derived_boost_interval": iv_boost,
        "fraction_of_interval_below_threshold": below,
        "straddles_kill_threshold": straddles,
        "central_below_threshold": (None if central is None
                                    else bool(s_b_of(float(central)) < thr)),
        "restated_criterion": (
            "THE PROJECT ENDS if the measured s_b on this project's own pores "
            f"is at or below {thr} of the blocked current, OR if the 1/f "
            "corner is at or above 50 kHz. UNCHANGED from Q37D. What changed "
            "is the best estimate it is compared against: s_b is no longer a "
            "chosen 0.1426 (boost x3) but an externally derived interval whose "
            "LOWER END sits below the threshold."),
        "second_criterion_added_by_Q40": (
            "A SECOND, INDEPENDENT KILL: if a four-homopolymer level "
            "measurement reproduces the published SPACING that Q40C says the "
            "model cannot -- i.e. if the real spacing is what Venta et al. "
            "report and the model's per-base contrast vector cannot be "
            "re-fitted to it while keeping the rest of the level model -- then "
            "the generative level map is wrong in a way that is invariant to "
            "every parameter the project has been tuning, and no amount of "
            "s_b, sensing length or blockade fixes it. This criterion is "
            "SCALE-FREE, which makes it cheaper and harder to argue with than "
            "the s_b one."),
        "cheapest_fastest_route": [
            {"step": "1. READ the 2025 four-homopolymer paper and the MspA "
                     "quadromer map spread",
             "cost_usd": 0, "time": "hours",
             "settles": "both criteria, to within a transfer assumption. If "
                        "the published four-level spacing matches the model's "
                        "c-vector, Q40C's failure was Venta-specific; if it "
                        "does not, the level model is refuted for $0."},
            {"step": "2. bench: four homopolymers through one 1.5 nm pore, "
                     "event-mean histograms",
             "cost_usd": 420, "time": "days once the rig runs",
             "settles": "s_b on THIS project's pores, all four level points, "
                        "and the spacing -- all three from one experiment. "
                        "This is the single most informative bench measurement "
                        "available and it is the same one Q37E named, with "
                        "four oligos instead of two."},
            {"step": "3. bench: 1/f corner from the open-pore PSD at the "
                     "operating salt",
             "cost_usd": 0, "time": "same session as step 2",
             "settles": "the second half of the original criterion, and it is "
                        "free once the rig is up."},
        ],
        "what_would_NOT_kill_it": "an accuracy shortfall at the derived s_b. "
                                  "That is a spec change, not a refutation: "
                                  "the device would still read at a lower "
                                  "accuracy and Q41E says what that is good "
                                  "for. The kill criteria are about the model "
                                  "being WRONG, not about the product being "
                                  "worse.",
    }
    detail["reading"] = (
        f"kill threshold s_b <= {thr}. The derived interval is "
        f"{iv_sb} (boost {iv_boost}), central "
        f"{detail['derived_s_b_central']}. It "
        + ("cannot be compared yet -- Q38C has NOT RUN" if iv_sb is None else
           ('STRADDLES the kill threshold' if straddles
            else 'does not straddle the threshold'))
        + ("" if below is None
           else f", with {below:.0%} of the interval below it")
        + ". "
        f"A second, SCALE-FREE kill criterion is added from Q40C: if the "
        f"published four-homopolymer spacing stands, the generative level map "
        f"is refuted independently of every parameter. Cheapest route to both: "
        f"read two papers ($0), then run four homopolymers through one pore "
        f"($420).")
    record("Q43D", "Q43", None if below is None else float(below), 0.0,
           detail, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q43e():
    t0 = time.time()
    NR = "NOT RUN"
    c43 = _raw("Q43C") or {}
    d43 = _raw("Q43D") or {}
    b43 = _raw("Q43B") or {}
    e41 = _raw("Q41E") or {}
    c40 = _raw("Q40C") or {}
    e38 = _raw("Q38E") or {}
    prior = _raw("Q37E") or {}
    free_checks = [r for r in (c43.get("bom") or []) if r["usd"] == 0]
    buys = [r for r in (c43.get("bom") or []) if r["usd"] > 0]
    page = {
        "budget_usd": 400,
        "BEFORE YOU SPEND ANYTHING": [r["action"] for r in free_checks]
        or [NR],
        "why_first": "three of the highest-EVI actions in the project cost "
                     "nothing and are reading published numbers. Q38 already "
                     "replaced the project's largest chosen parameter that "
                     "way, for $0, and it moved the headline by more than any "
                     "purchase on the list would.",
        "what_to_buy": buys or [NR],
        "buy_total_usd": sum(r["usd"] for r in buys) if buys else NR,
        "buy_change_from_Q37E": "FOUR homopolymer oligos, not two (A, C, G, T). "
                                "Two homopolymers reproduce a discrimination "
                                "that B3 showed constrains nothing; four "
                                "measure the level table's spacing, which Q40C "
                                "says the model gets wrong in a way no "
                                "parameter can fix. Same money, a strictly "
                                "stronger experiment. Also add a smaller cis "
                                "chamber -- $20, and it halves the sample "
                                "requirement (Q41D).",
        "what_to_measure_first": (
            "event-mean blockade histograms for poly-A, poly-C, poly-G and "
            "poly-T through ONE pore at ONE voltage. Report: the four means as "
            "fractions of the open-pore current, their spreads, and the number "
            "of events behind each. From those four numbers you get s_b "
            "directly (Q38A's mapping), the level SPACING (Q40C's test), and "
            "the 1/f corner from the same records' open-pore PSD."),
        "what_result_means_stop": [
            d43.get("restated_criterion", NR),
            d43.get("second_criterion_added_by_Q40", NR),
        ],
        "the_spec_as_it_stands": (e41.get("spec") or NR),
        "P_spec_works": (b43.get("p_spec_works") or NR),
        "three_numbers_not_to_trust": [
            "0.9229 -- the live accuracy claim. It rests on a CHOSEN x3 boost "
            "that Q38 replaces with an externally derived value about three "
            "times smaller. Q38D is the number to quote.",
            "the Q19/B2 external validation at 1.0000. B3 showed it survives "
            "f_c x1e5 and boost /300, and Q40D restates that as an unbounded "
            "constraint interval. It is not evidence for anything.",
            "any single P(spec works). Q43B gives three, at three parameter "
            "settings, and there is no basis for collapsing them.",
        ],
        "the_defect_to_look_at_first": (
            c40.get("reading") or NR),
        "what_it_is_good_for_at_each_accuracy": (
            (e41.get("honest_statement") or [NR])[-1]
            if e41.get("honest_statement") else NR),
        "prior_version": "Q37E, superseded. What changed: s_b is derived "
                         "rather than chosen (Q38); the first measurement is "
                         "four homopolymers rather than two (Q40); the noise "
                         "'pessimism' turned out to be a configuration "
                         "mismatch with no headroom in it (Q39); and the cost "
                         "is sample, not throughput (Q41).",
    }
    detail = {"page": page,
              "n_free_checks_above_first_purchase": len(free_checks),
              "degraded_fields": [k for k, v in page.items() if v == NR],
              "authoritative_copy": "report13.md section 26, regenerated after "
                                    "every item"}
    detail["reading"] = (
        f"handoff: {len(free_checks)} $0 external checks rank above the first "
        f"purchase; buy list ${page['buy_total_usd']}; first measurement is "
        f"four homopolymer histograms through one pore, which settles s_b, the "
        f"level spacing and the 1/f corner at once. Two kill criteria, one of "
        f"them scale-free. Do not quote 0.9229.")
    record("Q43E", "Q43", float(len(free_checks)), 0.0, detail,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q43f():
    """THE FINAL RESTATEMENT, and why a fifth-brief block needs one.

    Q43B and Q43E are READERS, and in a queue that runs one item per pass a
    reader can run before the thing it reads. Both ran at 04:57, before Q38D
    existed -- Q38D was BLOCKED at the time by a PicklingError in `cell38` --
    and they honestly rendered it NOT RUN. Q38D landed at 05:07 and Q39F later
    still. The driver only reads `state13.json` at startup, so clearing those
    two again mid-launch would not re-run them.

    Rather than re-score an existing id (two findings rows for one gate) or
    restart the driver again (which costs whatever legacy item is in flight),
    this item restates the closing numbers from EVERY source that now exists,
    under its own id, and supersedes them. `report13_fifth` section 26 prefers
    this over Q43E whenever it is present.
    """
    t0 = time.time()
    NR = "NOT RUN"
    d38, e38 = _raw("Q38D") or {}, _raw("Q38E") or {}
    c39, f39 = _raw("Q39C") or {}, _raw("Q39F") or {}
    c40 = _raw("Q40C") or {}
    a41, b41, d41 = _raw("Q41A") or {}, _raw("Q41B") or {}, _raw("Q41D") or {}
    c43, d43, e43 = _raw("Q43C") or {}, _raw("Q43D") or {}, _raw("Q43E") or {}
    superseded = []
    for rid, why in (("Q43B", "ran before Q38D and Q39F existed"),
                     ("Q43E", "ran before Q38D and Q39F existed"),
                     ("Q41E", "ran before Q38D existed")):
        if _raw(rid):
            superseded.append({"id": rid, "why": why})
    ps = {}
    for row in (d38.get("rows") or []):
        lbl = (f"s_b boost {row['boost']:g}"
               + (" (HISTORIC CHOSEN x3)" if abs(row["boost"] - 3.0) < 1e-9
                  else ""))
        ps[lbl] = _p_spec(row.get("per_draw_acc"))
    for row in (c39.get("rows") or []):
        if int(row.get("coverage", 0)) == 5:
            ps[f"chosen x3, corner {row['corner']} @5x"] = _p_spec(
                row.get("per_draw_acc"))
    for row in (f39.get("rows") or []):
        if int(row.get("coverage", 0)) == 5:
            ps[f"{row['s_b_setting']}, corner {row['corner']} @5x"] = _p_spec(
                row.get("per_draw_acc"))
    ch = min((r for r in (d41.get("rows") or [])),
             key=lambda r: r["mass_ng"], default=None)
    rows5 = [r for r in (b41.get("rows") or []) if r["genome"] == "5 kb insert"]
    closing = {
        "accuracy_at_derived_s_b": d38.get("central_acc", NR),
        "accuracy_at_chosen_x3": d38.get("historic_acc", NR),
        "drop": e38.get("delta_vs_live_claim", NR),
        "derived_boost_interval": d38.get("derived_interval_boost", NR),
        "smallest_coverage_clearing_090": (
            f39.get("smallest_coverage_clearing_090") or NR),
        "derived_s_b_rescued_by_re_anchored_corner": (
            f39.get("derived_s_b_rescued_by_re_anchored_corner", NR)),
        "external_validation_verdict": (c40.get("d_prime_fold_verdict", NR),
                                        c40.get("ratio_verdict", NR)),
        "coverage_for_090_at_chosen_x3": (
            (a41.get("coverage_needed_denovo") or {}).get("0.90", NR)),
        "sample_ng_lightest": (NR if ch is None else ch["mass_ng"]),
        "sample_utilisation": d41.get("median_utilisation_fraction", NR),
        "hours_5kb": (NR if not rows5 else
                      [min(r["hours_to_coverage"] for r in rows5),
                       max(r["hours_to_coverage"] for r in rows5)]),
        "bom_total_usd": c43.get("bom_total_usd", NR),
        "kill_straddles": d43.get("straddles_kill_threshold", NR),
    }
    lines = []
    if closing["accuracy_at_derived_s_b"] not in (NR, None):
        lines.append(
            f"THE NUMBER TO QUOTE is {closing['accuracy_at_derived_s_b']:.4f} "
            f"at the EXTERNAL-DERIVED s_b, not the 0.9229 the project has been "
            f"quoting and not the "
            f"{closing['accuracy_at_chosen_x3'] if isinstance(closing['accuracy_at_chosen_x3'], str) else format(closing['accuracy_at_chosen_x3'], '.4f')} "
            f"the chosen x3 reproduces. The replacement cost "
            f"{closing['drop'] if isinstance(closing['drop'], str) else format(closing['drop'], '+.4f')}.")
    else:
        lines.append("Q38D has NOT RUN; no derived-s_b accuracy exists.")
    if f39:
        lines.append(
            f"Coverage to 0.90, by cell: "
            f"{closing['smallest_coverage_clearing_090']}. A quieter corner "
            f"{'does' if closing['derived_s_b_rescued_by_re_anchored_corner'] else 'does NOT'} "
            f"rescue the derived s_b -- and Q39B calls that corner a "
            f"requirement rather than a measurement, while Q39E finds no "
            f"purchase that attacks the term it would need.")
    else:
        lines.append("Q39F has NOT RUN; the derived-s_b x re-anchored-corner "
                     "cell is still unmeasured.")
    lines.append(
        f"The external validation FAILED on both tests it was given: "
        f"pairwise d' {closing['external_validation_verdict'][0]}, scale-free "
        f"spacing {closing['external_validation_verdict'][1]}. The spacing "
        f"failure is invariant to s_b, sensing length and blockade, so it is "
        f"not a tuning problem.")
    lines.append(
        f"Sample, not time, is the cost: {closing['sample_ng_lightest']} ng at "
        f"the lightest row, utilisation {closing['sample_utilisation']}, "
        f"{closing['hours_5kb']} h for 5 kb on one ${'20'} pore.")
    detail = {
        "closing_numbers": closing,
        "supersedes": superseded,
        "why_supersession_rather_than_re_scoring": (
            "re-running Q43B/Q43E would append a SECOND findings row under an "
            "existing gate id, and restarting the driver to clear their state "
            "would cost whatever legacy item is in flight. A new id that "
            "explicitly names what it supersedes keeps one gate to one "
            "measurement and leaves the earlier, honestly-degraded rows on the "
            "record."),
        "statement": lines,
        "degraded": [k for k, v in closing.items() if v == NR],
        "prior_handoff": "Q43E, superseded on the numbers it rendered as NOT "
                         "RUN; its buy list, first measurement and kill "
                         "criteria stand unchanged.",
    }
    detail["reading"] = " ".join(lines)
    record("Q43F", "Q43",
           None if closing["accuracy_at_derived_s_b"] in (NR, None)
           else float(closing["accuracy_at_derived_s_b"]),
           None if closing["accuracy_at_chosen_x3"] in (NR, None)
           else float(closing["accuracy_at_chosen_x3"]),
           detail, no_artefact_check=True, note=detail["reading"][:2000],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q43A", what="the Q36 / Q27 / Q25 / Q26 close-out ledger",
             fn=q43a, register=register, max_reads=0, est_s=60,
             gates=["Q43A"]),
        dict(id="Q43B", what="cheapest config clearing 0.90, and P(spec works) "
                             "as intervals",
             fn=q43b, register=register, max_reads=0, est_s=60,
             gates=["Q43B"]),
        dict(id="Q43C", what="the final BOM by EVI and the external-check "
                             "candidates by influence",
             fn=q43c, register=register, max_reads=0, est_s=60,
             gates=["Q43C"]),
        dict(id="Q43D", what="the kill criterion, restated against the derived "
                             "s_b",
             fn=q43d, register=register, max_reads=0, est_s=60,
             gates=["Q43D"]),
        dict(id="Q43E", what="THE ONE-PAGE HANDOFF",
             fn=q43e, register=register, max_reads=0, est_s=60,
             gates=["Q43E"], needs=["Q43C", "Q43D"]),
        dict(id="Q43F", what="THE FINAL RESTATEMENT -- supersedes the readers "
                             "that ran before their inputs existed",
             fn=q43f, register=register, max_reads=0, est_s=60,
             gates=["Q43F"], needs=["Q39F"]),
    ]
