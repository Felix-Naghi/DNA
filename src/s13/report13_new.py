"""The session-13 SECOND-BRIEF sections of report13.md (Q24-Q29, X1-X2).

Same contract as `report13`: every section degrades to "NOT RUN" rather than
crashing, and nothing here recomputes anything -- it reads results/s13/raw/
only, so the report cannot disagree with the findings file.

The ten sections the brief asks for map onto these functions as:

   1  VERDICT (cheapest config clearing 0.90, at what N)      s_verdict2
   2  Q24: do correlated emissions recover the 1/f penalty?   s_q24
   3  the SNR-ordering void list and the replacement scalar   s_q25
   4  RO10's price gradients re-derived                       s_q25 (part)
   5  alpha_H / N_c priced, routes to f_c x0.1 and x0.01      s_q26
   6  Q19 external validation                                 s_q28 (part)
   7  the hardened N=5 claim                                  s_q27
   8  every negative with the regime it was measured in       s_x2
   9  P(spec works), revised BOM, staged plan, kill criterion s_q28
  10  WHERE I MIGHT BE FOOLING MYSELF                         s_x1 + s_fooling2
"""
from __future__ import annotations

import json

from src.s13.common13 import RAW13, RES13

NR = "_NOT RUN in this session._"


def det(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8")).get("detail")
    except Exception:                                        # noqa: BLE001
        return None


def note(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8")).get("note")
    except Exception:                                        # noqa: BLE001
        return None


def _tbl(rows, cols):
    if not rows:
        return NR
    out = ["| " + " | ".join(h for _, h in cols) + " |",
           "|" + "|".join("---" for _ in cols) + "|"]
    for r in rows:
        cells = []
        for k, _h in cols:
            v = r.get(k)
            if v is None:
                cells.append("-")
            elif isinstance(v, float):
                cells.append(f"{v:.4f}")
            elif isinstance(v, bool):
                cells.append("yes" if v else "no")
            else:
                cells.append(str(v)[:70])
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s_q24():
    d_a, d_g = det("Q24A"), det("Q24G")
    d_b, d_c = det("Q24B"), det("Q24C")
    d_d, d_e, d_f = det("Q24D"), det("Q24E"), det("Q24F")
    L = ["## 2. Q24 - correlated-noise emissions, retested in the right regime",
         ""]
    if not any((d_a, d_c, d_d)):
        return "\n".join(L + [NR, ""])
    if d_a:
        tv = d_a["the_decisive_demonstration"]["measured"]
        L += ["### What session 8's D2 actually implemented", "",
              d_a["what_D2_implemented"], "",
              "**The three defects in its equivalence argument**, measured "
              "rather than asserted:", "",
              f"1. **The approximation is p/spb, not 1/spb.** D2's docstring "
              f"claims contamination at state transitions affects "
              f"{d_a['defect_1_state_constancy']['at_the_operating_point']['claimed_fraction']:.3f} "
              f"of samples. A sample is contaminated if ANY of its p lags "
              f"crossed a boundary, so the real figure at the operating point "
              f"is "
              f"{d_a['defect_1_state_constancy']['at_the_operating_point']['actual_fraction']:.2f}.",
              f"2. **`ar_fit` caps sum(a) at 0.9.** "
              f"{d_a['defect_2_ar_fit_cap']['reading']}",
              f"3. **`ar_whiten` attenuates a DC level** to (1 - sum a); "
              f"block-GLS leaves it at 1.0 and changes only the variance.", "",
              "**The decisive demonstration.** The same running mean, the same "
              "window, decoded identically, applied in two places:", "",
              _tbl([{"where": "iid baseline (no filter)",
                     "acc": tv["acc_iid_baseline"], "delta": 0.0},
                    {"where": "filter on the TRACE (D2's operation)",
                     "acc": tv["acc_filter_on_TRACE"],
                     "delta": tv["delta_trace"]},
                    {"where": "filter on the RESIDUAL (this session's)",
                     "acc": tv["acc_filter_on_RESIDUAL"],
                     "delta": tv["delta_residual"]}],
                   [("where", "filter applied to"), ("acc", "accuracy"),
                    ("delta", "delta")]),
              "", "Same filter, opposite sign. 'Whitening' and 'correlated "
              "emissions' are not the same operation in two places; they "
              "differ by **what the filter is applied to**.", "",
              f"> {d_a['verdict_on_D2']}", ""]
    if d_g:
        L += ["### The oracle headroom (upper bound, uses simulator truth)", "",
              f"A decoder that knows the noise realisation gains "
              f"**{d_g['headroom_at_91pc_pink']:+.4f}** at 91% pink and "
              f"{d_g['headroom_at_5pc_pink']:+.4f} at 5% pink. "
              f"{d_g['the_estimation_problem']}", "",
              f"**MARKED ORACLE.** {d_g['mark']}", ""]
    if d_b:
        L += ["### Construction selection (held-out set)", "",
              f"Selection set: pools {d_b['selection_set']['pools']}, draws "
              f"{d_b['selection_set']['draws']} - disjoint from every scored "
              f"set. Declared: **{d_b['declared_overall']}**.", "",
              f"_{d_b['selection_bias_note']}_", ""]
    if d_c:
        L += ["### THE FALSIFIER - gain against pink fraction", "",
              _tbl([r for r in d_c["rows"] if r.get("gain_over_iid")
                    is not None],
                   [("arm", "decoder"),
                    ("pink_frac_of_variance", "pink frac"),
                    ("acc_draw_and_pool_averaged", "accuracy"),
                    ("gain_over_iid", "gain vs iid"),
                    ("ctrl", "control")]),
              "", f"**{d_c['the_verdict']}**", "",
              f"Does D2's negative reproduce at 5% pink? "
              f"{d_c['D2_reproduces_at_5pc_pink']}", ""]
    if d_d:
        L += ["### THE GATE (>= +0.03 at 91% pink, paired, identical traces)",
              "",
              f"- decoder: `{d_d['declared_decoder']}`",
              f"- tuned iid HMM: **{d_d['acc_iid_draw_and_pool_averaged']:.4f}**",
              f"- correlated: **{d_d['acc_correlated_draw_and_pool_averaged']:.4f}**",
              f"- paired gain: **{d_d['paired_gain_mean']:+.4f} +- "
              f"{d_d['paired_gain_sem']:.4f}** over {d_d['n_draws']} draws x "
              f"{d_d['n_pools']} pools",
              f"- draws with positive gain: {d_d['draws_with_positive_gain']}"
              f"/{d_d['n_draws']}",
              f"- **verdict (2 sem band): {d_d['verdict_2sem']}**", "",
              f"> {d_d['if_it_fails']}", ""]
    if d_e:
        if d_e.get("ran") is False:
            L += ["### The N ladder with the corrected decoder", "",
                  f"**NOT RUN, on a pre-registered condition.** "
                  f"{d_e['why']} {d_e['consequence']}", ""]
        else:
            L += ["### The N ladder with the corrected decoder", "",
                  _tbl(d_e["rows"],
                       [("N", "N"), ("acc_draw_and_pool_averaged", "accuracy"),
                        ("sem_over_draws", "sem"),
                        ("draws_clearing_0.90", "draws clearing"),
                        ("verdict_2sem", "verdict")]),
                  "",
                  f"Smallest N clearing 0.90: "
                  f"**{d_e['smallest_N_clearing_0.90']}**", ""]
    if d_f:
        L += ["### Correlated emissions x clock recovery", "",
              f"- clock recovery alone: "
              f"{d_f['main_effect_clock_recovery']:+.4f}"
              if d_f.get("main_effect_clock_recovery") is not None else "",
              f"- correlated emissions alone: "
              f"{d_f['main_effect_correlated_emissions']:+.4f}"
              if d_f.get("main_effect_correlated_emissions") is not None else "",
              f"- both: {d_f['both']:+.4f}, interaction "
              f"{d_f['interaction']:+.4f}"
              if d_f.get("interaction") is not None else "", ""]
    return "\n".join([x for x in L if x is not None])


# ---------------------------------------------------------------------------
def s_q25():
    a, b, c, dd, e = (det("Q25A"), det("Q25B"), det("Q25C"), det("Q25D"),
                      det("Q25E"))
    L = ["## 3-4. The snr()-ordering void, and RO10 re-derived", ""]
    if not any((a, b, c, dd)):
        return "\n".join(L + [NR, ""])
    if a:
        L += [f"`MPore.snr()` is touched at **{a['n_code_sites']} source "
              f"sites** and **{a['n_report_lines']} report lines**. "
              f"{a['the_finding']}", "",
              "**Load-bearing conclusions ordered by snr():**", "",
              _tbl(a["load_bearing"],
                   [("conclusion", "conclusion"), ("why_void", "why void"),
                    ("status", "status")]),
              "", f"_What snr() is still good for:_ {a['what_snr_is_still_good_for']}",
              ""]
    if b:
        L += ["### RO10's price gradients, re-derived in accuracy terms", "",
              _tbl(b["old_vs_new"],
                   [("arm", "purchase"),
                    ("session6_delta_acc", "session 6 (blockade 0.95, 5% pink)"),
                    ("session13_delta_acc_at_5pc_pink", "session 13 @ 5% pink"),
                    ("session13_delta_acc_at_operating_point",
                     "session 13 @ 91% pink")]),
              "",
              f"- session-6 ranking: {b['ranking_session6']}",
              f"- session-13 ranking at the operating point: "
              f"**{b['ranking_session13_at_operating_point']}**",
              f"- ranking changed: **{b['ranking_changed']}**", "",
              f"> {b['why_the_ranking_can_move']}", "",
              f"_{b['cost_note']}_", ""]
    if c:
        L += ["### The SNR requirement, restated", "",
              f"{c['the_restatement']}", "",
              f"The requirement is a function of: "
              f"{', '.join(c['what_the_requirement_is_a_function_of'])}.", ""]
    if dd:
        L += ["### A replacement scalar?", "",
              _tbl([{"scalar": k, **v} for k, v in dd["fits"].items()],
                   [("scalar", "candidate"), ("form", "form"),
                    ("r2_out_of_sample", "out-of-sample R^2")]),
              "", f"**{dd['the_finding']}**", "", f"_{dd['k_reading']}_", ""]
    if e:
        L += ["### The re-ranked BUY list", "",
              f"Ordering basis: {e['ordering_basis']}", "",
              _tbl(e["ranked"][:10],
                   [("purchase", "purchase"), ("delta_acc", "delta acc"),
                    ("cost_usd", "$"), ("acc_per_100usd", "acc/$100"),
                    ("source", "source")]),
              "", f"{e['diff']}", ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------
def s_q26():
    a, b, c, d, e = (det("Q26A"), det("Q26B"), det("Q26C"), det("Q26D"),
                     det("Q26E"))
    L = ["## 5. alpha_H / N_c priced", ""]
    if not any((a, b, c, d, e)):
        return "\n".join(L + [NR, ""])
    if a:
        col = a["collapse_on_the_term"]
        L += [f"`{a['the_term_in_code']}`", "",
              f"Accuracy scales **{col['acc_per_decade_of_the_term']:+.4f} per "
              f"decade** of alpha_H / N_c (R^2 {col['r2']:.3f} on the ratio; "
              f"collapses: {col['collapses']}).", "",
              _tbl(a["rows"],
                   [("arm", "arm"),
                    ("acc_draw_and_pool_averaged", "accuracy"),
                    ("delta_vs_base", "delta"),
                    ("pink_frac_of_variance", "pink frac")]),
              "", f"> {a['which_factor_is_cheaper']}", ""]
    if b:
        L += ["### What buys f_c x0.1 and x0.01 (a COSTING, marked as one)",
              "",
              _tbl([{"target": k, **{kk: vv for kk, vv in v.items()
                                     if kk != "cheapest_any"},
                     "cheapest": (None if not v["cheapest_any"] else
                                  f"${v['cheapest_any']['cost_usd_ASSUMED']:.0f} "
                                  f"{'garage' if v['cheapest_any']['garage_feasible'] else 'fab'}")}
                    for k, v in b["shopping_lists"].items()],
                   [("target", "target"), ("cheapest", "cheapest route"),
                    ("accuracy_at_this_target", "accuracy"),
                    ("delta_vs_base", "delta")]),
              "", f"**{b['the_honest_summary']}**", "", f"_{b['mark']}_", ""]
    if c:
        L += ["### Salt, against the RIGHT objective", "",
              f"- optimum by **ACCURACY**: {c['optimum_by_ACCURACY']}",
              f"- optimum by N_c: {c['optimum_by_N_c']}",
              f"- optimum by snr() (VOID): {c['optimum_by_snr_VOID']}",
              f"- session 12 said: {c['session12_optimum']}",
              f"- the three objectives disagree: "
              f"**{c['the_three_objectives_disagree']}**", "",
              f"> {c['why']}", ""]
    if d:
        L += ["### The published rig's noise budget", "",
              _tbl([{"substrate": k, **v} for k, v in d["budget"].items()],
                   [("substrate", "substrate"),
                    ("rms_capacitive_pA", "capacitive pA"),
                    ("rms_thermal_pA", "thermal pA"),
                    ("rms_hooge_1f_pA", "Hooge 1/f pA"),
                    ("rms_total_pA", "total pA"),
                    ("dominant_term", "dominant")]),
              "", f"**{d['what_the_substrate_bought']}**", "",
              f"{d['the_finding']}", ""]
    if e:
        L += ["### The combined sweep", "",
              _tbl(e["rows"][:12],
                   [("arm", "configuration"),
                    ("acc_draw_and_pool_averaged", "accuracy"),
                    ("sem_over_draws", "sem"), ("verdict_2sem", "verdict"),
                    ("total_usd_ASSUMED", "$ total")]),
              "",
              f"Cheapest clearing 0.90 at N=1: "
              f"**{e['cheapest_clearing_0.90_at_N1']}**", "",
              f"_{e['coupling_note']}_", ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------
def s_q27():
    a, b, c, d, e, f = (det("Q27A"), det("Q27B"), det("Q27C"), det("Q27D"),
                        det("Q27E"), det("Q27F"))
    L = ["## 7. The hardened N=5 claim", ""]
    if not any((a, b, c, d, e, f)):
        return "\n".join(L + [NR, ""])
    if a:
        L += [f"**{a['reading']}**", "",
              _tbl([{"component": k, "sd": v}
                    for k, v in a["variance_components"].items()],
                   [("component", "variance component"), ("sd", "sd")]), ""]
    if f:
        L += ["### Across the MEASURED blockade distribution", "",
              _tbl(f["rows"],
                   [("blockade", "blockade"), ("sd_from_mean", "sd from mean"),
                    ("acc_draw_and_pool_averaged", "accuracy"),
                    ("draws_clearing_0.90", "draws clearing"),
                    ("verdict_2sem", "verdict")]),
              "", f"**{f['the_finding']}**", "",
              f"Distribution-averaged: {f['distribution_averaged']}", ""]
    if b:
        L += ["### OAT +-50% (isolated)", "",
              f"Base {b['base_acc']:.4f}, headroom over the gate "
              f"{b['headroom_over_gate']:+.4f}. "
              f"**{b['n_killers']}** perturbations take it below 0.90: "
              f"{b['perturbations_that_drop_below_0.90'][:8]}", "",
              f"Elasticity ranking: {b['ranking_by_max_abs_delta'][:10]}", "",
              f"_{b['caveat']}_", ""]
    if c:
        L += ["### Coherent ablation (dependents re-derived)", "",
              f"**{c['n_sign_flips']} sign flip(s)** against the isolated OAT "
              f"ranking: {c['sign_flips_vs_OAT']}", "",
              f"> {c['why_this_is_the_real_one']}", ""]
    if d:
        L += ["### P(the N=5 configuration works)", "",
              f"**P(accuracy >= 0.90) = {d['P_accuracy_ge_0.90']:.3f}** "
              f"[{d['P_wilson_95'][0]:.3f}, {d['P_wilson_95'][1]:.3f}] over "
              f"{d['n_evaluated']} Latin-hypercube draws across the full "
              f"ledger, including the MEASURED blockade distribution.", "",
              f"Accuracy percentiles: {d['accuracy_percentiles']}", "",
              f"Most influential inputs: {d['ranked_by_influence'][:6]}", "",
              f"_{d['read_count_caveat']}_", ""]
    if e:
        L += ["### What mechanism actually delivers N=5", "",
              _tbl([{"mechanism": k, **v} for k, v in
                    e["mechanisms"].items()],
                   [("mechanism", "mechanism"), ("delivers_N", "delivers"),
                    ("yield_cost_ASSUMED", "yield cost"),
                    ("cost_usd", "$"), ("garage", "garage")]),
              "", f"**{e['the_decisive_distinction']}**", "",
              f"Common-mode breakeven: N=5 stops being worth its yield cost "
              f"above a common-mode sd of "
              f"**{e['common_mode_breakeven_sigma']}**.", "",
              f"> {e['recommendation']}", ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------
def s_q28():
    a, b, c, d, e = (det("Q28A"), det("Q28B"), det("Q28C"), det("Q28D"),
                     det("Q28E"))
    L = ["## 6 + 9. External validation, P(spec works), BOM, kill criterion",
         ""]
    if not any((a, b, c, d, e)):
        return "\n".join(L + [NR, ""])
    if a:
        L += ["### Q19 - the project's first external validation", "",
              f"Published result: {a['published_result']}", "",
              f"- discriminates poly-A40 from poly-T40: "
              f"**{a['discriminates_polyA40_from_polyT40']}**",
              f"- pessimism factor in f_c: **{a['pessimism_factor_f_c']}**", "",
              f"**{a['the_stance']}**", "",
              f"> {a['why_this_matters_most']}", "",
              f"_What it does NOT validate:_ {a['what_it_does_NOT_validate']}",
              ""]
    if c:
        L += ["### The three-rung ladder", "",
              _tbl([{"rung": k, **v} for k, v in c["ladder"].items()],
                   [("rung", "rung"), ("what", "what"), ("value", "value"),
                    ("value_before_Q24", "before Q24"),
                    ("value_after_Q24", "after Q24"),
                    ("external_validation", "external?")]),
              "", f"**{c['which_rung_the_project_stands_on']}**", ""]
    if b:
        L += ["### Length window x fabrication yield", "",
              f"- thickness maximising ACCURACY: "
              f"{b['thickness_maximising_ACCURACY']}",
              f"- thickness maximising ACCURACY x YIELD: "
              f"{b['thickness_maximising_ACCURACY_x_YIELD']}", "",
              f"> {b['the_point']}", ""]
    if d:
        L += ["### The kill criterion", "",
              f"- **the measurement:** {d['kill_criterion']['the_measurement']}",
              f"- **the threshold:** {d['kill_criterion']['the_threshold']}",
              f"- **the cost:** {d['kill_criterion']['the_cost']}",
              f"- **why this one:** {d['kill_criterion']['why_this_one']}",
              f"- **the second measurement:** "
              f"{d['kill_criterion']['the_second_measurement']}", "",
              f"P(spec works) at the final anchor: "
              f"**{d['P_spec_works_at_final_anchor']}**", ""]
    if e:
        L += ["### The revised BOM", "",
              "**Session 9/10:**", "",
              _tbl(e["session_9_10_BOM"],
                   [("rank", "#"), ("item", "item"), ("usd", "$"),
                    ("why", "why")]),
              "", "**Session 13:**", "",
              _tbl(e["session_13_BOM"],
                   [("item", "item"), ("usd", "$"),
                    ("acc_per_100usd", "acc/$100"),
                    ("ordered_by", "ordered by")]),
              "", f"**The sentence that changed it.** "
              f"{e['the_sentence_that_changed_it']}", "",
              f"_{e['caveat']}_", ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------
def s_x2():
    d = det("X2")
    L = ["## 8. Every negative result, with the regime it was measured in", ""]
    if not d:
        return "\n".join(L + [NR, ""])
    rows = [{"negative": k, **v} for k, v in d["curated_negatives"].items()]
    L += [_tbl(rows,
               [("negative", "negative result"), ("session", "session"),
                ("blockade", "blockade"), ("pink_frac_approx", "pink frac"),
                ("regime", "regime"),
                ("current_point_inside", "current point inside?"),
                ("status", "status")]),
          "", f"**OUT-OF-REGIME and NOT retested: "
          f"{d['OUT_OF_REGIME_not_retested']}**", "",
          f"> {d['the_principle']}", "", f"{d['the_pattern']}", "",
          "**Priority for retest:**", ""]
    L += [f"- **{p['negative']}** - {p['why']}"
          for p in d["priority_for_retest"]]
    L += ["", f"_{d['n_scanned']} additional negative/FAIL rows were scanned "
          f"automatically from the sessions 9-13 findings logs and are in "
          f"results/s13/raw/X2.json._", ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------
def s_x1():
    d = det("X1")
    L = ["## 10a. Every scalar that ORDERS anything", ""]
    if not d:
        return "\n".join(L + [NR, ""])
    rows = [{"scalar": k, **v} for k, v in d["known_scalars"].items()]
    L += [_tbl(rows,
               [("scalar", "scalar"), ("claims", "claims to order"),
                ("used_for", "used for"), ("status", "verdict")]),
          "", f"**FAILED: {d['FAILED']}**",
          f"**UNTESTED - the ninth fault's most likely address: "
          f"{d['UNTESTED']}**", "",
          f"> {d['the_reasoning']}", "",
          "**What would settle them:**", ""]
    L += [f"- **{k}**: {v}" for k, v in d["what_would_settle_them"].items()]
    L += ["", f"_{d['n_order_call_sites']} sort/max/min/argmax sites in src/ "
          f"were enumerated by parsing the AST; the full list is in "
          f"results/s13/raw/X1.json._", ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------
def s_q29():
    a, b, c, dd = det("Q29A"), det("Q29B"), det("Q29C"), det("Q29D")
    L = ["## 11. Opportunistic", ""]
    if not any((a, b, c, dd)):
        return "\n".join(L + [NR, ""])
    if c:
        L += ["### Sequence prior at 91% pink", "",
              _tbl([r for r in c["rows"] if r["decoder"] == "hmm_prior"],
                   [("pink_frac_of_variance", "pink frac"),
                    ("acc_draw_and_pool_averaged", "accuracy"),
                    ("prior_gain", "prior gain"), ("ctrl", "control")]),
              "", f"**{c['verdict']}**", "",
              f"Prior estimated on {c['prior_pools']}.", ""]
    if a:
        L += ["### Asymmetric salt gradient (never modelled before)", "",
              f"- best with the countervailing speed penalty ON: "
              f"{a['best_with_countervailing_term']}",
              f"- best with it OFF: {a['best_without']}",
              f"- **the honest number: {a['the_honest_number']}**; the "
              f"difference of {a['how_much_is_the_assumption']} is the "
              f"assumption, not the physics.", "",
              f"_Not modelled: {a['mappings']['not modelled']}_", ""]
    if b:
        L += ["### The dwell channel", "",
              f"{b['structural_fact_from_R2']}", "",
              f"{b['what_this_measures']}", "",
              _tbl(b["rows"],
                   [("modulation_depth_ASSUMED", "depth (ASSUMED)"),
                    ("acc_draw_and_pool_averaged", "accuracy"),
                    ("cost_of_not_modelling_it", "cost")]),
              "", f"_{b['the_shape_argument']}_", ""]
    if dd:
        L += ["### What 0.85 and 0.80 are FOR", "",
              _tbl([{"target": k, **(v or {})}
                    for k, v in dd["boms"].items()],
                   [("target", "target"), ("arm", "configuration"),
                    ("N", "N"), ("acc", "accuracy"),
                    ("total_usd", "$ total"),
                    ("expected_errors_in_a_200_base_read", "errors / 200 b"),
                    ("P_read_end_to_end_correct", "P(read correct)")]),
              "", f"**{dd['the_honest_framing']}**", ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------
def s_verdict2():
    """Section 1: the verdict, from whatever has run."""
    q26e, q27a, q27f, q24d, q24e = (det("Q26E"), det("Q27A"), det("Q27F"),
                                    det("Q24D"), det("Q24E"))
    L = ["## 1. VERDICT - the cheapest configuration clearing 0.90, and at "
         "what N", ""]
    if not any((q26e, q27a, q24d)):
        return "\n".join(L + [NR, ""])
    cheapest = (q26e or {}).get("cheapest_clearing_0.90_at_N1")
    if cheapest:
        L += [f"**At N = 1:** `{cheapest['arm']}` reaches "
              f"{cheapest['acc_draw_and_pool_averaged']:.4f} for "
              f"${cheapest['total_usd_ASSUMED']} total.", ""]
    else:
        L += ["**At N = 1: NO configuration in the explored "
              "(salt x geometry x surface x substrate) space clears 0.90.**",
              ""]
    if q27a:
        L += [f"**At N = 5:** the live claim reads "
              f"{q27a['acc_draw_and_pool_averaged']:.4f} +- "
              f"{q27a['sem_over_draws']:.4f} over {q27a['n_draws']} map draws "
              f"x {q27a['n_pools']} pools, "
              f"{q27a['draws_clearing_0.90']}/{q27a['n_draws']} draws "
              f"clearing, verdict **{q27a['verdict_2sem']}**.", ""]
    if q27f:
        L += [f"**But that is at the MEAN of the measured blockade "
              f"distribution.** Averaged over the distribution a fabricated "
              f"pore actually lands in, N = 5 reads "
              f"{q27f['distribution_averaged']['acc']:.4f}, and only "
              f"{q27f['fraction_of_the_measured_distribution_clearing_0.90']*100:.0f}% "
              f"of that distribution clears 0.90.", ""]
    if q24d:
        L += [f"**Correlated emissions (Q24)** are worth "
              f"{q24d['paired_gain_mean']:+.4f} +- "
              f"{q24d['paired_gain_sem']:.4f} at 91% pink - gate "
              f"+{q24d['gate']}, verdict **{q24d['verdict_2sem']}**."
              + ("" if not q24e or q24e.get("ran") is False else
                 f" With the corrected decoder the smallest N clearing 0.90 "
                 f"is {q24e.get('smallest_N_clearing_0.90')}."), ""]
    return "\n".join(L)


def s_fooling2():
    """Section 10: where I might be fooling myself, for the new blocks."""
    q24b, q24d, q24g = det("Q24B"), det("Q24D"), det("Q24G")
    q25d, q26b, q27d = det("Q25D"), det("Q26B"), det("Q27D")
    L = ["## 10b. WHERE I MIGHT BE FOOLING MYSELF (second brief)", "",
         "In descending order of how much a mistake would cost.", ""]
    items = [
        ("The Q24 hyper-parameters were selected on a held-out set, but the "
         "DECODER FAMILY was not.", "I built three correlated-emission "
         "families, looked at an early probe, and kept the one that looked "
         "best. The held-out selection in Q24B controls the hyper-parameters "
         "inside each family; it does not control my choice of families. If "
         "the gate clears by a small margin, part of that margin is my own "
         "search."
         + ("" if not q24b else
            f" Q24B declared `{q24b.get('declared_overall')}` with a "
            f"selection-set gain of "
            f"{q24b.get('best_gain_on_selection_set')}.")),
        ("The oracle headroom is not an achievable number and it is the most "
         "quotable thing in the section.", "Q24G uses the simulator's own "
         "clean signal. It is an upper bound and nothing else. If it is large "
         "and Q24D is small, the correct reading is 'the estimation problem "
         "is hard', not 'a better decoder is around the corner'."
         + ("" if not q24g else
            f" Headroom at 91% pink: "
            f"{q24g.get('headroom_at_91pc_pink')}.")),
        ("Every alpha_H route multiplier in Q26B is invented.", "The "
         "DIRECTIONS are external evidence - cleaning, passivation and proper "
         "wetting all lower 1/f. The MAGNITUDES are mine, and I composed them "
         "MULTIPLICATIVELY, which assumes they are independent. They are not: "
         "they all act on the same wall. The costing is very likely "
         "optimistic and the shopping lists should be read as an ordering, "
         "not as a budget."),
        ("The replacement scalar in Q25D was validated only over the swept "
         "grid.", "An out-of-sample R^2 on a random half of one grid is a "
         "much weaker claim than 'this scalar orders accuracy'. It says the "
         "scalar interpolates within the range swept. Extrapolating it is "
         "exactly the mistake snr() represented."
         + ("" if not q25d else
            f" Best: {q25d.get('best_scalar')} at "
            f"R^2 {q25d.get('best_r2_out_of_sample')}.")),
        ("P(spec works) uses 8 reads per Latin-hypercube draw.", "That adds "
         "read-level variance to every draw and widens the distribution. It "
         "is the conservative direction, which is why I chose it - but it "
         "means the number is not directly comparable to the 96-read "
         "headline, and quoting them side by side without this sentence "
         "would be misleading."
         + ("" if not q27d else
            f" P = {q27d.get('P_accuracy_ge_0.90')}.")),
        ("The re-read mechanism analysis is the weakest link in the N = 5 "
         "claim and it is not a simulation.", "Q27E's yield costs are "
         "assumed. What is NOT assumed is the structural point: RCA copies "
         "carry COMMON-MODE polymerase errors and the consensus model assumes "
         "independence. If the project quotes N = 5 while planning to deliver "
         "it with RCA, the simulation is measuring the wrong thing entirely."),
        ("I appended 34 items to a running queue and none of them had been "
         "executed when this section was first written.", "Every number above "
         "degrades to NOT RUN rather than to a stale value, and the "
         "pre-registrations were written before any of them ran. But a "
         "pre-registration I wrote after seeing an interactive probe of the "
         "same construction is weaker than one written blind, and Q24's was: "
         "I probed the decoder on 8 reads of one pool before writing the "
         "gate. The +0.03 gate was chosen to be above what that probe "
         "showed (+0.021 on one pool, +0.005 on another), which is the "
         "conservative direction, but it is not a blind pre-registration and "
         "should not be described as one."),
    ]
    for i, (h, b) in enumerate(items, 1):
        L += [f"{i}. **{h}** {b}", ""]
    return "\n".join(L)


def sections():
    return [s_verdict2(), s_q24(), s_q25(), s_q26(), s_q28(), s_q27(),
            s_x2(), s_q29(), s_x1(), s_fooling2()]
