"""Report sections for session 13's NINTH brief -- the 2D route.

  45  the reading-head sweep to w_eff = 1, and whether it closes W1
  46  ionic-liquid braking, and whether it closes W2
  47  the joint three-wall region, and which wall binds first
  48  the Feng validation, and the free-nucleotide-to-polymer gap
  49  MoS2 feasibility outside a lab
  50  the four-way decision

Own module, same reason as the other briefs': a failure to render one brief's
sections must not cost the others. EVERY SECTION DEGRADES TO "NOT RUN" and names
the item id that would fill it. The helpers are LOCAL COPIES of `report13`'s.
"""
from __future__ import annotations

import json

from src.s13.common13 import FINDINGS, RAW13, read_jsonl

NR = "_NOT RUN_"


def raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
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


def fin():
    return {r["id"]: r for r in read_jsonl(FINDINGS)}


def f4(v, nd=4):
    if v is None:
        return "-"
    if isinstance(v, bool):
        return "yes" if v else "no"
    try:
        return f"{float(v):.{nd}f}"
    except (TypeError, ValueError):
        return str(v)


def iv(v, nd=4):
    if not v or not isinstance(v, (list, tuple)) or len(v) != 2:
        return "-"
    if v[0] is None or v[1] is None:
        return "-"
    return f"[{float(v[0]):.{nd}f}, {float(v[1]):.{nd}f}]"


def table(rows, cols, fmt=None):
    if not rows:
        return NR
    fmt = fmt or {}
    out = ["| " + " | ".join(h for _, h in cols) + " |",
           "|" + "|".join("---" for _ in cols) + "|"]
    for r in rows:
        cells = []
        for k, _ in cols:
            v = r.get(k)
            if v is None:
                cells.append("-")
            elif k in fmt:
                try:
                    cells.append(fmt[k](v))
                except Exception:                            # noqa: BLE001
                    cells.append(str(v))
            elif isinstance(v, float):
                cells.append(f"{v:.4f}")
            elif isinstance(v, bool):
                cells.append("yes" if v else "no")
            else:
                cells.append(str(v).replace("|", "/")[:200])
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


F4 = lambda v: f"{v:.4f}"          # noqa: E731
F3 = lambda v: f"{v:.3f}"          # noqa: E731
F2 = lambda v: f"{v:.2f}"          # noqa: E731
F1 = lambda v: f"{v:.1f}"          # noqa: E731
F0 = lambda v: f"{v:.0f}"          # noqa: E731
FE = lambda v: f"{v:.0e}"          # noqa: E731


# ---------------------------------------------------------------------------
def s45():
    f, a, b, c, d, e = (raw("Q60F"), raw("Q60A"), raw("Q60B"), raw("Q60C"),
                        raw("Q60D"), raw("Q60E"))
    out = ["## 45. The reading head: w_eff 7 -> 1, and whether it closes W1",
           "",
           "The model had never simulated a membrane thinner than SiN. "
           "Single-layer MoS2 is ~0.65 nm -- about ONE base -- against the "
           "7-base head at the 2.4 nm effective sensing length Lee MEASURED "
           "and Q54A corrected the live spec to.", ""]

    out += ["### The audit ran first (Q60F)", ""]
    if not f:
        out += [NR + " -- Q60F. The standing anti-self-deception rule puts the "
                     "device-class audit, the channel-vs-decoder parity check "
                     "and the oracle-leakage probe BEFORE any 2D number.", ""]
    else:
        out += [f"{f['n_parameters_audited']} parameters of the 2D "
                f"configuration audited against a single-layer-MoS2 BOM: "
                f"**{f['n_matching']} match, {f['n_mismatched']} MISMATCH, "
                f"{f['n_latent']} latent**.", "",
                f"> {f.get('THE_2D_DEVICE_CLASS_FINDING', '')}", ""]
        p = f.get("parity") or {}
        out += ["**Channel-vs-decoder parity.** Q54A could not make this "
                "distinction -- setting `w` there moved the channel and the "
                "decoder together. Here they move separately.", "",
                table([
                    {"arm": "1-base channel, 1-mer decoder",
                     "acc": p.get("acc_w1_parity")},
                    {"arm": "7-base channel, 7-mer decoder",
                     "acc": p.get("acc_w7_parity")},
                    {"arm": "1-base CHANNEL, 4-mer decoder",
                     "acc": p.get("acc_channel1_decoder4")},
                    {"arm": "7-base CHANNEL, 1-mer decoder",
                     "acc": p.get("acc_channel7_decoder1")},
                ], [("arm", "arm"), ("acc", "de-novo acc")],
                    {"acc": F4}), "",
                f"Gain from the shorter head: **{f4(p.get('gain_from_w1'))}**; "
                f"fraction of it that survives replacing the decoder with a "
                f"4-mer model: **{f4(p.get('fraction_of_the_gain_that_survives_a_4mer_decoder'), 2)}**.",
                "", f"> {p.get('reading', '')}", ""]
        lk = f.get("leakage") or {}
        out += [f"**Oracle-calibration leakage.** Perturbing the decoder's "
                f"noise belief by x0.7 / x1.4 moves accuracy by at most "
                f"**{f4(lk.get('largest_move'))}** against a combined sampling "
                f"sd of {f4(lk.get('combined_sampling_sd'), 5)} "
                f"(moves more than 2 sd: {f4(lk.get('moves_more_than_2_sd'))}).",
                ""]

    out += ["### The sweep (Q60A)", ""]
    if not a:
        out += [NR + " -- Q60A.", ""]
    else:
        g = a.get("THE_GAP") or {}
        out += [f"> {g.get('arithmetic', '')}", "",
                f"**Does w_eff -> 1 close W1 on its own? "
                f"{'YES' if g.get('does_the_head_close_the_gap_on_its_own') else 'NO'}.** "
                f"The head buys a contrast multiplier of "
                f"{f4(g.get('contrast_multiplier_at_w1'), 2)}x against a "
                f"measured s_b gap of {f4(g.get('ratio_on_geometric_means'), 2)}x "
                f"-- {f4(g.get('fraction_of_the_gap_the_head_can_buy'), 2)} of it.",
                ""]
        rows = [r for r in (a.get("rows") or [])
                if r.get("coverage") == 20 and r.get("acc") is not None]
        out += [table(sorted(rows, key=lambda r: (r.get("arm_name", ""),
                                                  r.get("endpoint", ""),
                                                  -(r.get("w_eff") or 0))),
                      [("arm_name", "arm"), ("endpoint", "endpoint"),
                       ("w_eff", "w_eff"), ("L_eff_nm", "L_eff (nm)"),
                       ("s_b_applied", "s_b"), ("single_read_acc", "single"),
                       ("acc", "consensus@20"), ("ctrl", "control"),
                       ("verdict_vs_090", "vs 0.90")],
                      {"L_eff_nm": F2, "s_b_applied": F4,
                       "single_read_acc": F4, "acc": F4, "ctrl": F4}), "",
                f"> {a.get('the_unbought_brake', '')}", ""]
        for arm, per in (a.get("per_arm") or {}).items():
            out += [f"- **{arm}**: best at w=1 {f4(per.get('best_at_w1'))}, "
                    f"best at w=7 {f4(per.get('best_at_w7'))}, delta "
                    f"{f4(per.get('delta_w1_minus_w7'))} "
                    f"({f4(per.get('delta_in_combined_sd'), 1)} combined sd), "
                    f"verdict at w=1 {per.get('verdict_at_w1_vs_090')}"]
        out += [""]

    out += ["### Does 1/sqrt(w) hold to a one-base head? (Q60B)", ""]
    if not b:
        out += [NR + " -- Q60B.", ""]
    else:
        out += [f"> **{b.get('THE_LIMITATION_THAT_IS_THE_HEADLINE', '')}**", "",
                table([{"fit": k, **{kk: vv for kk, vv in (v or {}).items()
                                     if kk in ("b", "rms_residual",
                                               "n_points")}}
                       for k, v in (b.get("measured_fits") or {}).items()],
                      [("fit", "arm | endpoint"), ("b", "exponent b"),
                       ("rms_residual", "residual"), ("n_points", "n")],
                      {"b": F3, "rms_residual": F3}), "",
                f"k-mer count by w: {b.get('n_kmers_by_w')}; mean "
                f"nearest-neighbour gap ratio w=1 over w=7: "
                f"**{f4(b.get('nn_gap_ratio_w1_over_w7'), 1)}x**.", "",
                f"> {b.get('where_an_EXCESS_would_come_from', '')}", ""]

    out += ["### Degeneracy and the systematic ceiling (Q60C)", ""]
    if not c:
        out += [NR + " -- Q60C.", ""]
    else:
        out += [table(c.get("rows") or [],
                      [("endpoint", "endpoint"), ("w_eff", "w_eff"),
                       ("n_kmers", "k-mers"),
                       ("mean_nn_gap_over_level_sd", "nn gap / level sd"),
                       ("per_read_error", "per-read err"),
                       ("consensus_error_one_pore", "1-pore cons err"),
                       ("consensus_error_eight_pores", "8-pore cons err"),
                       ("systematic_fraction", "systematic frac"),
                       ("systematic_at_or_above_ONE", "ceiling?")],
                      {"mean_nn_gap_over_level_sd": F3,
                       "per_read_error": F4, "consensus_error_one_pore": F4,
                       "consensus_error_eight_pores": F4,
                       "systematic_fraction": F3}), "",
                f"Does depth start working again at a 1-base head? "
                f"{(c.get('DOES_DEPTH_START_WORKING_AGAIN') or {}).get('answer_per_endpoint')}",
                "",
                f"> {(c.get('DOES_DEPTH_START_WORKING_AGAIN') or {}).get('why_a_4_ENTRY_TABLE_SHOULD_HELP', '')}",
                ""]

    out += ["### The 2D s_b bracket, kept separate from the SiN one (Q60D)", ""]
    if not d:
        out += [NR + " -- Q60D.", ""]
    else:
        t = d.get("THE_2D_BRACKET") or {}
        s = d.get("THE_SiN_BRACKET_KEPT_SEPARATE") or {}
        out += [table([
            {"bracket": "2D (MoS2 SNR inversion)",
             "s_b": iv(t.get("s_b_interval_at_the_quoted_SNR_15")),
             "mark": t.get("mark")},
            {"bracket": "2D, whole grid",
             "s_b": iv(t.get("s_b_interval_over_the_whole_grid")),
             "mark": t.get("mark")},
            {"bracket": "SiN (bench-measured)",
             "s_b": iv(s.get("s_b_interval")), "mark": s.get("mark")},
            {"bracket": "protein (for reference)",
             "s_b": iv(d.get("protein_bracket_for_reference")),
             "mark": "EXTERNAL EVIDENCE, RANGE ONLY"},
        ], [("bracket", "bracket"), ("s_b", "s_b"), ("mark", "mark")]), "",
            f"> **{d.get('THE_LARGEST_WEAKNESS', '')}**", "",
            f"> {d.get('the_second_weakness', '')}", ""]

    out += ["### The gate (Q60E)", ""]
    if not e:
        out += [NR + " -- Q60E.", ""]
    else:
        r = e.get("THE_REGION") or {}
        out += [f"Region clearing 0.90 de novo at free coverage: "
                f"**{'EMPTY' if r.get('is_empty') else r.get('clearing_points_w_eff_s_b')}**. "
                f"Shallowest clearing coverage: "
                f"{r.get('shallowest_clearing_coverage')}.", "",
                table([r.get("best_point") or {}],
                      [("w_eff", "w_eff"), ("s_b", "s_b"),
                       ("coverage", "coverage"), ("single_read_acc", "single"),
                       ("acc", "de-novo acc"), ("ctrl", "control"),
                       ("sem_over_draws", "sem"),
                       ("verdict_vs_090", "vs 0.90")],
                      {"s_b": F4, "single_read_acc": F4, "acc": F4,
                       "ctrl": F4, "sem_over_draws": F4}), "",
                f"> {r.get('provenance', '')}", "",
                f"> {e.get('what_would_delete_this_region', '')}", ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s46():
    a, b, c, d, e = (raw("Q61A"), raw("Q61B"), raw("Q61C"), raw("Q61D"),
                     raw("Q61E"))
    out = ["## 46. Ionic-liquid braking, and whether it closes W2", "",
           "Q59B found that every number this project has produced rides on an "
           "unbought brake. Feng et al. bought it with chemistry instead of an "
           "enzyme. This section prices that chemistry on both sides -- an "
           "ionic liquid is viscous for the same reason it conducts badly, so "
           "a brake bought this way is paid for in SNR.", ""]

    out += ["### The gradient model (Q61A)", ""]
    if not a:
        out += [NR + " -- Q61A.", ""]
    else:
        out += [table(a.get("rows") or [],
                      [("liquid", "liquid"),
                       ("fraction_in_viscous_phase", "frac viscous"),
                       ("viscosity_ratio_vs_water", "eta / eta_water"),
                       ("slowdown_factor", "slowdown"),
                       ("i_open_scale", "signal x"),
                       ("noise_to_level_penalty", "noise/level x")],
                      {"fraction_in_viscous_phase": F2,
                       "viscosity_ratio_vs_water": F0,
                       "slowdown_factor": F2,
                       "i_open_scale": lambda v: f"{v:.4f}",
                       "noise_to_level_penalty": F2}), "",
                f"> **{a.get('THE_GRADIENT_ARITHMETIC', '')}**", "",
                f"> {a.get('the_dwell_cv_hypothesis', '')}", ""]

    out += ["### The braking optimum, re-derived on a 2D membrane (Q61B)", ""]
    if not b:
        out += [NR + " -- Q61B.", ""]
    else:
        out += [table([r for r in (b.get("rows") or [])
                       if r.get("acc") is not None and r.get("coverage") == 20],
                      [("arm_name", "arm"), ("v_bases", "v (b/s)"),
                       ("f_sample", "f_sample"),
                       ("samples_per_base", "samples/base"),
                       ("acc", "acc@20"), ("ctrl", "control"),
                       ("verdict_vs_090", "vs 0.90")],
                      {"v_bases": FE, "f_sample": FE,
                       "samples_per_base": F2, "acc": F4, "ctrl": F4}), "",
                f"Sessions 7-8 put the optimum at 1000 b/s under "
                f"1/f-dominated SiN noise with a 4-base head. The 2D optimum: "
                f"**{b.get('does_the_optimum_move')}**.", "",
                f"> {b.get('what_the_matched_band_arm_costs', '')}", ""]

    out += ["### Is the gradient enough? (Q61C)", ""]
    if not c:
        out += [NR + " -- Q61C.", ""]
    else:
        g = c.get("THE_GAP") or {}
        out += [table([
            {"quantity": "decades above the optimum, slow unbraked start",
             "value": g.get("decades_from_the_slow_unbraked_start")},
            {"quantity": "decades above the optimum, Feng's fast end",
             "value": g.get("decades_from_Fengs_fast_end")},
            {"quantity": "decades the best ionic-liquid gradient buys",
             "value": g.get("decades_the_best_gradient_buys")},
            {"quantity": "decades everything together buys (OPTIMISTIC)",
             "value": g.get("decades_everything_together_buys")},
            {"quantity": "residual gap, best case",
             "value": g.get("residual_decades_best_case")},
            {"quantity": "residual gap, worst case",
             "value": g.get("residual_decades_worst_case")},
        ], [("quantity", "quantity"), ("value", "decades")],
            {"value": F2}), "",
            f"Closes in the best case: **{f4(g.get('closes_in_the_best_case'))}**; "
            f"in the worst case: **{f4(g.get('closes_in_the_worst_case'))}**.",
            "", f"> {c.get('why_the_product_is_OPTIMISTIC', '')}", "",
            f"> {c.get('the_signal_side', '')}", ""]

    out += ["### Does viscosity regularise the dwell, or only slow it? (Q61D)",
            ""]
    if not d:
        out += [NR + " -- Q61D.", ""]
    else:
        r = d.get("THE_RESIDUAL_COST_OF_NOT_HAVING_A_MOTOR") or {}
        out += [f"At an identical speed, the enzyme's regularised dwell gives "
                f"**{f4(r.get('acc_with_the_enzyme_dwell'))}** and a memoryless "
                f"exponential dwell gives "
                f"**{f4(r.get('acc_with_the_viscosity_dwell'))}** -- a cost of "
                f"**{f4(r.get('accuracy_cost'))}** "
                f"({f4(r.get('cost_in_combined_sd'), 1)} combined sd, inside "
                f"the sampling noise: {f4(r.get('is_it_inside_the_sampling_noise'))}).",
                "", f"> {r.get('what_it_means', '')}", "",
                f"> {d.get('why_this_is_still_an_UPPER_BOUND', '')}", "",
                f"> {d.get('what_would_buy_regularity_without_an_enzyme', '')}",
                ""]

    out += ["### Cost and garage feasibility of the liquids (Q61E)", ""]
    if not e:
        out += [NR + " -- Q61E.", ""]
    else:
        out += [table(e.get("rows") or [],
                      [("liquid", "liquid"), ("viscosity_cP", "eta (cP)"),
                       ("conductivity_mS_cm", "sigma (mS/cm)"),
                       ("price_usd_per_25g", "$ / 25 g"),
                       ("verdict", "verdict"), ("why", "why")],
                      {"viscosity_cP": F0,
                       "conductivity_mS_cm": F2,
                       "price_usd_per_25g": F0}), "",
                f"> **{e.get('THE_BLOCKING_ITEM', '')}**", "",
                f"> {e.get('cost_is_not_the_constraint', '')}", ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s47():
    a, b, c, d = raw("Q62A"), raw("Q62B"), raw("Q62C"), raw("Q62D")
    out = ["## 47. The joint three-wall region, and which wall binds first", "",
           "Each wall has a candidate fix. The device needs all three at once, "
           "and this project has twice optimised an axis that was not binding.",
           ""]
    if not a:
        out += [NR + " -- Q62A. The joint sweep is the item that decides "
                     "whether the 2D route is a device or three separate "
                     "improvements that do not meet.", ""]
    else:
        r = a.get("THE_REGION") or {}
        fit = a.get("fit") or {}
        out += [f"Grid: **{a.get('n_grid_points')}** points "
                f"({a.get('n_readable')} readable in principle), "
                f"**{a.get('n_simulated_configurations')}** simulated at "
                f"coverages {a.get('coverages')}.", "",
                f"**SIMULATED rows clearing 0.90: "
                f"{r.get('n_SIMULATED_rows_clearing_090')}** "
                f"({r.get('n_SIMULATED_rows_unresolved')} unresolved). Region "
                f"empty on simulated points: "
                f"**{f4(r.get('is_empty_on_SIMULATED_points'))}**.", "",
                table([r.get("best_simulated_point") or {}],
                      [("bracket", "s_b bracket"), ("s_b", "s_b"),
                       ("w_eff", "w_eff"), ("slowdown", "brake x"),
                       ("i_white_amp", "amp pA/rtHz"), ("v_bases", "v (b/s)"),
                       ("coverage", "coverage"), ("acc", "acc"),
                       ("ctrl", "control"), ("sem_over_draws", "sem"),
                       ("verdict_vs_090", "vs 0.90")],
                      {"s_b": F4, "slowdown": F0, "v_bases": FE, "acc": F4,
                       "ctrl": F4, "sem_over_draws": F4}), "",
                f"Response-surface fit: R2 {f4(fit.get('r2'), 3)}, residual "
                f"{f4(fit.get('rms_residual'))}, on {fit.get('n_points')} "
                f"simulated points. "
                f"**{r.get('n_PREDICTED_grid_points_at_or_above_090')}** grid "
                f"points are PREDICTED at or above 0.90.", "",
                f"> {r.get('how_to_read_the_two_counts', '')}", ""]
        if r.get("clearing_points"):
            out += ["**The clearing points, simulated:**", "",
                    table(r["clearing_points"],
                          [("bracket", "bracket"), ("s_b", "s_b"),
                           ("w_eff", "w_eff"), ("slowdown", "brake x"),
                           ("i_white_amp", "amp"), ("coverage", "coverage"),
                           ("acc", "acc"), ("ctrl", "ctrl")],
                          {"s_b": F4, "slowdown": F0, "acc": F4,
                           "ctrl": F4}), ""]

    out += ["### The cheapest point in it (Q62B)", ""]
    if not b:
        out += [NR + " -- Q62B.", ""]
    else:
        cfg = b.get("FULL_CONFIGURATION") or {}
        bom = b.get("BOM") or {}
        out += [f"_{b.get('why', '')}_", "",
                table([{"field": k, "value": v} for k, v in cfg.items()],
                      [("field", "field"), ("value", "value")]), "",
                table([{"line": k, "usd": v} for k, v in bom.items()
                       if k.endswith("usd")],
                      [("line", "line"), ("usd", "$")], {"usd": F0}), ""]
        if b.get("reopening_condition_if_empty"):
            ro = b["reopening_condition_if_empty"]
            out += [f"**The region was empty.** Accuracy gap to the gate: "
                    f"{f4(ro.get('accuracy_gap'))}. "
                    f"{ro.get('axis_that_would_close_it_most_cheaply', '')}",
                    ""]

    out += ["### Which wall binds first (Q62C)", ""]
    if not c:
        out += [NR + " -- Q62C.", ""]
    else:
        out += [f"**BINDING FIRST: {c.get('THE_BINDING_WALL')}**", "",
                table(c.get("walls_ranked_by_accuracy_per_realistic_unit")
                      or [],
                      [("wall", "wall"), ("movement_unit", "per"),
                       ("d_acc", "d(acc)"), ("cost_to_move", "cost to move")],
                      {"d_acc": lambda v: f"{v:+.4f}"}), "",
                f"> {c.get('why_the_units_matter', '')}", "",
                f"> {c.get('the_honest_limitation', '')}", ""]

    out += ["### The tolerance stack (Q62D)", ""]
    if not d:
        out += [NR + " -- Q62D.", ""]
    else:
        out += [table(d.get("tolerances") or [],
                      [("axis", "axis"), ("unit", "unit"),
                       ("tolerance_factor", "tolerance"),
                       ("band_from_the_fit_residual", "band"),
                       ("mark", "mark")],
                      {"tolerance_factor": F2,
                       "band_from_the_fit_residual":
                           lambda v: iv(v, 2)}), "",
                f"Tightest: **{d.get('tightest')}**.", "",
                f"> {d.get('how_to_read_a_tolerance', '')}", "",
                f"> {d.get('the_stack', '')}", ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s48():
    a, b, c, d = raw("Q63A"), raw("Q63B"), raw("Q63C"), raw("Q63D")
    out = ["## 48. The Feng validation, and the free-nucleotide-to-polymer gap",
           "",
           "**The caveat that governs this entire section.** Feng et al. "
           "detected nucleotides STATISTICALLY -- single FREE nucleotides in "
           "transient residence -- NOT de-novo sequencing of a threaded "
           "polymer. Nothing here may be cited as evidence of sequencing. What "
           "a pass establishes is that four-base ionic discrimination is "
           "achievable in a 2D solid-state pore, which is real and much "
           "weaker.", ""]
    if not a:
        out += [NR + " -- Q63A.", ""]
    else:
        out += [f"> {a.get('THE_ACQUISITION_PROBLEM', '')}", "",
                table(a.get("rows") or [],
                      [("v_bases_unbraked", "v unbraked"),
                       ("fraction_in_viscous_phase", "frac viscous"),
                       ("slowdown", "slowdown"),
                       ("v_bases_after_the_brake", "v after brake"),
                       ("samples_per_base_at_16kHz", "samples/base @16 kHz"),
                       ("i_dc_pA", "I_dc (pA)"),
                       ("noise_to_level", "noise/level")],
                      {"v_bases_unbraked": FE, "fraction_in_viscous_phase": F2,
                       "slowdown": F1, "v_bases_after_the_brake": FE,
                       "samples_per_base_at_16kHz": lambda v: f"{v:.2e}",
                       "i_dc_pA": F0, "noise_to_level": F3}), "",
                f"> {a.get('why_this_target_is_harder_than_the_previous_two', '')}",
                ""]

    out += ["### The gate: four separable levels (Q63B)", ""]
    if not b:
        out += [NR + " -- Q63B.", ""]
    else:
        g = b.get("GATE") or {}
        out += [f"**Metric {f4(g.get('value'), 0)} separable levels against a "
                f"gate of {f4(g.get('gate'), 0)} -- "
                f"{'PASS' if g.get('passes') else 'FAIL'}.**", "",
                table([{"n_event_samples": k, **v}
                       for k, v in (b.get("by_event_samples") or {}).items()],
                      [("n_event_samples", "samples/event"),
                       ("n_separable_levels_min", "min separable"),
                       ("n_separable_levels_mean", "mean separable"),
                       ("min_gap_in_sigma", "min gap (sigma)"),
                       ("four_way_accuracy", "4-way acc"),
                       ("shuffled_control", "control")],
                      {"n_separable_levels_mean": F2, "min_gap_in_sigma": F2,
                       "four_way_accuracy": F3, "shuffled_control": F3}), "",
                table([{"frac": k, **v}
                       for k, v in (b.get("by_viscous_fraction") or {}).items()],
                      [("frac", "viscous fraction"),
                       ("n_separable_levels_min", "min separable"),
                       ("min_gap_in_sigma", "min gap (sigma)"),
                       ("four_way_accuracy", "4-way acc")],
                      {"min_gap_in_sigma": F2, "four_way_accuracy": F3}), "",
                f"> {b.get('why_the_viscous_fraction_is_swept', '')}", ""]

    out += ["### Does the validation constrain anything? (Q63C)", ""]
    if not c:
        out += [NR + " -- Q63C.", ""]
    else:
        v = c.get("IS_THE_VALIDATION_VACUOUS") or {}
        out += [f"**{f4(c.get('n_passing'), 0)} of {f4(c.get('n_points'), 0)} "
                f"swept points reproduce four separable levels "
                f"({f4(c.get('fraction_of_the_swept_region_that_passes'), 2)}). "
                f"Vacuous: {f4(v.get('answer'))}.**", "",
                f"> {v.get('criterion', '')}", ""]
        lb = c.get("the_independent_lower_bound_on_2D_s_b")
        if lb:
            out += [f"**An independent lower bound on 2D s_b.** The lowest s_b "
                    f"that still separates four levels at a 1-base head is "
                    f"**{f4(lb.get('min_s_b_that_still_separates_four_levels'), 5)}**. "
                    f"{lb.get('mark', '')}", "",
                    f"_Caveat: {lb.get('caveat', '')}_", ""]

    out += ["### THE GAP THAT MATTERS (Q63D)", ""]
    if not d:
        out += [NR + " -- Q63D.", ""]
    else:
        comp = d.get("THE_COMPONENTS_OF_THE_GAP") or {}
        tot = d.get("TOTAL_ACCURACY_COST_OF_THE_TRANSITION") or {}
        out += [table([{"component": k, "cost": (v or {}).get("cost"),
                        "why": (v or {}).get("why")}
                       for k, v in comp.items()],
                      [("component", "component"), ("cost", "accuracy cost"),
                       ("why", "why")],
                      {"cost": lambda x: f"{x:+.4f}"}), "",
                f"**Total cost of the transition: "
                f"{f4(tot.get('value'))}** "
                f"({f4(tot.get('in_combined_sd'), 1)} combined sd), from "
                f"free-nucleotide four-way classification to threaded "
                f"single-read base accuracy with neighbours; de-novo consensus "
                f"at depth then lands at {f4(tot.get('and_then_to_the_goal'))}.",
                "",
                f"> **{d.get('WHAT_IS_NOT_IN_THIS_NUMBER_AND_MAKES_IT_A_LOWER_BOUND', '')}**",
                "",
                f"> **{d.get('THE_SENTENCE_THIS_ITEM_EXISTS_TO_EARN', '')}**",
                ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s49():
    a, b, c, d = raw("Q64A"), raw("Q64B"), raw("Q64C"), raw("Q64D")
    out = ["## 49. MoS2 feasibility outside a lab", "",
           "_Every number in this section is ASSUMED unless its row says "
           "otherwise. **No vendor was queried and no catalogue was read.** "
           "That is stated rather than hedged, because a sourcing table that "
           "looks like it came from a supplier and did not is the most "
           "dangerous output this project can produce -- someone would order "
           "from it._", ""]

    out += ["### Sourcing (Q64A)", ""]
    out += [NR + " -- Q64A." if not a else
            table(a.get("rows") or [],
                  [("route", "route"), ("form", "form"),
                   ("usd_per_chip", "$ / chip"),
                   ("min_order_usd", "min order $"),
                   ("garage", "garage?"), ("risk", "main risk")],
                  {"usd_per_chip": F0, "min_order_usd": F0}), ""]
    if a:
        out += [f"> {a.get('the_honest_position', '')}", "",
                f"> {a.get('what_would_settle_it', '')}", ""]

    out += ["### Pore fabrication -- and the finding that matters (Q64B)", ""]
    if not b:
        out += [NR + " -- Q64B.", ""]
    else:
        out += [f"> **{b.get('THE_FINDING', '')}**", "",
                table(b.get("rows") or [],
                      [("route", "route"),
                       ("transfers_to_MoS2", "works in MoS2?"),
                       ("in_bom", "in BOM?"),
                       ("size_control", "size control"),
                       ("verdict", "verdict")]), "",
                f"**The replacement:** "
                f"{(b.get('THE_REPLACEMENT') or {}).get('route')} -- "
                f"{(b.get('THE_REPLACEMENT') or {}).get('why_it_is_still_hopeful', '')}",
                "", f"_Mark: {(b.get('THE_REPLACEMENT') or {}).get('mark', '')}_",
                "", f"> {b.get('the_order_to_try_things_in', '')}", ""]

    out += ["### Handling (Q64C)", ""]
    if not c:
        out += [NR + " -- Q64C.", ""]
    else:
        out += [table(c.get("rows") or [],
                      [("step", "step"), ("in_bom", "in BOM?"),
                       ("assumed_yield", "assumed yield"),
                       ("what_fails", "what fails")],
                      {"assumed_yield": F2}), "",
                f"Compound yield **{f4(c.get('compound_yield_per_chip'), 3)}**, "
                f"i.e. about **{f4(c.get('chips_per_working_pore'), 0)} chips "
                f"per working pore**.", "",
                f"> **{c.get('the_new_failure_mode_the_SiN_path_does_not_have', '')}**",
                ""]

    out += ["### The 2D BOM and the verdict (Q64D)", ""]
    if not d:
        out += [NR + " -- Q64D.", ""]
    else:
        out += [table(d.get("BOM_lines") or [],
                      [("line", "line"), ("usd", "$"), ("mark", "mark")],
                      {"usd": F0}), "",
                f"**Total ${f4(d.get('total_usd'), 0)}**; material cost per "
                f"WORKING device about "
                f"${f4(d.get('material_cost_per_WORKING_device'), 0)}.", "",
                f"## VERDICT: {d.get('VERDICT')}", "",
                f"{d.get('why', '')}", "",
                f"> **THE SINGLE BLOCKING ITEM.** "
                f"{d.get('THE_SINGLE_BLOCKING_ITEM', '')}", "",
                f"> {d.get('why_ONE_blocking_item_and_not_three', '')}", "",
                f"> {d.get('what_a_bench_session_should_do_first', '')}", ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s50():
    a, b, c, d = raw("Q65A"), raw("Q65B"), raw("Q65C"), raw("Q65D")
    out = ["## 50. The four-way decision", "",
           "A: protein pore + low-noise front end. B: MoS2 + ionic liquid + "
           "low-noise front end. C: SiN solid-state, coarse tasks and designed "
           "barcodes. D: stop. This SUPERSEDES Q57A-Q57C, which decided among "
           "three paths before the 2D route existed.", ""]
    if not a:
        out += [NR + " -- Q65A.", ""]
    else:
        comp = a.get("COMPLETENESS") or {}
        if not comp.get("is_a_full_decision", True):
            out += [f"> **PARTIAL DECISION.** Inputs missing: "
                    f"{', '.join(comp.get('inputs_MISSING') or [])}. "
                    f"{comp.get('how_to_read_a_partial_decision', '')}", ""]
        out += [table(a.get("rows") or [],
                      [("path", "path"), ("cost_usd", "$"),
                       ("difficulty", "difficulty"),
                       ("accuracy_interval", "accuracy"),
                       ("highest_rung", "highest rung"),
                       ("P_works", "P(works)"),
                       ("time_to_first_result_days", "days"),
                       ("single_blocking_risk", "blocking risk")],
                      {"cost_usd": F0, "P_works": F3,
                       "accuracy_interval": lambda v: iv(v),
                       "time_to_first_result_days": F0}), "",
                f"> {a.get('the_evidence_grade_problem', '')}", "",
                f"> {a.get('why_P_works_is_not_the_whole_decision', '')}", ""]
        for r in (a.get("rows") or []):
            fs = r.get("P_factors") or []
            if fs:
                out += [f"**{r['path']}** P(works) factors: " +
                        "; ".join(f"{x['factor']} = {x['p']:.2f}"
                                  for x in fs), ""]

    out += ["### The recommendation", ""]
    e = raw("Q65E")
    if e:
        # Q65E re-applies the SAME rule after every other block has drained and
        # supersedes Q65B, which can be written early on partial evidence.
        out += [f"_Q65B ran at "
                f"{f4(b.get('COMPLETENESS', {}).get('fraction_present') if b else None, 2)} "
                f"completeness and said {b.get('RECOMMENDATION') if b else '-'}; "
                f"Q65E re-applied the same rule at "
                f"{f4(e.get('completeness_now'), 2)} completeness. Changed: "
                f"**{f4(e.get('RECOMMENDATION_CHANGED'))}**. "
                f"{e.get('what_changed_it', '')}_", ""]
        b = e
    if not b:
        out += [NR + " -- Q65B.", ""]
    else:
        out += [f"# {b.get('RECOMMENDATION')}", "",
                f"**{b.get('IN_ONE_SENTENCE', '')}**", "",
                f"_The rule, stated before the numbers were read: "
                f"{b.get('the_rule_stated_before_the_numbers', '')}_", "",
                table([{"path": k, "why_it_loses": v} for k, v in
                       (b.get("why_the_other_three_lose") or {}).items()],
                      [("path", "path"), ("why_it_loses", "why")]), "",
                f"> {b.get('what_would_change_this_recommendation', '')}", ""]

    out += ["### The one-page handoff (Q65C)", ""]
    if not c:
        out += [NR + " -- Q65C.", ""]
    else:
        out += ["**BUY**", "",
                table(c.get("BUY") or [],
                      [("item", "item"), ("usd", "$"), ("why", "why")],
                      {"usd": F0}), "",
                f"Total: **${f4(c.get('buy_total_usd'), 0)}**", "",
                "**MEASURE, IN THIS ORDER**", "",
                table(c.get("MEASURE_IN_THIS_ORDER") or [],
                      [("order", "#"), ("measurement", "measurement"),
                       ("cost_usd", "$"), ("days", "days"),
                       ("decides", "decides"), ("STOP_IF", "STOP IF")],
                      {"cost_usd": F0, "days": F1}), "",
                "**WHAT THE DEVICE IS GOOD FOR AT EACH TIER**", "",
                table(c.get("WHAT_THE_DEVICE_IS_GOOD_FOR_AT_EACH_TIER") or [],
                      [("tier", "tier"), ("tasks", "tasks"),
                       ("requires", "requires")]), "",
                f"> {c.get('how_to_read_this_page', '')}", ""]

    out += ["### Can further simulation change this? (Q65D)", ""]
    if not d:
        out += [NR + " -- Q65D.", ""]
    else:
        q = d.get("CAN_FURTHER_SIMULATION_CHANGE_THE_RECOMMENDATION") or {}
        out += [f"**Answer: {'YES' if q.get('answer') else 'NO'}.**", "",
                f"> {q.get('statement', '')}", "",
                f"> {q.get('the_one_exception', '')}", "",
                table(d.get("deciders") or [],
                      [("path", "path"),
                       ("deciding_quantity", "deciding quantity"),
                       ("obtainable_by_simulation", "by simulation?"),
                       ("why", "why")]), "",
                "**The bench measurements now worth more than any compute:**",
                "",
                table(d.get("bench_measurements_ranked") or [],
                      [("rank", "#"), ("measurement", "measurement"),
                       ("cost_usd", "$"), ("days", "days"),
                       ("decides", "decides")],
                      {"cost_usd": F0, "days": F1}), "",
                f"> **{d.get('THE_SENTENCE', '')}**", "",
                f"> {d.get('what_this_does_NOT_say', '')}", ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def sections():
    out = []
    for fn in (s45, s46, s47, s48, s49, s50):
        try:
            out.append(fn())
        except Exception as e:                               # noqa: BLE001
            out.append(f"_Section {fn.__name__} failed to render: "
                       f"{type(e).__name__}: {e}. The findings themselves are "
                       f"unaffected and are in results/s13/findings13.jsonl._\n")
    return out
