"""Report sections for session 13's TENTH brief -- close the gate and decide.

  51  context hygiene, the archive audit, and the joint-region verdict
  52  the bench protocol, with the EVI ranking
  53  MoS2 sourcing and feasibility after the CBD blocker
  54  the four-way decision and the recommendation

Own module, same reason as the other briefs': a failure to render one brief's
sections must not cost the others. EVERY SECTION DEGRADES TO "NOT RUN" and names
the item id that would fill it. The helpers are LOCAL COPIES of `report13`'s.
"""
from __future__ import annotations

import json

from src.s13.common13 import RAW13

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


def f4(v, nd=4):
    if v is None:
        return "-"
    if isinstance(v, bool):
        return "yes" if v else "no"
    try:
        return f"{float(v):.{nd}f}"
    except (TypeError, ValueError):
        return str(v)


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
                cells.append(str(v).replace("|", "/").replace("\n", " ")[:220])
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


F4 = lambda v: f"{v:.4f}"          # noqa: E731
F3 = lambda v: f"{v:.3f}"          # noqa: E731
F2 = lambda v: f"{v:.2f}"          # noqa: E731
F1 = lambda v: f"{v:.1f}"          # noqa: E731
F0 = lambda v: f"{v:.0f}"          # noqa: E731
USD = lambda v: f"${float(v):,.0f}"                          # noqa: E731


# ---------------------------------------------------------------------------
def s51():
    a, b, c, d = raw("Q66A"), raw("Q66B"), raw("Q66C"), raw("Q66D")
    ga, gb, gc, gd = raw("Q67A"), raw("Q67B"), raw("Q67C"), raw("Q67D")
    out = ["## 51. Context hygiene, the archive audit, and the "
           "JOINT-REGION VERDICT", "",
           "The expensive half of this section is one word. The cheap half "
           "pays every future session and is put first because it took "
           "minutes.", ""]

    # --- Q66 ---------------------------------------------------------------
    out += ["### 51.1 HANDOFF.md (Q66A-Q66D)", ""]
    if not a:
        out += [NR + " -- Q66A.", ""]
    else:
        sc = a.get("size_comparison") or {}
        out += [f"`HANDOFF.md` is **{a.get('line_count')} lines** against a "
                f"hard cap of {a.get('cap')}, "
                f"{sc.get('HANDOFF.md_bytes')} bytes against report13.md's "
                f"{sc.get('report13.md_bytes')} -- a "
                f"**{f4(a.get('orientation_cost_reduction_x'), 0)}x** "
                f"reduction in what a session must read before it can act. "
                f"Contract: {'HELD' if a.get('contract_ok') else 'BROKEN'} "
                f"({len(a.get('sections_missing') or [])} missing, "
                f"{len(a.get('sections_not_permitted') or [])} outside the "
                f"permitted list).", "",
                f"> {a.get('what_is_banned_from_it', '')}", ""]
    if b:
        out += [f"**The pointer (Q66B):** "
                f"{'PRESENT' if b.get('pointer_present') else 'ABSENT'} in "
                f"report13.md's head. {b.get('why_a_pointer_and_not_a_move', '')}",
                ""]
    out += ["### 51.2 The archive audit (Q66C)", ""]
    if not c:
        out += [NR + " -- Q66C.", ""]
    else:
        out += [f"**{c.get('THE_ANSWER', '')}**", "",
                table([{"kind": "READ, reachable from the manifest",
                        "n": c.get("n_READ_reachable"),
                        "meaning": "would be BROKEN by the move. Gate: 0."},
                       {"kind": "READ, in unreachable legacy code",
                        "n": c.get("n_READ_unreachable"),
                        "meaning": "src/analyze*, src/reg, src/auto, "
                                   "src/s10-s12. Not in PARTS; never imported "
                                   "by this manifest."},
                       {"kind": "WRITE/CREATE, reachable",
                        "n": c.get("n_WRITE_reachable"),
                        "meaning": "writes, not reads. Cannot break."},
                       {"kind": "MENTION", "n": c.get("n_MENTION"),
                        "meaning": "a citation in a docstring or a provenance "
                                   "string. Not a dependency."}],
                      [("kind", "hit class"), ("n", "n"),
                       ("meaning", "what it means")]), ""]
        se = c.get("import_side_effects_found") or []
        if se:
            out += ["**One real side effect, reported rather than patched.**",
                    "",
                    table(se, [("module", "module"), ("directory", "dir"),
                               ("effect", "effect"), ("why_not", "why not "
                                                                 "repointed")]),
                    ""]
        if c.get("discrepancy_with_the_brief"):
            out += [f"**Discrepancy with the brief.** "
                    f"{c['discrepancy_with_the_brief']}", ""]
    if d:
        out += ["### 51.3 The standing rule (Q66D)", "",
                table(d.get("rules") or [], [("rule", "rule"),
                                             ("how_to_comply", "how to comply")]),
                ""]

    # --- Q67 ---------------------------------------------------------------
    out += ["### 51.4 The two penalties, as measured (Q67A)", ""]
    if not ga:
        out += [NR + " -- Q67A.", ""]
    else:
        n = ga.get("THE_NETTING") or {}
        out += [f"> {n.get('arithmetic', '')}", "",
                table([{"quantity": "contrast gain at w = 1 (sqrt(7))",
                        "value": n.get("contrast_gain_at_w1"),
                        "mark": "MODELLED (Q49D); NOT in the simulator"},
                       {"quantity": "thin-membrane 1/f cost at w = 1",
                        "value": n.get("noise_cost_at_w1"),
                        "mark": "MEASURED here (cell60.screen)"},
                       {"quantity": "NET multiplier",
                        "value": n.get("net_multiplier"), "mark": "derived"},
                       {"quantity": "measured class gap (solid-state vs "
                                    "protein)",
                        "value": n.get("measured_class_gap"),
                        "mark": "MEASURED (Q60A)"},
                       {"quantity": "fraction of the gap the head closes",
                        "value": n.get("fraction_of_the_gap_closed"),
                        "mark": "vs "
                                + f4(n.get("what_Q60A_reported_without_the_cost"),
                                     3)
                                + " reported before the cost was on the "
                                  "ledger"}],
                      [("quantity", "quantity"), ("value", "value"),
                       ("mark", "mark")], {"value": F3}), ""]
        p2 = ga.get("PENALTY_2_viscosity_brake_series_cap") or {}
        out += ["**The brake, under the series cap.** "
                f"`{p2.get('form', '')}`, limit `{p2.get('limit', '')}`.", "",
                f"> {p2.get('reading_of_the_limit', '')}", "",
                f"{p2.get('what_that_means_physically', '')}", "",
                table([{"f": k.split("=")[-1], "cap": v}
                       for k, v in (p2.get("ceiling_by_f") or {}).items()],
                      [("f", "fraction of the path in the viscous phase"),
                       ("cap", "maximum slowdown, ANY liquid")],
                      {"cap": F1}), ""]
        pk = ga.get("PENALTY_1_thin_membrane_1f_cost") or {}
        out += [f"_{pk.get('note_the_ratio_is_flat_in_s_b', '')}_", "",
                f"_The brief quoted the pair "
                f"{(pk.get('brief_quoted') or {}).get('w7')} -> "
                f"{(pk.get('brief_quoted') or {}).get('w1')}. That pair is not "
                f"on disk in this tree; the measured ratio is reported beside "
                f"it and the LARGER of the two is used throughout._", ""]

    out += ["### 51.5 THE VERDICT (Q67B)", ""]
    if not gb:
        out += [NR + " -- Q67B. **This is the decision blocker and it is "
                     "unanswered until this item runs.**", ""]
    else:
        out += [f"# {gb.get('VERDICT', '?')}", "",
                f"{gb.get('ONE_SENTENCE', '')}", "",
                table([{"stage": "SIMULATED rows examined",
                        "n": gb.get("n_simulated_rows_examined")},
                       {"stage": "clearing 0.90 BEFORE the audits",
                        "n": gb.get("n_clearing_before_the_audits")},
                       {"stage": "surviving all four audits",
                        "n": gb.get("n_surviving_all_four")}],
                      [("stage", "stage"), ("n", "n")]), "",
                "**The four checks.**", ""]
        out += [f"- {x}" for x in (gb.get("the_four_checks") or [])]
        out += ["", f"**What killed the rest:** "
                    f"{gb.get('what_killed_the_others') or 'nothing'}", ""]
        m = gb.get("THE_MONOLAYER_RESULT") or {}
        out += ["**The monolayer result, which is the real headline.**", "",
                f"> {m.get('why_this_is_the_headline', '')}", ""]
        bm = m.get("best_w1_point") or {}
        if bm:
            out += [f"Best w_eff = 1 point anywhere in the 2D grid: "
                    f"**{f4(bm.get('acc'))} +- {f4(bm.get('sem'))}** at "
                    f"s_b {f4(bm.get('s_b'))}, coverage {bm.get('coverage')} "
                    f"-- {f4(m.get('margin_below_the_gate_in_combined_sd'), 1)} "
                    f"combined sd BELOW the gate.", ""]
        if gb.get("survivors"):
            out += ["**Survivors.**", "",
                    table(gb["survivors"],
                          [("source", "item"), ("w_eff", "w"), ("s_b", "s_b"),
                           ("coverage", "cov"), ("acc", "acc"), ("sem", "sem"),
                           ("ctrl", "control")],
                          {"s_b": F4, "acc": F4, "sem": F4, "ctrl": F4}), ""]
        out += [f"_{gb.get('what_would_reopen_it', '')}_", ""]

    out += ["### 51.6 The cheapest point and the binding wall (Q67C)", ""]
    if not gc:
        out += [NR + " -- Q67C.", ""]
    elif gc.get("REGION") == "EMPTY":
        out += [f"Region **EMPTY**. {gc.get('what_this_item_reports_instead', '')}",
                "", f"**The one axis:** "
                    f"{(gc.get('the_one_axis') or {}).get('axis')} -- "
                    f"{(gc.get('the_one_axis') or {}).get('amount')} "
                    f"({(gc.get('the_one_axis') or {}).get('measurement')})", ""]
    else:
        cp = gc.get("cheapest_point") or {}
        out += [table([{"axis": k, "value": v} for k, v in cp.items()],
                      [("axis", "axis"), ("value", "value")]), "",
                table(gc.get("BOM_lines") or [],
                      [("line", "line"), ("usd", "USD"), ("mark", "mark")],
                      {"usd": USD}), "",
                f"**Total {USD(gc.get('total_usd') or 0)}.**", "",
                f"**BINDING WALL: {gc.get('THE_BINDING_WALL', '?')}.** "
                f"{gc.get('why_that_one', '')}", "",
                table(gc.get("walls") or [],
                      [("wall", "wall"), ("movement_unit", "movement unit"),
                       ("can_it_be_bought", "buyable?"),
                       ("how_well_is_it_known", "how well known")]), "",
                f"> {gc.get('THE_CAVEAT_THAT_OUTWEIGHS_THE_PRICE', '')}", ""]

    out += ["### 51.7 Q60B is a simulator limitation, not an exponent (Q67D)",
            ""]
    if not gd:
        out += [NR + " -- Q67D.", ""]
    else:
        out += [f"> {gd.get('THE_HEADLINE_IS_THE_LIMITATION', '')}", "",
                "**The two arms, reported separately. They may never be "
                "summed or averaged.**", "",
                table(gd.get("arms_reported_SEPARATELY") or [],
                      [("arm", "arm"), ("endpoint", "endpoint"),
                       ("b_exponent", "fitted b"),
                       ("rms_residual", "rms resid"),
                       ("what_the_exponent_means", "what it means")],
                      {"b_exponent": F4, "rms_residual": F4}), "",
                f"_{gd.get('why_they_may_never_be_summed_or_averaged', '')}_",
                "",
                "**What would derive contrast from geometry.**", "",
                table(gd.get("WHAT_WOULD_BE_NEEDED_TO_DERIVE_CONTRAST_FROM_GEOMETRY")
                      or [],
                      [("requirement", "requirement"), ("cost", "cost"),
                       ("mark", "mark")]), "",
                f"> {gd.get('the_honest_position', '')}", ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s52():
    a, b, c, d, e, f = (raw("Q68A"), raw("Q68B"), raw("Q68C"), raw("Q68D"),
                        raw("Q68E"), raw("Q68F"))
    out = ["## 52. The bench protocol for the path-independent rig", "",
           "The front end, the cell, the electrodes, the ADC and the CBD "
           "voltage path are common to every surviving path and are being "
           "built now, before the path decision. This is what they measure.",
           ""]

    out += ["### 52.1 M1 -- noise PSD versus bias (Q68A)", ""]
    if not a:
        out += [NR + " -- Q68A.", ""]
    else:
        p = a.get("protocol") or {}
        out += [f"**Settles:** {a.get('settles', '')}", "",
                table([{"k": "bias points (mV)",
                        "v": ", ".join(str(x) for x in
                                       p.get("bias_points_mV") or [])},
                       {"k": "polarity", "v": p.get("polarity")},
                       {"k": "record length", "v": f"{p.get('record_length_s')} s "
                                                   f"per point"},
                       {"k": "why that length", "v": p.get("why_60_s")},
                       {"k": "bandwidth",
                        "v": str((p.get("bandwidth") or {}).get("note"))},
                       {"k": "total acquisition",
                        "v": p.get("n_events_or_records")},
                       {"k": "cost", "v": f"${p.get('cost_usd', 0):.0f} -- "
                                          f"{p.get('why_free', '')}"}],
                      [("k", "item"), ("v", "protocol")]), "",
                "**The fit.**", ""]
        for k in ("step_1", "step_2", "step_3", "step_4"):
            if (p.get("fit") or {}).get(k):
                out += [f"- {p['fit'][k]}"]
        out += ["", "**What each outcome means.**", "",
                table(a.get("outcomes") or [],
                      [("n_range", "fitted n"), ("means", "means"),
                       ("mult_frac_implied", "mult_frac"),
                       ("what_it_changes", "what it changes")]), "",
                f"> **The control that makes it a measurement.** "
                f"{a.get('the_control_that_makes_it_a_measurement', '')}", ""]

    out += ["### 52.2 M2 -- open-pore conductance as a proxy for L_eff (Q68B)",
            ""]
    if not b:
        out += [NR + " -- Q68B.", ""]
    else:
        rp = b.get("REQUIRED_PRECISION_IF_d_IS_KNOWN") or {}
        out += [table(b.get("rows") or [],
                      [("L_eff_nm", "L_eff (nm)"), ("w_implied", "w implied"),
                       ("G_nS", "G (nS)"), ("I_at_200mV_pA", "I @200 mV (pA)")],
                      {"G_nS": F2, "I_at_200mV_pA": F0, "L_eff_nm": F1}), "",
                f"**Required precision, if d were known:** "
                f"{f4(rp.get('separation_pct'), 0)}% separation between "
                f"L = 2 nm and L = 6 nm; achievable precision "
                f"{f4(rp.get('achievable_precision_pct'), 2)}%. "
                f"{rp.get('verdict', '')}", "",
                "**And it still does not work.**", ""]
        dg = b.get("THE_DEGENERACY_THAT_IS_THE_REAL_ANSWER") or {}
        out += [f"> {dg.get('statement', '')}", "",
                table(dg.get("locus_at_fixed_G") or [],
                      [("L_eff_nm", "L_eff (nm)"),
                       ("d_nm_giving_the_same_G", "d giving the SAME G (nm)"),
                       ("area_ratio_blockade_proxy", "blockade proxy")],
                      {"L_eff_nm": F1, "d_nm_giving_the_same_G": F3,
                       "area_ratio_blockade_proxy": F3}), "",
                "**What breaks the degeneracy.**", "",
                table(dg.get("what_breaks_it") or [],
                      [("handle", "handle"), ("how", "how"), ("cost", "cost"),
                       ("mark", "mark")]), "",
                "**Pass/fail.**", "",
                table(b.get("PASS_FAIL") or [],
                      [("threshold", "threshold"), ("verdict", "verdict")]), ""]

    out += ["### 52.3 M3 -- the blockade histogram (Q68C)", ""]
    if not c:
        out += [NR + " -- Q68C.", ""]
    else:
        p = c.get("protocol") or {}
        out += [f"> {c.get('why_this_is_the_first_direct_test', '')}", "",
                "**Two templates, and the control comes first.**", "",
                table(p.get("templates") or [],
                      [("template", "template"), ("purpose", "purpose"),
                       ("why_it_is_first", "why")]), "",
                f"**Separation:** `{(p.get('separation') or {}).get('form', '')}` "
                f"-- {(p.get('separation') or {}).get('note', '')}", "",
                "**Events required.**", "",
                table(p.get("events_needed") or [],
                      [("n_events", "N events"),
                       ("relative_sd_of_an_sd_estimate", "rel sd of the sd"),
                       ("sigma_separating_the_bracket_endpoints",
                        "sigma separating [0.0141, 0.0266]"),
                       ("sem_on_the_blockade_mean", "sem on the blockade")],
                      {"relative_sd_of_an_sd_estimate": F4,
                       "sigma_separating_the_bracket_endpoints": F1,
                       "sem_on_the_blockade_mean": F4}), "",
                f"**N for a 5-sigma call on the bracket: "
                f"{p.get('n_events_for_a_5_sigma_call_on_the_bracket')}.** "
                f"Cost ${p.get('cost_usd', 0):.0f} ({p.get('cost_note', '')})",
                "", "**Pass/fail.**", ""]
        pf = c.get("PASS_FAIL") or {}
        out += [table([{"quantity": "blockade fraction",
                        "confirms": (pf.get("blockade") or {}).get("confirms"),
                        "falsifies": (pf.get("blockade") or {}).get("falsifies")},
                       {"quantity": "s_b",
                        "confirms": (pf.get("s_b") or {}).get("confirms"),
                        "falsifies": (pf.get("s_b") or {}).get("falsifies_low")}],
                      [("quantity", "quantity"), ("confirms", "CONFIRMS"),
                       ("falsifies", "FALSIFIES")]), "",
                f"> **REOPENS SiN DE NOVO:** "
                f"{(pf.get('s_b') or {}).get('REOPENS_SiN_DE_NOVO', '')}", "",
                f"_{(pf.get('s_b') or {}).get('the_awkward_middle', '')}_", ""]

    out += ["### 52.4 Confirms / falsifies / reopens (Q68D)", ""]
    if not d:
        out += [NR + " -- Q68D.", ""]
    else:
        out += [table(d.get("rows") or [],
                      [("measurement", "measurement"),
                       ("CONFIRMS_the_model", "CONFIRMS"),
                       ("FALSIFIES_the_model", "FALSIFIES"),
                       ("REOPENS_SiN_de_novo", "REOPENS SiN de novo"),
                       ("reopening_strength", "strength")]), "",
                f"> {d.get('the_asymmetry_worth_noticing', '')}", "",
                f"**{d.get('what_is_NOT_on_this_list_and_should_be', '')}**", ""]

    out += ["### 52.5 EVI ranking (Q68E)", ""]
    if not e:
        out += [NR + " -- Q68E.", ""]
    else:
        out += [f"P(useful device), prior: **{f4(e.get('P_useful_device_prior'))}**. "
                f"{e.get('form', '')}", "",
                table(e.get("factor_model") or [],
                      [("key", "factor"), ("p", "prior"), ("what", "what"),
                       ("settled_by", "settled by"),
                       ("prior_mark", "mark")], {"p": F2}), "",
                table(e.get("rows") or [],
                      [("rank", "rank"), ("measurement", "measurement"),
                       ("cost_usd", "cost"),
                       ("P_useful_if_favourable", "P if favourable"),
                       ("P_useful_if_unfavourable", "P if not"),
                       ("variance_in_P_resolved", "variance resolved")],
                      {"P_useful_if_favourable": F4,
                       "P_useful_if_unfavourable": F4,
                       "variance_in_P_resolved": F4, "cost_usd": F0}), "",
                f"**THE SINGLE MEASUREMENT: {e.get('THE_ANSWER', '')}.** "
                f"{e.get('why', '')}", "",
                f"> {e.get('the_ranking_rule', '')}", "",
                f"> {e.get('the_free_one', '')}", ""]

    out += ["### 52.6 What else the rig measures for nothing (Q68F)", ""]
    if not f:
        out += [NR + " -- Q68F.", ""]
    else:
        out += [table(f.get("rows") or [],
                      [("rank", "#"), ("measurement", "measurement"),
                       ("settles", "settles"), ("current_mark", "current mark"),
                       ("marginal_cost_usd", "marginal cost"),
                       ("free_byproduct_of", "by-product of")],
                      {"marginal_cost_usd": USD}), "",
                f"> {f.get('THE_POINT', '')}", "",
                f"**{f.get('the_one_that_should_be_promoted', '')}**", "",
                "**What still cannot be measured on this rig.**", ""]
        out += [f"- {x}" for x in
                (f.get("what_still_cannot_be_measured_on_this_rig") or [])]
        out += [""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s53():
    a, b = raw("Q69A"), raw("Q69B")
    out = ["## 53. MoS2 sourcing and feasibility, after the CBD blocker", ""]
    if not a:
        out += [NR + " -- Q69A.", ""]
    else:
        out += [f"> {a.get('THE_BLOCKER_RESTATED', '')}", "",
                table(a.get("rows") or [],
                      [("route", "route"),
                       ("named_candidates", "named candidates"),
                       ("usd_per_chip", "$/chip"),
                       ("min_order_usd", "min order"),
                       ("equipment_beyond_the_BOM", "beyond the BOM"),
                       ("verdict", "verdict")],
                      {"usd_per_chip": USD, "min_order_usd": USD}), "",
                "_Every supplier name and every price on that table is "
                "**NOT QUERIED IN THIS RUN**: names are from general "
                "knowledge, no catalogue was read, and no price was confirmed. "
                "Check before spending._", "",
                table(a.get("BOM_lines") or [],
                      [("line", "line"), ("usd", "USD"), ("mark", "mark")],
                      {"usd": USD}), "",
                f"**Total {USD(a.get('total_usd') or 0)}; material cost per "
                f"WORKING device about "
                f"{USD(a.get('material_cost_per_WORKING_device_usd') or 0)} at "
                f"an assumed {f4((a.get('compound_yield_used') or 0) * 100, 1)}% "
                f"compound yield.** {a.get('the_cost_that_is_not_money', '')}",
                "",
                f"# VERDICT: {a.get('VERDICT', '?')}", "",
                f"{a.get('why_not_NOT_FEASIBLE', '')}", "",
                f"{a.get('why_not_plain_GARAGE', '')}", "",
                "**The order to try things in.**", ""]
        out += [f"- {x}" for x in (a.get("the_order_to_try_things_in") or [])]
        out += [""]

    out += ["### 53.1 The free-nucleotide-to-threaded-polymer gap (Q69B)", ""]
    if not b:
        out += [NR + " -- Q69B.", ""]
    else:
        lb = b.get("LOWER_BOUND") or {}
        out += [f"> **{b.get('THE_CAVEAT_CARRIED_VERBATIM', '')}**", "",
                f"{b.get('the_one_term_that_can_be_quantified_without_new_assumptions', '')}",
                "",
                table(b.get("rows") or [],
                      [("n_events_in_the_published_statistics", "N events"),
                       ("sqrt_N_averaging_advantage", "sqrt(N) advantage")],
                      {"sqrt_N_averaging_advantage": F1}), "",
                f"**LOWER BOUND: {f4(lb.get('value_x'), 0)}x** at an assumed "
                f"N = {lb.get('at_an_assumed_N')}. {lb.get('statement', '')}",
                "", f"_{lb.get('why_it_is_a_LOWER_bound', '')}_", "",
                "**Terms omitted from the bound. All push the same way.**", "",
                table(b.get("terms_omitted_from_the_bound") or [],
                      [("term", "term"), ("direction", "direction"),
                       ("why", "why")]), "",
                f"> {b.get('what_this_does_to_the_2D_case', '')}", ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s54():
    c, d, e, f = raw("Q69C"), raw("Q69D"), raw("Q69E"), raw("Q69F")
    out = ["## 54. The four-way decision and the recommendation", ""]
    if not c:
        out += [NR + " -- Q69C.", ""]
    else:
        out += [table(c.get("rows") or [],
                      [("path", "path"), ("cost_usd", "cost"),
                       ("difficulty", "difficulty"),
                       ("accuracy_interval", "accuracy"),
                       ("highest_task_rung", "highest rung"),
                       ("P_works", "P(works)")],
                      {"cost_usd": USD, "P_works": F3}), "",
                table(c.get("rows") or [],
                      [("path", "path"), ("the_binding_item", "binding item"),
                       ("evidence_class", "evidence class")]), "",
                f"> **{c.get('the_column_that_actually_decides', '')}**", "",
                f"_{c.get('how_to_read_P_works', '')}_", "",
                "**What changed since Q57.**", ""]
        out += [f"- {x}" for x in (c.get("what_changed_since_Q57") or [])]
        out += [""]

    if not d:
        out += ["### The recommendation", "", NR + " -- Q69D.", ""]
    else:
        out += [f"# {d.get('RECOMMENDATION', '?')}", "",
                f"**{d.get('ONE_SENTENCE', '')}**", "",
                f"_The rule it follows._ {d.get('the_rule_it_follows', '')}",
                "",
                table([{"path": "A -- protein + low-noise front end",
                        "why_not": d.get("why_not_A")},
                       {"path": "B -- MoS2 + ionic liquid",
                        "why_not": d.get("why_not_B")},
                       {"path": "D -- stop", "why_not": d.get("why_not_D")}],
                      [("path", "not chosen"), ("why_not", "why not")]), "",
                f"> **The strongest argument against it.** "
                f"{d.get('THE_STRONGEST_ARGUMENT_AGAINST_IT', '')}", "",
                table([{"to": k, "what": v} for k, v in
                       (d.get("what_would_flip_it") or {}).items()],
                      [("to", "flips to"), ("what", "on what result")]), "",
                f"_{d.get('note_on_labelling', '')}_", ""]

    out += ["### 54.1 The one-page handoff (Q69E)", ""]
    if not e:
        out += [NR + " -- Q69E.", ""]
    else:
        out += list(e.get("ONE_PAGE") or [])
        out += ["", f"_{e.get('where_it_lives', '')}_", ""]

    out += ["### 54.2 Can further simulation change this? (Q69F)", ""]
    if not f:
        out += [NR + " -- Q69F.", ""]
    else:
        out += [f"# {f.get('ANSWER', '?')}", ""]
        out += [f"- {x}" for x in (f.get("why") or [])]
        mv = f.get("external_move_vs_internal_move") or {}
        out += ["",
                f"Measured exchange rate (Q58A): an EXTERNAL measurement moved "
                f"the headline by {f4(mv.get('external_mean_abs_move'))} on "
                f"average, an internal audit by "
                f"{f4(mv.get('internal_mean_abs_move'))} -- a factor of "
                f"{f4(mv.get('ratio'), 1)}.", "",
                f"> **The one exception, stated honestly.** "
                f"{f.get('the_one_exception_stated_honestly', '')}", "",
                "**The measurements now worth more than any compute.**", ""]
        out += [f"{x}" for x in (f.get("the_top_three_in_plain_order") or [])]
        out += ["",
                table(f.get("measurements_now_worth_more_than_any_compute")
                      or [],
                      [("rank", "#"), ("measurement", "measurement"),
                       ("settles", "settles"), ("cost_usd", "cost"),
                       ("variance_in_P_resolved", "variance resolved")],
                      {"cost_usd": F0, "variance_in_P_resolved": F4}), "",
                f"_{f.get('what_would_restart_simulation', '')}_", ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def sections():
    out = []
    for fn in (s51, s52, s53, s54):
        try:
            out.append(fn())
        except Exception as e:                               # noqa: BLE001
            out.append(f"_Section {fn.__name__} failed to render: "
                       f"{type(e).__name__}: {e}. The findings themselves are "
                       f"unaffected and are in results/s13/findings13.jsonl._\n")
    return out
