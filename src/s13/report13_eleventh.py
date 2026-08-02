"""Report sections for session 13's ELEVENTH brief -- the inversion.

  55  Q70  the inversion run to exhaustion: the w surface, the SiN re-kill,
           why context pays, where it stops, and the two contrast arms
  56  Q71  the long-context neural decoder, head to head with the tuned HMM
  57  Q72  the recommended product, optimised for the first time
  58  Q73  ceilings, coverage, multi-pore averaging and P(useful device)
  59  Q74  the build package

Own module, same reason as the other briefs': a failure to render one brief's
sections must not cost the others. EVERY SECTION DEGRADES TO "NOT RUN" and
names the item id that would fill it. The helpers are LOCAL COPIES of
`report13`'s.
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


# ---------------------------------------------------------------------------
def s55():
    g, a, b = raw("Q70G"), raw("Q70A"), raw("Q70B")
    c, d, e, f = raw("Q70C"), raw("Q70D"), raw("Q70E"), raw("Q70F")
    o = ["## 55. Q70 -- the inversion, run to exhaustion", ""]
    o.append("Fifteen sessions assumed a thick reading head is a liability. "
             "Q67B measured the opposite over w = 1, 2, 3 at fixed s_b. This "
             "block runs that axis to exhaustion, at both s_b brackets, with "
             "the audit first.")
    o += ["", "### 55.1 The audit, and it ran first (Q70G)", ""]
    if g is None:
        o.append(NR + " -- Q70G.")
    else:
        par = g.get("beam_parity") or {}
        o.append(f"* cell70 vs cell60: "
                 f"{(g.get('cell_guard') or {}).get('cell70_vs_cell60', '-')}")
        o.append(f"* beam parity: mean |exact - beam| "
                 f"{f4(par.get('mean_abs_delta'))} against a threshold of "
                 f"{f4(par.get('threshold_2_combined_sd'), 5)} -> "
                 f"**{'BEAM USABLE' if par.get('BEAM_USABLE') else 'BEAM NOT USABLE'}**")
        o.append(f"* w values quotable: {g.get('w_quotable')}")
        o += ["", table(par.get("rows") or [],
                        [("w", "w"), ("exact_acc", "exact"),
                         ("beam_acc", "beam"),
                         ("abs_delta", "|delta|"), ("n_cells", "cells")],
                        {"exact_acc": F4, "beam_acc": F4, "abs_delta": F4})]
        o += ["", "The two contrast arms, side by side and never summed:", "",
              table((g.get("contrast_arms") or [])[:12],
                    [("w", "w"), ("L_eff_nm", "L_eff nm"),
                     ("g_norm2", "||g||_2"),
                     ("n_eff_looks", "eff. looks"),
                     ("DERIVED_geom_contrast_vs_wref", "DERIVED"),
                     ("ASSUMED_sqrt_contrast_vs_wref", "ASSUMED sqrt"),
                     ("ratio_derived_over_assumed", "ratio")],
                    {"g_norm2": F4, "n_eff_looks": F2,
                     "DERIVED_geom_contrast_vs_wref": F4,
                     "ASSUMED_sqrt_contrast_vs_wref": F4,
                     "ratio_derived_over_assumed": F2})]
    o += ["", "### 55.2 The surface (Q70A)", ""]
    if a is None:
        o.append(NR + " -- Q70A.")
    else:
        o.append(note("Q70A") or "")
        o.append("")
        o.append(f"* rows: {a.get('n_live')} live of {a.get('n_rows')}; "
                 f"{a.get('n_skipped')} skipped")
        o.append(f"* optimum per bracket and coverage: "
                 f"`{json.dumps(a.get('THE_OPTIMUM') or {})[:900]}`")
        dd = a.get("DOES_CONTEXT_KEEP_PAYING_PAST_W3") or {}
        o.append(f"* **past w = 3: {dd.get('verdict')}** "
                 f"({dd.get('n_still_rising')} series still rising, "
                 f"{dd.get('n_falling')} falling, {dd.get('n_flat')} flat)")
        best = a.get("best_point") or {}
        o.append(f"* best point on the surface: {f4(best.get('acc'))} +- "
                 f"{f4(best.get('sem_over_draws'))} at w "
                 f"{best.get('w_eff')}, s_b {f4(best.get('s_b'))}, coverage "
                 f"{best.get('coverage')}, {best.get('bracket')} "
                 f"({best.get('verdict_vs_090')})")
        rows = [r for r in (a.get("rows") or []) if r.get("coverage") == 20]
        o += ["", "Accuracy at coverage 20, the free-coverage point:", "",
              table(rows[:60],
                    [("bracket", "bracket"), ("s_b", "s_b"), ("w_eff", "w"),
                     ("acc", "acc"), ("sem_over_draws", "sem"),
                     ("ctrl", "ctrl"), ("single_read_acc", "single"),
                     ("decode_mode", "decoder"),
                     ("verdict_vs_090", "vs 0.90")],
                    {"s_b": F4, "acc": F4, "sem_over_draws": F4, "ctrl": F4,
                     "single_read_acc": F4})]
    o += ["", "### 55.3 The SiN re-kill at the right head (Q70B)", ""]
    if b is None:
        o.append(NR + " -- Q70B.")
    else:
        o.append(f"**{b.get('VERDICT')}**")
        o.append("")
        o.append(b.get("the_answer", ""))
        o.append("")
        bp = b.get("best_point") or {}
        o.append(f"* best solid-state de-novo point: {f4(bp.get('acc'))} +- "
                 f"{f4(bp.get('sem_over_draws'))} at w {bp.get('w_eff')}, "
                 f"s_b {f4(bp.get('s_b'))}, coverage {bp.get('coverage')}")
        o.append(f"* margin below the gate: "
                 f"{f4(b.get('margin_below_gate_in_combined_sd'), 1)} "
                 f"combined sd")
        o.append(f"* improvement over the prior best on disk (0.7148): "
                 f"{f4(b.get('improvement_over_prior_best'))}")
        o += ["", table([r for r in (b.get("rows") or [])
                         if r.get("acc") is not None][:40],
                        [("w_eff", "w"), ("s_b", "s_b"),
                         ("coverage", "cov"), ("acc", "acc"),
                         ("sem_over_draws", "sem"), ("ctrl", "ctrl"),
                         ("verdict_vs_090", "vs 0.90")],
                        {"s_b": F4, "acc": F4, "sem_over_draws": F4,
                         "ctrl": F4})]
    o += ["", "### 55.4 Why context pays, and where it stops (Q70C, Q70D)", ""]
    if c is None:
        o.append(NR + " -- Q70C.")
    else:
        o.append(f"**{c.get('THE_MECHANISM')}**")
        o.append("")
        o.append(f"* systematic fraction vs w: "
                 f"`{json.dumps(c.get('SYSTEMATIC_FRACTION_VS_W') or {})}`")
        o.append(f"* does the ceiling move: "
                 f"{'YES' if c.get('does_the_ceiling_move') else 'NO'}")
        o += ["", table(c.get("level_diagnostics_by_w") or [],
                        [("w", "w"), ("n_states", "4^w"),
                         ("min_successor_gap_mean", "min 4-way gap"),
                         ("successor_spread_sd", "successor sd"),
                         ("n_eff_looks", "eff. looks"),
                         ("frac_level_variance_in_top3_slots",
                          "var in top 3 slots")],
                        {"min_successor_gap_mean": F4,
                         "successor_spread_sd": F4, "n_eff_looks": F2,
                         "frac_level_variance_in_top3_slots": F3})]
    if d is not None:
        o += ["", f"**What binds: {d.get('WHAT_BINDS')}**", "",
              f"Context stops paying at w = "
              f"{d.get('w_at_which_context_STOPS_paying')}.", "",
              d.get("the_closed_form", ""), "",
              d.get("the_consequence_for_a_device", "")]
    o += ["", "### 55.5 The structural fix, and the 2D correction "
              "(Q70E, Q70F)", ""]
    if e is None:
        o.append(NR + " -- Q70E.")
    else:
        o.append(f"**Fixable in code: "
                 f"{'YES' if e.get('IS_IT_FIXABLE_IN_CODE') else 'NO'}.** "
                 + (e.get("the_fix") or ""))
        o.append("")
        o.append((e.get("the_disagreement") or {}).get("reading", ""))
        o.append("")
        for arm, s in (e.get("arms") or {}).items():
            o.append(f"* **{arm}** arm: optimum w = {s.get('w_opt')}, "
                     f"mean acc by w "
                     f"`{json.dumps({k: round(v, 4) for k, v in (s.get('mean_acc_by_w') or {}).items()})}`")
        o.append("")
        o.append("_" + (e.get("NEVER_SUMMED") or "") + "_")
    if f is not None:
        o += ["", f"**Q70F -- the 2D inversion fault.** " + (f.get("THE_FAULT")
                                                            or ""), ""]
        o.append(note("Q70F") or "")
        o.append("")
        o.append(f"The Q67B w = 3 survivor "
                 f"{'SURVIVES' if f.get('DOES_THE_W3_SURVIVOR_SURVIVE') else 'DOES NOT SURVIVE'} "
                 f"the correction.")
    return "\n".join(x for x in o if x is not None)


def s56():
    a, b, c, d, e, f = (raw("Q71A"), raw("Q71B"), raw("Q71C"), raw("Q71D"),
                        raw("Q71E"), raw("Q71F"))
    o = ["## 56. Q71 -- the long-context neural decoder", ""]
    o.append("The CTC has lost to the tuned HMM in every session on a starved "
             "training budget. This block states the budget up front, spends "
             "it, and audits for leakage before quoting a number.")
    o += ["", "### 56.1 The budget, stated and then spent (Q71A)", ""]
    if a is None or a.get("NOT_RUN"):
        o.append(NR + " -- Q71A." + (f" {a.get('why')}" if a else ""))
    else:
        sp = a.get("BUDGET_ACTUALLY_SPENT") or {}
        o.append(note("Q71A") or "")
        o.append("")
        o.append(table([{"k": k, "v": sp.get(k)} for k in
                        ("kind", "n_parameters", "reads_seen", "steps",
                         "wall_s", "stopped_because", "best_val_loss",
                         "batch", "lr_max", "grad_clip", "device")],
                       [("k", "field"), ("v", "value")]))
    o += ["", "### 56.2 The leakage audit (Q71B)", ""]
    if b is None or b.get("NOT_RUN"):
        o.append(NR + " -- Q71B.")
    else:
        o.append(f"**{b.get('AUDIT_VERDICT')}**")
        o.append("")
        o.append(note("Q71B") or "")
        o.append("")
        for ch in (b.get("every_shared_information_channel") or []):
            o.append(f"* {ch}")
    o += ["", "### 56.3 Head to head with the tuned HMM (Q71C, Q71D)", ""]
    if c is None or c.get("NOT_RUN"):
        o.append(NR + " -- Q71C.")
    else:
        o.append(f"**{c.get('VERDICT')}**")
        o.append("")
        o.append(table(c.get("rows") or [],
                       [("bracket", "bracket"), ("w_eff", "w"),
                        ("coverage", "cov"), ("nn_acc", "NN"),
                        ("hmm_acc", "HMM"),
                        ("delta_nn_minus_hmm", "NN - HMM"),
                        ("delta_in_sem", "in sem"), ("winner", "winner")],
                       {"nn_acc": F4, "hmm_acc": F4,
                        "delta_nn_minus_hmm": F4, "delta_in_sem": F2}))
    if d is not None and not d.get("NOT_RUN"):
        o += ["", f"**{d.get('THE_ANSWER')}**", "",
              f"* advantage by w: "
              f"`{json.dumps({k: round(v, 4) for k, v in (d.get('advantage_by_w') or {}).items()})}`",
              f"* the pre-registered prediction that the advantage falls with "
              f"w: **{d.get('prediction_outcome')}**", "",
              d.get("what_this_settles", "")]
    o += ["", "### 56.4 The kill and the joint region, re-run with the net "
              "(Q71E)", ""]
    if e is None or e.get("NOT_RUN"):
        o.append(NR + " -- Q71E.")
    else:
        o.append(f"**{e.get('SOLID_STATE_DE_NOVO')}**")
        o.append("")
        o.append(note("Q71E") or "")
        o.append("")
        o.append(table(e.get("rows") or [],
                       [("bracket", "bracket"), ("w_eff", "w"),
                        ("s_b", "s_b"), ("coverage", "cov"),
                        ("nn_acc", "NN"), ("hmm_acc", "HMM"),
                        ("nn_verdict_vs_090", "NN vs 0.90")],
                       {"s_b": F4, "nn_acc": F4, "hmm_acc": F4}))
    o += ["", "### 56.5 The transformer variant (Q71F)", ""]
    o.append(NR + " -- Q71F." if (f is None or f.get("NOT_RUN"))
             else (note("Q71F") or ""))
    return "\n".join(x for x in o if x is not None)


def s57():
    a, b, c, d, e, f = (raw("Q72A"), raw("Q72B"), raw("Q72C"), raw("Q72D"),
                        raw("Q72E"), raw("Q72F"))
    o = ["## 57. Q72 -- the recommended product, optimised for the first time",
         ""]
    o.append("Q69D recommends a designed-barcode reader. Every session before "
             "this one optimised the thing the project decided not to build.")
    o += ["", "### 57.1 Codebook design against the measured channel (Q72A)",
          ""]
    if a is None:
        o.append(NR + " -- Q72A.")
    else:
        o.append(note("Q72A") or "")
        o.append("")
        o.append(f"* the design: `{json.dumps(a.get('THE_DESIGN') or {})}`")
        o.append("")
        o.append(table((a.get("design_table") or [])[:40],
                       [("length", "len"), ("composition", "composition"),
                        ("target_min_dist_subs", "d_min"),
                        ("n_codewords", "N"), ("payload_bits", "bits"),
                        ("bits_per_base", "bits/base"),
                        ("achieved_min_weighted_dist", "min weighted d")],
                       {"payload_bits": F2, "bits_per_base": F3,
                        "achieved_min_weighted_dist": F2}))
    o += ["", "### 57.2 How many barcodes, at what length and error (Q72B)",
          ""]
    o.append(NR + " -- Q72B." if b is None else
             f"`{json.dumps(b.get('BARCODES_DISTINGUISHABLE') or {})[:1500]}`")
    if b is not None:
        o += ["", b.get("the_shape_of_it", "")]
    o += ["", "### 57.3 The ECC (Q72C)", ""]
    o.append(NR + " -- Q72C." if c is None else (note("Q72C") or ""))
    if c is not None:
        o += ["", c.get("why_two_layers", ""), "",
              "_" + (c.get("the_honest_caveat") or "") + "_"]
    o += ["", "### 57.4 Coverage the barcode task needs (Q72D)", ""]
    if d is None:
        o.append(NR + " -- Q72D.")
    else:
        o.append(note("Q72D") or "")
        o.append("")
        o.append(table([r for r in (d.get("rows") or [])
                        if r.get("vote_id_acc") is not None],
                       [("coverage", "cov"), ("vote_id_acc", "vote id acc"),
                        ("sem_over_draws", "sem"),
                        ("single_read_id_acc", "single-read id"),
                        ("single_read_base_acc", "single-read base acc"),
                        ("mean_margin", "margin")],
                       {"vote_id_acc": F4, "sem_over_draws": F4,
                        "single_read_id_acc": F4,
                        "single_read_base_acc": F4, "mean_margin": F2}))
    o += ["", "### 57.5 The worst case (Q72E)", ""]
    if e is None:
        o.append(NR + " -- Q72E.")
    else:
        o.append(note("Q72E") or "")
        o.append("")
        o.append(table([r for r in (e.get("rows") or [])
                        if r.get("vote_id_acc") is not None],
                       [("axis", "axis"), ("value", "value"),
                        ("vote_id_acc", "vote id acc"),
                        ("worst_draw_acc", "worst single draw"),
                        ("single_read_id_acc", "single-read id")],
                       {"vote_id_acc": F4, "worst_draw_acc": F4,
                        "single_read_id_acc": F4}))
        o += ["", "_" + (e.get("why_the_worst_draw_matters") or "") + "_"]
    o += ["", "### 57.6 The product spec (Q72F)", ""]
    if f is None:
        o.append(NR + " -- Q72F.")
    else:
        o.append(note("Q72F") or "")
        o.append("")
        o.append(table(f.get("applications_this_supports") or [],
                       [("tier", "tier"), ("application", "application"),
                        ("why_it_works", "why")]))
    return "\n".join(x for x in o if x is not None)


def s58():
    a, b, c, d, e = (raw("Q73A"), raw("Q73B"), raw("Q73C"), raw("Q73D"),
                     raw("Q73E"))
    o = ["## 58. Q73 -- ceilings and coverage everywhere", ""]
    o.append("Coverage is free on this rig. That makes the systematic "
             "fraction the ceiling, and the ceiling the product.")
    o += ["", "### 58.1 Systematic vs stochastic (Q73A)", ""]
    if a is None:
        o.append(NR + " -- Q73A.")
    else:
        o.append(note("Q73A") or "")
        o.append("")
        o.append(table([r for r in (a.get("decomposition") or [])
                        if r.get("ok")],
                       [("name", "configuration"), ("w", "w"), ("s_b", "s_b"),
                        ("err_at_c1", "err(1)"), ("err_inf", "err_inf"),
                        ("systematic_fraction", "systematic frac"),
                        ("rms_residual", "fit rms")],
                       {"s_b": F4, "err_at_c1": F4, "err_inf": F4,
                        "systematic_fraction": F3, "rms_residual": F4}))
        o += ["", a.get("what_a_high_systematic_fraction_means", "")]
    o += ["", "### 58.2 The asymptotic ceilings (Q73B)", ""]
    if b is None:
        o.append(NR + " -- Q73B.")
    else:
        o.append(note("Q73B") or "")
        o.append("")
        o.append(table([r for r in (b.get("table") or []) if r.get("ok")],
                       [("name", "configuration"), ("w", "w"), ("s_b", "s_b"),
                        ("asymptotic_ceiling", "ceiling"),
                        ("depth_within_0p01_measured", "depth to 0.01"),
                        ("inside_the_measured_span", "in span")],
                       {"s_b": F4, "asymptotic_ceiling": F4}))
    o += ["", "### 58.3 Multi-pore averaging (Q73C)", ""]
    if c is None:
        o.append(NR + " -- Q73C.")
    else:
        o.append(note("Q73C") or "")
        o.append("")
        o.append(table([r for r in (c.get("rows") or [])
                        if r.get("acc") is not None],
                       [("n_pores", "pores"),
                        ("reads_per_pore", "reads/pore"),
                        ("acc", "acc"), ("sem_over_draws", "sem"),
                        ("sd_over_draws", "sd over draws"), ("ctrl", "ctrl")],
                       {"acc": F4, "sem_over_draws": F4,
                        "sd_over_draws": F4, "ctrl": F4,
                        "reads_per_pore": F2}))
        o += ["", c.get("the_direct_evidence", ""), "",
              c.get("the_cost", "")]
    o += ["", "### 58.4 The sequence prior at the new operating point (Q73D)",
          ""]
    o.append(NR + " -- Q73D." if d is None else (note("Q73D") or ""))
    if d is not None:
        o += ["", d.get("the_bound", ""), "",
              f"**{d.get('VERDICT')}**"]
    o += ["", "### 58.5 P(useful device) per path (Q73E)", ""]
    if e is None:
        o.append(NR + " -- Q73E.")
    else:
        o.append(note("Q73E") or "")
        o.append("")
        o.append(f"* de-novo path: P = {f4(e.get('P_denovo_useful_ge_0.90'))} "
                 f"{e.get('P_denovo_wilson_95')}")
        o.append(f"* barcode path: P = "
                 f"{f4(e.get('P_barcode_useful_id_1.0'))} "
                 f"{e.get('P_barcode_wilson_95')}")
        o.append(f"* most influential ledger axes: "
                 f"{(e.get('ranked_by_influence') or [])[:5]}")
        o += ["", (e.get("P_USEFUL_DEVICE_PER_PATH") or {}).get(
            "the_asymmetry", "")]
    return "\n".join(x for x in o if x is not None)


def s59():
    a, b, c, d, e = (raw("Q74A"), raw("Q74B"), raw("Q74C"), raw("Q74D"),
                     raw("Q74E"))
    o = ["## 59. Q74 -- the build package", ""]
    o.append("Everything in this section is a FILE under `build/`, not a "
             "paragraph. A report section is something to read; a BOM is "
             "something to buy from.")
    o.append("")
    rows = []
    for rid, what in (("Q74A", "build/BOM.md"),
                      ("Q74B", "build/BENCH_PROTOCOL.md"),
                      ("Q74C", "build/analysis/*.py"),
                      ("Q74D", "build/DECISION_TREE.md"),
                      ("Q74E", "build/README.md + HANDOFF pointer")):
        dd = raw(rid)
        art = (dd or {}).get("artefact") or {}
        rows.append({"item": rid, "artefact": what,
                     "written": bool(dd),
                     "lines": art.get("lines"),
                     "note": (note(rid) or "")[:200]})
    o.append(table(rows, [("item", "item"), ("artefact", "artefact"),
                          ("written", "written"), ("lines", "lines"),
                          ("note", "note")]))
    if c is not None:
        o += ["", "### 59.1 The analysis scripts are TESTED", "",
              f"{c.get('fraction_passing')} of the fitters recover their own "
              f"ground-truth parameter from synthetic traces.", "",
              table(c.get("test_result", {}).get("checks") or [],
                    [("parameter", "parameter"), ("truth", "truth"),
                     ("fitted", "fitted"), ("rel_error", "rel err"),
                     ("rel_tolerance", "tol"), ("PASS", "pass")],
                    {"truth": F4, "fitted": F4, "rel_error": F3,
                     "rel_tolerance": F2}),
              "", c.get("why_the_synthetic_test_exists", "")]
    if d is not None:
        o += ["", "### 59.2 The decision tree, in one line", "",
              f"**The decision is {d.get('the_decision')}. The kill is "
              f"{d.get('the_kill')}. The reopen is {d.get('the_reopen')}.**"]
    if e is not None:
        o += ["", f"`build/` contains {len(e.get('files_in_build') or [])} "
                  f"files. HANDOFF.md {e.get('handoff')}."]
    return "\n".join(x for x in o if x is not None)


def sections():
    out = []
    for fn in (s55, s56, s57, s58, s59):
        try:
            out.append(fn())
        except Exception as exc:                             # noqa: BLE001
            out.append(f"_Section {fn.__name__} failed to render: "
                       f"{type(exc).__name__}: {exc}. The findings themselves "
                       f"are unaffected and are in "
                       f"results/s13/findings13.jsonl._\n")
    return out
