"""Build report13.md from what actually ran.

Every section degrades to "NOT RUN" rather than crashing, so the report can be
generated at any point in the night and is never a lie about coverage. Numbers
are read from results/s13/raw/*.json -- nothing here recomputes anything, so
the report cannot disagree with the findings file.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

from src.s13.common13 import (COMBINED_SD, FINDINGS, RES13, RAW13, ROOT,
                              SD_CORPUS, SD_DRAW, SD_POOL, SD_SEED, log,
                              read_jsonl)

OUT = ROOT / "report13.md"
NR = "_NOT RUN in this session._"


def raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:                                        # noqa: BLE001
        return None


def det(rid):
    r = raw(rid)
    return None if r is None else r.get("detail")


def note(rid):
    r = raw(rid)
    return None if r is None else r.get("note")


def state():
    p = RES13 / "state13.json"
    if not p.exists():
        return {}
    try:
        return json.loads(p.read_text(encoding="utf-8")).get("items", {})
    except Exception:                                        # noqa: BLE001
        return {}


def table(rows, cols, fmt=None):
    """rows: list of dicts. cols: list of (key, header)."""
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
            else:
                cells.append(str(v))
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


F4 = lambda v: f"{v:.4f}"          # noqa: E731
F3 = lambda v: f"{v:.3f}"          # noqa: E731
F2 = lambda v: f"{v:.2f}"          # noqa: E731
F1 = lambda v: f"{v:.1f}"          # noqa: E731


# ---------------------------------------------------------------------------
def s_verdict():
    a2, a4, a5, s1 = det("A2"), det("A4"), det("A5"), det("S1")
    n1, n2, y2 = det("N1"), det("N2"), det("Y2")
    L = ["## 1. VERDICT at measured blockade", ""]
    if a2 is None:
        L += [NR, ""]
        return "\n".join(L)
    n3 = next(r for r in a2["rows"] if r["N"] == 3)
    # the question is about ANY configuration, not about the one session 12
    # happened to quote, so every scored row in the session is scanned
    surviving = []
    for rid, d in (("A2", a2), ("A4", det("A4")), ("N1", det("N1")),
                   ("N2", det("N2")), ("Y2", y2)):
        if not d:
            continue
        for r in d.get("rows", []):
            if (r.get("verdict") == "CLEARS"
                    and r.get("acc_draw_and_pool_averaged", 0) >= 0.90):
                surviving.append({
                    "source": rid,
                    "config": r.get("arm", "cheap (salt+geometry)")
                              + (f", L_eff {r['L_eff_nm']} nm"
                                 if "L_eff_nm" in r else ""),
                    "N": r.get("N"),
                    "acc": r["acc_draw_and_pool_averaged"],
                    "sem": r.get("sem_over_draws"),
                    "draws_clearing":
                        f"{r.get('n_draws_clearing_090')}/"
                        f"{r.get('n_draws', 8)}"})
    L += [
        f"**Does the project have any configuration above 0.90 at the measured "
        f"blockade of 0.25?**", "",
        f"**{'YES -- but not the one it was resting on.' if surviving else 'NO.'}**",
        "",
    ]
    if surviving:
        best = max(surviving, key=lambda r: r["acc"])
        L += [
            f"{len(surviving)} scored configuration(s) clear 0.90 on the mean "
            f"with the full +-2 sem margin. The strongest is **"
            f"{best['config']} at N = {best['N']}: {best['acc']:.4f} +- "
            f"{best['sem']:.4f}, {best['draws_clearing']} level-map draws "
            f"clearing**. All of them buy the margin with RE-READS, not with "
            f"hardware.", "",
            table(sorted(surviving, key=lambda r: -r["acc"]),
                  [("config", "configuration"), ("N", "N"), ("acc", "acc"),
                   ("sem", "sem"), ("draws_clearing", "draws clearing"),
                   ("source", "item")]), "",
        ]
    L += [
        f"The project's surviving live claim -- the cheap $20 arm at N = 3 "
        f"re-reads, which session 12 scored at **0.9078 +- 0.0014** with 8/8 "
        f"level-map draws clearing -- scores "
        f"**{n3['acc_draw_and_pool_averaged']:.4f} +- "
        f"{n3['sem_over_draws']:.4f}** at the measured blockade, with "
        f"{n3['n_draws_clearing_090']}/{n3['n_draws']} draws clearing. That is "
        f"**{n3['acc_draw_and_pool_averaged'] - 0.9078:+.4f}** against the "
        f"session-12 number and "
        f"**{n3['margin_over_combined_sd']:+.1f} combined sd** from the 0.90 "
        f"gate: **{n3['verdict']}**. The pre-registered `ge 0.90` gate on that "
        f"row is **FAILED**.", "",
        "So the specific row the BUY rested on does not survive the "
        "re-anchoring, and the honest headline is that the project's stated "
        "operating point moved from clearing to not clearing. What survives is "
        "the same $20 arm at a higher re-read count -- which costs time per "
        "molecule rather than money, and is the cheapest response available.",
        "",
        "Session 12's number was measured at a blockade of 0.50 and the "
        "session-6-to-11 numbers at 0.95. Neither value is inside the measured "
        "envelope of 0.15-0.40. The correction is not a refinement; it moves "
        "the operating point out of the regime every prior headline was "
        "measured in.", "",
    ]
    if a4:
        t = a4["targets"]
        L += [f"The re-read ceiling, fitted over N = 1..50, is "
              f"**{a4['ceiling_estimate']:.4f}**. "
              + "; ".join(f"{k}: {v['why']}" for k, v in t.items()) + ".", ""]
    if s1:
        L += [f"Over a 2000-draw Latin hypercube spanning the entire plausible "
              f"ledger -- blockade, boost, multiplicative share, front-end "
              f"noise, translocation speed, salt, pool, seed, map draw and "
              f"corpus -- **{s1['frac_reaching_090']*100:.1f}%** of draws "
              f"reach 0.90.", ""]
    ceil = []
    for d in (n1, n2):
        if d:
            ceil += d["summary"]
    if ceil:
        L += ["Per-architecture ceilings (no N passes these):", "",
              table(ceil, [("arm", "architecture"), ("extra_usd", "extra $"),
                           ("acc_N1", "N=1"), ("acc_N3", "N=3"),
                           ("acc_Nmax", "N=50"), ("ceiling_A", "ceiling"),
                           ("ceiling_clears_090", "clears 0.90?")]), ""]
    return "\n".join(L)


def s_headline():
    a2 = det("A2")
    L = ["## 2. The re-anchored headline, with all four variance components",
         ""]
    if a2 is None:
        return "\n".join(L + [NR, ""])
    n3 = next(r for r in a2["rows"] if r["N"] == 3)
    L += [
        f"**{n3['acc_draw_and_pool_averaged']:.4f}** per-base accuracy, cheap "
        f"$20 arm, N = 3 re-reads, 96 reads, blockade 0.25 MEASURED, averaged "
        f"over {n3['n_draws']} level-map draws x 8 molecule pools.", "",
        "| component | sd | source |", "|---|---|---|",
        f"| pool | {SD_POOL:.4f} | MEASURED, report11 P1f, re-measured |",
        f"| seed | {SD_SEED:.4f} | MEASURED |",
        f"| draw (level map) | {SD_DRAW:.4f} | MEASURED |",
        f"| corpus | {SD_CORPUS:.4f} | MEASURED |",
        f"| **combined** | **{COMBINED_SD:.5f}** | quadrature sum |", "",
        f"Measured this run at this configuration: sd over draws "
        f"{n3['sd_over_draws']:.4f}, sem over draws {n3['sem_over_draws']:.4f}, "
        f"mean sd over pools {n3['mean_sd_pool']:.4f}. Shuffled control "
        f"{n3['ctrl']:.4f}; the row beats its control by "
        f"{n3['beats_control_by']:.4f}, which is "
        f"{n3['beats_control_by']/COMBINED_SD:.0f}x the combined sd.", "",
        "Full ladder:", "",
        table(a2["rows"], [("N", "N"), ("acc_draw_and_pool_averaged", "acc"),
                           ("sem_over_draws", "sem"), ("ctrl", "control"),
                           ("n_draws_clearing_090", "draws clearing"),
                           ("margin_over_combined_sd", "margin (sd)"),
                           ("verdict", "verdict")],
              {"margin_over_combined_sd": lambda v: f"{v:+.1f}"}), "",
    ]
    return "\n".join(L)


def s_q19():
    b1, b2, b3, b4 = det("B1"), det("B2"), det("B3"), det("B4")
    L = ["## 3. Q19 - did the model reproduce a published successful "
         "experiment?", ""]
    if b2 is None:
        return "\n".join(L + [NR, ""])
    L += [
        f"**Yes, and by an enormous margin -- which is itself the finding.**",
        "",
        f"Configured to the published rig (1.5 nm pore, 5 nm SiN, 2.4 nm "
        f"effective thickness MEASURED, 200 mV, blockade 0.25), the model "
        f"discriminates poly-A40 from poly-T40 at a held-out accuracy of "
        f"**{b2['heldout_accuracy']:.4f}** against a chance rate of 0.50 and a "
        f"permutation control of {b2['control_shuffled_labels']:.4f}, using "
        f"the paper's own observable (event blockade fraction against the "
        f"open-pore current in the same trace). d' = {b2['d_prime']:.0f}.", "",
        f"So the model does NOT under-predict real hardware on this task, and "
        f"the twelve sessions of cost conclusions are not biased pessimistic "
        f"by this mechanism.", "",
    ]
    if b3:
        L += [
            "**But the margin is so large that the validation is weak.** "
            f"{b3['what_the_experiment_excludes']}", "",
            "How far the reproduction survives:", "",
            table(b3["f_c_rows"], [("f_c_multiplier", "1/f power x"),
                                   ("heldout_accuracy", "2-way acc"),
                                   ("total_pA", "in-band rms (pA)"),
                                   ("clears_gate", "clears 0.75?")],
                  {"f_c_multiplier": lambda v: f"{v:g}",
                   "total_pA": F1}), "",
            table(b3["boost_rows"], [("boost_divisor", "s_b boost /"),
                                     ("boost", "boost"),
                                     ("heldout_accuracy", "2-way acc"),
                                     ("clears_gate", "clears 0.75?")],
                  {"boost_divisor": lambda v: f"{v:g}", "boost": F3}), "",
        ]
    if b1:
        L += [f"Noise budget at that configuration: "
              f"{b1['rows'][-1]['total_pA']:.1f} pA in-band rms "
              f"({b1['rows'][-1]['white_pA']:.1f} white + "
              f"{b1['rows'][-1]['pink_pA']:.1f} pink) against the published "
              f"sub-10 pA figure -- {b1['noise_verdict']}. The bandwidth of "
              f"the published figure is not stated in the source available to "
              f"this run, so the comparison is made in the model's own "
              f"5 Hz - 8 kHz band and is marked ASSUMED on that point.", ""]
    if b4:
        L += [f"Extending to four classes at the same rig: 4-way homopolymer "
              f"discrimination is {b4['acc_at_N1']:.4f} at N = 1, and "
              f"{b4['reading']}.", "",
              table(b4["rows"], [("N", "N"), ("heldout_accuracy", "4-way acc"),
                                 ("control", "control"),
                                 ("verdict", "vs 0.90")]), ""]
    return "\n".join(L)


def s_ladder():
    b5 = det("B5")
    L = ["## 4. The homopolymer -> 4-way -> full-read accuracy ladder", ""]
    if b5 is None:
        return "\n".join(L + [NR, ""])
    L += [
        "All four rungs at ONE configuration (the published rig at measured "
        "blockade), so the gap cannot be confused with a difference of "
        "hardware.", "",
        table(b5["rungs"], [("rung", "task"), ("task_classes", "classes"),
                            ("chance", "chance"), ("accuracy", "accuracy"),
                            ("control", "control"), ("note", "what it is")]),
        "",
        "Cost of each step:", "",
        table(b5["drops"], [("from", "from"), ("to", "to"), ("drop", "drop")]),
        "", f"**{b5['the_point']}**", "",
    ]
    return "\n".join(L)


def s_length():
    y1, y2, y3, y4, y5 = (det("Y1"), det("Y2"), det("Y3"), det("Y4"),
                          det("Y5"))
    L = ["## 5. Sensing length re-anchored, and the joint yield", ""]
    if y1 is None and y2 is None:
        return "\n".join(L + [NR, ""])
    if y1:
        L += [f"The measured effective/physical ratio is **{y1['ratio']:.2f}** "
              f"({y1['ratio_source']}).", "",
              table(y1["rows"], [("membrane_nm", "membrane (nm)"),
                                 ("L_eff_nm", "L_eff (nm)"),
                                 ("implied_w", "bases in window"),
                                 ("inside_window", "inside the window?"),
                                 ("decoder_exact_feasible",
                                  "exactly decodable?")],
                    {"membrane_nm": F1, "L_eff_nm": F2}), "",
              f"**{y1['the_finding']}**", "",
              f"_Caveat:_ {y1['transfer_assumption']}", ""]
    if y2:
        L += ["The window itself, measured at blockade 0.25, N = 3, "
              "decoder-exact at every scored row:", "",
              table(y2["rows"], [("L_eff_nm", "L_eff (nm)"), ("w", "w"),
                                 ("acc_draw_and_pool_averaged", "acc"),
                                 ("sem_over_draws", "sem"),
                                 ("lower_2sem", "lower 2-sem"),
                                 ("n_draws_clearing_090", "draws clearing"),
                                 ("verdict", "verdict")]), "",
              f"Window on the mean: {y2['lengths_clearing_on_mean']} nm "
              f"(width {y2['window_width_nm_on_mean']:.2f} nm). "
              f"The window "
              + ("**CLOSED inside the sweep**" if
                 y2["window_closed_inside_the_sweep"] else
                 "**was still open at the top of the sweep**")
              + f"; the exact sweep reached w = {y2['w_exact_max_affordable']}"
              + (" and was truncated by the 4.0 s/read cost budget."
                 if y2["truncated_by_cost"] else "."), ""]
    if y3:
        L += [f"Artefact audit: {y3['reading']}.", ""]
    if y4:
        L += ["**Joint yield -- the buy gate:**", "",
              table(y4["results"], [("membrane_nm", "membrane (nm)"),
                                    ("L_eff_nm", "L_eff (nm)"),
                                    ("membrane_inside_window", "inside?"),
                                    ("p_geometry_inside", "P(geometry)"),
                                    ("p_map_clears_given_inside",
                                     "P(map clears | inside)"),
                                    ("joint_yield", "joint"),
                                    ("pores_per_usable_pore", "pores per "
                                     "usable pore")],
                    {"membrane_nm": F1, "L_eff_nm": F2,
                     "pores_per_usable_pore": lambda v: f"{v:.0f}"}), ""]
    if y5:
        L += [f"**Thin membranes (Q20e).** {y5['decision_rule']}", "",
              f"Price: {y5['price_mark']}", "",
              f"CBD feasibility at 5 nm: {y5['cbd_feasibility_at_5nm']}", ""]
    return "\n".join(L)


def s_chosen():
    z1, z2 = det("Z1"), det("Z2")
    L = ["## 6. Every CHOSEN-not-derived parameter still in the model, ranked "
         "by influence", ""]
    if z1 is None:
        return "\n".join(L + [NR, ""])
    L += [
        f"{z1['n_catalogued']} inputs catalogued: "
        f"{z1['n_settled_this_session']} settled by external measurement this "
        f"session, {z1['n_still_chosen']} still CHOSEN, of which "
        f"{z1['n_settleable_on_bench_rig']} are settleable on the bench rig.",
        "", f"**{z1['the_lesson']}**", "",
        table(z1["rows"], [("parameter", "parameter"), ("value", "value"),
                           ("mark", "mark"), ("code_sites", "code sites"),
                           ("settleable_on_bench_rig", "bench-checkable?")],
              {"value": lambda v: "-" if v is None else f"{v}"}), "",
    ]
    if z2:
        L += ["Ranked by measured influence (OAT +-50% at the anchored "
              "operating point):", "",
              table(z2["rows"], [("rank", "#"), ("field", "parameter"),
                                 ("max_abs_delta", "|max delta acc|"),
                                 ("in_combined_sd", "x combined sd"),
                                 ("mark", "mark"),
                                 ("inside_noise", "inside noise?")],
                    {"in_combined_sd": F1}), "",
              f"**High-influence AND still chosen AND checkable on the bench "
              f"rig: {z2['high_influence_chosen_and_checkable']}** -- these "
              f"are the candidates for the next externally-sourced correction "
              f"of the kind the blockade turned out to be.", ""]
    return "\n".join(L)


def s_rereads():
    a4, n1, n2, p3 = det("A4"), det("N1"), det("N2"), det("P3")
    L = ["## 7. Re-reads, ceilings, EVI at the new anchor", ""]
    if a4:
        L += ["**Re-reads and the ceiling.** " + (note("A4") or ""), "",
              table(a4["rows"], [("N", "N"),
                                 ("acc_draw_and_pool_averaged", "acc"),
                                 ("sem_over_draws", "sem"), ("ctrl", "ctrl"),
                                 ("n_draws_clearing_090", "draws clearing"),
                                 ("verdict", "verdict")]), "",
              f"Fitted ceiling **{a4['ceiling_estimate']:.4f}** "
              f"(p = {a4['fit']['p']:.2f}, R2 = {a4['fit']['r2']:.3f}). "
              f"{a4['ceiling_note']}", "",
              "N required for each target:", "",
              table([{"target": k, **v} for k, v in a4["targets"].items()],
                    [("target", "target"), ("N_required", "N required"),
                     ("reachable", "reachable?"), ("why", "why")]), ""]
    rows = []
    for d in (n1, n2):
        if d:
            rows += d["summary"]
    if rows:
        L += ["**Per architecture.**", "",
              table(rows, [("arm", "architecture"), ("extra_usd", "extra $"),
                           ("gain_N1_to_N3", "gain N1->N3"),
                           ("ceiling_A", "ceiling"),
                           ("draw_sd_at_N1", "draw sd @N=1"),
                           ("draw_sd_at_Nmax", "draw sd @N=50"),
                           ("rereads_average_over_draw",
                            "re-reads average the draw?")]), "",
              "The last two columns are the argument: re-reads average over "
              "the CHANNEL realisation, and the level-map draw is fixed for a "
              "given pore, so the draw-to-draw spread is the part no N can "
              "touch.", ""]
    if p3:
        L += ["**EVI at the measured blockade.**", "",
              table(p3["rows"], [("rank", "#"), ("parameter", "parameter"),
                                 ("EVI", "EVI"),
                                 ("EVI_in_combined_sd", "x combined sd"),
                                 ("action_changes_with_theta",
                                  "changes the action?"),
                                 ("settled_by_rig", "settled by the rig?")],
                    {"EVI_in_combined_sd": lambda v: f"{v:+.1f}"}), "",
              f"The level-map draw's EVI is "
              f"{p3['map_evi_now'] if p3['map_evi_now'] is None else round(p3['map_evi_now'], 4)} "
              f"against session 12's 0.0000 -- still "
              f"{'zero within the combined sd' if p3['map_evi_still_zero'] else 'NOT zero'}. "
              f"{p3['why_map_evi_is_zero']}", ""]
    m1 = "Session 12's second null -- that nothing grades a pore in advance " \
         "(best LOO R2 -0.027 against a permutation p95 of -0.025) -- was " \
         "not re-run this session; it is a property of the level map, which " \
         "the blockade anchor does not touch, and it is carried forward " \
         "unchanged and marked as CARRIED, not re-measured."
    L += [m1, ""]
    return "\n".join(L)


def s_pspec():
    a5 = det("A5")
    L = ["## 8. P(spec works) from the draw distribution at measured blockade",
         ""]
    if a5 is None:
        return "\n".join(L + [NR, ""])
    L += [
        table(a5["rows"], [("boost", "s_b boost"),
                           ("acc_draw_and_pool_averaged", "acc"),
                           ("sd_over_draws", "sd over draws"),
                           ("n_draws_clearing_090", "draws clearing"),
                           ("p_spec_works_empirical", "P(works) empirical"),
                           ("p_spec_works_gaussian_tail",
                            "P(works) Gaussian tail"),
                           ("z_to_gate", "z to gate")],
              {"p_spec_works_gaussian_tail": lambda v: f"{v:.2e}",
               "z_to_gate": lambda v: f"{v:+.2f}"}), "",
        f"Session 12 reported 0.070 at boost x3 and 0.007 at x1.5, both under "
        f"a blockade of 0.95 -- a value 3.8x the measured one.", "",
        f"_{a5['gaussian_tail_note']}_", "",
    ]
    return "\n".join(L)


def s_bom():
    p1, p2, p4, g1, r3 = det("P1"), det("P2"), det("P4"), det("G1"), det("R3")
    L = ["## 9. Revised BOM, staged plan, kill criterion", ""]
    if p1:
        L += ["### What the $335 rig still settles", "",
              table(p1["settles"], [("quantity", "quantity"),
                                    ("status", "status"), ("from", "from"),
                                    ("evi", "EVI")],
                    {"evi": lambda v: "-" if v is None else f"{v:+.4f}"}), "",
              f"**Still the right first purchase: "
              f"{'YES' if p1['still_the_right_first_purchase'] else 'NO'}.** "
              f"{p1['why']}", "",
              f"**Change to the spec:** {p1['what_changed_in_the_spec']}", ""]
    if p2:
        L += ["### The measurement, with pass/fail written down first", "",
              table(p2["statistics_and_thresholds"],
                    [("statistic", "statistic"), ("confirms", "CONFIRMS"),
                     ("kills", "KILLS"), ("unresolved", "unresolved")]), "",
              "Acquisition: " + "; ".join(f"**{k}** {v}" for k, v in
                                          p2["measurement"].items()), ""]
    if g1:
        L += ["### The staged plan", "",
              table(g1["stages"], [("stage", "#"), ("name", "stage"),
                                   ("cost_usd", "$"), ("what", "what"),
                                   ("decision", "decision"),
                                   ("if_kill", "if it fails"),
                                   ("if_pass", "if it passes")]), "",
              f"_{g1['principle']}_", ""]
    if r3:
        L += ["### If 0.90 is out of reach", "",
              table([{"target": k, **(v or {})} for k, v in
                     r3["boms"].items()],
                    [("target", "target"), ("arm", "configuration"),
                     ("N", "N"), ("acc", "accuracy"),
                     ("total_usd", "total $")]), "",
              "What those accuracies are actually FOR:", ""]
        for k, v in r3["what_these_accuracies_are_for"].items():
            L += [f"- **{k}** - {v}"]
        L += ["", f"**{r3['the_honest_framing']}**", ""]
    if p4:
        L += ["### Kill criterion", "",
              f"**{p4['kill_criterion']['statement']}**", "",
              f"Cheapest fastest route: {p4['cheapest_fastest_route']['what']} "
              f"(${p4['cheapest_fastest_route']['cost_usd']}, "
              f"{p4['cheapest_fastest_route']['time']}). "
              f"{p4['cheapest_fastest_route']['why_it_is_the_cheapest']}", "",
              f"What it cannot settle: "
              f"{p4['cheapest_fastest_route']['what_it_cannot_settle']}", ""]
        for k, v in p4["on_each_side"].items():
            L += [f"- **{k}** - {v}"]
        L += [""]
    return "\n".join(L)


def s_fooling():
    a7, z3, z1, b3, r2 = det("A7"), det("Z3"), det("Z1"), det("B3"), det("R2")
    L = ["## 10. WHERE I MIGHT BE FOOLING MYSELF", ""]
    items = []
    items.append(
        "**The eighth fault is found, and it is mine as much as session 12's.** "
        "A7 shows the model's own `snr()` -- which every prior session used to "
        "rank configurations -- does not order accuracy"
        + (f" (Spearman {a7['spearman_snr_vs_acc']:+.3f} across a 9-cell "
           f"blockade x 1/f grid)" if a7 else "")
        + ". Session 12 read its blockade sweep as 'a deeper blockade is a "
        "bigger signal'. It is not: a deeper blockade suppresses the "
        "multiplicative 1/f term, which is the damaging one, while the fixed "
        "white floor grows relatively and costs little. The direction of every "
        "blockade conclusion was right by accident and the mechanism was "
        "wrong.")
    if a7 and a7.get("exchange_rate_pink_over_white"):
        items.append(
            f"**The exchange rate is the number to distrust next.** The fit "
            f"puts one unit of pink relative noise at "
            f"{a7['exchange_rate_pink_over_white']:.1f}x the accuracy cost of "
            f"one unit of white. That is a two-term linear fit over nine "
            f"cells; it is a real effect but the coefficient is soft, and "
            f"anything downstream that leans on the exact ratio rather than "
            f"its sign is leaning on too little data.")
    items.append(
        "**The validation is real but weak, and it would be easy to oversell.** "
        "The model reproduces the published poly-A/poly-T discrimination"
        + (f" at d' = {b3['d_prime_at_nominal']:.0f}" if b3 else "")
        + ". A d' that large means the experiment would have been reproduced "
        "by almost any model with roughly the right level axis. It excludes "
        "gross error and it does NOT confirm the assumed s_b boost, which is "
        "the parameter the project's accuracy actually turns on. Quoting Q19 "
        "as 'the model is validated' would be the single most misleading "
        "sentence available in this report.")
    if z3:
        oc = z3["oracle_calibration"]
        items.append(
            f"**The oracle calibration is still in every headline.** `prepare` "
            f"regresses the trace on the simulator's TRUE clean level sequence "
            f"to recover scale, shift and sigma. Priced at the measured "
            f"blockade it is worth {oc['oracle_worth']:+.4f} "
            f"({oc['oracle_worth_in_combined_sd']:+.1f}x the combined sd): "
            f"{oc['verdict']}.")
        items.append(
            f"**The second leakage route is NOT priced and is larger.** "
            f"{z3['second_leakage_route']['what']} {z3['second_leakage_route']['priced']}")
        if z3["n_above_098"]:
            items.append(
                f"**{z3['n_above_098']} finding(s) in this session sit above "
                f"0.98** and were pulled for audit: "
                + ", ".join(r["id"] for r in z3["high_rows"]) + ". Homopolymer "
                "discrimination legitimately saturates -- poly-A and poly-T "
                "are the two extremes of the level axis and the event mean "
                "averages hundreds of samples -- but a saturated number is "
                "never evidence of a capability at the sequence level.")
    items.append(
        "**The blockade is measured; its TRANSFER is not.** Lee et al. measure "
        "0.25 for 40 nt ssDNA through ~2.5 nm pores. This project's spec is a "
        "1.5 nm pore reading 200-base genomic molecules. The blockade fraction "
        "is reported near-independent of membrane thickness, which is "
        "reassuring about one axis and says nothing about pore diameter or "
        "analyte length. I have carried a measured number across a gap I have "
        "not measured, which is a smaller error than the one it replaced but "
        "is the same KIND of error.")
    items.append(
        "**The same is true of the 0.48 length ratio**, which is one estimate "
        "from one pore's ionic current, carried to a CBD double-cone pore of "
        "different profile. Y1's conclusion that the 10 nm membrane is the "
        "binding constraint rests entirely on that transfer.")
    if r2:
        items.append(
            "**Dwell time is absent from the model, not measured as absent.** "
            + r2["therefore"])
    if z1:
        items.append(
            f"**{z1['n_still_chosen']} parameters remain CHOSEN**, and "
            f"{len(z1['not_settleable_names'])} of them cannot be settled on "
            f"the bench rig at all ({', '.join(z1['not_settleable_names'])}). "
            f"The level map's rho and the per-base level contributions are "
            f"among them, and they set the map-draw lottery that dominates the "
            f"variance. The project's largest single uncertainty is one no "
            f"purchase in the BOM can reduce.")
    items.append(
        "**The N-required numbers are extrapolations, not measurements.** "
        "A4's N for 0.95 and 0.99 comes from a three-parameter fit "
        "extrapolated past the top of a ladder that stops at N = 50. Where the "
        "fit says a target is unreachable because the asymptote sits below it, "
        "that conclusion is robust; where it names a specific large N, that "
        "number should be read as an order of magnitude and nothing more.")
    items.append(
        "**A cost probe ran on a machine I was also using.** Interactive "
        "probes were run from a second shell during A2, before the "
        "single-writer discipline was tightened for the cost-probed items. "
        "Accuracy is seed-deterministic so no accuracy number is affected, but "
        "any wall-clock figure recorded in that window is not trustworthy, and "
        "Y2's cost probe explicitly discards itself if it sees an outsider "
        "process for exactly this reason.")
    L += [f"{i+1}. {t}" for i, t in enumerate(items)]
    L += [""]
    return "\n".join(L)


# ---------------------------------------------------------------------------
def coverage():
    st = state()
    rows = [{"item": k, "status": v.get("status"),
             "wall_s": v.get("wall_s"), "msg": (v.get("msg") or "")[:80]}
            for k, v in st.items()]
    done = sum(1 for r in rows if r["status"] == "done")
    return ("## Appendix - coverage\n\n"
            f"{done}/{len(rows)} queued items completed.\n\n"
            + table(rows, [("item", "item"), ("status", "status"),
                           ("wall_s", "wall (s)"), ("msg", "note")],
                    {"wall_s": lambda v: "-" if v is None else f"{v:.0f}"})
            + "\n")


def main():
    fs = list(read_jsonl(FINDINGS))
    head = [
        "# Report 13 - the blockade re-anchored to a measurement",
        "",
        "> **DO NOT ORIENT FROM THIS FILE. Read `HANDOFF.md` (under 150 lines, "
        "regenerated after every queue item) and come back here only for a "
        "specific number, by section.** (Q66b)",
        "",
        f"_Generated {time.strftime('%Y-%m-%d %H:%M:%S')} from "
        f"results/s13/findings13.jsonl ({len(fs)} scored findings). Figures in "
        f"plots13/, numbers in results/s13/._",
        "",
        "**External evidence this session is built on.** Lee, Ahn, Kim, Jeon, "
        "Lee, Kim, Yoon, Kim, Ha, Kim, _A Low-Noise Solid-State Nanopore "
        "Platform Based on a Highly Insulating Substrate_, Scientific Reports "
        "**4**:7448 (2014). MEASURED blockade fraction dI_B/I_0 for 40 nt "
        "ssDNA through ~2.5 nm pores: 29.5 +- 5.7% at 20 nm SiN, 25.4 +- 4.5% "
        "at 10 nm, 25.3 +- 3.3% at 5 nm -- near-independent of membrane "
        "thickness. A 1.5 nm pore in 5 nm SiN, effective thickness 2.4 nm "
        "estimated from the ionic current, discriminated poly-A40 from "
        "poly-T40. A quartz substrate held ionic-current RMS below 10 pA.",
        "",
        "**What that retires.** This tree carried two incompatible blockade "
        "conventions, 0.50 and 0.95, with 0.06 of accuracy between them and "
        "zero derivations behind either. Both are outside the measured "
        "envelope -- 0.95 is 3.8x the measured value and 0.50 is 2.0x it. Both "
        "are RETIRED, and `anchor13.assert_not_retired` refuses to build a "
        "session-13 headline pore at either. Every accuracy number in sessions "
        "6 to 12 used one of them.",
        "",
        "---", "",
    ]
    body = [s_verdict(), s_headline(), s_q19(), s_ladder(), s_length(),
            s_chosen(), s_rereads(), s_pspec(), s_bom(), s_fooling(),
            coverage()]
    # The SECOND-BRIEF sections (Q24-Q29, X1-X2) live in their own module so
    # that this one could not be corrupted by an edit while a driver was
    # reloading it. A failure there must not cost the rest of the report.
    try:
        import importlib

        import src.s13.report13_new as rn
        body += ["", "---", "",
                 "# Session 13, second brief: Q24-Q29", ""]
        body += importlib.reload(rn).sections()
    except Exception as e:                                   # noqa: BLE001
        body += ["", "---", "",
                 f"_The second-brief sections failed to render: "
                 f"{type(e).__name__}: {e}. The findings themselves are "
                 f"unaffected and are in results/s13/findings13.jsonl._", ""]
    # The THIRD-BRIEF sections (Q30-Q32, and report items 11 and 12) live in
    # their own module for the same reason the second-brief ones do: a failure
    # to render one brief's sections must not cost the other two.
    try:
        import importlib

        import src.s13.report13_third as rt
        body += ["", "---", "",
                 "# Session 13, third brief: Q30-Q32", ""]
        body += importlib.reload(rt).sections()
    except Exception as e:                                   # noqa: BLE001
        body += ["", "---", "",
                 f"_The third-brief sections failed to render: "
                 f"{type(e).__name__}: {e}. The findings themselves are "
                 f"unaffected and are in results/s13/findings13.jsonl._", ""]
    # The FOURTH-BRIEF sections (Q34-Q37, report items 15-18, plus the live
    # open-audit ledger as 19) live in their own module for the same reason the
    # other two briefs' do.
    try:
        import importlib

        import src.s13.report13_fourth as rf
        body += ["", "---", "",
                 "# Session 13, fourth brief: Q34-Q37", ""]
        body += importlib.reload(rf).sections()
    except Exception as e:                                   # noqa: BLE001
        body += ["", "---", "",
                 f"_The fourth-brief sections failed to render: "
                 f"{type(e).__name__}: {e}. The findings themselves are "
                 f"unaffected and are in results/s13/findings13.jsonl._", ""]
    # The FIFTH-BRIEF sections (Q38-Q43, report items 20-26) live in their own
    # module for the same reason the other three briefs' do.
    try:
        import importlib

        import src.s13.report13_fifth as r5
        body += ["", "---", "",
                 "# Session 13, fifth brief: Q38-Q43", ""]
        body += importlib.reload(r5).sections()
    except Exception as e:                                   # noqa: BLE001
        body += ["", "---", "",
                 f"_The fifth-brief sections failed to render: "
                 f"{type(e).__name__}: {e}. The findings themselves are "
                 f"unaffected and are in results/s13/findings13.jsonl._", ""]
    # The SIXTH-BRIEF sections (Q44-Q48, report items 27-33) live in their own
    # module for the same reason the other four briefs' do.
    try:
        import importlib

        import src.s13.report13_sixth as r6
        body += ["", "---", "",
                 "# Session 13, sixth brief: Q44-Q48", ""]
        body += importlib.reload(r6).sections()
    except Exception as e:                                   # noqa: BLE001
        body += ["", "---", "",
                 f"_The sixth-brief sections failed to render: "
                 f"{type(e).__name__}: {e}. The findings themselves are "
                 f"unaffected and are in results/s13/findings13.jsonl._", ""]
    # The SEVENTH-BRIEF sections (Q49-Q53, report items 34-38) live in their
    # own module for the same reason the other five briefs' do.
    try:
        import importlib

        import src.s13.report13_seventh as r7
        body += ["", "---", "",
                 "# Session 13, seventh brief: Q49-Q53", ""]
        body += importlib.reload(r7).sections()
    except Exception as e:                                   # noqa: BLE001
        body += ["", "---", "",
                 f"_The seventh-brief sections failed to render: "
                 f"{type(e).__name__}: {e}. The findings themselves are "
                 f"unaffected and are in results/s13/findings13.jsonl._", ""]
    # The EIGHTH-BRIEF sections (Q54-Q59, report items 39-44) live in their
    # own module for the same reason the other six briefs' do.
    try:
        import importlib

        import src.s13.report13_eighth as r8
        body += ["", "---", "",
                 "# Session 13, eighth brief: Q54-Q59 -- the decision", ""]
        body += importlib.reload(r8).sections()
    except Exception as e:                                   # noqa: BLE001
        body += ["", "---", "",
                 f"_The eighth-brief sections failed to render: "
                 f"{type(e).__name__}: {e}. The findings themselves are "
                 f"unaffected and are in results/s13/findings13.jsonl._", ""]
    # The NINTH-BRIEF sections (Q60-Q65, report items 45-50) live in their own
    # module for the same reason the other seven briefs' do.
    try:
        import importlib

        import src.s13.report13_ninth as r9
        body += ["", "---", "",
                 "# Session 13, ninth brief: Q60-Q65 -- the 2D route", ""]
        body += importlib.reload(r9).sections()
    except Exception as e:                                   # noqa: BLE001
        body += ["", "---", "",
                 f"_The ninth-brief sections failed to render: "
                 f"{type(e).__name__}: {e}. The findings themselves are "
                 f"unaffected and are in results/s13/findings13.jsonl._", ""]
    # The TENTH-BRIEF sections (Q66-Q69, report items 51-54) live in their own
    # module for the same reason the other eight briefs' do.
    try:
        import importlib

        import src.s13.report13_tenth as r10
        body += ["", "---", "",
                 "# Session 13, tenth brief: Q66-Q69 -- close the gate and "
                 "decide", ""]
        body += importlib.reload(r10).sections()
    except Exception as e:                                   # noqa: BLE001
        body += ["", "---", "",
                 f"_The tenth-brief sections failed to render: "
                 f"{type(e).__name__}: {e}. The findings themselves are "
                 f"unaffected and are in results/s13/findings13.jsonl._", ""]
    # The ELEVENTH-BRIEF sections (Q70-Q74, report items 55-59) live in their
    # own module for the same reason the other nine briefs' do.
    try:
        import importlib

        import src.s13.report13_eleventh as r11
        body += ["", "---", "",
                 "# Session 13, eleventh brief: Q70-Q74 -- the inversion, the "
                 "neural decoder, and the product", ""]
        body += importlib.reload(r11).sections()
    except Exception as e:                                   # noqa: BLE001
        body += ["", "---", "",
                 f"_The eleventh-brief sections failed to render: "
                 f"{type(e).__name__}: {e}. The findings themselves are "
                 f"unaffected and are in results/s13/findings13.jsonl._", ""]
    OUT.write_text("\n".join(head + body), encoding="utf-8")
    log(f"report13: wrote {OUT} ({OUT.stat().st_size} bytes)")
    # HANDOFF.md is regenerated HERE rather than from the driver, so that it is
    # rewritten by exactly the same call the driver already makes after every
    # item (Q66a). Wrapped, because a handoff that fails to render must not
    # cost the report that was just written.
    try:
        import importlib

        import src.s13.handoff13 as h13
        importlib.reload(h13).main()
    except Exception as e:                                   # noqa: BLE001
        log(f"report13: HANDOFF.md refresh FAILED: {type(e).__name__}: {e}")


if __name__ == "__main__":
    main()
