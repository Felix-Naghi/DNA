"""Report sections for session 13's SEVENTH brief.

  34  s_b stratification by pore class, with per-class brackets
  35  the pore-class decision re-run on the right axis
  36  the shape mismatch, the sign flip, and the structural validation gate
  37  consensus and the task ladder across the solid-state bracket
  38  THE INTERVAL HEADLINE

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


def sgn(v, nd=4):
    if v is None:
        return "-"
    try:
        return f"{float(v):+.{nd}f}"
    except (TypeError, ValueError):
        return str(v)


def iv(v, nd=4):
    if not v or not isinstance(v, (list, tuple)) or len(v) != 2:
        return "-"
    if v[0] is None or v[1] is None:
        return "-"
    return f"[{f4(v[0], nd)}, {f4(v[1], nd)}]"


def table(rows, cols):
    if not rows:
        return "_no rows_\n"
    out = ["| " + " | ".join(h for _k, h in cols) + " |",
           "|" + "|".join("---" for _ in cols) + "|"]
    for r in rows:
        cells = []
        for k, _h in cols:
            v = r.get(k)
            cells.append("-" if v is None
                         else str(v).replace("|", "/").replace("\n", " "))
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out) + "\n"


def missing(ids):
    F = fin()
    return [i for i in ids if i not in F]


def head(n, title, ids):
    miss = missing(ids)
    s = [f"## {n}. {title}", ""]
    if miss:
        s += [f"_{', '.join(miss)} {'has' if len(miss) == 1 else 'have'} NOT "
              f"RUN. What follows is whatever is on disk._", ""]
    return s


# ---------------------------------------------------------------------------
def s34_stratification():
    out = head(34, "s_b stratifies by PORE CLASS -- the empty intersection was "
                   "a modelling error", ["Q49A", "Q49B", "Q49D", "Q49E"])
    a, b = raw("Q49A"), raw("Q49B")
    d, e = raw("Q49D"), raw("Q49E")
    if not a:
        out += [NR + " -- Q49A is the item that decides this section.", ""]
    else:
        out += [
            "**The verdict.** " + str(a.get("THE_VERDICT", NR)), "",
            "Q44D bounded s_b from four published endpoints and their "
            "intersection was EMPTY. The standing response would be to widen "
            "the interval and call the sources inconsistent. The split is "
            "not random, though: both SOLID-STATE sources sit low and the "
            "PROTEIN-PORE source sits high, which is the known physical fact "
            "that protein pores discriminate bases far better than "
            "solid-state ones. Partitioned by pore class:", "",
            table([{"endpoint": r.get("endpoint"),
                    "class": r.get("pore_class"),
                    "boost": iv(r.get("boost"), 3),
                    "s_b": iv(r.get("s_b")),
                    "kind": r.get("kind"),
                    "argument": str(r.get("argument", ""))[:120]}
                   for r in (a.get("endpoints_with_class") or [])],
                  [("endpoint", "endpoint"), ("class", "pore class"),
                   ("boost", "boost"), ("s_b", "s_b"), ("kind", "kind"),
                   ("argument", "why that class")]), "",
        ]
        pc = a.get("per_class") or {}
        out += [table([{"cls": k,
                        "n": v.get("n_endpoints"),
                        "inter": iv(v.get("intersection_boost"), 3),
                        "s_b": iv(v.get("intersection_s_b")),
                        "ok": "NON-EMPTY" if v.get("non_empty") else "EMPTY"}
                       for k, v in sorted(pc.items())],
                      [("cls", "pore class"), ("n", "endpoints"),
                       ("inter", "within-class boost intersection"),
                       ("s_b", "s_b"), ("ok", "verdict")]), "",
                f"Cross-class intersection: "
                f"**{a.get('cross_class_intersection') or 'EMPTY'}**. The two "
                f"classes are "
                f"{'DISJOINT' if a.get('classes_are_disjoint') else 'not disjoint'}, "
                f"and protein sits "
                f"{f4(a.get('class_ratio_protein_over_solid_state_geometric_mean'), 2)}x "
                f"above solid-state on the geometric mean.", "",
                "**What it means for the live spec.** "
                + str(a.get("what_it_means_for_the_live_spec", "")), "",
                "**The honest caveat.** " + str(a.get("honest_caveat", "")), "",
                "**The standing check this establishes.** "
                + str(a.get("the_standing_check_this_establishes", "")), ""]
    if b:
        out += ["### 34.1 The two brackets, and a third opinion", "",
                table([{"cls": r.get("pore_class"),
                        "boost": iv(r.get("bracket_boost"), 3),
                        "s_b": iv(r.get("bracket_s_b")),
                        "n": r.get("n_endpoints"),
                        "nver": r.get("n_endpoints_not_range_only"),
                        "third": iv(r.get("third_opinion_s_b"), 3),
                        "agree": f4(r.get("third_opinion_agrees"))}
                       for r in (b.get("brackets") or [])],
                      [("cls", "pore class"), ("boost", "bracket (boost)"),
                       ("s_b", "bracket (s_b)"), ("n", "endpoints"),
                       ("nver", "not range-only"),
                       ("third", "in-tree third opinion s_b"),
                       ("agree", "agrees?")]), "",
                "The third opinion is `src/s10/mchannel.py`'s "
                "`spread_ref` docstring, written three sessions ago for a "
                "different purpose: _\"ONT-class protein pores run "
                "sigma_level/I_blocked ~ 0.10-0.15, solid-state SiN ~ 0.03\"_. "
                "It is in exactly the s_b definition, so it needs no "
                "conversion, and it is used as a CHECK rather than as an "
                "arbiter.", ""]
        v = b.get("verification_of_the_two_range_only_endpoints") or {}
        for k in ("what_was_done", "outcome_protein", "outcome_solid_state",
                  "consequence"):
            if v.get(k):
                out += [f"**{k.replace('_', ' ').capitalize()}.** "
                        + str(v[k]), ""]
        out += ["**How this changes Q48B.** "
                + str(b.get("how_this_changes_Q48B", "")), ""]
    if d:
        out += ["### 34.2 Where the class gap physically comes from", "",
                table([{"c": str(r.get("candidate"))[:70],
                        "mult": (iv(r.get("multiplier_on_s_b"), 2)
                                 if isinstance(r.get("multiplier_on_s_b"),
                                               (list, tuple))
                                 else str(r.get("multiplier_on_s_b"))[:40]),
                        "eng": str(r.get("engineerable_in_solid_state"))[:150]}
                       for r in (d.get("candidates") or [])],
                      [("c", "candidate"), ("mult", "multiplier on s_b"),
                       ("eng", "engineerable in solid-state?")]), "",
                "**The answer.** " + str(d.get("THE_ANSWER", "")), "",
                "**The honest weakness.** "
                + str(d.get("the_honest_weakness", "")), ""]
    if e:
        out += ["### 34.3 Is there a solid-state route to protein-like s_b?", "",
                table([{"r": str(x.get("route"))[:70],
                        "cost": x.get("cost_usd"),
                        "g": str(x.get("garage_feasible"))[:40],
                        "v": str(x.get("verdict"))[:200]}
                       for x in (e.get("routes") or [])],
                      [("r", "route"), ("cost", "$"),
                       ("g", "garage-feasible"), ("v", "verdict")]), "",
                "**The answer.** " + str(e.get("THE_ANSWER", "")), "",
                str(e.get("the_consequence_for_the_project", "")), "",
                "**Cheapest thing that would change this.** "
                + str(e.get("cheapest_thing_that_would_change_this_conclusion",
                            "")), ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s35_pore_class():
    out = head(35, "the pore-class decision, re-run on the right axis",
               ["Q50A", "Q50B", "Q50C", "Q50D"])
    a, b = raw("Q50A"), raw("Q50B")
    c, d = raw("Q50C"), raw("Q50D")
    out += ["Session 8's D4 chose solid-state over protein on level spread in "
            "pA -- 45 pA against 10 pA -- at a COMMON s_b, before the "
            "additive/multiplicative noise split existed, before the blockade "
            "was anchored to a measurement, and before s_b was ever externally "
            "anchored. If s_b is pore-type-dependent, that decision was made "
            "on the wrong axis.", ""]
    if a:
        out += ["**What D4 got wrong.** " + str(a.get("what_D4_got_wrong", "")),
                "",
                table([{"cls": r.get("pore_class"),
                        "s_b": f4(r.get("s_b")),
                        "c": r.get("coverage"),
                        "acc": f4(r.get("acc")),
                        "sem": f4(r.get("sem_over_draws")),
                        "ctrl": f4(r.get("ctrl")),
                        "sr": f4(r.get("single_read_acc")),
                        "n2l": f4(r.get("noise_to_level"), 3),
                        "pink": f4(r.get("pink_frac_of_variance"), 2),
                        "hr": f4(r.get("level_headroom"), 1),
                        "v": r.get("variant")}
                       for r in (a.get("rows") or [])
                       if r.get("acc") is not None],
                      [("cls", "class"), ("s_b", "s_b"), ("c", "cov"),
                       ("acc", "accuracy"), ("sem", "sem"),
                       ("ctrl", "control"), ("sr", "single-read"),
                       ("n2l", "noise/level"), ("pink", "pink frac"),
                       ("hr", "headroom"), ("v", "variant")]), "",
                "**The comparison.** " + str(a.get("reading", "")), ""]
        vr = a.get("variant_rows") or []
        if vr:
            out += ["Protein-class variants at coverage 5 -- the acquisition "
                    "band, the amplifier and the 1/f corner, each carried "
                    "separately so none can be confounded with the pore:", "",
                    table([{"v": r.get("variant"), "s_b": f4(r.get("s_b")),
                            "acc": f4(r.get("acc")),
                            "sem": f4(r.get("sem_over_draws")),
                            "n2l": f4(r.get("noise_to_level"), 3)}
                           for r in vr],
                          [("v", "variant"), ("s_b", "s_b"),
                           ("acc", "accuracy"), ("sem", "sem"),
                           ("n2l", "noise/level")]), ""]
    else:
        out += [NR + " -- Q50A.", ""]
    if b:
        out += ["### 35.1 The garage route, priced", "",
                table([{"r": str(x.get("requirement"))[:60],
                        "cost": x.get("cost_usd"),
                        "g": str(x.get("garage_feasible"))[:36],
                        "b": str(x.get("blocking_step"))[:110]}
                       for x in (b.get("requirements") or [])],
                      [("r", "requirement"), ("cost", "$"),
                       ("g", "garage-feasible"), ("b", "blocking step")]), "",
                "**The enzyme question, re-opened.** "
                + str((b.get("the_enzyme_question") or {}).get(
                    "is_a_motor_still_needed", "")), "",
                str((b.get("the_enzyme_question") or {}).get(
                    "the_asymmetry_that_matters", "")), "",
                "**Summary.** " + str(b.get("the_honest_summary", "")), ""]
    if c:
        out += ["### 35.2 The decision table", "",
                table([{"cls": r.get("pore_class"),
                        "s_b": iv(r.get("s_b_bracket")),
                        "noise": str(r.get("noise_type"))[:60],
                        "blk": str(r.get("blockade"))[:34],
                        "cost": r.get("cost_usd"),
                        "g": str(r.get("garage_feasible"))[:48],
                        "acc": iv(r.get("consensus_at_c20_REALISTIC_DEPTH")),
                        "ev": str(r.get("evidence_quality"))[:70]}
                       for r in (c.get("table") or [])],
                      [("cls", "pore class"), ("s_b", "s_b"),
                       ("noise", "noise type"), ("blk", "blockade"),
                       ("cost", "$"), ("g", "garage-feasible"),
                       ("acc", "consensus @20"), ("ev", "evidence quality")]),
                "", "**How to read it.** " + str(c.get("how_to_read_it", "")),
                ""]
    if d:
        out += ["### 35.3 The fork", "",
                "**" + str(d.get("THE_CORNER", NR)) + "**", "",
                str(d.get("what_the_project_should_do", "")), ""]
        if d.get("what_specifically_blocks_protein"):
            out += ["What specifically blocks it:", "",
                    table(d["what_specifically_blocks_protein"],
                          [("requirement", "requirement"),
                           ("blocking_step", "blocking step"),
                           ("cost_usd", "$")]), ""]
        out += ["**Why this fork was never examined.** "
                + str(d.get("why_this_fork_was_never_examined", "")), ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s36_shape():
    out = head(36, "the shape mismatch, the sign flip, and the structural "
                   "validation gate", ["Q51A", "Q51B", "Q51C", "Q51D"])
    a, b = raw("Q51A"), raw("Q51B")
    c, d = raw("Q51C"), raw("Q51D")
    out += ["Q44E decomposed the external-validation failure exactly: 39% of "
            "the log fold error is removable by ANY pure scale -- which is all "
            "a wrong s_b or a wrong noise level can be -- 7% is the one signed "
            "term, and the remaining 61% is SHAPE, i.e. the level table's "
            "structure. No parameter fixes a structural error, which is why "
            "the validation has failed twice.", ""]
    if a:
        conv = a.get("the_sign_convention_is_pinned_not_chosen") or {}
        out += ["### 36.1 The sign convention had to be pinned first", "",
                "_" + str(conv.get("convention", "")) + "_", "",
                str(conv.get("why_it_had_to_be_pinned_first", "")), "",
                str(conv.get("consequence_for_the_carry_forward_claim", "")),
                "",
                table([{"v": k,
                        "pin": f4((conv.get("pinned_counts_out_of_3")
                                   or {}).get(k), 2),
                        "opp": f4((conv.get(
                            "opposite_convention_counts_out_of_3")
                            or {}).get(k), 2)}
                       for k in (conv.get("pinned_counts_out_of_3") or {})],
                      [("v", "contrast vector"),
                       ("pin", "pair orderings correct (PINNED) /3"),
                       ("opp", "under the opposite convention /3")]), ""]
        val = a.get("validation") or {}
        out += ["### 36.2 The flip, on the validation", "",
                table([{"v": k,
                        "cvec": str(v.get("contrast_vector"))[:60],
                        "ord": f4((v.get("orderings") or {}).get(
                            "mean_pair_orderings_correct_PINNED_convention"),
                            2),
                        "full": f4((v.get("orderings") or {}).get(
                            "frac_draws_full_order_correct_PINNED"), 2),
                        "fold": f4(v.get("worst_fold_error"), 2),
                        "shape": f4(v.get("frac_irreducible_shape"), 3)}
                       for k, v in val.items()],
                      [("v", "variant"), ("cvec", "contrast vector"),
                       ("ord", "pair orderings /3"),
                       ("full", "frac draws full order right"),
                       ("fold", "worst d' fold error"),
                       ("shape", "frac irreducible shape")]), "",
                "### 36.3 The flip, on accuracy", "",
                table([{"v": r.get("variant"), "c": r.get("coverage"),
                        "acc": f4(r.get("acc")),
                        "sem": f4(r.get("sem_over_draws")),
                        "ctrl": f4(r.get("ctrl")),
                        "sr": f4(r.get("single_read_acc")),
                        "nd": r.get("n_draws"), "np": r.get("n_pools")}
                       for r in (a.get("accuracy_rows") or [])],
                      [("v", "variant"), ("c", "cov"), ("acc", "accuracy"),
                       ("sem", "sem"), ("ctrl", "control"),
                       ("sr", "single-read"), ("nd", "draws"),
                       ("np", "pools")]), "",
                "**The two results, kept apart.** "
                + str((a.get("THE_TWO_RESULTS_KEPT_APART") or {}).get(
                    "validation", "")), "",
                "On accuracy: "
                + str((a.get("THE_TWO_RESULTS_KEPT_APART") or {}).get(
                    "accuracy", "")), "",
                "**Why this had to be measured.** "
                + str(a.get("why_this_had_to_be_measured", "")), ""]
    else:
        out += [NR + " -- Q51A is the item that runs the flip.", ""]
    if c:
        out += ["### 36.4 Does correcting the shape change accuracy?", "",
                table([{"c": r.get("coverage"),
                        "base": f4(r.get("baseline_acc")),
                        "corr": f4(r.get("corrected_acc")),
                        "d": sgn(r.get("paired_difference")),
                        "sem": f4(r.get("sem_over_draws")),
                        "v": r.get("verdict"),
                        "dir": r.get("direction")}
                       for r in (c.get("rows") or [])],
                      [("c", "cov"), ("base", "baseline"),
                       ("corr", "corrected"), ("d", "paired diff"),
                       ("sem", "sem"), ("v", "verdict"),
                       ("dir", "direction")]), "",
                "**The consequence.** " + str(c.get("THE_CONSEQUENCE", "")), "",
                "**Why a wrong table can decode identically.** "
                + str(c.get("why_a_wrong_table_can_decode_identically", "")),
                ""]
    if b:
        out += ["### 36.5 The remaining structural error", "",
                "**The hard limit on this comparison.** "
                + str(b.get("the_hard_limit_on_this_comparison", "")), "",
                str(b.get("which_kmer_classes_are_mis_ordered", "")), "",
                "**What would settle it.** "
                + str(b.get("what_would_settle_it", "")), ""]
    if d:
        out += ["### 36.6 THE GATE", "",
                f"Metric (worst pairwise d' fold error at the corrected "
                f"vector, `{d.get('corrected_vector_chosen')}`): "
                f"**{f4(d.get('metric_worst_fold_error'), 2)}** against a gate "
                f"of {f4(d.get('gate', [None, None])[1], 1)} and a baseline "
                f"control of {f4(d.get('control_baseline_worst_fold_error'), 2)}"
                f" -- **{'PASS' if d.get('PASSES_THE_GATE') else 'FAIL'}**.",
                "",
                "_" + str(d.get("gate_provenance", "")) + "_", "",
                "_" + str(d.get("how_it_was_chosen", "")) + "_", "",
                str(d.get("reading", "")), "",
                "**What a pass would mean.** "
                + str(d.get("what_a_pass_would_mean", "")), "",
                "**What a fail means.** " + str(d.get("what_a_fail_means", "")),
                "",
                "**Caveat carried forward.** "
                + str(d.get("caveat_carried_forward", "")), ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s37_bracket():
    out = head(37, "consensus, the ceiling and the task ladder ACROSS THE "
                   "SOLID-STATE BRACKET",
               ["Q49C", "Q52A", "Q52B", "Q52C", "Q52D", "Q52E"])
    c49 = raw("Q49C")
    a, b = raw("Q52A"), raw("Q52B")
    c, d, e = raw("Q52C"), raw("Q52D"), raw("Q52E")
    if c49:
        out += ["### 37.1 The live spec at its own class's bracket", "",
                "**" + str(c49.get("reading", "")) + "**", "",
                table([{"b": f4(r.get("boost"), 3), "s_b": f4(r.get("s_b")),
                        "w": r.get("where_in_the_bracket"),
                        "c": r.get("coverage"), "acc": f4(r.get("acc")),
                        "sem": f4(r.get("sem_over_draws")),
                        "ctrl": f4(r.get("ctrl")),
                        "sr": f4(r.get("single_read_acc")),
                        "sdp": f4(r.get("sd_over_pools")),
                        "sdd": f4(r.get("sd_over_draws")),
                        "v": r.get("verdict_vs_090")}
                       for r in (c49.get("rows") or [])],
                      [("b", "boost"), ("s_b", "s_b"),
                       ("w", "where in bracket"), ("c", "cov"),
                       ("acc", "accuracy"), ("sem", "sem"),
                       ("ctrl", "control"), ("sr", "single-read"),
                       ("sdp", "sd(pool)"), ("sdd", "sd(draw)"),
                       ("v", "vs 0.90")]), ""]
    else:
        out += [NR + " -- Q49C.", ""]
    if a:
        out += ["### 37.2 The consensus curve to depth 100", "",
                table([{"b": f4(r.get("boost"), 3), "e": r.get("endpoint"),
                        "c": r.get("coverage"), "acc": f4(r.get("acc")),
                        "sem": f4(r.get("sem_over_draws")),
                        "ctrl": f4(r.get("ctrl")),
                        "cl": f"{r.get('n_draws_clearing_090')}/"
                              f"{r.get('n_draws')}",
                        "v": r.get("verdict_vs_090")}
                       for r in (a.get("rows") or [])],
                      [("b", "boost"), ("e", "endpoint"), ("c", "cov"),
                       ("acc", "accuracy"), ("sem", "sem"),
                       ("ctrl", "control"), ("cl", "draws clearing 0.90"),
                       ("v", "verdict")]), "",
                f"Still climbing at depth 100: "
                f"{a.get('still_climbing_at_100')}. Gain from coverage 1 to "
                f"100: {a.get('gain_from_coverage_1_to_100')}.", "",
                "**Why this is lower than Q45A.** "
                + str((a.get("how_this_compares_to_Q45A") or {}).get(
                    "why_it_is_lower", "")), ""]
    if b:
        out += ["### 37.3 The systematic fraction and the ceiling", "",
                table([{"b": f4(r.get("boost"), 3), "s_b": f4(r.get("s_b")),
                        "e": r.get("endpoint"),
                        "er": f4(r.get("per_read_error")),
                        "sf": f4(r.get(
                            "systematic_fraction_of_the_per_read_error"), 3),
                        "map": f4(r.get("map_draw_component")),
                        "A": f4(r.get("fitted_asymptote")),
                        "fl": f4(r.get("asymptotic_error_floor")),
                        "res": f4(r.get("fit_rms_residual")),
                        "hp": f4(r.get("err_rate_hp3"), 3),
                        "nhp": f4(r.get("err_rate_nonhp3"), 3)}
                       for r in (b.get("rows") or [])],
                      [("b", "boost"), ("s_b", "s_b"), ("e", "endpoint"),
                       ("er", "per-read error"),
                       ("sf", "systematic fraction"),
                       ("map", "map component"), ("A", "fitted asymptote"),
                       ("fl", "error floor"), ("res", "fit residual"),
                       ("hp", "err rate in hp>=3"),
                       ("nhp", "err rate outside")]), "",
                f"Systematic-fraction ratio, low endpoint over high: "
                f"**{f4(b.get('systematic_fraction_ratio_low_over_high'), 3)}**.",
                ""]
        dd = b.get("does_the_ceiling_fall_faster_than_single_read_accuracy")
        if isinstance(dd, dict):
            out += [f"Single-read ratio (low/high) "
                    f"{f4(dd.get('single_read_ratio_low_over_high'), 4)} "
                    f"against asymptote ratio "
                    f"{f4(dd.get('asymptote_ratio_low_over_high'), 4)}. "
                    + str(dd.get("reading", "")), ""]
    if c:
        out += ["### 37.4 Multi-pore averaging at the bracket", "",
                table([{"b": f4(r.get("boost"), 3), "e": r.get("endpoint"),
                        "np": r.get("n_pores"),
                        "rp": f4(r.get("reads_per_pore"), 1),
                        "acc": f4(r.get("acc")),
                        "g": sgn(r.get("paired_gain_vs_1_pore")),
                        "s": f4(r.get("paired_sem")),
                        "fi": f4(r.get("frac_cells_improved"), 2)}
                       for r in (c.get("rows") or [])],
                      [("b", "boost"), ("e", "endpoint"), ("np", "pores"),
                       ("rp", "reads/pore"), ("acc", "accuracy"),
                       ("g", "paired gain vs 1"), ("s", "sem"),
                       ("fi", "frac cells improved")]), "",
                str(c.get("reading", "")), "",
                "**The mechanism being tested.** "
                + str(c.get("the_mechanism_being_tested", "")), ""]
    if d:
        out += ["### 37.5 The task ladder, per bracket endpoint", ""]
        for k, ep in sorted((d.get("per_endpoint") or {}).items()):
            out += [f"**boost {k} ({ep.get('endpoint')}, s_b "
                    f"{f4(ep.get('s_b'))}) -- highest clearing rung "
                    f"{ep.get('highest_rung_clearing')}**", "",
                    table([{"r": r.get("rung"),
                            "t": str(r.get("task"))[:70],
                            "need": f4(r.get("required_acc"), 3),
                            "dep": r.get("required_depth"),
                            "got": f4(r.get("achieved")),
                            "sem": f4(r.get("sem")),
                            "v": r.get("verdict"),
                            "f": r.get(
                                "verdict_flips_if_threshold_moves_by_0.02")}
                           for r in (ep.get("rows") or [])],
                          [("r", "rung"), ("t", "task"),
                           ("need", "needs acc"), ("dep", "needs depth"),
                           ("got", "achieved"), ("sem", "sem"),
                           ("v", "verdict"), ("f", "flips at +-0.02?")]), ""]
        out += ["**What the device can honestly be sold as.** "
                + str(d.get("what_the_device_can_honestly_be_sold_as", "")),
                "", "_" + str(d.get("threshold_caveat", "")) + "_", "",
                str(d.get("methylation_is_out_of_scope", "")), ""]
    if e:
        out += ["### 37.6 Reference-guided resequencing (a DIFFERENT product)",
                "",
                table([{"b": f4(r.get("boost"), 3), "e": r.get("endpoint"),
                        "c": r.get("coverage"), "acc": f4(r.get("acc")),
                        "sem": f4(r.get("sem_over_draws")),
                        "dn": f4(r.get("denovo_at_the_same_point")),
                        "l": sgn(r.get("lift_over_denovo"))}
                       for r in (e.get("rows") or [])],
                      [("b", "boost"), ("e", "endpoint"), ("c", "cov"),
                       ("acc", "ref-guided"), ("sem", "sem"),
                       ("dn", "de-novo same point"), ("l", "lift")]), "",
                "**What it requires.**", ""]
        out += [f"- {x}" for x in (e.get("what_it_REQUIRES") or [])]
        out += ["", "Rungs unlocked over de novo: "
                + str(e.get("rungs_unlocked_over_de_novo")), "",
                "**The honest framing.** "
                + str(e.get("the_honest_framing", "")), "",
                "The historic 0.9957 figure was measured at "
                + str((e.get("the_historic_figure") or {}).get("anchor", ""))
                + " -- "
                + str((e.get("the_historic_figure") or {}).get(
                    "why_it_cannot_be_carried_across", "")), ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def s38_headline():
    out = head(38, "THE INTERVAL HEADLINE, and the close-out",
               ["Q53A", "Q53B", "Q53C", "Q53D", "Q53E"])
    a, b = raw("Q53A"), raw("Q53B")
    c, d, e = raw("Q53C"), raw("Q53D"), raw("Q53E")
    if b:
        h = b.get("THE_HEADLINE") or {}
        pc = b.get("the_pore_class") or {}
        out += ["### 38.1 The number to quote", "",
                f"**Pore class: {pc.get('class')}.** s_b bracket "
                f"{iv(pc.get('bracket_s_b'))} (boost "
                f"{iv(pc.get('bracket_boost'), 3)}, {pc.get('bracket_source')}).",
                "",
                table([{"q": k.replace("_", " "), "v": iv(v)}
                       for k, v in h.items()
                       if isinstance(v, (list, tuple))],
                      [("q", "quantity"), ("v", "interval over the bracket")]),
                "",
                f"Highest task rung at the WORST endpoint: "
                f"**{h.get('highest_task_rung_at_the_WORST_endpoint')}**.", "",
                "**The four variance components.**", "",
                table([{"k": k, "v": f4(v, 5)}
                       for k, v in (b.get("the_four_variance_components")
                                    or {}).items()
                       if isinstance(v, (int, float))],
                      [("k", "component"), ("v", "sd")]), "",
                str((b.get("the_four_variance_components") or {}).get(
                    "how_they_compare", "")), "",
                "**What this supersedes.**", ""]
        for k, v in (b.get("SUPERSEDES") or {}).items():
            out += [f"- `{k}`: {v}"]
        out += ["", "**What is still NOT in this interval.**", ""]
        out += [f"- {x}" for x in
                (b.get("what_is_still_NOT_in_this_interval") or [])]
        out += ["", "**How to quote it.** " + str(b.get("how_to_quote_it", "")),
                ""]
    else:
        out += [NR + " -- Q53B is the headline item.", ""]
    if c:
        out += ["### 38.2 P(useful device)", "",
                str(c.get("reading", "")), "",
                "The two sources of variation included:", ""]
        out += [f"- {x}" for x in
                (c.get("the_two_sources_of_variation_included") or [])]
        out += ["", "What this probability does NOT cover:", ""]
        out += [f"- {x}" for x in
                (c.get("what_this_probability_does_NOT_cover") or [])]
        out += [""]
    if d:
        out += ["### 38.3 The final BOM, ranked by EVI", "",
                table([{"r": x.get("rank"), "i": str(x.get("item"))[:60],
                        "c": x.get("cost_usd"),
                        "w": str(x.get("what_it_buys"))[:220],
                        "m": str(x.get("measured_by"))[:40],
                        "e": str(x.get("evi"))[:110]}
                       for x in (d.get("bom") or [])],
                      [("r", "#"), ("i", "item"), ("c", "$"),
                       ("w", "what it buys"), ("m", "measured by"),
                       ("e", "EVI")]), "",
                str(d.get("reading", "")), ""]
        ch = d.get("remaining_chosen_not_derived_parameters_ranked")
        if ch:
            out += ["Remaining CHOSEN-not-derived parameters, ranked by "
                    "influence:", "",
                    table([x if isinstance(x, dict) else {"p": str(x)}
                           for x in ch],
                          [("parameter", "parameter"), ("influence", "influence"),
                           ("how_to_settle_it", "how to settle it")]
                          if isinstance(ch[0], dict) and "parameter" in ch[0]
                          else [("p", "parameter")]), ""]
    if a:
        out += ["### 38.4 What is actually still open", "",
                table([{"b": str(x.get("block"))[:60],
                        "s": x.get("status"),
                        "on": ", ".join(x.get("items_on_disk") or []),
                        "miss": ", ".join(x.get("items_missing") or [])}
                       for x in (a.get("blocks") or [])],
                      [("b", "block"), ("s", "status"),
                       ("on", "on disk"), ("miss", "missing")]), "",
                "_" + str(a.get("the_point_of_this_item", "")) + "_", ""]
    if e:
        out += ["### 38.5 THE ONE-PAGE HANDOFF", "",
                "_" + str(e.get("the_one_sentence_version", "")) + "_", ""]
        for x in (e.get("handoff") or []):
            out += [f"**{x.get('heading')}.** {x.get('text')}", ""]
        k = e.get("kill_criterion") or {}
        out += ["**KILL CRITERION.** " + str(k.get("criterion", "")), "",
                str(k.get("why_that_threshold", "")), "",
                "If it fires: " + str(k.get("what_to_do_if_it_fires", "")), "",
                "Second criterion: " + str(k.get("second_criterion", "")), ""]
        if e.get("degraded_lines"):
            out += [f"_Handoff lines that degraded to NOT RUN: "
                    f"{e['degraded_lines']}._", ""]
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
def sections():
    out = []
    for fn in (s34_stratification, s35_pore_class, s36_shape, s37_bracket,
               s38_headline):
        try:
            out.append(fn())
        except Exception as exc:                             # noqa: BLE001
            out.append(f"_Section {fn.__name__} failed to render: "
                       f"{type(exc).__name__}: {exc}. The findings themselves "
                       f"are unaffected and are in "
                       f"results/s13/findings13.jsonl._\n")
    return out
