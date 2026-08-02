"""Report sections for session 13's SIXTH brief.

  27  the round-trip result, and the range-vs-spacing determination
  28  the s_b interval, with provenance per endpoint
  29  the systematic ceiling and the consensus curve to depth 100
  30  multi-pore averaging over the map draw
  31  the task ladder, and the highest clearing rung
  32  total model pessimism
  33  THE NUMBER TO QUOTE, the round-trip ledger and the one-page handoff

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
    return f"[{f4(v[0], nd)}, {f4(v[1], nd)}]"


def table(rows, cols):
    if not rows:
        return "_no rows_\n"
    out = ["| " + " | ".join(h for _k, h in cols) + " |",
           "|" + "|".join("---" for _ in cols) + "|"]
    for r in rows:
        out.append("| " + " | ".join("-" if r.get(k) is None else str(r.get(k))
                                     for k, _h in cols) + " |")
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
def s27_roundtrip():
    out = head(27, "the round trip, and range versus spacing",
               ["Q44A", "Q44B", "Q44C", "Q44E", "Q44F"])
    a, b = raw("Q44A"), raw("Q44B")
    c, e, f = raw("Q44C"), raw("Q44E"), raw("Q44F")
    out += [
        "**The contradiction this resolves.** `s_b` was derived FROM published "
        "homopolymer amplitudes (Q38C) and the model carrying it then failed to "
        "reproduce the same paper's pairwise discrimination and spacing "
        "(Q40C). A parameter fitted to data that cannot reproduce that data is "
        "a contradiction, not a finding, so nothing downstream of 0.7655 was "
        "trustworthy until it was resolved. It resolved into TWO separate "
        "faults, one of which was previously unknown.", ""]
    if a:
        alg, sim = a.get("algebraic_leg") or {}, a.get("simulated_leg") or {}
        out += [
            "**Q44A -- the fit round-trips.** The derivation fitted exactly one "
            "scalar: the SPREAD of the three measured amplitudes, converted "
            "through `k_hp`. Put back into the model it recovers",
            "",
            table([
                {"leg": "algebra, on the code's own level tables",
                 "recovered": f4(alg.get("recovered_sd_of_dI_nA_mean")),
                 "published": f4(alg.get("published_sd_of_dI_nA")),
                 "fold": f4(alg.get("fold_error"), 3)},
                {"leg": "the SIMULATOR (simulate_mult, 30 nt homopolymers, "
                        "open-pore level from the flanks)",
                 "recovered": f4(sim.get("recovered_sd_of_dI_nA_mean")),
                 "published": f4(alg.get("published_sd_of_dI_nA")),
                 "fold": f4(sim.get("fold_error"), 3)},
                {"leg": "CONTROL: the naive route without k_hp",
                 "recovered": f4((a.get("control_naive_no_k_hp") or {})
                                 .get("recovered_sd_of_dI_nA")),
                 "published": f4(alg.get("published_sd_of_dI_nA")),
                 "fold": f4((a.get("control_naive_no_k_hp") or {})
                            .get("fold_error"), 3)},
            ], [("leg", "leg"), ("recovered", "recovered sd(dI) nA"),
                ("published", "published nA"), ("fold", "fold error")]),
            f"Gate 1.25. **{a.get('verdict', NR)}.** What does NOT round-trip "
            f"is the pairwise PATTERN, which was never fitted: the published "
            f"blockade order is "
            f"`{sim.get('published_order_by_blockade', '-')}` and the model "
            f"reproduces it on "
            f"{f4(sim.get('frac_draws_reproducing_the_order'), 2)} of level-map "
            f"draws.", ""]
        sg = sim.get("the_sign_of_the_contrast_vector") or {}
        if sg:
            out += [
                f"**The sign, found in passing.** In this model a higher level "
                f"is a higher current, so a high-contrast base blocks LESS -- "
                f"and `BASE_C` puts A highest while the measurement has A "
                f"blocking MOST. The model gets "
                f"{sg.get('pair_orderings_correct_as_is')}/"
                f"{sg.get('n_pairs')} pair orderings right as it stands and "
                f"{sg.get('pair_orderings_correct_under_a_pure_sign_flip')}/"
                f"{sg.get('n_pairs')} under a pure sign flip, which the "
                f"pipeline should be invariant to. That is a free gain in "
                f"external consistency and it is EXPECTED-INVARIANT rather "
                f"than measured -- a one-afternoon check.", ""]
    else:
        out += [f"Q44A {NR}.", ""]
    if b:
        g = b.get("geometry_in_table_sd_units") or {}
        d = b.get("the_determination") or {}
        cf = b.get("the_correction_factor") or {}
        out += [
            "**Q44B -- range or spacing, settled empirically.** Over the "
            f"model's own level tables ({b.get('n_draws')} draws, "
            f"{b.get('n_kmers')} k-mers at w={b.get('w')}), in table-sd units:",
            "",
            table([{"quantity": k.replace("_", " "),
                    "sd units": f4((g.get(k) or {}).get("mean"), 4)}
                   for k in ("full_range", "typical_pairwise",
                             "one_base_shift_neighbour", "adjacent_sorted",
                             "homopolymer_A_to_C", "homopolymer_A_to_T",
                             "homopolymer_span_all_four")],
                  [("quantity", "quantity"), ("sd units", "sd units")]),
            f"The homopolymers sit at percentiles A "
            f"{f4((b.get('homopolymer_percentiles') or {}).get('pct_A', {}).get('mean'), 0)}, "
            f"C {f4((b.get('homopolymer_percentiles') or {}).get('pct_C', {}).get('mean'), 0)}, "
            f"G {f4((b.get('homopolymer_percentiles') or {}).get('pct_G', {}).get('mean'), 0)}, "
            f"T {f4((b.get('homopolymer_percentiles') or {}).get('pct_T', {}).get('mean'), 0)} "
            f"-- near but not at the extremes. The measured A/C separation is "
            f"{f4(d.get('A/C separation as a fraction of the full range'), 3)} "
            f"of the full range and "
            f"{f4(d.get('A/C separation in units of a typical pairwise spacing'), 2)}x "
            f"a typical pairwise spacing, i.e. **interpretation (iii), between "
            f"range and spacing**. So the naive reading would have INFLATED "
            f"s_b, not deflated it -- the opposite of the suspected direction.",
            "",
            f"The correction factor to the adopted s_b from this question alone "
            f"is **{f4(cf.get('correction_to_adopted_s_b_fold'), 3)}x** "
            f"(analytic k_hp {f4(cf.get('k_hp_analytic'))} against empirical "
            f"{f4(cf.get('k_hp_empirical'))}). The derivation did NOT confuse "
            f"range with spacing.", ""]
    else:
        out += [f"Q44B {NR}.", ""]
    if f:
        out += [
            "**Q44F -- the fault that WAS there, and it was not the one the "
            "brief suspected.** The two legs of the round trip disagreeing is "
            "what found it: holding the derived BOOST fixed across the two "
            "salts made the simulated leg miss by 1.65x while the algebra "
            "closed to 1.001. The derivation measured s_b at the published "
            "rig's salt and used it at the live spec's 4 M without the model's "
            "own transfer law, `s_b(C) = s0 (1 - C*/C)/(1 - C*)`.",
            "",
            table([{"quantity": "transfer factor at C_meas = "
                                f"{f4(f.get('C_meas_M_assumed'), 1)} M",
                    "value": f4(f.get("transfer_factor_central"), 4)},
                   {"quantity": "s_b adopted -> corrected",
                    "value": f"{f4(f.get('s_b_adopted'), 5)} -> "
                             f"{f4(f.get('s_b_corrected_central'), 5)}"},
                   {"quantity": "boost-equivalent adopted -> corrected",
                    "value": f"{f4(f.get('boost_adopted'), 3)} -> "
                             f"{f4(f.get('boost_corrected_central'), 3)}"},
                   {"quantity": "sensitivity range of the factor "
                                "(C_meas 0.5-4 M, C* 0.2-0.6 M)",
                    "value": iv(f.get("transfer_factor_range"), 2)},
                   {"quantity": "corrected boost over that range",
                    "value": iv(f.get("boost_corrected_range"), 2)},
                   {"quantity": "the pore-diameter leg of the same transfer",
                    "value": f4((f.get("the_area_leg_is_exactly_one") or {})
                                .get("factor"), 3)}],
                  [("quantity", "quantity"), ("value", "value")]),
            f"**Direction discipline.** This correction is FAVOURABLE and it "
            f"rests on an ASSUMED C* and on a salt the source does not record. "
            f"It is reported as a bracket and the headline stays uncorrected. "
            f"{f.get('what_would_settle_it', '')}", ""]
    else:
        out += [f"Q44F {NR}.", ""]
    if c:
        rows = [{"boost": f"{r.get('boost'):g}" if r.get("boost") is not None
                 else "-",
                 "s_b": f4(r.get("s_b"), 4),
                 "acc": f4(r.get("acc")),
                 "sem": f4(r.get("sem_over_draws")),
                 "sd_pool": f4(r.get("sd_over_pools")),
                 "sd_site": f4(r.get("sd_over_sites")),
                 "draws>=0.90": f"{r.get('n_draws_clearing_090')}/"
                                f"{r.get('n_draws')}",
                 "verdict": r.get("verdict_vs_090"),
                 "provenance": (r.get("provenance") or "")[:58]}
                for r in (c.get("rows") or [])]
        out += ["**Q44C -- all of them side by side, one configuration.**", "",
                table(rows, [("boost", "boost"), ("s_b", "s_b"),
                             ("acc", "acc"), ("sem", "sem/draws"),
                             ("sd_pool", "sd pool"), ("sd_site", "sd site"),
                             ("draws>=0.90", "draws >=0.90"),
                             ("verdict", "verdict"),
                             ("provenance", "provenance")]),
                ""]
        sbs = c.get("THE_THREE_SIDE_BY_SIDE") or {}
        out += ["| headline | accuracy |", "|---|---|"] + [
            f"| {k} | {f4(v) if not isinstance(v, list) else iv(v)} |"
            for k, v in sbs.items()] + [""]
    else:
        out += [f"Q44C {NR}.", ""]
    if e:
        at = e.get("attribution") or {}
        out += [
            "**Q44E -- the attribution, and it is not (A) or (B).** Both "
            "candidate causes act on the pairwise d' vector as a PURE SCALE: a "
            "wrong s_b multiplies every d' by one factor and less noise "
            "divides every d' by one factor. So the failure splits exactly.",
            "",
            table([
                {"term": "worst pairwise d' fold error, as measured",
                 "value": f4(e.get("raw_worst_fold_error"), 2)},
                {"term": "the same after the BEST POSSIBLE scale "
                         f"({f4(e.get('best_scale_factor'), 2)}x)",
                 "value": f4(e.get(
                     "residual_worst_fold_error_after_optimal_scaling"), 2)},
                {"term": "fraction of the log fold error removable by ANY "
                         "scale -- (A) and (B) TOGETHER",
                 "value": f4(at.get(
                     "fraction_of_log_fold_error_removable_by_ANY_scale_"
                     "(A_plus_B)"), 3)},
                {"term": "fraction attributable to the KNOWN noise pessimism "
                         "-- (B) alone",
                 "value": f4(at.get(
                     "fraction_attributable_to_the_KNOWN_noise_pessimism_"
                     "(B_alone)"), 3)},
                {"term": "fraction irreducible SHAPE -- neither (A) nor (B)",
                 "value": f4(at.get(
                     "fraction_irreducible_SHAPE_(neither_A_nor_B)"), 3)},
            ], [("term", "term"), ("value", "value")]),
            f"**Consequence, stated because the two readings are opposite.** "
            f"{e.get('consequence_for_0.7655', '')}", ""]
    else:
        out += [f"Q44E {NR}.", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s28_interval():
    out = head(28, "the s_b interval, with provenance per endpoint", ["Q44D"])
    d = raw("Q44D")
    if not d:
        return "\n".join(out + [f"Q44D {NR} -- it is the item that bounds s_b "
                                f"from more than one paper.", ""])
    rows = [{"endpoint": (e.get("endpoint") or "")[:64],
             "kind": e.get("kind"),
             "boost_lo": f4(e.get("boost_lo"), 3),
             "boost_hi": f4(e.get("boost_hi"), 3),
             "mark": (e.get("mark") or "")[:46]}
            for e in (d.get("endpoints") or [])]
    out += [
        "**One paper cannot pin the project's most load-bearing parameter.** "
        "Four independent endpoints, each with its own route and its own mark:",
        "", table(rows, [("endpoint", "endpoint"), ("kind", "kind"),
                         ("boost_lo", "boost lo"), ("boost_hi", "boost hi"),
                         ("mark", "mark")]),
        f"- union: **{iv(d.get('union_boost'), 2)}**",
        f"- intersection of all four: "
        f"**{iv(d.get('intersection_boost_all_four'), 2) if d.get('intersection_boost_all_four') else 'EMPTY'}**",
        f"- intersection of the two SOLID-STATE sources (the like-for-like "
        f"pair): **{iv(d.get('intersection_boost_solid_state_only'), 2) if d.get('intersection_boost_solid_state_only') else 'EMPTY'}**",
        "",
        f"**{d.get('the_finding', '')}** {d.get('why_that_matters', '')}", "",
        "Where the candidate values fall:", "",
        table([{"value": k,
                "boost": f4((v or {}).get("boost"), 3),
                "in union": f4((v or {}).get("inside_union")),
                "in 4-way": f4((v or {}).get(
                    "inside_all_four_intersection")),
                "in solid-state": f4((v or {}).get(
                    "inside_solid_state_intersection"))}
               for k, v in (d.get("where_the_candidate_values_fall")
                            or {}).items()],
              [("value", "candidate"), ("boost", "boost"),
               ("in union", "in union"), ("in 4-way", "in 4-way inter."),
               ("in solid-state", "in solid-state inter.")]),
        "**Endpoints 3 and 4 are RANGE ONLY and flagged NEEDS VERIFICATION**: "
        "the protein-pore table scale and the methylation shift were quoted as "
        "wide ranges from general familiarity and were not re-read from a "
        "primary source during this run. They are deliberately wide for that "
        "reason, and a bench session should replace them with the tables' own "
        "numbers.", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s29_ceiling():
    out = head(29, "the systematic ceiling, and the curve to depth 100",
               ["Q45A", "Q45T", "Q45B", "Q45C", "Q45D"])
    a, t = raw("Q45A"), raw("Q45T")
    b, c, d = raw("Q45B"), raw("Q45C"), raw("Q45D")
    out += [
        "**Why this block exists.** Q34D measured that coverage substitutes "
        "for per-molecule re-reads at -0.0017 +- 0.0018, so coverage is FREE. "
        "Thirteen sessions asked whether SINGLE-READ accuracy clears 0.90; the "
        "question that survives Q34D is where CONSENSUS plateaus, and that "
        "turns entirely on the systematic fraction. No "
        "reference-coordinate voting appears anywhere in this block -- that "
        "route leaks +0.063 and is section 31's separate product.", ""]
    rows = []
    for src in (a, t):
        for r in ((src or {}).get("rows") or []):
            rows.append({"boost": f"{r.get('boost'):g}",
                         "cov": r.get("coverage"),
                         "acc": f4(r.get("acc")),
                         "sem": f4(r.get("sem_over_draws")),
                         "sd_pool": f4(r.get("sd_over_pools")),
                         "sd_draw": f4(r.get("sd_over_draws")),
                         "sd_site": f4(r.get("sd_over_sites")),
                         "single": f4(r.get("single_read_acc")),
                         "ctrl": f4(r.get("ctrl")),
                         "draws": f"{r.get('n_draws_clearing_090')}/"
                                  f"{r.get('n_draws')}",
                         "verdict": r.get("verdict_vs_090")})
    rows.sort(key=lambda r: (r["boost"], int(r["cov"] or 0)))
    if rows:
        out += ["**The curve.** All four variance components separate on every "
                "row.", "",
                table(rows, [("boost", "boost"), ("cov", "coverage"),
                             ("acc", "acc"), ("sem", "sem/draws"),
                             ("sd_pool", "sd pool"), ("sd_draw", "sd draw"),
                             ("sd_site", "sd site"),
                             ("single", "single-read"), ("ctrl", "control"),
                             ("draws", "draws >=0.90"),
                             ("verdict", "verdict")]), ""]
    else:
        out += [f"Q45A/Q45T {NR}.", ""]
    if b:
        one = ((b.get("what_the_systematic_part_is_made_of") or {})
               .get("one_pore") or {})
        out += [
            "**Q45B -- the split, and it is the project's ceiling.**", "",
            table([
                {"term": "per-read error at the derived anchor",
                 "value": f4(b.get("per_read_error_at_this_anchor"))},
                {"term": f"consensus error at coverage {b.get('coverage')}, "
                         f"ONE pore",
                 "value": f4(b.get("consensus_error_one_pore_at_c30"))},
                {"term": f"consensus error at coverage {b.get('coverage')}, "
                         f"EIGHT pores, same total coverage",
                 "value": f4(b.get("consensus_error_eight_pores_at_c30"))},
                {"term": "the MAP-DRAW component (systematic in one pore, "
                         "stochastic across pores)",
                 "value": f4(b.get("map_draw_component"))},
                {"term": "SYSTEMATIC fraction of the per-read error",
                 "value": f4(b.get(
                     "systematic_fraction_of_the_per_read_error"), 4)},
                {"term": "systematic fraction EXCLUDING the map",
                 "value": f4(b.get("systematic_fraction_excluding_the_map"), 4)},
                {"term": "stochastic fraction (what coverage buys)",
                 "value": f4(b.get("stochastic_fraction"), 4)},
                {"term": "error rate inside homopolymer runs >= 3",
                 "value": f4(one.get(
                     "error_rate_in_homopolymer_runs_ge_3"), 4)},
                {"term": "error rate outside them",
                 "value": f4(one.get("error_rate_outside_them"), 4)},
                {"term": "homopolymer enrichment",
                 "value": f4(one.get("homopolymer_enrichment"), 2)},
                {"term": "mean nearest-neighbour level distance at ERROR "
                         "positions (table sd units)",
                 "value": f4(one.get(
                     "mean_nn_level_distance_at_error_positions"), 4)},
                {"term": "the same at CORRECT positions",
                 "value": f4(one.get(
                     "mean_nn_level_distance_at_correct_positions"), 4)},
                {"term": "degeneracy signal (>1 implicates degeneracy)",
                 "value": f4(one.get("degeneracy_signal"), 3)},
            ], [("term", "term"), ("value", "value")]),
            "The degeneracy diagnostic is threshold-free by construction: no "
            "cut-off on 'how close is degenerate' is chosen anywhere, because a "
            "chosen threshold is a chosen parameter and this session has ten "
            "faults from those.", ""]
    else:
        out += [f"Q45B {NR} -- it is the item that measures the ceiling.", ""]
    if c:
        out += ["**Q45C -- the asymptote, beside the deepest MEASURED point.**",
                "",
                table([{"boost": f"{r.get('boost'):g}",
                        "asymptote": f4(r.get("fitted_asymptote")),
                        "floor": f4(r.get("asymptotic_error_floor")),
                        "p": f4(r.get("fit_exponent_p"), 2),
                        "resid": f4(r.get("fit_rms_residual"), 5),
                        "deepest": f"c={r.get('deepest_measured_coverage')} -> "
                                   f"{f4(r.get('deepest_measured_accuracy'))}",
                        "within 0.01": f4(r.get(
                            "depth_within_0.01_of_the_asymptote"), 1),
                        "0.90": f4(r.get("clears_090_asymptotically")),
                        "0.99": f4(r.get("clears_099_asymptotically"))}
                       for r in (c.get("rows") or [])
                       if r.get("fitted_asymptote") is not None],
                      [("boost", "boost"), ("asymptote", "fitted asymptote"),
                       ("floor", "error floor"), ("p", "p"),
                       ("resid", "fit resid"),
                       ("deepest", "deepest measured"),
                       ("within 0.01", "depth within 0.01"),
                       ("0.90", "clears 0.90"), ("0.99", "clears 0.99")]),
                "A three-parameter fit extrapolated past its data is exactly "
                "the kind of number this session distrusts, so the deepest "
                "measured point is on the same row and the crossing depth is "
                "interpolated, never extrapolated.", ""]
    else:
        out += [f"Q45C {NR}.", ""]
    if d:
        out += ["**Q45D -- is the CEILING a lottery?** A spread in single-read "
                "accuracy is a lottery coverage averages away. A spread in the "
                "ceiling is not.", "",
                table([{"boost": f"{r.get('boost'):g}",
                        "cov": r.get("coverage"),
                        "worst": f4(r.get("worst_draw_acc")),
                        "best": f4(r.get("best_draw_acc")),
                        "sd": f4(r.get("sd_over_draws")),
                        "ratio": f4(r.get("worst_over_best_error_ratio"), 2),
                        "0.90": f4(r.get("frac_draws_clearing_090"), 2),
                        "0.99": f4(r.get("frac_draws_clearing_099"), 2)}
                       for r in (d.get("rows") or [])],
                      [("boost", "boost"), ("cov", "coverage"),
                       ("worst", "worst draw"), ("best", "best draw"),
                       ("sd", "sd over draws"),
                       ("ratio", "worst/best error"),
                       ("0.90", "frac >=0.90"), ("0.99", "frac >=0.99")]),
                f"{d.get('how_to_price_it', '')} _{d.get('caveat', '')}_", ""]
    else:
        out += [f"Q45D {NR}.", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s30_multipore():
    out = head(30, "multi-pore averaging over the map draw", ["Q45E"])
    e = raw("Q45E")
    if not e:
        return "\n".join(out + [f"Q45E {NR} -- it is the item that decides "
                                f"whether a second pore is the "
                                f"highest-leverage purchase in the BOM.", ""])
    out += [
        f"**The question.** Re-reads through ONE pore cannot average over that "
        f"pore's level table. Reading the same region through several pores "
        f"can. If it works, the systematic map component becomes stochastic "
        f"and a second pore buys something coverage cannot. Total coverage is "
        f"held FIXED at {e.get('total_coverage_held_fixed_at')} across all "
        f"arms, so the comparison is not confounded with more reads.", "",
        table([{"pores": r.get("n_pores"),
                "reads each": f4(r.get("reads_per_pore"), 1),
                "acc": f4(r.get("acc")),
                "sem": f4(r.get("sem_over_draws")),
                "sd_pool": f4(r.get("sd_over_pools")),
                "gain": sgn(r.get("paired_gain_vs_1_pore")),
                "paired sem": f4(r.get("paired_sem")),
                "cells improved": f4(r.get("frac_cells_improved"), 2)}
               for r in (e.get("rows") or [])],
              [("pores", "pores"), ("reads each", "reads each"),
               ("acc", "acc"), ("sem", "sem/draws"), ("sd_pool", "sd pool"),
               ("gain", "paired gain vs 1"), ("paired sem", "paired sem"),
               ("cells improved", "frac cells improved")]),
        f"- map component measured independently in Q45B: "
        f"**{f4(e.get('map_component_from_Q45B'))}**",
        f"- gain at 5 pores as a multiple of that component: "
        f"**{f4(e.get('gain_vs_map_component'), 2)}**", "",
        f"_{e.get('prediction_check', '')}_", "",
        f"**What a 'pore' is here, stated so the row is not over-read.** "
        f"{e.get('what_a_pore_is_here', '')}", "",
        f"{e.get('bom_consequence', '')}", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s31_ladder():
    out = head(31, "the task ladder, and the highest rung that clears",
               ["Q46A", "Q46B", "Q46C", "Q46D"])
    a, b, c, d = raw("Q46A"), raw("Q46B"), raw("Q46C"), raw("Q46D")
    out += ["**Why the target was wrong.** The project optimised toward 0.90 "
            "de-novo base accuracy. 0.90 is not a rung on any task ladder -- "
            "it sits between amplicon verification and strain ID -- so "
            "clearing or missing it was never the decision it was treated "
            "as.", ""]
    if b:
        out += [table([{"rung": r.get("rung"),
                        "task": (r.get("task") or "")[:52],
                        "needs": f4(r.get("required_acc"), 3),
                        "depth": r.get("required_depth"),
                        "measured": f4(r.get("measured_acc")),
                        "verdict": r.get("verdict"),
                        "flips": f4(r.get("verdict_flips")),
                        "mark": (r.get("mark") or "")[:24]}
                       for r in (b.get("rows") or [])],
                      [("rung", "#"), ("task", "task"),
                       ("needs", "needs acc"), ("depth", "depth"),
                       ("measured", "measured"), ("verdict", "verdict"),
                       ("flips", "flips at +-0.02"), ("mark", "mark")]),
                f"- highest rung that clears: "
                f"**{b.get('highest_rung_that_clears', NR)}**",
                f"- highest that clears ROBUSTLY to a +-0.02 shift in the "
                f"ASSUMED threshold: "
                f"**{b.get('highest_rung_that_clears_ROBUSTLY', NR)}**",
                f"- anchor used: boost {f4(b.get('anchor_boost_used'), 3)} "
                f"({b.get('anchor_note', '')})", "",
                "**The thresholds are ASSUMED and that is load-bearing.** They "
                "were not verified against primary sources in this run, so "
                "every verdict is re-scored with the threshold moved +-0.02 "
                "and the rows that flip are named above. A ladder whose "
                "verdicts survive that shift is usable; one whose verdicts "
                "flip is not.", ""]
    else:
        out += [f"Q46B {NR}.", ""]
    if a:
        oos = a.get("the_rung_that_is_not_a_number") or {}
        out += [f"**The rung that is not a number.** "
                f"{oos.get('task', '')} -- {oos.get('basis', '')}", ""]
    if c:
        out += ["**Q46C -- resequencing, reported separately and re-measured at "
                "the current anchor.**", "",
                table([{"boost": f"{r.get('boost'):g}",
                        "cov": r.get("coverage"),
                        "acc": f4(r.get("acc")),
                        "sem": f4(r.get("sem_over_draws")),
                        "covered": f4(r.get("frac_target_covered"), 3),
                        "prov": (r.get("provenance") or "")[:40]}
                       for r in (c.get("rows") or [])],
                      [("boost", "boost"), ("cov", "coverage"),
                       ("acc", "acc"), ("sem", "sem/draws"),
                       ("covered", "frac target covered"),
                       ("prov", "anchor")]),
                f"- leak against de novo at the derived anchor: "
                f"`{c.get('leak_vs_denovo_at_the_derived_anchor')}`",
                f"- the historic 0.9957 was measured at boost x3 "
                f"({(c.get('historic_figure') or {}).get('why_it_is_not_the_headline', '')})",
                "", "**What it requires:** "
                + " ".join((c.get("what_it_requires") or [])), "",
                "**What it unlocks that de novo does not:** "
                + "; ".join((c.get("what_it_unlocks_that_de_novo_does_not")
                             or [])), "",
                "**What it cannot:** "
                + "; ".join((c.get("what_it_cannot_unlock") or [])), ""]
    else:
        out += [f"Q46C {NR}.", ""]
    if d:
        out += ["**Q46D -- the honest pitch at each tier.** Each names the "
                "highest rung it supports AND the first rung it fails, in the "
                "same sentence.", ""]
        out += [f"- {t.get('pitch')}" for t in (d.get("tiers") or [])]
        out += ["", f"_{d.get('what_no_tier_can_do', '')}_", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s32_pessimism():
    out = head(32, "total model pessimism", ["Q47A", "Q47B", "Q47C"])
    a, b, c = raw("Q47A"), raw("Q47B"), raw("Q47C")
    out += ["**What Q39B already settled, and it constrains this hard.** Of "
            "six noise terms with a published value, ZERO moved when "
            "re-anchored -- the model was already at every published figure. "
            "The excess is entirely the Hooge 1/f term (79% of the in-band "
            "variance at the rig configuration, 91% at the live spec), and the "
            "model has no capacitive term at all, so the published substrate "
            "trick cannot be represented. 'Re-anchor every pessimistic term' "
            "is therefore, honestly, ONE term.", ""]
    if a:
        out += [f"**Q47A -- Q39F, prediction and all.** {a.get('verdict', '')}",
                "", f"_{a.get('the_condition_that_does_not_go_away', '')}_", ""]
    else:
        out += [f"Q47A {NR}.", ""]
    if b:
        out += ["**Q47B -- everything movable re-anchored at once.**", "",
                table([{"noise": r.get("noise"),
                        "boost": f"{r.get('boost'):g}",
                        "cov": r.get("coverage"),
                        "acc": f4(r.get("acc")),
                        "sem": f4(r.get("sem_over_draws")),
                        "sd_pool": f4(r.get("sd_over_pools")),
                        "verdict": r.get("verdict_vs_090")}
                       for r in (b.get("rows") or [])],
                      [("noise", "noise"), ("boost", "boost"),
                       ("cov", "coverage"), ("acc", "acc"),
                       ("sem", "sem/draws"), ("sd_pool", "sd pool"),
                       ("verdict", "verdict")]),
                "**The parity audit, which is the point.** A gain must follow "
                "the CHANNEL and survive the decoder still believing the old "
                "noise, or it is the decoder being told the answer.", "",
                table([{"anchor": k,
                        "matched_quiet": sgn(v.get("gain_matched_quiet")),
                        "channel_only": sgn(v.get("gain_channel_only")),
                        "decoder_only": sgn(v.get("gain_decoder_only")),
                        "leakage": f4(v.get("leakage_metric")),
                        "ratio of ratios": f4(v.get("ratio_of_ratios"), 3)}
                       for k, v in (b.get("parity_audits") or {}).items()],
                      [("anchor", "anchor boost"),
                       ("matched_quiet", "gain matched"),
                       ("channel_only", "gain channel-only"),
                       ("decoder_only", "gain decoder-only"),
                       ("leakage", "leakage (gate 0.02)"),
                       ("ratio of ratios", "ratio of ratios")]),
                f"- headroom at coverage 5 by anchor: "
                f"`{b.get('headroom_at_coverage_5')}`",
                f"- _{b.get('the_condition', '')}_", ""]
    else:
        out += [f"Q47B {NR}.", ""]
    if c:
        l1 = c.get("leg_1_noise") or {}
        l2 = c.get("leg_2_discrimination") or {}
        l3 = c.get("leg_3_accuracy") or {}
        bd = c.get("the_bound") or {}
        out += ["**Q47C -- the three legs, signs kept separate.**", "",
                table([
                    {"leg": "NOISE, rig configuration",
                     "model": f4(l1.get(
                         "model_in_band_rms_pA_at_the_rig_configuration"), 2),
                     "published": f4(l1.get("published_ceiling_pA"), 1),
                     "fold": f4(l1.get("fold_at_the_rig_configuration"), 2),
                     "sign": "PESSIMISTIC"},
                    {"leg": "NOISE, live spec",
                     "model": f4(l1.get(
                         "model_in_band_rms_pA_at_the_live_spec"), 2),
                     "published": f4(l1.get("published_ceiling_pA"), 1),
                     "fold": f4(l1.get("fold_at_the_live_spec"), 2),
                     "sign": "PESSIMISTIC (but see below)"},
                    {"leg": "DISCRIMINATION (pairwise d')",
                     "model": "-", "published": "-",
                     "fold": f4(l2.get("worst_fold_error"), 2),
                     "sign": "NO SIGN"},
                    {"leg": "ACCURACY (all movable terms re-anchored)",
                     "model": "-", "published": "-",
                     "fold": sgn(l3.get("mean_headroom")),
                     "sign": "PESSIMISTIC IF PURCHASABLE"},
                ], [("leg", "leg"), ("model", "model"),
                    ("published", "published"), ("fold", "fold / gain"),
                    ("sign", "sign")]),
                f"**THE BOUND on how much better a real device could be than "
                f"every number in this project: "
                f"[{f4(bd.get('lower_end'))}, {f4(bd.get('upper_end'))}] of "
                f"accuracy.** {bd.get('why_the_lower_end_is_zero', '')}", "",
                f"_{l1.get('but', '')}_", "",
                f"**{c.get('how_to_quote_this', '')}**", ""]
    else:
        out += [f"Q47C {NR}.", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s33_closeout():
    out = head(33, "the number to quote, the round-trip ledger, and the "
                   "handoff",
               ["Q48A", "Q48B", "Q48C", "Q48D", "Q48E", "Q48F"])
    a, b, c = raw("Q48A"), raw("Q48B"), raw("Q48C")
    d, e, f = raw("Q48D"), raw("Q48E"), raw("Q48F")
    if b:
        ivs = b.get("THE_INTERVAL") or {}
        out += ["**Q48B -- THE NUMBER TO QUOTE. It supersedes Q43F's single "
                "0.7655.**", "",
                table([{"quantity": k.replace("_", " "), "interval": iv(v)}
                       for k, v in ivs.items()],
                      [("quantity", "quantity"), ("interval", "interval")]),
                table([{"boost": f"{r.get('boost'):g}",
                        "cov": r.get("coverage"),
                        "acc": f4(r.get("acc")),
                        "sem": f4(r.get("sem_over_draws")),
                        "sd_pool": f4(r.get("sd_over_pools")),
                        "sd_draw": f4(r.get("sd_over_draws")),
                        "sd_site": f4(r.get("sd_over_sites")),
                        "prov": (r.get("provenance") or "")[:44]}
                       for r in (b.get("rows") or [])],
                      [("boost", "boost"), ("cov", "coverage"),
                       ("acc", "acc"), ("sem", "sem/draws"),
                       ("sd_pool", "sd pool"), ("sd_draw", "sd draw"),
                       ("sd_site", "sd site"), ("prov", "endpoint")]),
                f"The four session variance components are "
                f"`{(b.get('the_four_variance_components') or {}).get('sd_pool')}` "
                f"pool, `{(b.get('the_four_variance_components') or {}).get('sd_seed')}` "
                f"seed, `{(b.get('the_four_variance_components') or {}).get('sd_draw')}` "
                f"draw, `{(b.get('the_four_variance_components') or {}).get('sd_corpus')}` "
                f"corpus, combined "
                f"`{(b.get('the_four_variance_components') or {}).get('combined_sd')}`. "
                f"**The s_b interval moves accuracy by far more than that, so "
                f"the headline uncertainty is the PARAMETER, not the "
                f"sampling.**", ""]
        un = b.get("endpoints_OUTSIDE_the_parameterisation") or {}
        if un:
            out += [f"Endpoints named but NOT quoted, because they leave the "
                    f"parameterisation (pore headroom below 3, where k-mer "
                    f"levels reach zero current): `{list(un)}`.", ""]
    else:
        out += [f"Q48B {NR} -- it is the item that replaces the headline.", ""]
    if c:
        out += [f"**Q48C -- P(useful device), not P(spec works).** Highest "
                f"rung that clears: {c.get('highest_rung_that_clears', NR)}. "
                f"P over the s_b interval: "
                f"**{f4(c.get('P_useful_device_over_the_s_b_interval'), 3)}**; "
                f"per endpoint `{c.get('P_by_s_b_endpoint')}`; at the "
                f"best-supported endpoint "
                f"{f4(c.get('P_at_the_best_supported_endpoint'), 3)}. Dominant "
                f"uncertainty: {c.get('what_dominates')}.", "",
                f"_{c.get('prior_over_s_b', '')} {c.get('caveat', '')}_", ""]
    if f:
        out += ["**Q48F -- THE STANDING ROUND-TRIP LEDGER.** "
                f"{f.get('THE_STANDING_RULE', '')}", "",
                table([{"parameter": (r.get("parameter") or "")[:40],
                        "source": (r.get("source") or "")[:38],
                        "tested": f4(r.get("round_trip_tested")),
                        "fold": f4(r.get("fold_error_simulator")
                                   or r.get("fold_error_algebra"), 3),
                        "status": (str(r.get("status") or ""))[:52]}
                       for r in (f.get("ledger") or [])],
                      [("parameter", "parameter"), ("source", "source"),
                       ("tested", "round-trip tested"), ("fold", "fold"),
                       ("status", "status")]),
                f"_{f.get('the_sensitivity_clause', '')}_", ""]
    if d:
        out += ["**Q48D -- the BOM by EVI.**", "",
                table([{"item": (r.get("item") or "")[:56],
                        "term": r.get("term_it_attacks"),
                        "gain": f4(r.get("measured_gain")),
                        "cost": ("free" if r.get("cost_usd") == 0
                                 else f4(r.get("cost_usd"), 0))}
                       for r in (d.get("bom") or [])],
                      [("item", "item"), ("term", "term it attacks"),
                       ("gain", "measured gain"), ("cost", "cost")]),
                f"- second pore: **{d.get('second_pore_verdict', NR)}** "
                f"(gain at 2 pores {f4(d.get('second_pore_gain_2'))}, at 5 "
                f"{f4(d.get('second_pore_gain_5'))})",
                f"- ranking rule: _{d.get('the_ranking_rule', '')}_", "",
                "**Remaining CHOSEN-not-derived parameters, by influence:**",
                "",
                table([{"parameter": (r.get("parameter") or "")[:44],
                        "influence": (r.get("influence") or "")[:70],
                        "settle": (r.get("cheapest_way_to_settle") or "")[:60]}
                       for r in (d.get("remaining_chosen_parameters_ranked")
                                 or [])],
                      [("parameter", "parameter"),
                       ("influence", "influence"),
                       ("settle", "cheapest way to settle")]), ""]
    if a:
        out += [f"**Q48A -- what the earlier briefs actually left open.** "
                f"{a.get('the_answer', '')} "
                f"_{a.get('why_no_re_measurement', '')}_", ""]
    if e:
        out += ["**Q48E -- THE ONE-PAGE HANDOFF.** Supersedes Q37E and Q43F.",
                ""]
        for k, v in (e.get("handoff") or {}).items():
            if isinstance(v, list):
                out += [f"**{k}**"] + [f"- {x}" for x in v if x] + [""]
            else:
                out += [f"**{k}** {v}", ""]
        out += [f"_{e.get('the_honest_summary', '')}_", ""]
    else:
        out += [f"Q48E {NR}.", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def sections():
    out = []
    for fn in (s27_roundtrip, s28_interval, s29_ceiling, s30_multipore,
               s31_ladder, s32_pessimism, s33_closeout):
        try:
            out.append(fn())
        except Exception as ex:                              # noqa: BLE001
            out.append(f"_section {fn.__name__} failed to render: "
                       f"{type(ex).__name__}: {ex}. The findings themselves "
                       f"are unaffected._\n")
        out.append("")
    return out
