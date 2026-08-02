"""Report sections for session 13's EIGHTH brief.

  39  the solid-state kill, confirmed at the MEASURED sensing length, with the
      systematic ceiling
  40  the protein path: accuracy and garage feasibility
  41  what the cheap device actually delivers, with the highest clearing rung
  42  the three-way decision and the recommendation
  43  the parameter-to-device-class audit
  44  the one-page handoff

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


def pct(v, nd=1):
    try:
        return f"{100.0 * float(v):.{nd}f}%"
    except (TypeError, ValueError):
        return "-"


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
F2 = lambda v: f"{v:.2f}"          # noqa: E731
F0 = lambda v: f"{v:.0f}"          # noqa: E731
FE = lambda v: f"{v:.0e}"          # noqa: E731


# ---------------------------------------------------------------------------
def s39():
    a, b, c, d = (raw("Q54A"), raw("Q54B"), raw("Q54C"), raw("Q54D"))
    out = ["## 39. The solid-state kill, confirmed at the MEASURED sensing "
           "length", ""]
    if not a:
        out += [f"{NR} -- Q54A fills this.", ""]
    else:
        out += [
            f"**The last optimism, removed.** Every session-13 number was "
            f"measured at an effective sensing length of "
            f"{f4(a.get('L_assumed_nm'), 2)} nm, which is `part_q24.WIN['L']` "
            f"and is CHOSEN. The MEASURED value from the same paper that "
            f"anchors the blockade is {f4(a.get('L_measured_nm'), 2)} nm, and "
            f"it has sat in `anchor13.RIG` beside the assumed one for the "
            f"whole session. {f4(a.get('L_measured_nm'), 2)} nm is a "
            f"{a.get('w_from_L', {}).get(str(a.get('L_measured_nm')), '?')}"
            f"-base reading head against the assumed 4, and the model's own "
            f"level map averages over the head, so the per-k-mer contrast "
            f"falls by x{f4(a.get('contrast_loss_from_the_longer_head'), 3)}.",
            "",
            table(a.get("rows") or [],
                  [("arm_name", "arm"), ("boost", "boost"), ("s_b", "s_b"),
                   ("coverage", "cov"), ("acc", "accuracy"),
                   ("sem_over_draws", "sem"), ("ctrl", "control"),
                   ("single_read_acc", "single read"),
                   ("verdict_vs_090", "vs 0.90")],
                  {"boost": F4, "s_b": F4}),
            "",
            f"**How much worse it gets.** Mean change from the corrected "
            f"length, over every bracket point and coverage: "
            f"{f4(a.get('mean_delta_measured_minus_baseline'))} accuracy, "
            f"against a combined sampling sd of 0.00723. Consensus at coverage "
            f"20 at the corrected length spans "
            f"{iv(a.get('headline_interval_consensus_c20'))} across the "
            f"bracket; single-read spans "
            f"{iv(a.get('headline_interval_single_read'))}.", "",
            table(a.get("deltas") or [],
                  [("boost", "boost"), ("coverage", "cov"),
                   ("baseline_L1.36_w4", "L 1.36, w 4"),
                   ("measured_L2.40_w7", "L 2.40, w 7"),
                   ("mismatch_L2.40_w4", "L 2.40, w 4 (mismatch)"),
                   ("delta_measured_minus_baseline", "delta"),
                   ("delta_in_combined_sd", "in sd")],
                  {"boost": F4, "delta_in_combined_sd": F2}),
            "",
            f"_{a.get('why_the_two_w_arms_are_both_reported')}_", "",
            f"_What this does NOT correct: "
            f"{a.get('what_this_does_NOT_correct')}_", "",
        ]
    out += ["### 39b. Why depth makes it worse -- the systematic ceiling", ""]
    if not b:
        out += [f"{NR} -- Q54B fills this.", ""]
    else:
        out += [
            table(b.get("rows") or [],
                  [("endpoint", "endpoint"), ("s_b", "s_b"),
                   ("per_read_error", "per-read error"),
                   ("consensus_error_one_pore", "consensus err (1 pore)"),
                   ("consensus_error_eight_pores", "consensus err (8 pores)"),
                   ("map_draw_component", "map component"),
                   ("systematic_fraction", "systematic fraction"),
                   ("systematic_at_or_above_ONE", "ceiling <= single read"),
                   ("depth_delta_c20_minus_c1", "acc(20) - acc(1)")],
                  {"s_b": F4, "systematic_fraction": pct}),
            "",
            f"**Is it a physical ceiling?** "
            f"{b.get('IS_IT_A_PHYSICAL_CEILING', {}).get('answer')}. "
            f"{b.get('IS_IT_A_PHYSICAL_CEILING', {}).get('criterion', '')}",
            "",
            f"_{b.get('why_depth_can_make_it_WORSE')}_", "",
        ]
    out += ["### 39c. THE VERDICT", ""]
    if not c:
        out += [f"{NR} -- Q54C fills this.", ""]
    else:
        out += [
            f"> **{c.get('THE_RECORD')}**", "",
            f"Scanned {c.get('n_rows_scanned')} solid-state de-novo rows from "
            f"{', '.join(c.get('sources_scanned') or [])} at coverages "
            f"{c.get('coverages_present')}. "
            f"{c.get('n_clearing_090')} clear 0.90; "
            f"{c.get('n_unresolved')} are UNRESOLVED; "
            f"{c.get('n_rows_with_ANY_draw_clearing_090')} rows have even a "
            f"single map draw clearing it.", "",
            table((c.get("rows") or [])[:12],
                  [("source", "item"), ("s_b", "s_b"), ("coverage", "cov"),
                   ("acc", "accuracy"), ("sem", "sem"), ("ctrl", "control"),
                   ("verdict", "verdict")], {"s_b": F4}),
            "",
            f"_{c.get('what_this_does_not_say')}_", "",
        ]
    out += ["### 39d. What would have to be MEASURED to overturn it", ""]
    if not d:
        out += [f"{NR} -- Q54D fills this.", ""]
    else:
        out += [
            f"Inverting the MEASURED accuracy-vs-s_b relation "
            f"({(d.get('inversion') or {}).get('form', '-')}, "
            f"{(d.get('inversion') or {}).get('n_points', 0)} points, rms "
            f"residual {f4((d.get('inversion') or {}).get('rms_residual'))}) "
            f"gives the s_b a solid-state pore would need to reach 0.90 at "
            f"depth 20: **{f4(d.get('s_b_required_for_090_at_depth_20'))}**, "
            f"against a measured solid-state bracket of "
            f"{iv(d.get('solid_state_bracket_s_b'))} -- a factor of "
            f"{f4(d.get('factor_above_the_highest_solid_state_endpoint'), 1)}x "
            f"above the highest published solid-state endpoint.", "",
            table(d.get("THE_BENCH_RESULT_THAT_WOULD_REOPEN_IT") or [],
                  [("measurement", "measurement"),
                   ("result_that_reopens", "result that reopens it"),
                   ("plausibility", "plausibility"),
                   ("cost_usd", "$")], {"cost_usd": F0}),
            "",
            f"_{d.get('the_honest_summary')}_", "",
        ]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s40():
    a, b, g = raw("Q55A"), raw("Q55B"), raw("Q55G")
    f, c, d, e = raw("Q55F"), raw("Q55C"), raw("Q55D"), raw("Q55E")
    out = ["## 40. The protein path: accuracy, and what it would take to "
           "build one", ""]
    if not a:
        out += [f"{NR} -- Q55A fills this.", ""]
    else:
        out += [
            f"**At the shared front end, the protein pore sits on its own "
            f"control.** Across the protein bracket "
            f"{iv(a.get('protein_bracket_s_b'))} at coverages "
            f"{a.get('coverages')}, every row lands within noise of its "
            f"shuffled-label control. The class's 5.78x advantage in RELATIVE "
            f"level spread is spent on its ~15x smaller current: the "
            f"amplifier's white floor does not scale down with the pore. "
            f"Q50A predicted exactly this.", "",
            table([r for r in (a.get("rows") or [])
                   if r.get("variant") == "baseline"],
                  [("s_b", "s_b"), ("coverage", "cov"), ("acc", "accuracy"),
                   ("ctrl", "control"), ("single_read_acc", "single read"),
                   ("noise_to_level", "noise/level"),
                   ("level_headroom", "headroom"),
                   ("verdict_vs_090", "vs 0.90")],
                  {"s_b": F4, "noise_to_level": F4, "level_headroom": F2}),
            "",
            f"Verdict at the shared front end (Q55B): "
            f"**{(b or {}).get('VERDICT', NR)}**, accuracy "
            f"{iv((b or {}).get('accuracy_interval_over_the_BRACKET_only'))}.",
            "",
        ]
    out += ["### 40b. The amplifier, not s_b, is the protein pore's binding "
            "constraint", ""]
    if not f:
        out += [f"{NR} -- Q55F fills this.", ""]
    else:
        out += [
            f"One variant broke the pattern and it was not a pore parameter: "
            f"the SAME pore behind a "
            f"{f4(f.get('quiet_amplifier_pA_rtHz'), 3)} pA/rtHz front end "
            f"instead of 0.060. It is the only configuration in this session "
            f"where depth helps by more than the combined sd.", "",
            table([r for r in (f.get("rows") or [])
                   if r.get("arm_name") == "quiet_amp"],
                  [("s_b", "s_b"), ("coverage", "cov"), ("acc", "accuracy"),
                   ("ctrl", "control"), ("single_read_acc", "single read"),
                   ("noise_to_level", "noise/level"),
                   ("verdict_vs_090", "vs 0.90")],
                  {"s_b": F4, "noise_to_level": F4}),
            "",
            "**Where the amplifier threshold is**, at the bracket mid, "
            "coverage 20:", "",
            table(f.get("amplifier_sweep_at_c20") or [],
                  [("i_white_amp", "pA/rtHz"), ("acc", "accuracy"),
                   ("ctrl", "control"), ("above_control_by", "above control"),
                   ("noise_to_level", "noise/level")],
                  {"i_white_amp": lambda v: f"{v:.3f}"}),
            "",
            f"_{f.get('the_reframe')}_", "",
            f"Verdict at the quiet front end (Q55G): "
            f"**{(g or {}).get('VERDICT', NR)}**, accuracy "
            f"{iv((g or {}).get('accuracy_interval_at_the_quiet_front_end'))}"
            f"{'' if not (g or {}).get('coverage_interval_to_clear') else ', clearing at coverage ' + str((g or {}).get('coverage_interval_to_clear'))}. "
            f"This SUPERSEDES Q55B.", "",
        ]
    out += ["### 40c. The motor question, measured", ""]
    if not d:
        out += [f"{NR} -- Q55D fills this.", ""]
    else:
        out += [
            table(d.get("rows") or [],
                  [("arm_name", "kinetics"), ("v_bases", "bases/s"),
                   ("motion", "motion"), ("dwell_cv", "dwell cv"),
                   ("samples_per_base", "samples/base"),
                   ("coverage", "cov"), ("acc", "accuracy"),
                   ("ctrl", "control")],
                  {"v_bases": FE, "samples_per_base": F2, "dwell_cv": F2}),
            "",
            f"**Does free coverage substitute for a motor?** "
            f"**{d.get('DOES_FREE_COVERAGE_SUBSTITUTE_FOR_A_MOTOR')}**. "
            f"{d.get('why_depth_cannot_substitute_if_it_does_not')}", "",
            f"_{d.get('what_passive_braking_can_actually_buy')}_", "",
        ]
    out += ["### 40d. Garage feasibility, per requirement", ""]
    if not c:
        out += [f"{NR} -- Q55C fills this.", ""]
    else:
        out += [
            table(c.get("rows") or [],
                  [("requirement", "requirement"), ("grade", "grade"),
                   ("cost_usd", "$"), ("blocking_step", "the blocking step"),
                   ("mark", "mark")], {"cost_usd": F0}),
            "",
            f"_{c.get('THE_HARD_PART')}_", "",
            f"_{c.get('what_is_NOT_hard')}_", "",
            f"_{c.get('every_row_is_JUDGED')}_", "",
        ]
    if e:
        rev = (g or {}).get("revised_total_usd")
        rev_s = "" if rev is None else (f", revised to ${f4(rev, 0)} once the "
                                        f"front end is a BOM line")
        blocker = ((g or {}).get("revised_blocking_item")
                   or e.get("THE_SINGLE_BLOCKING_ITEM"))
        out += ["### 40e. The protein BOM and the verdict", "",
                table(e.get("bom") or [],
                      [("line", "line"), ("cost_usd", "$"),
                       ("source", "source"), ("mark", "mark")],
                      {"cost_usd": F0}),
                "",
                f"**Total ${f4(e.get('total_usd'), 0)}{rev_s}. "
                f"VERDICT: {e.get('VERDICT')}.** Single blocking item: "
                f"{blocker}", "",
                f"_{e.get('honesty_note')}_", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s41():
    p, b, a, c, d = (raw("Q56P"), raw("Q56B"), raw("Q56A"), raw("Q56C"),
                     raw("Q56D"))
    out = ["## 41. What the cheap solid-state pore actually delivers", ""]
    out += ["### 41a. Composition, measured rather than inferred", ""]
    if not p:
        out += [f"{NR} -- Q56P fills this.", ""]
    else:
        out += [
            table(p.get("rows") or [],
                  [("endpoint", "endpoint"), ("s_b", "s_b"),
                   ("coverage", "cov"), ("gc_abs_error", "|dGC|"),
                   ("gc_signed_error", "signed dGC"),
                   ("gc_target_mean", "target GC"),
                   ("kmer3_cosine", "3-mer cosine"),
                   ("kmer3_l1", "3-mer L1"), ("len_ratio", "len ratio")],
                  {"s_b": F4}),
            "",
            f"_{p.get('bias_vs_scatter')}_", "",
            f"_{p.get('why_this_is_not_per_base_accuracy')}_", "",
        ]
    out += ["### 41b. Designed barcodes -- the most likely surviving product",
            ""]
    if not b:
        out += [f"{NR} -- Q56B fills this.", ""]
    else:
        out += [
            f"Codebooks of {b.get('barcode_length')}-base words, greedy "
            f"construction (no homopolymer above 2, GC in [0.4, 0.6]), read "
            f"end-to-end through the pore at boost "
            f"{f4(b.get('measured_at_boost'))} (s_b {f4(b.get('s_b'))}) at the "
            f"CORRECTED sensing length, decoded by nearest codeword over the "
            f"whole construct.", "",
            table(b.get("rows") or [],
                  [("arm", "arm"), ("min_dist", "min edit dist"),
                   ("codebook_size", "codebook"), ("coverage", "depth"),
                   ("single_read_id_accuracy", "ID acc, 1 read"),
                   ("vote_id_accuracy", "ID acc, vote"),
                   ("id_error_rate", "ID error"),
                   ("chance_level", "chance"),
                   ("base_accuracy_on_the_construct", "per-base acc")]),
            "",
            f"**{b.get('how_many_distinguishable_barcodes')}**", "",
            f"_{b.get('the_ECC_argument')}_", "",
            f"_{b.get('what_it_cannot_do')}_", "",
        ]
    out += ["### 41c. The task ladder at the realistic endpoints", ""]
    if not a:
        out += [f"{NR} -- Q56A fills this.", ""]
    else:
        for key, ep in (a.get("per_endpoint") or {}).items():
            out += [f"**{ep.get('endpoint')} (boost {key}, s_b "
                    f"{f4(ep.get('s_b'))})** -- highest clearing rung "
                    f"{ep.get('highest_rung_clearing')}: "
                    f"{ep.get('highest_task_clearing') or 'NOTHING CLEARS'}",
                    "",
                    table(ep.get("rows") or [],
                          [("rung", "#"), ("task", "task"),
                           ("metric", "metric"), ("required", "required"),
                           ("required_depth", "depth"),
                           ("achieved", "achieved"), ("sem", "sem"),
                           ("verdict", "verdict"),
                           ("verdict_flips_if_threshold_moves", "flips if")]),
                    ""]
        out += [f"_{a.get('thresholds_are_ASSUMED')}_", ""]
    out += ["### 41d. Reference-guided resequencing, separately", ""]
    if not c:
        out += [f"{NR} -- Q56C fills this.", ""]
    else:
        out += [
            table(c.get("unlocked") or [],
                  [("boost", "boost"), ("coverage", "cov"),
                   ("refguided_accuracy", "ref-guided"),
                   ("denovo_accuracy_at_the_same_depth", "de novo"),
                   ("lift", "lift"),
                   ("refguided_highest_rung", "rung (ref)"),
                   ("denovo_highest_rung", "rung (de novo)"),
                   ("rungs_unlocked", "unlocked")], {"boost": F4}),
            "",
            f"_{c.get('the_de_novo_leak')}_", "",
            f"_{c.get('note_on_the_corrected_length')}_", "",
        ]
    if d:
        out += ["### 41e. What it can honestly be sold as", "",
                f"> **{d.get('WHAT_IT_CAN_HONESTLY_BE_SOLD_AS')}**", "",
                f"**What it is NOT.** {d.get('WHAT_IT_IS_NOT')}", "",
                f"_{d.get('the_caveat_that_travels_with_it')}_", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s42():
    a, b, c = raw("Q57A"), raw("Q57B"), raw("Q57C")
    out = ["## 42. The three-way decision", ""]
    if not a:
        out += [f"{NR} -- Q57A fills this.", ""]
    else:
        out += [
            table(a.get("rows") or [],
                  [("path", "path"), ("cost_usd", "$"),
                   ("difficulty", "difficulty"),
                   ("accuracy_verdict", "accuracy verdict"),
                   ("highest_rung", "highest rung"),
                   ("blocking_item", "blocking item")], {"cost_usd": F0}),
            "",
            "**What changed this session**", "",
        ] + [f"- {x}" for x in (a.get("what_changed_this_session") or [])] + [
            "", f"_{a.get('the_shape_of_the_decision')}_", ""]
    if b:
        out += ["### 42b. P(works), cost, time, blocking risk", "",
                table(b.get("rows") or [],
                      [("path", "path"), ("P_works", "P(works)"),
                       ("total_cost_usd", "$"),
                       ("time_to_first_result_days", "days to first result"),
                       ("single_blocking_risk", "single blocking risk")],
                      {"P_works": lambda v: f"{v:.3f}", "total_cost_usd": F0,
                       "time_to_first_result_days": F0}),
                ""]
        for r in (b.get("rows") or []):
            out += [f"**{r.get('path')}** -- P(works) = "
                    f"{f4(r.get('P_works'), 3)}, decomposed:", ""]
            out += [f"  - {x['factor']}: {f4(x['p'], 2)}"
                    for x in (r.get("factors") or [])]
            out += [""]
        out += [f"_{b.get('the_shared_risk')}_", ""]
    if c:
        out += ["### 42c. THE RECOMMENDATION", "",
                f"> **{c.get('RECOMMENDATION')}. "
                f"{c.get('IN_ONE_SENTENCE')}**", "",
                f"**Derivation.** {c.get('derivation')}", "",
                f"**The strongest argument against it.** "
                f"{c.get('THE_STRONGEST_ARGUMENT_AGAINST_IT')}", "",
                f"**What would flip it to A.** "
                f"{c.get('what_would_flip_it_to_A')}", "",
                f"**What would flip it to C.** "
                f"{c.get('what_would_flip_it_to_C')}", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s43():
    a, b = raw("Q59A"), raw("Q59B")
    out = ["## 43. The parameter-to-device-class audit", "",
           "_The standing check this brief adds: for every key parameter, "
           "state which physical device class its value implies, and confirm "
           "that class matches the BOM._", ""]
    if not a:
        out += [f"{NR} -- Q59A fills this.", ""]
    else:
        out += [
            f"**The BOM.** {a.get('BOM_device_class')}", "",
            f"{a.get('n_parameters_audited')} parameters audited: "
            f"{a.get('n_matching')} match, {a.get('n_mismatched')} MISMATCH, "
            f"{a.get('n_latent')} latent.", "",
            table(a.get("rows") or [],
                  [("parameter", "parameter"), ("value", "value"),
                   ("mark", "mark"),
                   ("implied_device_class", "device class its value implies"),
                   ("matches_bom", "matches BOM"),
                   ("already_fixed_by", "fixed by")]),
            "",
            f"> **{a.get('THE_NEW_FINDING')}**", "",
            f"**Why this check catches what the others missed.** "
            f"{a.get('why_this_check_catches_what_the_others_missed')}", "",
            f"_{a.get('the_standing_rule_going_forward')}_", "",
        ]
    out += ["### 43b. The kinetics mismatch, measured", ""]
    if not b:
        out += [f"{NR} -- Q59B fills this.", ""]
    else:
        out += [
            table(b.get("rows") or [],
                  [("arm_name", "kinetics"), ("v_bases", "bases/s"),
                   ("motion", "motion"), ("dwell_cv", "dwell cv"),
                   ("samples_per_base", "samples/base"),
                   ("coverage", "cov"), ("acc", "accuracy"),
                   ("ctrl", "control"),
                   ("readable_in_principle", "readable")],
                  {"v_bases": FE, "samples_per_base": F2, "dwell_cv": F2}),
            "",
            f"**{b.get('the_measured_consequence')}**", "",
            f"_{b.get('why_this_is_an_UPPER_BOUND_on_unbraked_performance')}_",
            "",
            f"_{b.get('what_it_does_NOT_say')}_", "",
        ]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s44():
    d, a, bb, cc = raw("Q57D"), raw("Q58A"), raw("Q58B"), raw("Q58C")
    dd = raw("Q58D")
    out = ["## 44. The one-page handoff, and the stop condition", ""]
    if not d:
        out += [f"{NR} -- Q57D fills this.", ""]
    else:
        out += [
            f"### $400 and a bench tomorrow -- {d.get('recommended_path')}",
            "", f"> {d.get('the_one_sentence')}", "",
            f"_{d.get('how_to_read_this_page_given_the_recommendation', '')}_",
            "",
            "**What to buy**", "",
            table(d.get("what_to_buy") or [],
                  [("item", "item"), ("cost_usd", "$"), ("why", "why")],
                  {"cost_usd": F0}),
            "", f"Total ${f4(d.get('buy_total_usd'), 0)} of a "
                f"${f4(d.get('budget_usd'), 0)} budget.", "",
            "**What to measure, in order, and what result means STOP**", "",
            table(d.get("what_to_measure_first") or [],
                  [("order", "#"), ("what", "what"), ("why", "why"),
                   ("stop_if", "STOP if"), ("cost_usd", "$")],
                  {"cost_usd": F0}),
            "",
            f"**What the device is good for.** rung "
            f"{(d.get('what_the_device_is_good_for') or {}).get('highest_rung_clearing_at_the_worst_realistic_endpoint')}"
            f" -- "
            f"{(d.get('what_the_device_is_good_for') or {}).get('task') or 'nothing measured clears'}"
            f"; designed barcodes up to "
            f"{(d.get('what_the_device_is_good_for') or {}).get('designed_barcodes')} "
            f"distinguishable tags.", "",
            f"_{d.get('the_caveat_on_every_number_here')}_", "",
        ]
    out += ["### 44b. Can further simulation change the recommendation?", ""]
    if not a:
        out += [f"{NR} -- Q58A fills this.", ""]
    else:
        out += [
            table(a.get("headline_history") or [],
                  [("session", "session"), ("headline", "headline"),
                   ("what", "what it was"), ("moved_by", "moved by"),
                   ("note", "note")]),
            "",
            f"{a.get('n_external_moves')} moves came from EXTERNAL "
            f"measurements (mean |move| {f4(a.get('mean_external_move'))}) and "
            f"{a.get('n_internal_moves')} from internal audits (mean |move| "
            f"{f4(a.get('mean_internal_move'))}). Monotone downward: "
            f"{a.get('monotone_downward')}.", "",
            f"> **Can further simulation change the recommendation? "
            f"{a.get('CAN_SIMULATION_CHANGE_THE_RECOMMENDATION')}.**", "",
        ] + [f"- {x}" for x in (a.get("why_not") or [])] + [
            "", f"_{a.get('what_simulation_could_still_move')}_", ""]
    if bb:
        out += ["### 44c. The bench measurements, ranked by EVI", "",
                table(bb.get("evi_ranked") or [],
                      [("rank", "#"), ("measurement", "measurement"),
                       ("settles", "settles"), ("cost_usd", "$"),
                       ("days", "days"),
                       ("decision_it_changes", "decision it changes"),
                       ("result_that_changes_it", "result that changes it")],
                      {"cost_usd": F0}),
                "",
                f"> **{bb.get('RECOMMENDATION')}**", "",
                "**What stopping means concretely**", ""]
        out += [f"- {x}" for x in
                (bb.get("what_stopping_means_concretely") or [])]
        out += ["", f"_{bb.get('what_would_restart_simulation')}_", ""]
    if cc:
        out += ["### 44d. The one remaining computation", "",
                f"**{cc.get('computation')}**", ""]
        if cc.get("the_closest_candidate"):
            out += [f"_Closest candidate: {cc.get('the_closest_candidate')} "
                    f"-- {cc.get('why_even_that_does_not_qualify')}_", ""]
    if dd:
        out += ["### 44e. The cancellation record", "",
                f"{dd.get('queue_state_when_the_brief_arrived')}", "",
                f"**{dd.get('why_nothing_was_cancelled')}**", "",
                table(dd.get("what_WOULD_have_been_cancelled") or [],
                      [("item", "item"), ("status", "status"),
                       ("why", "why it would have been cancelled")]),
                "", "**What was done instead**", ""]
        out += [f"- {x}" for x in (dd.get("what_was_done_instead") or [])]
        out += ["", f"_{dd.get('the_standing_rule_going_forward')}_", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
def sections():
    out = []
    for fn in (s39, s40, s41, s42, s43, s44):
        try:
            out += [fn(), ""]
        except Exception as e:                               # noqa: BLE001
            out += [f"_Section {fn.__name__} failed to render: "
                    f"{type(e).__name__}: {e}._", ""]
    return out
