"""The session-13 THIRD-BRIEF sections of report13.md (Q30-Q32).

Same contract as `report13` and `report13_new`: nothing here recomputes an
accuracy, every section degrades to "NOT RUN" rather than to a stale number,
and a failure in this module cannot take the rest of the report down with it.

  (11) estimation-gap status -- CLOSED, OPEN PROBLEM or RESOLVED-NEGATIVE,
       with the oracle headroom stated either way            s_estimation_gap
  (12) which gates were blind and which were probe-informed  s_provenance
   Q31 the hardened N = 5 claim, audited                     s_q31
   Q32 what landed and what did not, plus the revised BOM    s_q32

Section 12 recomputes its ledger from prereg13.jsonl and findings13.jsonl on
every render rather than reading Q32Z's stored output, so an item that lands
after Q32Z ran still appears in the table.
"""
from __future__ import annotations

import json

from src.s13.common13 import RAW13

NR = "_NOT RUN in this session._"


def det(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8")).get("detail")
    except Exception:                                        # noqa: BLE001
        return None


def _f(v, nd=4):
    if v is None:
        return "-"
    if isinstance(v, float):
        return f"{v:.{nd}f}"
    return str(v)


def _tbl(rows, cols):
    if not rows:
        return NR
    out = ["| " + " | ".join(h for _, h in cols) + " |",
           "|" + "|".join("---" for _ in cols) + "|"]
    for r in rows:
        # A findings block may store a ranking as a list of STRINGS rather
        # than a list of dicts (Q31R's `ranked_by_influence` does), and a bare
        # `r.get` then raises AttributeError and costs the whole brief's
        # sections. The row is coerced instead, so a differently-shaped record
        # degrades to one readable column rather than deleting five sections.
        if not isinstance(r, dict):
            r = {cols[0][0]: str(r)}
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
                cells.append(str(v)[:90])
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


# ---------------------------------------------------------------------------
def s_estimation_gap():
    """(11) -- the status, with the oracle headroom stated either way."""
    a, b = det("Q30A"), det("Q30B")
    c, d, e, f = det("Q30C"), det("Q30D"), det("Q30E"), det("Q30F")
    L = ["## 11. THE ESTIMATION GAP - closed, open, or resolved-negative", ""]
    if not any((a, b, c, d, e)):
        return "\n".join(L + [
            NR,
            "",
            "_Q24D FAILED at +0.0043 +- 0.0014 against a +0.03 gate, beside an "
            "ORACLE headroom of +0.1210 measured on the same traces. Until "
            "Q30 runs, that pair stands as FAIL-BUT-HEADROOM-OPEN and must not "
            "be read as resolved-negative._", ""])

    head = None
    for src in (e, a, b, c, d):
        if src:
            head = (src.get("oracle_headroom_at_91pc_pink")
                    or (src.get("oracle_reference") or {}).get(
                        "oracle_headroom_at_91pc_pink"))
            if head is not None:
                break

    if e:
        status = e.get("estimation_gap_status")
        L += [f"**STATUS: {status}.**", ""]
        L += [f"- declared estimator: `{e.get('declared_estimator')}` "
              f"({e.get('declaration_provenance')})",
              f"- paired gain over the tuned iid HMM: "
              f"**{_f(e.get('paired_gain_mean'))} +- "
              f"{_f(e.get('paired_gain_sem'))}** over "
              f"{e.get('n_draws')} draws x {e.get('n_pools')} pools",
              f"- draws with a positive gain: "
              f"{e.get('draws_with_positive_gain')}/{e.get('n_draws')}",
              f"- gate {_f(e.get('gate'))}, verdict (2 sem band): "
              f"**{e.get('verdict_2sem')}**",
              f"- ORACLE headroom at 91% pink: **{_f(head)}**; fraction of it "
              f"captured: "
              f"{_f(e.get('fraction_of_oracle_headroom_captured'), 3)}",
              f"- Q24D, for comparison: {_f(e.get('q24d_for_comparison'))}",
              ""]
        L += ["> " + str(e.get("the_distinction_that_matters", "")), ""]
        L += [f"_Gate provenance: {e.get('gate_provenance')}_", ""]
        if e.get("rows"):
            L += ["", _tbl(e["rows"], [
                ("draw", "draw"), ("acc_iid", "iid"),
                ("acc_estimator", "estimator"), ("paired_gain", "gain"),
                ("ctrl_est", "control")]), ""]
    else:
        L += ["**STATUS: NOT YET SCORED.** Q30E has not run. The oracle "
              f"headroom stands at {_f(head)} and Q24D's practical gain at "
              "+0.0043.", ""]

    if a:
        L += ["### Why a FAIL here is not a closure", "",
              a.get("why_this_is_not_closed", ""), "",
              "**What Q24 never tried.** " + a.get("what_q24_never_tried", ""),
              "",
              f"Structural checks: contains `hmm_tuned` exactly: "
              f"**{a.get('contains_hmm_tuned_exactly')}**; contains Q24G's "
              f"oracle arm exactly: **{a.get('contains_q24g_oracle_exactly')}**. "
              f"A construction that contains both the baseline and the ceiling "
              f"as exact special cases cannot be measuring something other "
              f"than the gap between them.", ""]

    if b:
        L += ["### EM over the complete path - gain per iteration", ""]
        L += [_tbl(b.get("per_iteration") or [], [
            ("p", "AR order"), ("iters", "EM iterations"), ("acc", "accuracy"),
            ("gain_over_iid", "gain vs iid"),
            ("delta_from_previous_iter", "delta from previous"),
            ("ctrl", "control")]), ""]
        dec = b.get("headroom_decomposition") or {}
        L += ["**The headroom, decomposed.** The two arms below are ORACLE and "
              "are upper bounds only.", "",
              f"- best PRACTICAL arm on the selection set: "
              f"`{dec.get('practical_best_on_selection_set')}` at "
              f"{_f(dec.get('practical_best_gain'))}",
              f"- with rho taken from the true residual: "
              f"{_f(dec.get('ORACLE_rho_gain'))} "
              f"(cost of estimating the noise model: "
              f"{_f(dec.get('cost_of_estimating_rho'))})",
              f"- with the signal known exactly: "
              f"{_f(dec.get('ORACLE_signal_gain'))} "
              f"(cost of estimating the signal: "
              f"{_f(dec.get('cost_of_estimating_the_signal'))})", "",
              "_" + str(dec.get("mark", "")) + "_", ""]

    if c:
        if c.get("ran") is False:
            L += ["### The learned estimator", "",
                  f"**NOT RUN.** {c.get('why')}", "",
                  "_" + str(c.get("consequence", "")) + "_", ""]
        else:
            tr = (c.get("training") or {}).get("real") or {}
            L += ["### The learned estimator (dilated 1-D conv net)", "",
                  f"- trained on pools "
                  f"{(c.get('leakage') or {}).get('training_pools')}, draws "
                  f"{(c.get('leakage') or {}).get('training_draws')}; "
                  f"evaluated on pools "
                  f"{(c.get('leakage') or {}).get('evaluation_pools')}, draws "
                  f"{(c.get('leakage') or {}).get('evaluation_draws')}",
                  f"- device: {tr.get('device')}, validation MSE "
                  f"{_f(tr.get('val_mse'), 5)} against a target variance of "
                  f"{_f(tr.get('val_mse_baseline'), 5)}",
                  f"- best held-out gain: "
                  f"**{_f(c.get('best_gain_on_selection_set'))}** "
                  f"(`{c.get('declared_from_Q30C')}`)",
                  f"- SHUFFLED-TARGET control net: "
                  f"{_f(c.get('shuffled_control_gain'))}; the real net beats "
                  f"its control by {_f(c.get('beats_shuffled_control_by'))}",
                  ""]
            L += [_tbl(c.get("rows") or [], [
                ("arm", "arm"), ("acc", "accuracy"),
                ("gain_over_iid", "gain vs iid"),
                ("sem_over_draws", "sem"), ("ctrl", "control")]), ""]

    if d:
        L += ["### Ridge Yule-Walker instead of the hard 0.9 cap", "",
              d.get("what_this_replaces", ""), "",
              f"Declared `{d.get('declared_from_Q30D')}` (lam "
              f"{d.get('declared_lam')}, eta {d.get('declared_eta')}), chosen "
              f"on fold A at {_f(d.get('chosen_on_fold_A_gain'))} and "
              f"confirmed on fold B at "
              f"{_f(d.get('confirmed_on_fold_B_gain'))}. Survives the second "
              f"fold: **{d.get('selection_survives_the_second_fold')}**.", "",
              _tbl(d.get("surface") or [], [
                  ("lam", "lam"), ("eta", "eta"),
                  ("gain_fold_A", "gain fold A"),
                  ("gain_fold_B", "gain fold B"),
                  ("mean_gain", "mean")]), ""]

    if f:
        L += ["### The N ladder with the declared estimator", ""]
        if f.get("ran") is False:
            L += [f"**NOT RUN, on a pre-registered condition.** {f.get('why')}",
                  "", "_" + str(f.get("consequence", "")) + "_", ""]
        else:
            L += [_tbl(f.get("rows") or [], [
                ("N", "N"), ("arm", "arm"), ("acc", "accuracy"),
                ("sem", "sem"), ("ctrl", "control"),
                ("draws_clearing", "draws clearing"),
                ("verdict_vs_0.90", "vs 0.90")]), "",
                f"N = 3: **{f.get('N3_clears_0.90')}**; N = 1: "
                f"**{f.get('N1_clears_0.90')}**", ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------
def s_provenance():
    """(12) -- which gates were blind and which were probe-informed."""
    L = ["## 12. Which gates were BLIND and which were PROBE-INFORMED", ""]
    try:
        from src.s13.part_q32 import classify_gates
        rows, defaulted = classify_gates()
    except Exception as e:                                   # noqa: BLE001
        return "\n".join(L + [f"_ledger unavailable: {type(e).__name__}: {e}_",
                              ""])
    if not rows:
        return "\n".join(L + [NR, ""])
    blind = [r for r in rows if r["provenance"] == "BLIND"]
    probe = [r for r in rows if r["provenance"] == "PROBE-INFORMED"]
    L += [f"{len(rows)} gated findings: **{len(blind)} blind**, "
          f"**{len(probe)} probe-informed**.", "",
          "A pre-registration written after seeing a probe of the same "
          "construction is weaker evidence than one written blind, in both "
          "directions: it is less likely to be a fluke and more likely to have "
          "been placed where it was because of what the probe showed. A FAIL "
          "against a probe-informed threshold and a FAIL against a blind one "
          "are not the same claim and this table exists so they are not read "
          "as one.", ""]
    L += [_tbl(sorted(rows, key=lambda r: (r["provenance"], r["id"])), [
        ("id", "id"), ("gate", "gate"), ("metric", "metric"),
        ("verdict", "verdict"), ("provenance", "provenance"),
        ("why", "why")]), ""]
    if defaulted:
        L += ["_Classified BLIND by the default rule (registered before the "
              "item ran, no probe on record) rather than by an explicit marker: "
              + ", ".join(defaulted) + ". A reader who knows otherwise about "
              "any of these should move it._", ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------
def s_q31():
    d = det("Q31R")
    L = ["## 7b. The hardened N = 5 claim, audited", ""]
    if not d:
        return "\n".join(L + [NR, ""])
    L += [d.get("why_this_is_an_audit_and_not_a_rerun", ""), "",
          f"{d.get('n_answered')}/{d.get('n_sub_asks')} sub-asks answered.", "",
          _tbl(d.get("coverage") or [], [
              ("sub_ask", "sub-ask"), ("answered_by", "answered by"),
              ("answered", "answered"), ("reading", "reading")]), ""]
    h = d.get("hardened_claim")
    if h:
        L += ["### The claim at full width", "",
              f"**{_f(h.get('acc'))} +- {_f(h.get('sem'))}** over "
              f"{h.get('n_draws')} level-map draws x {h.get('n_pools')} "
              f"molecule pools; clearing fraction "
              f"{_f(h.get('draws_clearing'), 3)}; holds at full width: "
              f"**{h.get('holds_at_full_width')}**.", ""]
    t = d.get("blockade_tail")
    if t:
        L += ["### Across the MEASURED blockade distribution", "",
              f"At the mean (0.25): {_f(t.get('at_the_mean'))}. At "
              f"0.25 - 2sd = 0.16: **{_f(t.get('at_minus_2sd_0.16'))}**, "
              f"survives: **{t.get('survives_at_minus_2sd')}**.", "",
              _tbl(t.get("rows") or [], [
                  ("blockade", "blockade"), ("sd_from_mean", "sd from mean"),
                  ("acc_draw_and_pool_averaged", "accuracy"),
                  ("sem_over_draws", "sem"),
                  ("draws_clearing_0.90", "draws clearing"),
                  ("verdict_2sem", "verdict")]), ""]
    p = d.get("p_works")
    if p:
        L += ["### P(N = 5 works) over the full ledger", "",
              f"**{_f(p.get('P_N5_works'), 3)}** from {p.get('n_draws')} Latin "
              f"hypercube draws ({p.get('n_evaluated')} evaluated) at "
              f"{p.get('reads_per_draw')} reads each.", "",
              "_" + str(p.get("read_count_caveat", "")) + "_", "",
              _tbl(p.get("ranked_by_influence") or [], [
                  ("param", "parameter"), ("name", "parameter"),
                  ("influence", "influence"), ("spearman", "spearman")]), ""]
    el = d.get("elasticity")
    if el:
        L += ["### Elasticity ranking (OAT +-50%)", "",
              _tbl(el.get("ranking") or [], [
                  ("param", "parameter"), ("name", "parameter"),
                  ("max_abs_delta", "max |delta|"),
                  ("delta", "delta")]), "",
              "_" + str(el.get("caveat", "")) + "_", ""]
        if el.get("coherent_sign_flips_vs_OAT") is not None:
            L += [f"Coherent re-derivation flips the sign of "
                  f"{el['coherent_sign_flips_vs_OAT']} OAT conclusion(s). "
                  + str(el.get("why_coherent_is_the_real_one", "")), ""]
    m = d.get("mechanism")
    if m:
        L += ["### The physical re-read mechanism", "",
              f"Candidates: {', '.join(m.get('mechanisms') or [])}.", "",
              "**" + str(m.get("recommendation", "")) + "**", "",
              str(m.get("the_decisive_distinction", "")), ""]
    if d.get("not_answered"):
        L += ["_NOT ANSWERED: " + "; ".join(d["not_answered"]) + "._", ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------
def s_q32():
    L = ["## 13. Did the queued work land, and the revised BOM", ""]
    try:
        from src.s13.part_q32 import completion_rows
        rows = completion_rows()
    except Exception:                                        # noqa: BLE001
        rows = (det("Q32A") or {}).get("rows") or []
    if rows:
        L += [_tbl(rows, [("ask", "ask"), ("status", "status"),
                          ("n_done", "done"), ("n_items", "items"),
                          ("outstanding", "outstanding")]), ""]
    else:
        L += [NR, ""]
    d = det("Q32D")
    if d:
        L += ["### Revised BOM and kill criterion", "",
              f"**{d.get('honest_status')}**", "",
              f"- inputs used: {', '.join(d.get('inputs_used') or []) or '-'}",
              f"- inputs missing: "
              f"{', '.join(d.get('inputs_missing') or []) or 'none'}", ""]
        for line in d.get("consequences_for_the_bom") or []:
            L += ["- " + str(line)]
        L += [""]
    return "\n".join(L)


def s_fooling3():
    """The third brief's own self-deception list. Hand-written, because the
    things worth confessing are the ones no item measured."""
    L = ["## 14. WHERE I MIGHT BE FOOLING MYSELF (third brief)", "",
         "In descending order of how much a mistake would cost.", ""]
    items = [
        "**An interactive probe of mine contention-damaged a measured item, "
        "and this time it cost a number rather than a caveat.** While the Q30 "
        "code was being smoke-tested from a second shell, the driver reached "
        "Y2, whose cost probe correctly detected outsider processes and "
        "discarded 3/3 probes as CONTENTION-DAMAGED, then stopped its exact "
        "sweep at w = 2. Y2's ACCURACY numbers are seed-deterministic and are "
        "unaffected; its COST numbers for w = 3 do not exist because of me. "
        "The single-writer discipline worked exactly as designed -- it refused "
        "to report a damaged measurement -- and the damage was still mine.",

        "**The Q30 estimator FAMILIES were chosen after reading Q24G's "
        "source, not blind.** The decomposition in this section -- that the "
        "oracle's advantage is applying the filter to the noise alone, so the "
        "whole gap is the signal estimate -- is what selected EM over the "
        "complete path, the posterior mean, the Wiener-gated feedback and the "
        "conv net. Q30B/C/D hold out the HYPER-PARAMETERS on pools 8-15 and "
        "the gate is scored on pools 0-7, so the numbers are not selected on "
        "the data they are scored on. But the family search was informed, and "
        "if a gate clears by a small margin part of that margin is my search.",

        "**The posterior-mean and Wiener arms were added to Q30B after a "
        "4-read interactive probe.** That probe showed them at -0.005 to "
        "+0.000 against an iid baseline of 0.8863, i.e. inside the +-1-base "
        "resolution of a 218-base read and therefore uninformative. They were "
        "added because they are the principled attack on the diagnosed "
        "bottleneck, not because the probe favoured them -- but the sequence "
        "was probe-then-register and it is recorded here as such.",

        "**Q30E's gate is inherited, not blind.** +0.03 comes from Q24D, "
        "which was itself set after an interactive probe. Section 12 carries "
        "this per gate. Two FAILs against the same probe-informed threshold "
        "are one piece of evidence about that threshold, not two.",

        "**The oracle headroom is the most quotable number in this report and "
        "the least achievable.** Q24G, and the structural check in Q30A that "
        "reproduces it to 1e-15, both hand the decoder the simulator's clean "
        "signal. It is an upper bound. If Q30E fails, the correct reading is "
        "'the estimation problem is hard', not 'a better decoder is around the "
        "corner' -- and equally not 'there is nothing there'.",

        "**Q31 is an audit, not a measurement.** Its numbers are Q27's. If "
        "Q27 is wrong, Q31R repeats the error with an extra layer of "
        "confidence-inspiring formatting on top. The one thing it does "
        "independently is refuse to fill an unanswered sub-ask from a "
        "neighbouring item's grid.",

        "**The learned estimator is trained on the simulator that scores it.** "
        "Pools and level-map draws are disjoint, so there is no leakage in the "
        "usual sense -- but every trace it ever sees comes from this project's "
        "own channel model. A net that learns this simulator's noise perfectly "
        "would tell us nothing about a real pore, and its held-out gain here "
        "is a statement about the model, not about hardware.",
    ]
    L += [f"{i+1}. {t}" for i, t in enumerate(items)]
    L += [""]
    return "\n".join(L)


def sections():
    return [s_estimation_gap(), s_provenance(), s_q31(), s_q32(), s_fooling3()]
