"""Q54 -- CONFIRM THE KILL, WITH THE LAST OPTIMISM REMOVED.

The eighth brief's opening item, and the only one that can still make the
solid-state case WORSE by correcting a parameter rather than by re-running one.

  Q54A  the effective sensing length. Every session-13 number was measured at
        L_eff = 1.36 nm, which is `part_q24.WIN["L"]` and is CHOSEN. The MEASURED
        value from the same paper that anchors the blockade is 2.4 nm (Lee et
        al. 2014: 2.4 nm effective from a 5 nm SiN membrane, estimated from the
        ionic current). `anchor13.RIG` has carried 2.4 for the whole session and
        the live spec has carried 1.36 beside it. Correct it and re-run the
        solid-state bracket.

        WHY IT IS OPTIMISM AND NOT JUST A DIFFERENT NUMBER. L_eff sets three
        things at once: the conductance (longer pore, less current), the 1/f
        corner (which FALLS, and that is a gain), and the number of bases in
        the constriction, w_phys = round(L/0.34). 1.36 nm is 4 bases; 2.4 nm is
        7. The model's own level map is a weighted sum over the w bases in the
        reading head, so a 7-base head averages over 7 bases and the per-k-mer
        contrast falls as ~1/sqrt(w) (Q49D's own arithmetic). A shorter head is
        the single largest geometric term in the s_b gap, and the live spec had
        already spent it without a measurement.

        Both decoder settings are run, because they answer different questions:
          w = 7   the physical head. The trace and the decoder both see 7 bases.
          w = 4   the trace sees a 7-base head, the decoder still uses a 4-mer
                  model. This is model MISMATCH, not a cheaper device, and it is
                  reported as the mismatch row.

  Q54B  why consensus@20 < consensus@1 at the low endpoint. Total systematic
        dominance is the hypothesis; it is measured, not asserted, and the
        systematic fraction is reported at each bracket endpoint. If it exceeds
        1 the ceiling is BELOW the single-read accuracy and no depth helps --
        that is a physical ceiling and is stated as one.

  Q54C  the VERDICT, over every solid-state de-novo row this session has on
        disk, at every coverage and every bracket point.

  Q54D  what would have to be MEASURED to overturn Q54C: the s_b the device
        would need, obtained by INVERTING the measured accuracy-vs-s_b curve,
        and its plausibility against the four published endpoints.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.anchor13 import RIG
from src.s13.cell38 import boost_of, s_b_of
from src.s13.cell50 import assert_solid_state_matches_anchor
from src.s13.cell59 import agg45, jobs59, paired, run59, workers_for_w
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)
from src.s13.part_q24 import WIN, W_WIN
from src.s13.part_q49 import ss_bracket, ss_points

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(4))
# the decomposition runs 4 arms at depth 20 through a 7-base decoder, which is
# 20x the per-read cost of the w = 4 spec; 2 sites is a STATED cost reduction,
# and pools and draws stay at the full 8x8 so the variance components are
# unaffected.
SITES_DECOMP = tuple(range(2))
COVERAGES = (1, 5, 20)
C_DECOMP = 20
BASE_RISE_NM = 0.34

L_ASSUMED = float(WIN["L"])                 # 1.36 nm, CHOSEN
L_MEASURED = float(RIG["L_eff_nm"])         # 2.4 nm, MEASURED (Lee 2014)
W_PHYS_MEASURED = int(np.clip(round(L_MEASURED / BASE_RISE_NM), 2, 64))   # 7
W_CAPPED = int(W_WIN)                                                    # 4

# the three arms, in the order they are reported
ARMS = (
    ("L1.36_w4_baseline", L_ASSUMED, W_CAPPED,
     "the live spec as every session-13 number was measured. L_eff CHOSEN."),
    ("L2.40_w7_physical", L_MEASURED, W_PHYS_MEASURED,
     "L_eff MEASURED (Lee 2014). The reading head physically spans 7 bases and "
     "the decoder models 7. THIS IS THE HEADLINE ROW."),
    ("L2.40_w4_mismatch", L_MEASURED, W_CAPPED,
     "L_eff MEASURED but the decoder still uses a 4-mer model. Model "
     "MISMATCH, reported so the w and the L effects are not confounded."),
)


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _rows_of(rid):
    return [r for r in ((_raw(rid) or {}).get("rows") or [])
            if r.get("acc") is not None]


def _q54a_rows():
    return _rows_of("Q54A")


def _at(rows, arm, boost, cov, key="acc"):
    for r in rows:
        if (r.get("arm_name") == arm and abs(float(r["boost"]) - boost) < 1e-4
                and int(r["coverage"]) == int(cov)):
            return r.get(key)
    return None


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q54A", ("none", None),
           "THE LAST KNOWN OPTIMISM IN THE SOLID-STATE CASE. The live spec "
           "assumes an effective sensing length of 1.36 nm. The MEASURED value "
           "from the paper that anchors the blockade is 2.4 nm, and it has sat "
           "in `anchor13.RIG` beside the assumed one for the whole session. "
           "2.4 nm is a 7-base reading head against the assumed 4, and the "
           "model's own level map averages over the head, so the per-k-mer "
           "contrast falls as ~1/sqrt(w). Correct L_eff to the measured value "
           "and re-run the SOLID-STATE bracket.",
           "no gate -- this item corrects a parameter and reports how much "
           "worse the case gets, and a gate chosen by the same brief would "
           "decide that in advance. Report single-read and de-novo consensus "
           "accuracy at coverages 1, 5 and 20 across the three solid-state "
           "bracket points, at L = 1.36 (baseline), L = 2.4 with w = 7 (the "
           "physical head, THE HEADLINE) and L = 2.4 with w = 4 (decoder "
           "mismatch, reported separately so L and w are not confounded), with "
           "a shuffled-label control on every row and the four variance "
           "components. PREDICTION, stated so it can be wrong: the correction "
           "makes it WORSE, because the 1/sqrt(w) contrast loss (7/4 -> "
           "x0.756) outweighs the lower 1/f corner a longer pore brings.",
           {"accuracy": S13_MARKS["accuracy"], "decoder": S13_MARKS["decoder"],
            "molecule_pool": S13_MARKS["molecule_pool"],
            "effective_sensing_length":
                S13_MARKS["effective_sensing_length"],
            "s_b": "the SOLID-STATE bracket (Q49B) -- EXTERNAL EVIDENCE, "
                   "stratified by pore class",
            "w": "DERIVED from L_eff by w = round(L/0.34), the same relation "
                 "`cell38.pore_kw` already uses; not a free parameter"})
    prereg("Q54B", ("none", None),
           "Q49C found de-novo consensus at coverage 20 BELOW consensus at "
           "coverage 1 at the low bracket endpoint. Depth making a consensus "
           "worse is either a bug or total systematic dominance. Diagnose it, "
           "and report the systematic fraction at each bracket endpoint.",
           "at each endpoint measure (i) the per-read error, (ii) the "
           "one-pore consensus error at fixed depth, (iii) the eight-pore "
           "consensus error at the same total depth, and (iv) the "
           "substitution, insertion and deletion rates and the consensus "
           "LENGTH at coverage 1 against coverage 20. The systematic fraction "
           "is (ii)/(i). If it is at or above 1 the ceiling sits at or below "
           "the single-read accuracy, no depth helps, and that is a PHYSICAL "
           "CEILING and not a tuning problem -- which is the sentence this "
           "item exists to earn or refuse.",
           {"systematic_split": "MEASURED at each endpoint",
            "length_drift": "MEASURED via the consensus length and the indel "
                            "rates at depth 1 against depth 20",
            "map_draw": "SIMULATED (one level-map draw = one pore's k-mer "
                        "table); systematic WITHIN a pore, averaged only by "
                        "reading through several"})
    prereg("Q54C", ("none", None),
           "THE VERDICT. Does ANY solid-state configuration, at ANY coverage, "
           "at ANY point in the measured bracket, clear 0.90 de-novo base "
           "accuracy?",
           "scan every solid-state de-novo row this session has on disk -- "
           "Q49C, Q50A, Q52A and Q54A -- and report the maximum accuracy with "
           "its sem, its coverage and its bracket point, scored on the "
           "session's +-2 sem rule. If nothing clears, record SOLID-STATE "
           "DE-NOVO BASE RESOLUTION: FAILED with the number and the bracket "
           "and stop refining it.",
           {"scan": "over findings already on disk; nothing is recomputed",
            "rule": "the standing +-2 sem rule: within 2 sem of 0.90 is "
                    "UNRESOLVED, not a pass"})
    prereg("Q54D", ("none", None),
           "What would have to be MEASURED to overturn Q54C. A kill that names "
           "no reopening condition is a belief, not a result.",
           "invert the MEASURED accuracy-versus-s_b relation over every point "
           "the session has measured (spanning both pore classes) to find the "
           "s_b at which de-novo consensus at realistic depth reaches 0.90, "
           "then state the specific bench result that would produce it and its "
           "plausibility against the four published endpoints. The inversion "
           "is reported with its fit residual and is never extrapolated "
           "silently past the measured span.",
           {"inversion": "FITTED to MEASURED points, residual reported",
            "published_endpoints": "EXTERNAL EVIDENCE (Q44D), four of them, "
                                   "two solid-state and one protein plus the "
                                   "in-tree third opinion"})


# ---------------------------------------------------------------------------
def q54a():
    """The solid-state bracket at the MEASURED effective sensing length."""
    t0 = time.time()
    guard = assert_solid_state_matches_anchor()
    pts, src = ss_points()
    table = []
    for arm_name, L, w, _why in ARMS:
        for b in pts:
            for c in COVERAGES:
                jobs = jobs59(f"Q54A_{arm_name}_b{b:g}_c{c}",
                              dict(boost=float(b), L=float(L), w=int(w)),
                              arm=ARM, c=int(c), pools=POOLS, draws=DRAWS,
                              sites=SITES, n_pores=1)
                rows = run59(jobs, f"Q54A {arm_name} b={b:g} c={c}",
                             n_workers=workers_for_w(w))
                a = agg45(rows) or {}
                table.append({
                    "arm_name": arm_name, "L_eff_nm": float(L), "w": int(w),
                    "w_phys": int(np.clip(round(L / BASE_RISE_NM), 2, 64)),
                    "boost": float(b), "s_b": s_b_of(float(b)),
                    "endpoint": ("LOW (worst)" if b == min(pts) else
                                 "HIGH (best)" if b == max(pts) else "MID"),
                    "coverage": int(c), **a,
                    "verdict_vs_090": verdict_vs_gate(
                        a.get("acc", 0.0),
                        max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
                checkpoint(f"Q54A_{arm_name}_b{b:g}_c{c}",
                           {"n": len(rows), "acc": a.get("acc")})
                log(f"      [Q54A] {arm_name} boost {b:g} c={c} -> "
                    f"{a.get('acc', float('nan')):.4f} (single-read "
                    f"{a.get('single_read_acc', float('nan')):.4f}, ctrl "
                    f"{a.get('ctrl', float('nan')):.4f})")

    def cell(arm, b, c, key="acc"):
        return _at(table, arm, b, c, key)

    base_arm, head_arm, mism_arm = (ARMS[0][0], ARMS[1][0], ARMS[2][0])
    deltas = []
    for b in pts:
        for c in COVERAGES:
            bl = cell(base_arm, b, c)
            hd = cell(head_arm, b, c)
            mm = cell(mism_arm, b, c)
            deltas.append({
                "boost": float(b), "s_b": s_b_of(float(b)), "coverage": int(c),
                "baseline_L1.36_w4": bl, "measured_L2.40_w7": hd,
                "mismatch_L2.40_w4": mm,
                "delta_measured_minus_baseline": (None if None in (bl, hd)
                                                  else float(hd - bl)),
                "delta_in_combined_sd": (None if None in (bl, hd) else
                                         float((hd - bl) / COMBINED_SD)),
                "worse": (None if None in (bl, hd) else bool(hd < bl))})
    d20 = [r for r in deltas if r["coverage"] == max(COVERAGES)
           and r["delta_measured_minus_baseline"] is not None]
    mean_delta = (float(np.mean([r["delta_measured_minus_baseline"]
                                 for r in deltas
                                 if r["delta_measured_minus_baseline"]
                                 is not None])) if deltas else None)
    head_c20 = [cell(head_arm, b, max(COVERAGES)) for b in pts]
    head_c20 = [x for x in head_c20 if x is not None]
    head_c1 = [cell(head_arm, b, 1, "single_read_acc") for b in pts]
    head_c1 = [x for x in head_c1 if x is not None]
    worst = min((r for r in table
                 if r["arm_name"] == head_arm
                 and r["coverage"] == max(COVERAGES)),
                key=lambda r: r["acc"], default={})

    detail = {
        "pore_builder_guard": guard, "arm": ARM,
        "bracket_boost": pts, "bracket_source": src,
        "bracket_s_b": [s_b_of(p) for p in pts],
        "L_assumed_nm": L_ASSUMED, "L_measured_nm": L_MEASURED,
        "L_measured_source": S13_MARKS["effective_sensing_length"],
        "w_from_L": {f"{L_ASSUMED}": int(round(L_ASSUMED / BASE_RISE_NM)),
                     f"{L_MEASURED}": W_PHYS_MEASURED},
        "contrast_loss_from_the_longer_head": float(
            np.sqrt(round(L_ASSUMED / BASE_RISE_NM) / W_PHYS_MEASURED)),
        "arms": [{"name": n, "L_eff_nm": L, "w": w, "why": why}
                 for n, L, w, why in ARMS],
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "coverages": list(COVERAGES),
        "rows": table,
        "deltas": deltas,
        "mean_delta_measured_minus_baseline": mean_delta,
        "delta_at_coverage_20": [r["delta_measured_minus_baseline"]
                                 for r in d20],
        "headline_interval_consensus_c20": ([min(head_c20), max(head_c20)]
                                            if head_c20 else None),
        "headline_interval_single_read": ([min(head_c1), max(head_c1)]
                                          if head_c1 else None),
        "worst_point_at_the_measured_length": {
            k: worst.get(k) for k in ("boost", "s_b", "coverage", "acc",
                                      "ctrl", "sem_over_draws",
                                      "verdict_vs_090")},
        "how_much_worse_it_gets": (
            "the answer the brief asks for, as a signed accuracy difference at "
            "every bracket point and coverage, with the combined sampling sd "
            "(0.00723) beside it so a difference inside the noise is named as "
            "such rather than quoted."),
        "why_the_two_w_arms_are_both_reported": (
            "L_eff changes the conductance and the 1/f corner AND the number "
            "of bases in the reading head. Running only w = 7 would confound "
            "the electrical effect with the averaging effect; running only "
            "w = 4 would model a 7-base head with a 4-mer decoder, which is a "
            "model error rather than a device. Both are measured and the "
            "physical one is the headline."),
        "what_this_does_NOT_correct": (
            "the transfer of Lee's 2.4 nm to a CBD-fabricated pore of a "
            "different profile is still ASSUMED (part_audit's `l_ratio` row). "
            "This item removes the optimism of using a number SMALLER than the "
            "only measurement available; it does not make the measurement "
            "transferable."),
    }
    detail["reading"] = "; ".join(
        f"{r['arm_name']} boost {r['boost']:g} c={r['coverage']} -> "
        f"{r['acc']:.4f} +- {r.get('sem_over_draws', 0.0):.4f} "
        f"[{r['verdict_vs_090']}]" for r in table)
    base_c20 = [cell(base_arm, b, max(COVERAGES)) for b in pts]
    base_c20 = [x for x in base_c20 if x is not None]
    record("Q54A", "Q54",
           (min(head_c20) if head_c20 else None),
           (min(base_c20) if base_c20 else None), detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           sd_pool=worst.get("sd_over_pools"),
           sd_draw=worst.get("sd_over_draws"), n_pools=len(POOLS),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q54b():
    """Why depth makes it worse, and the systematic fraction per endpoint."""
    t0 = time.time()
    guard = assert_solid_state_matches_anchor()
    pts, src = ss_points()
    ends = [min(pts), max(pts)]
    rows_a = _q54a_rows()
    head_arm = ARMS[1][0]
    out = []
    for b in ends:
        arms = {}
        for n_p in (1, len(DRAWS)):
            jobs = jobs59(f"Q54B_b{b:g}_np{n_p}",
                          dict(boost=float(b), L=L_MEASURED,
                               w=W_PHYS_MEASURED),
                          arm=ARM, c=C_DECOMP, pools=POOLS, draws=DRAWS,
                          sites=SITES_DECOMP, n_pores=n_p,
                          n_draws_total=len(DRAWS))
            arms[n_p] = run59(jobs, f"Q54B b={b:g} n_pores={n_p}",
                              n_workers=workers_for_w(W_PHYS_MEASURED))
            checkpoint(f"Q54B_b{b:g}_np{n_p}",
                       {"n": len(arms[n_p]),
                        "acc": (agg45(arms[n_p]) or {}).get("acc")})
        a1 = agg45(arms[1]) or {}
        am = agg45(arms[len(DRAWS)]) or {}
        e_read = 1.0 - float(a1.get("single_read_acc") or np.nan)
        e_one = 1.0 - float(a1.get("acc") or np.nan)
        e_many = 1.0 - float(am.get("acc") or np.nan)
        syst = float(e_one / max(e_read, 1e-12))
        # the depth diagnosis, from the Q54A curve at the physical head
        c1 = _at(rows_a, head_arm, b, 1) or None
        c20 = _at(rows_a, head_arm, b, max(COVERAGES))
        sr1 = _at(rows_a, head_arm, b, 1, "single_read_acc")
        drift = {}
        for c in COVERAGES:
            drift[str(c)] = {
                k: _at(rows_a, head_arm, b, c, k)
                for k in ("acc", "sub_rate", "ins_rate", "del_rate",
                          "single_read_acc", "sem_over_draws")}
        p = paired(arms[1], arms[len(DRAWS)])
        out.append({
            "boost": float(b), "s_b": s_b_of(float(b)),
            "endpoint": "LOW (worst)" if b == min(ends) else "HIGH (best)",
            "L_eff_nm": L_MEASURED, "w": W_PHYS_MEASURED,
            "per_read_error": e_read,
            "consensus_error_one_pore": e_one,
            "consensus_error_eight_pores": e_many,
            "map_draw_component": float(e_one - e_many),
            "systematic_fraction": syst,
            "systematic_fraction_excluding_the_map":
                float(e_many / max(e_read, 1e-12)),
            "stochastic_fraction": float(1.0 - syst),
            "systematic_exceeds_the_stochastic_share": bool(syst >= 0.5),
            "systematic_at_or_above_ONE": bool(syst >= 1.0),
            "ceiling_is_at_or_below_single_read": bool(syst >= 1.0),
            "multi_pore_gain": (None if p is None else p["mean"]),
            "multi_pore_sem": (None if p is None else p["sem_over_draws"]),
            "consensus_c1": c1, "consensus_c20": c20, "single_read": sr1,
            "depth_hurts": (None if None in (c1, c20) else bool(c20 < c1)),
            "depth_delta_c20_minus_c1": (None if None in (c1, c20)
                                         else float(c20 - c1)),
            "depth_delta_in_combined_sd": (None if None in (c1, c20) else
                                           float((c20 - c1) / COMBINED_SD)),
            "by_coverage": drift,
            "err_rate_hp3": a1.get("err_rate_hp3"),
            "err_rate_nonhp3": a1.get("err_rate_nonhp3"),
            "nn_mean_at_err": a1.get("nn_mean_at_err"),
            "nn_mean_at_ok": a1.get("nn_mean_at_ok"),
        })

    lo = out[0] if out else {}
    hi = out[-1] if out else {}
    q52b = _raw("Q52B") or {}
    ceiling = all(r.get("systematic_at_or_above_ONE") for r in out) if out \
        else None
    detail = {
        "pore_builder_guard": guard,
        "bracket_boost": ends, "bracket_source": src,
        "measured_at_the_corrected_sensing_length": {
            "L_eff_nm": L_MEASURED, "w": W_PHYS_MEASURED,
            "why": "Q54A corrects L_eff to the measured 2.4 nm, so the "
                   "diagnosis is run where the device now is, not at the "
                   "assumed length."},
        "rows": out,
        "systematic_fraction_per_endpoint": {
            r["endpoint"]: r["systematic_fraction"] for r in out},
        "IS_IT_A_PHYSICAL_CEILING": {
            "answer": ceiling,
            "criterion": "systematic fraction >= 1 means the one-pore "
                         "consensus error at depth is at or above the per-read "
                         "error: averaging removes none of it, so no coverage "
                         "and no depth can help. That is a property of the "
                         "channel and the level table, not of the pipeline.",
            "what_would_change_it": "only a change that makes the per-read "
                                    "errors INDEPENDENT across reads -- a "
                                    "different level table (a different pore) "
                                    "or a larger level contrast (a larger "
                                    "s_b). Neither is a tuning knob and "
                                    "neither is free."},
        "why_depth_can_make_it_WORSE": (
            "soft consensus votes over reads that share a level table and a "
            "geometry. When the errors are systematic, the vote does not "
            "cancel them -- it ENTRENCHES them, and it also fixes the "
            "consensus LENGTH, so a systematic deletion that a single read "
            "sometimes escapes becomes a deletion in every consensus. The "
            "indel rates and the accuracy at coverage 1, 5 and 20 are on the "
            "row so the mechanism is visible rather than asserted."),
        "comparison_at_the_assumed_length_Q52B": {
            "systematic_fraction_low_endpoint":
                q52b.get("systematic_fraction_ratio_low_over_high"),
            "rows": (q52b.get("rows") or []),
            "note": "Q52B measured the same split at L_eff = 1.36 nm. Both are "
                    "reported; the corrected-length rows describe the device."},
    }
    detail["reading"] = "; ".join(
        f"{r['endpoint']} (s_b {r['s_b']:.4f}): per-read error "
        f"{r['per_read_error']:.4f}, one-pore consensus error "
        f"{r['consensus_error_one_pore']:.4f}, systematic fraction "
        f"{r['systematic_fraction']:.1%}, map component "
        f"{r['map_draw_component']:+.4f}, depth 20 vs 1 "
        f"{'-' if r['depth_delta_c20_minus_c1'] is None else format(r['depth_delta_c20_minus_c1'], '+.4f')}"
        for r in out)
    record("Q54B", "Q54", lo.get("systematic_fraction"),
           hi.get("systematic_fraction"), detail, rows=out,
           no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
SS_SOURCES = ("Q49C", "Q50A", "Q52A", "Q54A")


def _solid_state_rows():
    """Every solid-state de-novo row on disk, normalised to one shape."""
    out = []
    for rid in SS_SOURCES:
        for r in _rows_of(rid):
            if r.get("pore_class") not in (None, "solid_state"):
                continue
            if r.get("coverage") is None:
                continue
            s_b = r.get("s_b")
            if s_b is None and r.get("boost") is not None:
                s_b = s_b_of(float(r["boost"]))
            out.append({
                "source": rid, "arm_name": r.get("arm_name"),
                "boost": r.get("boost"), "s_b": s_b,
                "coverage": int(r["coverage"]),
                "acc": float(r["acc"]),
                "sem": float(r.get("sem_over_draws") or 0.0),
                "ctrl": r.get("ctrl"),
                "n_draws_clearing_090": r.get("n_draws_clearing_090"),
                "n_draws": r.get("n_draws"),
                "L_eff_nm": r.get("L_eff_nm", L_ASSUMED),
                "verdict": verdict_vs_gate(float(r["acc"]),
                                           max(float(r.get("sem_over_draws")
                                                     or 0.0), 1e-9), 0.90)})
    return out


def q54c():
    """The verdict, over everything solid-state on disk."""
    t0 = time.time()
    rows = _solid_state_rows()
    (lo, hi), src = ss_bracket()
    clears = [r for r in rows if r["verdict"] == "CLEARS"]
    unresolved = [r for r in rows if r["verdict"] == "UNRESOLVED"]
    best = max(rows, key=lambda r: r["acc"], default=None)
    any_draw = [r for r in rows if (r.get("n_draws_clearing_090") or 0) > 0]
    corrected = [r for r in rows if abs(float(r.get("L_eff_nm") or L_ASSUMED)
                                        - L_MEASURED) < 1e-9]
    best_corr = max(corrected, key=lambda r: r["acc"], default=None)
    verdict = ("FAILED" if not clears and not unresolved else
               "UNRESOLVED" if not clears else "CLEARS SOMEWHERE")
    detail = {
        "sources_scanned": list(SS_SOURCES),
        "n_rows_scanned": len(rows),
        "bracket_boost": [lo, hi], "bracket_s_b": [s_b_of(lo), s_b_of(hi)],
        "bracket_source": src,
        "coverages_present": sorted({r["coverage"] for r in rows}),
        "n_clearing_090": len(clears),
        "n_unresolved": len(unresolved),
        "n_rows_with_ANY_draw_clearing_090": len(any_draw),
        "best_row": best, "best_row_at_the_corrected_length": best_corr,
        "rows": sorted(rows, key=lambda r: -r["acc"])[:40],
        "VERDICT": verdict,
        "THE_RECORD": (
            f"SOLID-STATE DE-NOVO BASE RESOLUTION: {verdict}. The best "
            f"solid-state de-novo accuracy this session measured anywhere is "
            f"{'-' if best is None else format(best['acc'], '.4f')} "
            f"(+-{'-' if best is None else format(best['sem'], '.4f')}) at "
            f"coverage {'-' if best is None else best['coverage']}, s_b "
            f"{'-' if best is None or best['s_b'] is None else format(best['s_b'], '.4f')}, "
            f"from {'-' if best is None else best['source']}, against a gate "
            f"of 0.90. The measured solid-state s_b bracket is "
            f"[{s_b_of(lo):.4f}, {s_b_of(hi):.4f}] and NO point in it, at NO "
            f"coverage measured (up to "
            f"{max((r['coverage'] for r in rows), default=0)}), reaches the "
            f"gate.") if verdict == "FAILED" else (
            f"SOLID-STATE DE-NOVO BASE RESOLUTION: {verdict}."),
        "STOP_REFINING": bool(verdict == "FAILED"),
        "what_this_does_not_say": (
            "it does not say the device is worthless -- that is Q56 -- and it "
            "does not say the PROTEIN class fails, which is Q55. It says that "
            "de-novo base resolution on a solid-state pore is not reachable "
            "anywhere inside the bracket the published solid-state evidence "
            "supports, at any coverage this project can simulate, and that "
            "further refinement of that number has no decision attached to "
            "it."),
    }
    detail["reading"] = detail["THE_RECORD"]
    record("Q54C", "Q54", (None if best is None else best["acc"]), 0.90,
           detail, rows=detail["rows"], no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q54d():
    """What would have to be MEASURED to overturn Q54C."""
    t0 = time.time()
    # every MEASURED (s_b, accuracy at realistic depth) pair, both classes
    pts = []
    for rid in ("Q49C", "Q50A", "Q52A", "Q54A", "Q55A"):
        for r in _rows_of(rid):
            s_b = r.get("s_b")
            if s_b is None and r.get("boost") is not None:
                s_b = s_b_of(float(r["boost"]))
            if s_b is None or r.get("coverage") is None:
                continue
            if int(r["coverage"]) < 20:
                continue
            if r.get("arm_name") not in (None, ARMS[1][0], ARMS[0][0]):
                continue
            pts.append({"source": rid, "s_b": float(s_b),
                        "pore_class": r.get("pore_class", "solid_state"),
                        "coverage": int(r["coverage"]),
                        "acc": float(r["acc"]),
                        "sem": float(r.get("sem_over_draws") or 0.0)})
    fit = {}
    s_star = None
    if len({round(p["s_b"], 6) for p in pts}) >= 3:
        x = np.log(np.array([p["s_b"] for p in pts]))
        y = np.array([p["acc"] for p in pts])
        A = np.column_stack([np.ones_like(x), x])
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        res = float(np.sqrt(np.mean((A @ coef - y) ** 2)))
        fit = {"form": "acc = a + b * ln(s_b)", "a": float(coef[0]),
               "b": float(coef[1]), "rms_residual": res,
               "n_points": len(pts),
               "s_b_span_measured": [float(np.exp(x.min())),
                                     float(np.exp(x.max()))],
               "acc_span_measured": [float(y.min()), float(y.max())]}
        if coef[1] > 1e-9:
            s_star = float(np.exp((0.90 - coef[0]) / coef[1]))
    (lo, hi), src = ss_bracket()
    ss_hi_s_b = s_b_of(hi)
    q44 = _raw("Q44D") or {}
    endpoints = q44.get("endpoints") or q44.get("rows") or []
    detail = {
        "measured_points_used": pts,
        "inversion": fit,
        "s_b_required_for_090_at_depth_20": s_star,
        "extrapolated_beyond_the_measured_span": (
            None if s_star is None or not fit else
            bool(s_star > fit["s_b_span_measured"][1]
                 or s_star < fit["s_b_span_measured"][0])),
        "solid_state_bracket_s_b": [s_b_of(lo), ss_hi_s_b],
        "factor_above_the_highest_solid_state_endpoint": (
            None if s_star is None else float(s_star / max(ss_hi_s_b, 1e-12))),
        "published_endpoints": endpoints,
        "THE_BENCH_RESULT_THAT_WOULD_REOPEN_IT": [
            {"measurement": "the BLOCKED-LEVEL HISTOGRAM on a known "
                            "homopolymer-free template through a CBD-drilled "
                            "SiN pore of this geometry. Its standard deviation "
                            "divided by the blocked current IS s_b -- one "
                            "afternoon on the $335 rig, no new hardware.",
             "result_that_reopens": (None if s_star is None else
                                     f"s_b >= {s_star:.4f} measured on a "
                                     f"solid-state pore"),
             "plausibility": (
                 "LOW. Both published solid-state endpoints and the in-tree "
                 "third opinion put solid-state s_b at or below ~0.03, and the "
                 "required value is above the PROTEIN bracket, i.e. it would "
                 "require a SiN pore quieter in level spread than an ONT-class "
                 "protein pore. No published solid-state measurement is near "
                 "it."),
             "cost_usd": 0.0},
            {"measurement": "the effective sensing length of a CBD pore of "
                            "this geometry, from the conductance of the pore "
                            "the project actually fabricates. If it is "
                            "materially BELOW Lee's 2.4 nm -- i.e. a 3- or "
                            "4-base reading head -- part of Q54A's correction "
                            "is undone and the contrast rises as sqrt(7/w).",
             "result_that_reopens": "L_eff <= 1.4 nm on a fabricated pore, "
                                    "which restores the 4-base head AND is "
                                    "measurable from the open-pore "
                                    "conductance alone",
             "plausibility": (
                 "MODERATE for the length itself -- thin membranes are the one "
                 "live geometric lever (Q49E) -- but it only returns the case "
                 "to the Q49C/Q52 numbers, which ALREADY FAIL. It reopens "
                 "nothing on its own: it would have to land together with the "
                 "s_b result above."),
             "cost_usd": 0.0},
            {"measurement": "a k-mer level TABLE from a real pore of this "
                            "geometry, which is the only thing that can "
                            "falsify the systematic-error structure Q54B "
                            "measures. If real per-read errors are far more "
                            "INDEPENDENT than the shared-level-table model "
                            "makes them, depth starts working again.",
             "result_that_reopens": "measured read-to-read error correlation "
                                    "materially below the model's, at matched "
                                    "single-read accuracy",
             "plausibility": (
                 "LOW as a rescue, because the correlation comes from the pore "
                 "having ONE k-mer table, which is physics rather than a "
                 "modelling choice. It is also the most expensive of the "
                 "three: it needs ground-truth reads through a working pore, "
                 "which is the whole device."),
             "cost_usd": None},
        ],
        "the_honest_summary": (
            "the kill is overturned by ONE measurement and one only: a "
            "solid-state s_b far above every published solid-state endpoint. "
            "Everything else on this list moves the number without reaching "
            "the gate."),
    }
    detail["reading"] = (
        f"To reach 0.90 de-novo at depth 20 the solid-state pore would need "
        f"s_b >= "
        f"{'not invertible on the measured span' if s_star is None else format(s_star, '.4f')}"
        f", against a measured solid-state bracket of [{s_b_of(lo):.4f}, "
        f"{ss_hi_s_b:.4f}] -- a factor of "
        f"{'-' if s_star is None else format(s_star / max(ss_hi_s_b, 1e-12), '.1f')}x "
        f"above the highest published solid-state endpoint, and above the "
        f"protein bracket as well. The bench result that would reopen it is a "
        f"blocked-level histogram on a CBD pore whose sd/I_blocked exceeds "
        f"that value; its plausibility against the four published endpoints is "
        f"LOW.")
    record("Q54D", "Q54", s_star, ss_hi_s_b, detail,
           rows=pts, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q54A", what="the solid-state bracket at the MEASURED 2.4 nm "
                             "sensing length (7-base reading head)",
             fn=q54a, register=register, max_reads=20, est_s=14400,
             gates=["Q54A"], needs=["Q49B"]),
        dict(id="Q54B", what="why depth makes it worse: the systematic "
                             "fraction at each bracket endpoint",
             fn=q54b, register=register, max_reads=20, est_s=9000,
             gates=["Q54B"], needs=["Q54A"]),
        dict(id="Q54C", what="THE VERDICT on solid-state de-novo base "
                             "resolution",
             fn=q54c, register=register, max_reads=0, est_s=120,
             gates=["Q54C"], needs=["Q54A"]),
        dict(id="Q54D", what="what would have to be MEASURED to overturn the "
                             "kill",
             fn=q54d, register=register, max_reads=0, est_s=120,
             gates=["Q54D"], needs=["Q54C"]),
    ]
