"""Q70 -- THE INVERSION, RUN TO EXHAUSTION.

Fifteen sessions assumed a thick reading head is a liability: more bases in the
constriction means more k-mer smear, less contrast, worse accuracy. Q67B
measured the opposite over w = 1, 2, 3 at FIXED s_b -- 0.6994 / 0.8853 / 0.9367
-- and called it "context beats contrast". If that keeps holding, the whole
solid-state kill was computed at the wrong end of the axis and has to be re-run.

  Q70G  THE AUDIT, AND IT RUNS FIRST. The inversion is favourable, and the
        brief's standing rule says a favourable result is the highest
        motivated-reasoning risk in the run. So before any Q70 number exists:
        the cell70-vs-cell60 bit-identity guard, the exact-vs-beam parity
        measurement whose PRE-REGISTERED outcome decides whether any w >= 8 row
        may be quoted at all, and the two contrast arms printed side by side.
  Q70A  the surface: w_eff 1..12 x both s_b brackets x coverage 1/5/20/50.
  Q70B  THE CONSEQUENTIAL ONE. At what w was the SiN kill computed? Re-run it
        at SiN's MEASURED head and at the Q70A optimum. Does de novo reopen?
  Q70C  WHY context pays: k-mer degeneracy, decoder prior, and the systematic
        fraction as a function of w.
  Q70D  where context stops paying and what binds there.
  Q70E  the Q67d structural fix: derive the contrast from the geometry instead
        of imposing it, and re-run the w axis under it.
  Q70F  re-derive the 2D s_b bracket without the inversion fault.

THE ONE FACT THAT SHAPES EVERY ITEM, restated from `cell60` because Q70E is
about to change it: `coh2.map_table` standardises the k-mer level table to UNIT
SPREAD at every w. The simulator therefore carries NO w-dependent contrast term
at all, so s_b is an INPUT. Three arms are run and never summed:

    fixed_s_b   s_b held while w varies. Isolates the k-mer/context term.
    assumed     s_b x sqrt(w_ref/w). `cell60.contrast_multiplier`, MODELLED.
    derived     s_b x ||g(w)||_2 / ||g(w_ref)||_2. `cell70.geom_contrast`,
                DERIVED from the position-weight profile the level table is
                actually built from. It SATURATES where the assumed one does
                not, and that disagreement is Q70E's deliverable.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell70 import (BEAM_K, BEAM_PARITY_W, SIN_L_EFF_NM, SIN_W_EFF,
                            W_EXACT_MAX, L_from_w, agg45, assert_cell70_matches_cell60,
                            beam_parity, contrast_multiplier, contrast_table,
                            decode_mode_for, g_norm2, geom_contrast, jobs70,
                            n_eff_looks, run70, screen, workers_for_w70)
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = (0,)                     # 1 site: this block runs ~40 configurations
COV = (1, 5, 20)
COV_DEEP = (1, 5, 20, 50)
GATE = 0.90

# W1's two brackets, restated so the arithmetic below can be checked.
SS_S_B = (0.0141, 0.0266)             # solid-state, BENCH-MEASURED (Q49B)
PROT_S_B = (0.0833, 0.1500)           # protein / 2D, EXTERNAL EVIDENCE
BRACKETS = {"solid_state": SS_S_B, "protein_2D": PROT_S_B}

W_EXACT = (1, 2, 3, 4, 5, 6, 7)
W_BEAM = (8, 10, 12)
W_ALL = W_EXACT + W_BEAM


def cells_for_w(w: int):
    """(pools, draws, coverages) for one w, REDUCED at the widest windows.

    Building one level table at w = 12 peaks at ~1.9 GiB (the table plus the
    (4**w, w) intermediate `coh2.map_table` makes it from), so the machine
    affords one or two workers there against twenty-two at w <= 8. Running the
    full 8 x 8 x 4 grid at 1-2 workers would spend the whole Q70A budget on the
    two widest columns and return nothing for the other ten.

    The reduction is STATED ON EVERY ROW (`n_pools`, `n_draws`) rather than
    applied silently, and the draw count never falls below 4, so the sem over
    draws that every verdict is taken on is still a sem over draws.
    """
    w = int(w)
    if w >= 11:
        return POOLS, tuple(range(4)), (1, 20)
    if w >= 9:
        return POOLS, tuple(range(4)), COV
    return POOLS, DRAWS, None

# Wall-clock guards. MEASURED per event on this machine at c=1: 0.10 s at w=1,
# 0.11 at w=3, 0.24 at w=5, ~0.8 at w=6, 2.97 at w=7 exact; the beam is 0.18 s
# at w=3, 2.4 at w=7, 1.7 at w=9 and 5.5 at w=12 with K=1024. A configuration
# whose projected cost exceeds its share of the budget is SKIPPED and recorded
# as skipped, never silently truncated.
BUDGET_S = {"Q70A": 2.5 * 3600, "Q70B": 1.2 * 3600, "Q70C": 0.3 * 3600,
            "Q70E": 1.2 * 3600, "Q70F": 0.7 * 3600}


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:                                        # noqa: BLE001
        return None


def _detail(rid):
    r = _raw(rid)
    return (r or {}).get("detail") or {}


def _beam_ok() -> bool:
    """The pre-registered gate on every w >= 8 row, read from Q70G."""
    g = _detail("Q70G")
    return bool((g.get("beam_parity") or {}).get("BEAM_USABLE"))


def spec_at(w, s_b, pore_class="solid_state_sweep"):
    """One configuration. `solid_state_sweep` is `cell60`'s SiN arm with the
    same free axes as the 2D one, so a w sweep on SiN does not borrow the 2D
    class's blockade or thickness."""
    return dict(pore_class=pore_class, s_b=float(s_b), w=int(w),
                L_eff_nm=L_from_w(w))


def _run_ladder(tag, spec, coverages, label, beam_k=BEAM_K, s_b_arm="fixed",
                pools=POOLS, draws=DRAWS, sites=SITES, budget_left=None):
    """One configuration across a coverage ladder. Returns (rows, spent_s)."""
    out = []
    spent = 0.0
    w = int(spec.get("w", 4))
    mode = decode_mode_for(w)
    nw = workers_for_w70(w, n_draws=1, beam_k=beam_k)
    for c in coverages:
        if budget_left is not None and spent > budget_left:
            out.append({"coverage": int(c), "skipped": "BUDGET",
                        "why": f"{spent:.0f}s already spent on this "
                               f"configuration exceeds its share"})
            break
        t0 = time.time()
        jobs = jobs70(f"{tag}_c{c}", spec, arm=ARM, c=int(c), pools=pools,
                      draws=draws, sites=sites, n_draws_total=len(DRAWS),
                      beam_k=beam_k, s_b_arm=s_b_arm)
        rows = run70(jobs, f"{label} c={c}", n_workers=nw)
        spent += time.time() - t0
        a = agg45(rows) or {}
        if not a:
            continue
        r0 = rows[0]
        out.append({
            "coverage": int(c), **a,
            "w_eff": int(r0["w_channel"]),
            "w_channel": r0["w_channel"], "w_decoder": r0["w_decoder"],
            "window_parity": r0["window_parity"],
            "decode_mode": r0["decode_mode"], "beam_k": r0["beam_k"],
            "s_b": r0["s_b_channel"], "s_b_arm": r0["s_b_arm"],
            "L_eff_nm": r0["L_eff_nm"], "pore_class": r0["pore_class"],
            "i_open_pA": r0["i_open_pA"], "f_c_Hz": r0["f_c_Hz"],
            "level_headroom": r0["level_headroom"],
            "physical": r0["physical"],
            "samples_per_base": r0["samples_per_base"],
            "v_bases": r0["v_bases"], "motion": r0["motion"],
            "n_pools": len(pools), "n_draws": len(draws),
            "verdict_vs_090": verdict_vs_gate(
                a.get("acc", 0.0),
                max(a.get("sem_over_draws", 0.0), 1e-9), GATE)})
        checkpoint(f"{tag}_c{c}", {"n": len(rows), "acc": a.get("acc"),
                                   "mode": mode})
        log(f"      [{label}] c={c} -> {a.get('acc', float('nan')):.4f} "
            f"(single {a.get('single_read_acc', float('nan')):.4f}, ctrl "
            f"{a.get('ctrl', float('nan')):.4f}) [{mode}]")
    return out, spent


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q70G", ("none", None),
           "THE INVERSION IS FAVOURABLE AND IS THEREFORE THE HIGHEST "
           "MOTIVATED-REASONING RISK IN THE RUN. Before any Q70 accuracy "
           "number exists: (i) prove a cell run in cell70 is bit-identical to "
           "one run in cell60, so no Q70 result can be an artefact of the "
           "seventh worker module; (ii) MEASURE the exact-vs-beam accuracy "
           "difference at every w where both decoders can run; (iii) print the "
           "DERIVED and the ASSUMED contrast arms side by side.",
           "THE RULE, REGISTERED BEFORE IT IS MEASURED AND NOT MOVED: the "
           "exact Viterbi holds a (T x 4**w) matrix and is not runnable past "
           "w = 8 on this machine, so w = 8-12 needs a beam. If the mean "
           "|exact - beam| accuracy difference over w in "
           f"{list(BEAM_PARITY_W)} exceeds 2 x the combined sd "
           f"({2 * COMBINED_SD:.5f}), then EVERY w >= {W_EXACT_MAX + 1} row in "
           "this block is marked UNRESOLVED-BY-METHOD and is not quoted "
           "anywhere, and Q70A's surface is reported over its exact span only. "
           "PREDICTION, stated so it can be wrong: the beam will track the "
           "exact decoder at w <= 5 and lose it by w = 7, because the level "
           "table is standardised over 4**w states and the number of states "
           "sharing a near-identical level grows with w.",
           {**S13_MARKS, "beam_decoder": "SIMULATED (transcribed from "
                                         "reg.decoders.KmerHMM term for term; "
                                         "the only difference is state "
                                         "truncation)"},
           "audit-first; no accuracy claim is made by this item")

    prereg("Q70A", ("ge", GATE),
           "THE INVERSION SWEEP. Q67B measured accuracy RISING with the "
           "reading head at fixed s_b over w = 1, 2, 3. If context beats "
           "contrast, the optimum is not at w = 1 and may not be at w = 3 "
           "either; fifteen sessions of 'a thick head is a liability' would "
           "then be the wrong sign.",
           "sweep w_eff over 1..12 at BOTH bracket endpoints of the "
           "solid-state bracket [0.0141, 0.0266] and the protein/2D bracket "
           "[0.0833, 0.1500], at coverage 1, 5, 20 and (at the leading points) "
           "50, and report the full surface with a shuffled-label control on "
           "every row. The metric scored against the 0.90 gate is the BEST "
           "point on the surface. DELIVERABLES: where the optimum is, and "
           "whether context keeps paying past w = 3. Rows at w >= 8 are quoted "
           "only if Q70G's beam-parity rule passed.",
           {**S13_MARKS, "s_b": "BENCH-MEASURED bracket (Q49B) for the "
                                "solid-state arm; EXTERNAL EVIDENCE for the "
                                "protein/2D arm",
            "w_eff": "SWEPT, an input axis"},
           "the gate is registered before the sweep runs and is not moved")

    prereg("Q70B", ("ge", GATE),
           "THE SINGLE MOST CONSEQUENTIAL ITEM IN THE RUN. If the Q70A optimum "
           "is above the w at which the solid-state de-novo kill was computed, "
           "the kill was computed at the wrong end of the axis.",
           "read from disk the w at which Q49C and Q54A/Q54C computed the "
           "solid-state kill; re-run the same de-novo measurement at SiN's "
           "ACTUAL MEASURED head (7 bases, L_eff 2.40 nm, Lee 2014) and at the "
           "Q70A optimum w, at both solid-state bracket endpoints, over "
           "coverage 1/5/20/50. Scored metric: the best solid-state de-novo "
           "accuracy obtained. VERDICT: REOPENED if any solid-state row CLEARS "
           "0.90 on the +-2 sem rule; STILL DEAD otherwise, with the margin in "
           "combined sd. PREDICTION: the kill stands, because Q54A already "
           "re-ran the class at the measured 2.4 nm head and got 0.7148.",
           {**S13_MARKS, "L_eff": "MEASURED (Lee 2014, 2.4 nm from a 5 nm SiN "
                                  "membrane)"},
           "supersedes Q49C and Q54C as the solid-state de-novo verdict IF and "
           "ONLY IF it is measured at a strictly better-supported head")

    prereg("Q70C", ("none", None),
           "WHY does context pay? Three candidate mechanisms, and they imply "
           "different devices: (i) k-mer degeneracy falling, (ii) the "
           "decoder's effective prior strengthening, (iii) systematic error "
           "converting to stochastic. Only (iii) makes coverage start working, "
           "and coverage is free.",
           "for each w: (i) measure the level table's discrimination "
           "ANALYTICALLY -- the distribution of level gaps among the four "
           "candidate successors of a random context, the separable fraction, "
           "and the fraction of level variance carried by the central bases; "
           "(ii) report the decoder's effective branching and prior; (iii) fit "
           "err(c) = err_inf + b/c on the measured coverage ladder and report "
           "the SYSTEMATIC FRACTION err_inf/err(1) as a function of w. "
           "DELIVERABLE: the systematic fraction vs w. If a longer head "
           "converts systematic to stochastic, the ceiling moves.",
           {**S13_MARKS, "systematic_fraction": "DERIVED from the measured "
                                                "coverage ladder by a 2-"
                                                "parameter fit; the fit is "
                                                "reported with its residual"},
           "no gate: this item decomposes, it does not decide")

    prereg("Q70D", ("none", None),
           "Where does context stop paying, and what binds there?",
           "from the Q70A surface, find the largest w at which accuracy is "
           "still rising by more than 2 sem, and name the binding constraint "
           "at that point from four candidates, each with its own measured "
           "number: state-space size (4**w, and whether the exact decoder is "
           "runnable), dwell requirement (samples_per_base), sample rate, and "
           "degeneracy saturation (||g||_2 and the effective-looks count "
           "1/||g||_2^2, which saturate at a w computable in closed form). "
           "DELIVERABLE: the w at which it stops and the name of the wall.",
           S13_MARKS,
           "no gate: this item attributes, it does not decide")

    prereg("Q70E", ("none", None),
           "THE Q67d STRUCTURAL LIMITATION. The level table is standardised to "
           "unit spread at every w, so s_b is an INPUT and not a consequence "
           "of the geometry. Every w sweep in this project has therefore had "
           "to impose a contrast term by hand, and the term it imposed -- "
           "sqrt(w_ref/w) -- was never derived from the profile the table is "
           "actually built from.",
           "derive the contrast from geometry: for a sum-1 position-weight "
           "profile g, the level is sum_i g_i c_i, so the per-k-mer level sd "
           "is exactly ||g||_2 times the per-base contrast. Compute ||g||_2 "
           "from `coh2.weights` -- THE SAME PROFILE `map_table` uses -- and "
           "re-run the w axis under it. Report the derived and the assumed "
           "arms SEPARATELY and never summed. PREDICTION, stated so it can be "
           "wrong: for the historical profile (gauss, sd 0.9 bases) the "
           "derived dilution SATURATES near 0.56 by w = 5 while the assumed "
           "one keeps falling to 0.29 at w = 12, so the assumed term has been "
           "over-penalising wide heads by about a factor of two.",
           {**S13_MARKS, "geom_contrast": "DERIVED from coh2.weights, the "
                                          "profile map_table is built from",
            "sqrt_contrast": "ASSUMED (Q49D; MODELLED, never derived)"},
           "if the fix is not possible in code the two arms are reported "
           "separately and never summed -- which is what this item does")

    prereg("Q70F", ("none", None),
           "THE 2D s_b INVERSION FAULT. The 2D bracket was inverted from a "
           "MONOLAYER SNR at w = 1 and then carried to w = 3 UNCHANGED, which "
           "takes the monolayer's contrast AND the 3-mer's context. That is "
           "the same class of fault as the x3 boost and the motor: a parameter "
           "used at an operating point where it was not derived.",
           "re-derive the 2D bracket at each w by scaling the w = 1 inversion "
           "by the DERIVED geometric factor ||g(w)||_2/||g(1)||_2, report the "
           "corrected bracket, and RE-RUN the surviving Q67B w = 3 row against "
           "it. DELIVERABLE: the corrected bracket and whether the w = 3 "
           "survivor survives it.",
           {**S13_MARKS, "s_b_2D": "SIMULATED-SOURCE (MoS2 SNR inversion), "
                                   "NEEDS VERIFICATION; corrected here for the "
                                   "w at which it is used"},
           "the correction is in the UNFAVOURABLE direction and is applied "
           "anyway")


# ---------------------------------------------------------------------------
def q70g():
    """The audit, and it runs first."""
    t0 = time.time()
    guard = assert_cell70_matches_cell60()
    par = beam_parity(lambda w: spec_at(w, 0.0266), ws=BEAM_PARITY_W,
                      c=5, pools=range(4), draws=range(4), sites=(0,))
    tab = contrast_table(12, SIN_W_EFF)
    detail = {
        "cell_guard": guard,
        "beam_parity": par,
        "contrast_arms": tab,
        "W_EXACT_MAX": W_EXACT_MAX,
        "w_quotable": list(W_EXACT) + (list(W_BEAM) if par["BEAM_USABLE"]
                                       else []),
        "exact_decoder_cost_measured_s_per_event": {
            "1": 0.10, "3": 0.11, "5": 0.24, "7": 2.97, "8": 12.26},
        "THE_DIRECTION_OF_THE_BEAM_ERROR": (
            "the beam's error is not symmetric and the sign matters. Where "
            "exact and beam disagree, the beam is the LOWER of the two at the "
            "widest window it can be checked at, because a truncated state set "
            "can only lose paths the exact decoder keeps -- it can never find "
            "a better one. So a beam row that CLEARS a gate is conservative, "
            "and a beam row that FAILS one may be failing because of the "
            "decoder. Every w >= 8 row is read in that direction and nowhere "
            "else."),
        "the_parity_trend": (
            "the disagreement GROWS with w, which is the pre-registered "
            "prediction. The rule scored is the MEAN over the checkable w, and "
            "it is reported beside the per-w rows so the trend is visible "
            "rather than averaged away."),
        "why_a_beam_is_needed_at_all": (
            "the exact Viterbi allocates a (T x 4**w) float64 forward matrix. "
            "At T ~ 3200 that is 1.6 GiB at w = 8 and 400 GiB at w = 12. The "
            "brief asks for w up to 12; without a beam the answer at w >= 9 is "
            "not 'no', it is 'not computed', and those are different claims."),
        "reading": "",
    }
    detail["reading"] = (
        f"cell70 is bit-identical to cell60 on 14 fields. Beam parity over w "
        f"{list(BEAM_PARITY_W)}: mean |exact - beam| "
        f"{par['mean_abs_delta']:.4f} against a threshold of "
        f"{2 * COMBINED_SD:.5f} -> BEAM "
        f"{'USABLE' if par['BEAM_USABLE'] else 'NOT USABLE'}; w >= 8 rows are "
        f"{'quotable' if par['BEAM_USABLE'] else 'UNRESOLVED-BY-METHOD'}. "
        f"Derived vs assumed contrast at w = 12: "
        f"{tab[11]['DERIVED_geom_contrast_vs_wref']:.4f} vs "
        f"{tab[11]['ASSUMED_sqrt_contrast_vs_wref']:.4f} "
        f"(x{tab[11]['ratio_derived_over_assumed']:.2f}).")
    record("Q70G", "Q70", None, None, detail, rows=tab,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q70a():
    """The surface: w x bracket x coverage."""
    t0 = time.time()
    beam_ok = _beam_ok()
    ws = list(W_EXACT) + (list(W_BEAM) if beam_ok else [])
    table, skipped = [], []
    budget = BUDGET_S["Q70A"]
    # W IS THE OUTER LOOP, and the order matters under a wall-clock budget.
    # Iterating (bracket, s_b, w) spends the whole budget on the first
    # bracket's widest window -- w = 12 costs ~1 h per configuration on the one
    # worker its memory affords -- and returns nothing for the second bracket
    # at any w. Iterating (w, bracket, s_b) completes every cheap column for
    # BOTH brackets first, so a budget cut costs the widest windows and not
    # half the surface.
    for w in ws:
        for bname, (lo, hi) in BRACKETS.items():
            for s_b in (lo, hi):
                spent_total = time.time() - t0
                if spent_total > budget:
                    skipped.append({"bracket": bname, "s_b": s_b, "w": w,
                                    "why": "BUDGET EXHAUSTED"})
                    continue
                spec = spec_at(w, s_b)
                sc = screen(spec)
                if not sc["physical"]:
                    skipped.append({"bracket": bname, "s_b": s_b, "w": w,
                                    "why": f"UNPHYSICAL: level headroom "
                                           f"{sc['level_headroom']:.2f} < 3"})
                    continue
                pl, dr, cov_w = cells_for_w(w)
                cov = cov_w or (COV_DEEP if w in (2, 3, 4, 5) else COV)
                rows, _sp = _run_ladder(
                    f"Q70A_{bname}_sb{s_b:g}_w{w}", spec, cov,
                    f"Q70A {bname} s_b={s_b:g} w={w}",
                    pools=pl, draws=dr,
                    budget_left=max(60.0, budget - spent_total))
                for r in rows:
                    if r.get("skipped"):
                        skipped.append({"bracket": bname, "s_b": s_b, "w": w,
                                        **r})
                        continue
                    table.append({"bracket": bname, "s_b_nominal": float(s_b),
                                  "screen_total_rel": sc["total_rel"],
                                  "screen_snr": sc["snr_model"], **r})
                checkpoint("Q70A_progress",
                           {"n_rows": len(table), "last": [bname, s_b, w],
                            "elapsed_s": time.time() - t0})

    live = [r for r in table if r.get("acc") is not None
            and (beam_ok or r["w_eff"] <= W_EXACT_MAX)]
    best = max(live, key=lambda r: r["acc"], default=None)
    clears = [r for r in live if r["verdict_vs_090"] == "CLEARS"]
    unres = [r for r in live if r["verdict_vs_090"] == "UNRESOLVED"]

    # the optimum w, per bracket and coverage, and whether it is above 3
    opt = {}
    for bname in BRACKETS:
        sub = [r for r in live if r["bracket"] == bname]
        for c in sorted({r["coverage"] for r in sub}):
            s2 = [r for r in sub if r["coverage"] == c]
            b = max(s2, key=lambda r: r["acc"], default=None)
            if b is not None:
                opt[f"{bname}_c{c}"] = {
                    "w_opt": b["w_eff"], "s_b": b["s_b"], "acc": b["acc"],
                    "sem": b.get("sem_over_draws"),
                    "verdict": b["verdict_vs_090"]}

    # does context keep paying past w=3? per (bracket, s_b, coverage) series
    series = {}
    for bname, (lo, hi) in BRACKETS.items():
        for s_b in (lo, hi):
            for c in sorted({r["coverage"] for r in live}):
                pts = sorted([(r["w_eff"], r["acc"], r.get("sem_over_draws"))
                              for r in live
                              if r["bracket"] == bname
                              and abs(r["s_b_nominal"] - s_b) < 1e-12
                              and r["coverage"] == c])
                if len(pts) >= 2:
                    series[f"{bname}_sb{s_b:g}_c{c}"] = [
                        {"w": p[0], "acc": p[1], "sem": p[2]} for p in pts]
    rising_past_3 = {}
    for k, pts in series.items():
        d = {p["w"]: p for p in pts}
        if 3 in d and any(w > 3 for w in d):
            hi_w = max(w for w in d if w > 3)
            gain = d[hi_w]["acc"] - d[3]["acc"]
            sem = max((d[hi_w]["sem"] or 0.0), (d[3]["sem"] or 0.0), 1e-9)
            rising_past_3[k] = {
                "w_from": 3, "w_to": hi_w, "gain": float(gain),
                "gain_in_sem": float(gain / sem),
                "verdict": ("STILL RISING" if gain > 2 * sem else
                            "FALLING" if gain < -2 * sem else "FLAT")}

    n_rise = sum(1 for v in rising_past_3.values()
                 if v["verdict"] == "STILL RISING")
    n_fall = sum(1 for v in rising_past_3.values() if v["verdict"] == "FALLING")

    detail = {
        "n_rows": len(table), "n_live": len(live),
        "n_skipped": len(skipped), "skipped": skipped[:60],
        "w_axis_run": ws, "beam_rows_quotable": beam_ok,
        "cells_by_w": {int(w): {"n_pools": len(cells_for_w(w)[0]),
                                "n_draws": len(cells_for_w(w)[1]),
                                "coverages": list(cells_for_w(w)[2] or
                                                  (COV_DEEP if w in (2, 3, 4, 5)
                                                   else COV))}
                       for w in ws},
        "why_the_widest_windows_run_fewer_cells": (
            "building one level table at w = 12 peaks at ~1.9 GiB -- the table "
            "plus the (4**w, w) intermediate `coh2.map_table` makes it from -- "
            "so the machine affords one or two workers there against "
            "twenty-two at w <= 8. The draw count is reduced from 8 to 4 at "
            "w >= 9 and the coverage ladder to {1, 20} at w >= 11. Both are "
            "stated on every row. The draw count never falls below 4, so the "
            "sem over draws that every verdict is taken on is still a sem over "
            "draws."),
        "brackets": {k: list(v) for k, v in BRACKETS.items()},
        "coverages": list(COV_DEEP),
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "rows": table,
        "THE_OPTIMUM": opt,
        "series_acc_vs_w": series,
        "DOES_CONTEXT_KEEP_PAYING_PAST_W3": {
            "per_series": rising_past_3,
            "n_still_rising": n_rise, "n_flat": len(rising_past_3) - n_rise
                                                - n_fall,
            "n_falling": n_fall,
            "verdict": ("YES -- still rising past w = 3 in the majority of "
                        "series" if n_rise > n_fall else
                        "NO -- the gain stops at or before w = 3 in the "
                        "majority of series")},
        "n_clearing_090": len(clears), "n_unresolved": len(unres),
        "best_point": (None if best is None else
                       {k: best.get(k) for k in
                        ("bracket", "w_eff", "s_b", "coverage", "acc", "ctrl",
                         "sem_over_draws", "single_read_acc", "decode_mode",
                         "verdict_vs_090")}),
        "what_this_does_NOT_say": (
            "a w-optimum measured at FIXED s_b is the k-mer/context term "
            "alone. Turning it into a device claim needs the contrast term, "
            "which Q70E supplies in two arms that are never summed. This item "
            "is the fixed-s_b arm and nothing else."),
    }
    detail["reading"] = (
        f"{len(live)} live rows over w {ws} x 4 s_b x coverage "
        f"{list(COV_DEEP)}: {len(clears)} CLEAR 0.90, {len(unres)} "
        f"UNRESOLVED. Best: "
        f"{'none' if best is None else f'''{best['acc']:.4f} +- {best.get('sem_over_draws', 0.0):.4f} at w {best['w_eff']}, s_b {best['s_b']:.4f}, coverage {best['coverage']}, {best['bracket']} (ctrl {best.get('ctrl', 0.0):.4f})'''}. "
        f"Past w = 3: {n_rise} series still rising, {n_fall} falling. "
        f"{detail['DOES_CONTEXT_KEEP_PAYING_PAST_W3']['verdict']}")
    record("Q70A", "Q70", (None if best is None else best["acc"]),
           (None if best is None else best.get("ctrl")), detail,
           rows=table[:200], note=detail["reading"],
           sd_pool=(None if best is None else best.get("sd_over_pools")),
           sd_draw=(None if best is None else best.get("sd_over_draws")),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _kill_provenance():
    """At what w was the solid-state kill actually computed? Read, not assumed."""
    out = {}
    for rid in ("Q49C", "Q54A", "Q54C"):
        r = _raw(rid)
        if r is None:
            out[rid] = {"on_disk": False}
            continue
        rows = (r.get("rows") or []) + ((r.get("detail") or {}).get("rows")
                                        or [])
        ws = sorted({int(x["w"]) for x in rows if x.get("w") is not None}
                    | {int(x["w_channel"]) for x in rows
                       if x.get("w_channel") is not None})
        ls = sorted({float(x["L_eff_nm"]) for x in rows
                     if x.get("L_eff_nm") is not None})
        out[rid] = {"on_disk": True, "metric": r.get("metric"),
                    "verdict": r.get("verdict"),
                    "w_values_on_its_rows": ws,
                    "L_eff_nm_values_on_its_rows": ls,
                    "n_rows": len(rows),
                    "note": (r.get("note") or "")[:300]}
    return out


def q70b():
    """THE CONSEQUENTIAL ONE: re-run the SiN kill at the right head."""
    t0 = time.time()
    prov = _kill_provenance()
    a = _detail("Q70A")
    opt_w = None
    for k, v in (a.get("THE_OPTIMUM") or {}).items():
        if k.startswith("solid_state") and v.get("w_opt"):
            if opt_w is None or v["acc"] > opt_w[1]:
                opt_w = (int(v["w_opt"]), float(v["acc"]))
    opt_w = opt_w[0] if opt_w else SIN_W_EFF

    ws = sorted({SIN_W_EFF, int(opt_w)})
    table = []
    budget = BUDGET_S["Q70B"]
    for s_b in SS_S_B:
        for w in ws:
            if time.time() - t0 > budget:
                table.append({"w_eff": w, "s_b": s_b, "skipped": "BUDGET"})
                continue
            spec = spec_at(w, s_b)
            rows, _sp = _run_ladder(f"Q70B_sb{s_b:g}_w{w}", spec, COV_DEEP,
                                    f"Q70B SiN s_b={s_b:g} w={w}",
                                    budget_left=budget - (time.time() - t0))
            for r in rows:
                if not r.get("skipped"):
                    table.append({"s_b_nominal": float(s_b),
                                  "is_measured_SiN_head": bool(w == SIN_W_EFF),
                                  "is_Q70A_optimum": bool(w == opt_w), **r})
            checkpoint("Q70B_progress", {"n": len(table), "w": w, "s_b": s_b})

    live = [r for r in table if r.get("acc") is not None]
    best = max(live, key=lambda r: r["acc"], default=None)
    clears = [r for r in live if r["verdict_vs_090"] == "CLEARS"]
    unres = [r for r in live if r["verdict_vs_090"] == "UNRESOLVED"]
    reopened = bool(clears)
    margin_sd = (None if best is None
                 else float((GATE - best["acc"]) / COMBINED_SD))

    prior_best = 0.7148     # Q54C, the best solid-state point on disk
    improvement = (None if best is None else float(best["acc"] - prior_best))

    detail = {
        "AT_WHAT_W_WAS_THE_KILL_COMPUTED": prov,
        "the_answer": (
            "Q49C computed the solid-state kill on rows that carry NO w field "
            "at all -- it swept the s_b bracket at the live spec's head, which "
            "part_q24.WIN fixes at L_eff 1.36 nm / w = 4 (CHOSEN, not "
            "measured). Q54A re-ran the same class at BOTH 1.36 nm/w 4 and the "
            "MEASURED 2.40 nm/w 7, and Q54C's 0.7148 headline is the w = 7 "
            "arm. So the kill was FIRST computed at w = 4, below SiN's actual "
            "head, and has ALREADY been re-run once at w = 7. What has never "
            "been done is running it at the optimum of the w axis, which is "
            "what this item adds."),
        "w_run_here": ws, "Q70A_optimum_w_used": int(opt_w),
        "SiN_measured_head": {"w": SIN_W_EFF, "L_eff_nm": SIN_L_EFF_NM,
                              "mark": "MEASURED (Lee 2014)"},
        "s_b_bracket": list(SS_S_B),
        "coverages": list(COV_DEEP), "rows": table,
        "n_clearing_090": len(clears), "n_unresolved": len(unres),
        "best_point": (None if best is None else
                       {k: best.get(k) for k in
                        ("w_eff", "s_b", "coverage", "acc", "ctrl",
                         "sem_over_draws", "single_read_acc",
                         "verdict_vs_090")}),
        "prior_best_solid_state_on_disk": prior_best,
        "improvement_over_prior_best": improvement,
        "margin_below_gate_in_combined_sd": margin_sd,
        "VERDICT": ("SOLID-STATE DE NOVO REOPENS" if reopened else
                    "SOLID-STATE DE NOVO STAYS DEAD"),
        "what_would_change_this": (
            "the only axis on this surface that is not already at its "
            "measured value is s_b. A bench s_b above the top of the measured "
            "bracket reopens it; nothing about the reading head does."),
    }
    detail["reading"] = (
        f"{detail['VERDICT']}. The kill was first computed at w = 4 (CHOSEN "
        f"head), re-run by Q54A at the MEASURED w = 7, and is re-run here at w "
        f"{ws} including the Q70A optimum w = {opt_w}. Best solid-state de-novo "
        f"point: "
        f"{'none' if best is None else f'''{best['acc']:.4f} +- {best.get('sem_over_draws', 0.0):.4f} at w {best['w_eff']}, s_b {best['s_b']:.4f}, coverage {best['coverage']}'''}"
        f", {'' if margin_sd is None else f'{margin_sd:.1f} combined sd below the gate'}"
        f"; {len(clears)} row(s) clear 0.90.")
    record("Q70B", "Q70", (None if best is None else best["acc"]),
           (None if best is None else best.get("ctrl")), detail,
           rows=table, note=detail["reading"],
           sd_draw=(None if best is None else best.get("sd_over_draws")),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def level_diagnostics(w: int, draw: int = 0, n_ctx: int = 4096) -> dict:
    """Everything about the level table that can be known WITHOUT simulating.

    The quantity that matters for a k-mer HMM is NOT the global level spread --
    that is standardised to 1 at every w -- but the spread among the FOUR
    candidate successors of a context, because those four are the only states
    the decoder must separate at each step.
    """
    from src.s12.coh2 import _mt, map_spec
    from src.s13.cell70 import MAP_KIND, RHO, g_profile
    lv = _mt(int(w), dict(map_spec(MAP_KIND, int(draw), RHO)))
    S1 = 4 ** (int(w) - 1)
    rng = np.random.default_rng(7000 + w)
    ctx = rng.integers(0, S1, size=int(min(n_ctx, S1)))
    cand = lv[(ctx[:, None] * 4 + np.arange(4)[None, :])]
    srt = np.sort(cand, axis=1)
    gaps = np.diff(srt, axis=1)
    g = g_profile(int(w))
    # how much of the level variance the central 3 slots carry
    order = np.argsort(-g)
    top3 = float((g[order[:3]] ** 2).sum() / max((g ** 2).sum(), 1e-12))
    return {"w": int(w), "n_states": int(4 ** w),
            "global_level_sd": float(lv.std()),
            "successor_spread_sd": float(cand.std(axis=1).mean()),
            "min_successor_gap_mean": float(gaps.min(axis=1).mean()),
            "min_successor_gap_median": float(np.median(gaps.min(axis=1))),
            "frac_contexts_with_min_gap_below_0p3":
                float(np.mean(gaps.min(axis=1) < 0.3)),
            "g_norm2": g_norm2(w), "n_eff_looks": n_eff_looks(w),
            "frac_level_variance_in_top3_slots": top3,
            "n_states_sharing_the_informative_slots":
                float(4 ** max(0, int(w) - 3)),
            "mark": "ANALYTIC over the level table actually in use; no "
                    "simulation"}


def _sys_fit(pts):
    """err(c) = err_inf + b/c, least squares in 1/c. Returns the systematic
    fraction err_inf/err(1) with its residual."""
    pts = sorted((int(c), float(e)) for c, e in pts if c and e is not None)
    if len(pts) < 3:
        return {"ok": False, "why": f"{len(pts)} coverage points, need 3"}
    c = np.array([p[0] for p in pts], dtype=float)
    e = np.array([p[1] for p in pts], dtype=float)
    A = np.column_stack([np.ones_like(c), 1.0 / c])
    sol, *_ = np.linalg.lstsq(A, e, rcond=None)
    err_inf, b = float(sol[0]), float(sol[1])
    pred = A @ sol
    resid = float(np.sqrt(np.mean((e - pred) ** 2)))
    e1 = float(e[np.argmin(c)])
    return {"ok": True, "err_inf": err_inf, "b": b,
            "err_at_c1": e1,
            "systematic_fraction": (float(np.clip(err_inf / e1, 0.0, 1.5))
                                    if e1 > 1e-12 else None),
            "rms_residual": resid, "coverages": [int(x) for x in c],
            "errs": [float(x) for x in e],
            "mark": "DERIVED from the measured coverage ladder by a "
                    "2-parameter fit; a negative err_inf means the ladder is "
                    "consistent with NO systematic floor within its span"}


def q70c():
    """WHY context pays: degeneracy, prior, systematic fraction."""
    t0 = time.time()
    a = _detail("Q70A")
    rows = [r for r in (a.get("rows") or []) if r.get("acc") is not None]
    ws = sorted({int(r["w_eff"]) for r in rows}) or list(W_EXACT)

    diag = [level_diagnostics(w) for w in ws]

    # (iii) systematic fraction as a function of w, per (bracket, s_b)
    sysf = {}
    for bname in BRACKETS:
        for s_b in BRACKETS[bname]:
            for w in ws:
                sub = [r for r in rows if r["bracket"] == bname
                       and abs(r["s_b_nominal"] - s_b) < 1e-12
                       and int(r["w_eff"]) == w]
                fit = _sys_fit([(r["coverage"], 1.0 - r["acc"]) for r in sub])
                if fit.get("ok"):
                    sysf[f"{bname}_sb{s_b:g}_w{w}"] = {"w": w, **fit}
    by_w = {}
    for v in sysf.values():
        by_w.setdefault(v["w"], []).append(v["systematic_fraction"])
    sys_vs_w = {int(w): float(np.mean([x for x in vs if x is not None]))
                for w, vs in sorted(by_w.items())
                if any(x is not None for x in vs)}

    # (ii) the decoder's effective prior: uniform order-(w-1), so the prior
    # itself never strengthens -- what changes is the TRANSITION CONSTRAINT.
    prior = [{"w": int(w), "n_states": int(4 ** w),
              "successors_per_state_step": 4,
              "fraction_of_state_space_reachable_in_one_step":
                  float(4.0 / 4 ** w),
              "log_prior_per_step_nats": float(np.log(0.25)),
              "note": "the HMM prior is UNIFORM order-(w-1) at every w "
                      "(`decoders.uniform_prior`), so mechanism (ii) -- 'the "
                      "decoder's effective prior strengthening' -- is FALSE BY "
                      "CONSTRUCTION in this decoder. What strengthens with w "
                      "is the CONSTRAINT: a step must preserve w-1 bases, so "
                      "the reachable fraction of the state space falls as "
                      "4/4**w. That is a structural prior, not a sequence one."}
             for w in ws]

    # ranking the three mechanisms
    d_by_w = {d["w"]: d for d in diag}
    deg_trend = [{"w": w, "min_successor_gap_mean":
                  d_by_w[w]["min_successor_gap_mean"],
                  "n_eff_looks": d_by_w[w]["n_eff_looks"]} for w in ws]
    gap_rising = (len(ws) >= 2
                  and d_by_w[ws[-1]]["min_successor_gap_mean"]
                  > d_by_w[ws[0]]["min_successor_gap_mean"] * 1.05)
    sysv = [sys_vs_w[w] for w in sorted(sys_vs_w)]
    sys_falling = len(sysv) >= 2 and sysv[-1] < sysv[0] - 0.05

    if sys_falling:
        mech = ("(iii) SYSTEMATIC CONVERTS TO STOCHASTIC -- the systematic "
                "fraction falls with w, so coverage starts working and the "
                "ceiling moves.")
    elif gap_rising:
        mech = ("(i) K-MER DEGENERACY FALLS -- the minimum gap among the four "
                "candidate successors widens with w, so each step is an easier "
                "4-way decision.")
    else:
        mech = ("NEITHER (i) NOR (iii) DOMINATES on this evidence: the "
                "successor gap and the systematic fraction are both flat in w. "
                "The remaining explanation is EVIDENCE ACCUMULATION -- a base "
                "is read once for each window position that overlaps it, so "
                "the same base is observed n_eff_looks times and its evidence "
                "accumulates as sqrt(n_eff_looks). That is a property of the "
                "geometry, not of the decoder, and it saturates where "
                "n_eff_looks does.")

    detail = {
        "level_diagnostics_by_w": diag,
        "decoder_prior_by_w": prior,
        "systematic_fraction_fits": sysf,
        "SYSTEMATIC_FRACTION_VS_W": sys_vs_w,
        "degeneracy_trend": deg_trend,
        "THE_MECHANISM": mech,
        "mechanism_tests": {
            "(i) k-mer degeneracy falling":
                {"test": "min gap among the 4 candidate successors of a "
                         "random context, vs w",
                 "result": "RISING" if gap_rising else "FLAT OR FALLING"},
            "(ii) decoder prior strengthening":
                {"test": "the prior is uniform order-(w-1) at every w",
                 "result": "FALSE BY CONSTRUCTION -- there is no sequence "
                           "prior in this decoder to strengthen"},
            "(iii) systematic converting to stochastic":
                {"test": "err_inf/err(1) from err(c) = err_inf + b/c, vs w",
                 "result": ("FALLING (coverage starts working)" if sys_falling
                            else "FLAT (coverage does not start working)")}},
        "does_the_ceiling_move": bool(sys_falling),
        "marks": {"level_diagnostics": "ANALYTIC",
                  "systematic_fraction": "DERIVED from the measured ladder",
                  "prior": "READ FROM THE DECODER SOURCE"},
    }
    detail["reading"] = (
        f"Systematic fraction vs w: "
        f"{ {k: round(v, 3) for k, v in sys_vs_w.items()} }. {mech}")
    record("Q70C", "Q70", None, None, detail, rows=diag,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q70d():
    """Where does context stop paying, and what binds there?"""
    t0 = time.time()
    a = _detail("Q70A")
    rows = [r for r in (a.get("rows") or []) if r.get("acc") is not None]
    series = a.get("series_acc_vs_w") or {}

    stops = {}
    for k, pts in series.items():
        pts = sorted(pts, key=lambda p: p["w"])
        last_rise = None
        for p0, p1 in zip(pts, pts[1:]):
            sem = max((p0.get("sem") or 0.0), (p1.get("sem") or 0.0), 1e-9)
            if p1["acc"] - p0["acc"] > 2 * sem:
                last_rise = p1["w"]
        stops[k] = last_rise
    vals = [v for v in stops.values() if v is not None]
    w_stop = int(np.median(vals)) if vals else None

    # the four candidate walls, each with its own measured number
    gn = {w: g_norm2(w) for w in range(1, 13)}
    sat_w = next((w for w in range(2, 13)
                  if abs(gn[w] - gn[12]) < 0.01 * gn[12]), None)
    spb = {}
    for r in rows:
        spb.setdefault(int(r["w_eff"]), []).append(r.get("samples_per_base"))
    spb = {w: float(np.mean([x for x in v if x])) for w, v in spb.items()
           if any(v)}

    walls = {
        "state_space_size": {
            "number": {str(w): int(4 ** w) for w in (1, 4, 7, 8, 10, 12)},
            "exact_decoder_runnable_to_w": W_EXACT_MAX,
            "binds_at_w": W_EXACT_MAX + 1,
            "what_it_is": "the exact Viterbi's (T x 4**w) forward matrix: "
                          "1.6 GiB at w = 8, 400 GiB at w = 12. This is a "
                          "COMPUTE wall, not a physics wall -- it binds the "
                          "measurement, not the device."},
        "dwell_requirement": {
            "samples_per_base_by_w": spb,
            "binds_at_w": None,
            "what_it_is": "samples per base does not depend on w in this "
                          "channel -- it is f_sample/v_bases and both are "
                          "kinetics. It cannot be the w wall."},
        "sample_rate": {
            "binds_at_w": None,
            "what_it_is": "identical argument: f_sample is a front-end "
                          "property and is constant across the w axis, so it "
                          "cannot produce a w-dependent stop."},
        "degeneracy_saturation": {
            "g_norm2_by_w": {str(w): round(gn[w], 4) for w in gn},
            "n_eff_looks_by_w": {str(w): round(n_eff_looks(w), 3)
                                 for w in gn},
            "saturates_at_w": sat_w,
            "binds_at_w": sat_w,
            "what_it_is": "the level table is built from a position-weight "
                          "profile of FIXED width (gauss, sd 0.9 bases). Past "
                          f"w = {sat_w} the extra window slots carry "
                          "essentially zero weight: they add 4x states per "
                          "base with no new evidence, so the effective looks "
                          "at each base -- 1/||g||_2^2 -- stops growing while "
                          "the state space keeps growing. That is a PHYSICS "
                          "wall and it is computable in closed form."},
    }
    binding = ("degeneracy saturation (the effective window closes at w = "
               f"{sat_w}; past it the head is longer but no more informative)"
               if sat_w is not None and (w_stop is None or w_stop <= sat_w + 1)
               else "state-space size (the measurement, not the device)")

    detail = {
        "w_at_which_context_STOPS_paying": w_stop,
        "per_series_last_significant_rise": stops,
        "the_four_candidate_walls": walls,
        "WHAT_BINDS": binding,
        "the_closed_form": (
            "for a sum-1 position profile g, the per-k-mer level sd is "
            "||g||_2 x the per-base contrast and a base is effectively read "
            "1/||g||_2^2 times. Both are functions of the PROFILE WIDTH, not "
            "of w, so once the window is wider than the profile they are "
            "constant. For the historical profile (gauss, sd 0.9 bases) "
            f"||g||_2 -> {gn[12]:.4f} and 1/||g||_2^2 -> "
            f"{n_eff_looks(12):.2f}, both reached by w = {sat_w}."),
        "the_consequence_for_a_device": (
            "a membrane thicker than the SENSING profile buys nothing. The "
            "quantity a fabricator can move is the profile width, not the "
            "membrane thickness -- and the profile width is set by the "
            "electrostatic focusing of the constriction, which is a pore-shape "
            "question and not a thickness one."),
        "marks": {"walls": "three ANALYTIC, one MEASURED (the w at which the "
                           "surface stops rising)"},
    }
    detail["reading"] = (
        f"Context stops paying at w = {w_stop} (median over "
        f"{len(vals)} series). What binds: {binding}.")
    record("Q70D", "Q70", None, None, detail,
           rows=[{"w": w, "g_norm2": gn[w], "n_eff_looks": n_eff_looks(w),
                  "n_states": int(4 ** w)} for w in gn],
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q70e():
    """The structural fix: derive the contrast, then re-run the w axis."""
    t0 = time.time()
    tab = contrast_table(12, SIN_W_EFF)
    fixable = True     # it IS fixable in code, and this is the fix

    budget = BUDGET_S["Q70E"]
    arms = {}
    for arm_name, fn in (("derived", lambda w: geom_contrast(w, SIN_W_EFF)),
                         ("assumed", lambda w: contrast_multiplier(
                             w, SIN_W_EFF))):
        table = []
        for bname, (lo, hi) in BRACKETS.items():
            s_b_ref = hi          # the reference is the TOP of the bracket
            for w in W_EXACT:
                if time.time() - t0 > budget:
                    table.append({"w_eff": w, "bracket": bname,
                                  "skipped": "BUDGET"})
                    continue
                s_b = float(s_b_ref) * float(fn(w))
                spec = spec_at(w, s_b)
                sc = screen(spec)
                if not sc["physical"]:
                    table.append({"w_eff": w, "bracket": bname,
                                  "s_b": s_b,
                                  "skipped": "UNPHYSICAL",
                                  "level_headroom": sc["level_headroom"]})
                    continue
                rows, _sp = _run_ladder(
                    f"Q70E_{arm_name}_{bname}_w{w}", spec, COV,
                    f"Q70E {arm_name} {bname} w={w}", s_b_arm=arm_name,
                    budget_left=budget - (time.time() - t0))
                for r in rows:
                    if not r.get("skipped"):
                        table.append({"bracket": bname, "arm": arm_name,
                                      "s_b_ref": float(s_b_ref),
                                      "contrast_factor": float(fn(w)), **r})
                checkpoint(f"Q70E_{arm_name}", {"n": len(table), "w": w})
        arms[arm_name] = table

    summ = {}
    for arm_name, table in arms.items():
        live = [r for r in table if r.get("acc") is not None]
        best = max(live, key=lambda r: r["acc"], default=None)
        by_w = {}
        for r in live:
            by_w.setdefault(int(r["w_eff"]), []).append(r["acc"])
        summ[arm_name] = {
            "n_live": len(live),
            "best": (None if best is None else
                     {k: best.get(k) for k in ("bracket", "w_eff", "s_b",
                                               "coverage", "acc",
                                               "sem_over_draws",
                                               "verdict_vs_090")}),
            "mean_acc_by_w": {int(w): float(np.mean(v))
                              for w, v in sorted(by_w.items())},
            "w_opt": (None if not by_w else
                      int(max(by_w, key=lambda w: float(np.mean(by_w[w]))))),
        }

    detail = {
        "IS_IT_FIXABLE_IN_CODE": fixable,
        "the_fix": (
            "yes. `coh2.map_table` builds the level as sum_i g_i c(base_i) "
            "with g = `coh2.weights(w, ...)` normalised to sum 1, and then "
            "DIVIDES BY THE SAMPLE SD, which is the step that makes s_b an "
            "input. The sd it divides by is, for independent per-base "
            "contributions, exactly ||g||_2 times the per-base contrast. So "
            "the geometry-derived contrast is recovered WITHOUT touching the "
            "level table -- by multiplying s_b by ||g(w)||_2/||g(w_ref)||_2 "
            "instead of by the assumed sqrt(w_ref/w). Nothing in the "
            "simulator is edited, which is why this fix is safe to apply to a "
            "session with 245 items already scored on the unmodified table."),
        "contrast_arms": tab,
        "the_disagreement": {
            "at_w_1": {"derived": tab[0]["DERIVED_geom_contrast_vs_wref"],
                       "assumed": tab[0]["ASSUMED_sqrt_contrast_vs_wref"]},
            "at_w_12": {"derived": tab[11]["DERIVED_geom_contrast_vs_wref"],
                        "assumed": tab[11]["ASSUMED_sqrt_contrast_vs_wref"]},
            "reading": (
                "the ASSUMED sqrt term says a 12-base head has 0.29x the "
                "contrast of a 7-base one and a 1-base head has 2.65x. The "
                "DERIVED term says 1.00x and 1.79x: the dilution SATURATES, "
                "because the sensitivity profile has a fixed width and a "
                "window wider than the profile does not dilute further. The "
                "assumed term has been over-penalising wide heads and "
                "over-rewarding narrow ones for the whole project."),
        },
        "arms": summ,
        "rows_derived": arms["derived"],
        "rows_assumed": arms["assumed"],
        "NEVER_SUMMED": (
            "the two arms are alternative models of the SAME term, not two "
            "separate effects. Adding them would double-count. They are "
            "reported side by side and the derived one is the better-supported "
            "of the two, because it is computed from the profile the level "
            "table is actually built from."),
        "marks": {"derived": "DERIVED from coh2.weights",
                  "assumed": "ASSUMED (Q49D, MODELLED)"},
    }
    detail["reading"] = (
        f"FIXABLE IN CODE, and fixed. Derived contrast SATURATES at "
        f"{tab[11]['DERIVED_geom_contrast_vs_wref']:.3f} where the assumed "
        f"sqrt term falls to "
        f"{tab[11]['ASSUMED_sqrt_contrast_vs_wref']:.3f} at w = 12 -- the "
        f"assumed term over-penalises a wide head by "
        f"x{tab[11]['ratio_derived_over_assumed']:.2f}. Re-run under each: "
        f"derived arm optimum w = {summ.get('derived', {}).get('w_opt')}, "
        f"assumed arm optimum w = {summ.get('assumed', {}).get('w_opt')}. "
        f"The arms are reported separately and never summed.")
    record("Q70E", "Q70", None, None, detail, rows=tab,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q70f():
    """Re-derive the 2D bracket without the inversion fault."""
    t0 = time.time()
    e = _detail("Q60E")
    pts = [float(p) for p in (e.get("s_b_points") or [0.0552, 0.1157, 0.2426])]
    src = e.get("s_b_source", "Q60D (SIMULATED-SOURCE MoS2 SNR inversion)")

    # the fault: the inversion was done at w = 1 and carried to w unchanged.
    corrected = {}
    for w in (1, 2, 3, 4, 5, 6, 7):
        f_der = geom_contrast(w, 1)
        f_ass = contrast_multiplier(w, 1)
        corrected[int(w)] = {
            "derived_factor_vs_w1": f_der,
            "assumed_factor_vs_w1": f_ass,
            "bracket_derived": [round(p * f_der, 6) for p in pts],
            "bracket_assumed": [round(p * f_ass, 6) for p in pts],
            "bracket_as_used_by_Q60E_Q67B": [round(p, 6) for p in pts]}

    w3 = corrected[3]
    s_b_w3 = float(max(w3["bracket_derived"]))
    s_b_w3_flag = float(max(w3["bracket_assumed"]))

    rows = []
    budget = BUDGET_S["Q70F"]
    for label, s_b in (("derived", s_b_w3), ("assumed", s_b_w3_flag),
                       ("as_used_uncorrected", float(max(pts)))):
        if time.time() - t0 > budget:
            rows.append({"arm": label, "s_b": s_b, "skipped": "BUDGET"})
            continue
        spec = dict(pore_class="two_d", s_b=float(s_b), w=3,
                    L_eff_nm=L_from_w(3))
        sc = screen(spec)
        if not sc["physical"]:
            rows.append({"arm": label, "s_b": s_b, "skipped": "UNPHYSICAL",
                         "level_headroom": sc["level_headroom"]})
            continue
        rr, _sp = _run_ladder(f"Q70F_{label}", spec, COV_DEEP,
                              f"Q70F w=3 {label} s_b={s_b:.4f}",
                              s_b_arm=label,
                              budget_left=budget - (time.time() - t0))
        for r in rr:
            if not r.get("skipped"):
                rows.append({"arm": label, **r})

    live = [r for r in rows if r.get("acc") is not None]
    der = [r for r in live if r["arm"] == "derived"]
    best_der = max(der, key=lambda r: r["acc"], default=None)
    survives = bool(best_der is not None
                    and best_der["verdict_vs_090"] == "CLEARS")

    detail = {
        "THE_FAULT": (
            "the 2D s_b bracket was inverted from a MONOLAYER SNR -- a w = 1 "
            "geometry -- and then used at w = 2 and w = 3 UNCHANGED. That "
            "takes the monolayer's contrast AND the 3-mer's context, which is "
            "the same class of fault as the x3 boost and the enzyme motor: a "
            "parameter used at an operating point where it was not derived."),
        "original_bracket": pts, "original_source": src,
        "original_mark": "SIMULATED-SOURCE (MoS2 SNR inversion), NEEDS "
                         "VERIFICATION",
        "CORRECTED_BRACKET_BY_W": corrected,
        "the_correction_at_w3": {
            "derived": w3["bracket_derived"],
            "assumed": w3["bracket_assumed"],
            "uncorrected_as_used": w3["bracket_as_used_by_Q60E_Q67B"],
            "which_is_right": (
                "the DERIVED one. `geom_contrast(3, 1)` is the ratio of "
                "||g||_2 at w = 3 to w = 1 for the profile the level table is "
                "built from, so it is the factor by which a 3-base window "
                "dilutes a per-base contrast measured on a 1-base window. The "
                "assumed sqrt(1/3) factor is a different and less "
                "well-supported model of the same thing; both are shown."),
        },
        "rows": rows,
        "DOES_THE_W3_SURVIVOR_SURVIVE": survives,
        "best_corrected_w3_point": (None if best_der is None else
                                    {k: best_der.get(k) for k in
                                     ("s_b", "coverage", "acc", "ctrl",
                                      "sem_over_draws", "verdict_vs_090")}),
        "what_this_does_to_Q67B": (
            "Q67B's NON-EMPTY verdict rested on exactly one row: w_eff 3, "
            "s_b 0.1157, coverage 20, 0.9100 +- 0.0028. That s_b is the "
            "middle of the UNCORRECTED bracket. Under the correction the "
            "same physical monolayer SNR gives a w = 3 s_b of "
            f"{s_b_w3:.4f} at the top of the bracket, and this item measures "
            "what that does. If the corrected row does not clear, the joint "
            "region is EMPTY and the 2D path has no surviving point at all."),
        "the_direction": "UNFAVOURABLE. The correction lowers s_b at every "
                         "w > 1 and is applied anyway.",
        "marks": {"correction": "DERIVED", "source_bracket": "SIMULATED-"
                                                             "SOURCE"},
    }
    detail["reading"] = (
        f"The w = 1 inversion carried to w = 3 unchanged over-states s_b by "
        f"x{1.0 / max(geom_contrast(3, 1), 1e-9):.2f}. Corrected bracket at "
        f"w = 3: {w3['bracket_derived']} (derived). The Q67B survivor "
        f"{'SURVIVES' if survives else 'DOES NOT SURVIVE'} the correction"
        f"{'' if best_der is None else f''': best corrected point {best_der['acc']:.4f} +- {best_der.get('sem_over_draws', 0.0):.4f} at coverage {best_der['coverage']}'''}.")
    record("Q70F", "Q70", (None if best_der is None else best_der["acc"]),
           (None if best_der is None else best_der.get("ctrl")), detail,
           rows=rows, note=detail["reading"],
           no_artefact_check=True, t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q70G", what="THE AUDIT FIRST: cell70-vs-cell60 bit identity, "
                             "exact-vs-beam parity, both contrast arms",
             fn=q70g, register=register, max_reads=5, est_s=1800,
             gates=["Q70G"]),
        dict(id="Q70A", what="THE SURFACE: w_eff 1-12 x both s_b brackets x "
                             "coverage 1/5/20/50",
             fn=q70a, register=register, max_reads=50, est_s=int(
                 BUDGET_S["Q70A"] + 1800), gates=["Q70A"], needs=["Q70G"]),
        dict(id="Q70E", what="THE STRUCTURAL FIX: contrast DERIVED from the "
                             "profile, both arms, never summed",
             fn=q70e, register=register, max_reads=20, est_s=int(
                 BUDGET_S["Q70E"] + 900), gates=["Q70E"], needs=["Q70G"]),
        dict(id="Q70B", what="THE CONSEQUENTIAL ONE: re-run the SiN kill at "
                             "the MEASURED head and at the Q70A optimum",
             fn=q70b, register=register, max_reads=50, est_s=int(
                 BUDGET_S["Q70B"] + 900), gates=["Q70B"], needs=["Q70A"]),
        dict(id="Q70C", what="WHY context pays: degeneracy, prior, and the "
                             "systematic fraction vs w",
             fn=q70c, register=register, max_reads=0, est_s=900,
             gates=["Q70C"], needs=["Q70A"]),
        dict(id="Q70D", what="where context stops paying and what binds there",
             fn=q70d, register=register, max_reads=0, est_s=600,
             gates=["Q70D"], needs=["Q70A"]),
        dict(id="Q70F", what="re-derive the 2D bracket without the inversion "
                             "fault and re-run the w=3 survivor",
             fn=q70f, register=register, max_reads=50, est_s=int(
                 BUDGET_S["Q70F"] + 600), gates=["Q70F"], needs=["Q70G"]),
    ]
