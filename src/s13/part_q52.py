"""Q52 -- WHAT SURVIVES AT THE SOLID-STATE BRACKET.

Coverage is free (Q34D, -0.0017 +- 0.0018), so single-read accuracy was never
the product spec. If the solid-state s_b bracket puts single-read accuracy near
0.59, the entire question becomes the SYSTEMATIC fraction: how much of the
per-read error averages out with depth, and where the curve stops.

  Q52A  the consensus curve to depth 100 AT THE SOLID-STATE BRACKET ENDPOINTS,
        not at 0.7655/0.8496
  Q52B  the systematic fraction and the asymptotic ceiling AT EACH ENDPOINT.
        A low s_b raises the systematic share, so the ceiling may fall FASTER
        than single-read accuracy does -- that is quantified, not asserted.
  Q52C  multi-pore averaging at the bracket. At a low s_b the map draw is a
        larger share of a smaller signal, so a second pore should be worth
        MORE, not less.
  Q52D  the task ladder at the achieved consensus accuracy across the bracket:
        CLEARS / MARGINAL / FAILS per rung per endpoint, and the highest rung
        that clears at the WORST endpoint -- which is what the device can
        honestly be sold as.
  Q52E  reference-guided resequencing, separately, with what it requires and
        which rungs it unlocks that de novo does not.

Q45 measured all of this at the DERIVED boost 0.9518 and at Q44's corrected
value. Q49 has since established that both lie ABOVE the solid-state bracket and
are therefore not supported by solid-state evidence. This item re-measures the
same quantities where the device actually is.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import s_b_of
from src.s13.cell45 import agg45, jobs45, paired, run45
from src.s13.cell50 import assert_solid_state_matches_anchor
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)
from src.s13.part_q46 import LADDER, _at_depth, _verdict
from src.s13.part_q49 import ss_bracket, ss_points

ARM = "cross_span_denovo"
REF_ARM = "cross_span_refguided"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(4))
SITES_DEEP = tuple(range(2))
COVERAGES = (1, 2, 3, 5, 10, 20, 30)
COVERAGES_DEEP = (50, 100)
C_DECOMP = 30
MULTI_PORE = (1, 2, 3, 5)
C_MULTI = 20
REF_COVERAGES = (1, 5, 20)
THRESH_ROBUSTNESS = 0.02


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _endpoints():
    """The two SOLID-STATE bracket endpoints. The mid is measured by Q49C and
    is not re-measured here -- the deep curve is the expensive part and the
    brief asks for it at the ENDPOINTS."""
    (lo, hi), src = ss_bracket()
    return [round(float(lo), 4), round(float(hi), 4)], src


def _curve_rows(rid_list=("Q52A",)):
    rows = []
    for rid in rid_list:
        for r in ((_raw(rid) or {}).get("rows") or []):
            if r.get("acc") is not None:
                rows.append(r)
    return rows


def _fit_asymptote(cov, acc):
    """acc(c) = A - K c^-p, p on a grid and (A, K) by least squares.

    The same estimator Q45C used, copied rather than imported so that a later
    edit to part_q45 cannot silently change what this item means.
    """
    c = np.asarray(cov, dtype=float)
    a = np.asarray(acc, dtype=float)
    best = None
    for p in np.linspace(0.2, 2.0, 91):
        X = np.column_stack([np.ones_like(c), -c ** (-p)])
        coef, *_ = np.linalg.lstsq(X, a, rcond=None)
        res = float(np.sqrt(np.mean((X @ coef - a) ** 2)))
        if best is None or res < best[0]:
            best = (res, float(p), float(coef[0]), float(coef[1]))
    res, p, A, K = best
    return {"fitted_asymptote": float(min(A, 1.0)), "fit_exponent_p": p,
            "fit_K": K, "fit_rms_residual": res}


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q52A", ("none", None),
           "Q45's consensus curve was measured at the DERIVED boost 0.9518 and "
           "at Q44's corrected value. Q49 established that both lie ABOVE the "
           "solid-state bracket and are therefore not supported by "
           "solid-state evidence for a solid-state device. Re-measure the "
           "de-novo consensus curve to depth 100 at the bracket ENDPOINTS.",
           "no gate: the project's 0.90 was chosen when single-read accuracy "
           "was the product, and coverage is now free. Report accuracy at "
           "coverages 1 to 100 at both endpoints with a control on every row, "
           "the four variance components, and the fraction of draws clearing "
           "0.90 -- and let Q52D decide what the number is good for. "
           "PREDICTION: the curve is far below Q45's and, because the "
           "per-read error is much larger, it is still climbing at depth 100.",
           {"accuracy": S13_MARKS["accuracy"], "decoder": S13_MARKS["decoder"],
            "molecule_pool": S13_MARKS["molecule_pool"],
            "s_b": "the SOLID-STATE bracket endpoints (Q49B) -- EXTERNAL "
                   "EVIDENCE, stratified by pore class",
            "n_sites_deep": "2 of part_q34's 8 at coverage 50 and 100, a "
                            "stated cost reduction; pools and draws stay at "
                            "the full 8x8"})
    prereg("Q52B", ("none", None),
           "The systematic fraction and the asymptotic ceiling AT EACH BRACKET "
           "ENDPOINT. A low s_b raises the systematic share, so the ceiling "
           "may fall FASTER than single-read accuracy does.",
           "at each endpoint, split the per-read error into a stochastic part "
           "that averages out with depth and a systematic part that does not, "
           "using the one-pore against eight-pore ablation at fixed total "
           "coverage for the map component, and fit the asymptote on the "
           "measured curve. Report BOTH, and report the ratio of the "
           "systematic fraction at the two endpoints -- that ratio is the "
           "quantity the brief actually asks for and it has never been "
           "measured.",
           {"systematic_split": "MEASURED here at each endpoint",
            "asymptote": "FITTED, with its residual and the deepest MEASURED "
                         "point always beside it",
            "map_draw": "SIMULATED (coh2 map_table draw = one pore's level "
                        "table)"})
    prereg("Q52C", ("none", None),
           "Multi-pore averaging at the solid-state bracket. Q45E measured it "
           "at the derived s_b; at a LOW s_b the map draw is a larger share of "
           "a smaller signal, so a second pore should be worth MORE.",
           "sweep 1, 2, 3 and 5 pores at FIXED TOTAL COVERAGE 20 at the "
           "bracket endpoints, paired cell-for-cell against the one-pore arm. "
           "Report the gain and compare it against Q45E's gain at the derived "
           "s_b. A gain that RISES as s_b falls confirms the mechanism; one "
           "that falls refutes it, and either is reported.",
           {"multi_pore": "SIMULATED (one level-map draw per pore)",
            "total_coverage": "held FIXED across arms",
            "comparison_point": "Q45E at the derived s_b, already on disk"})
    prereg("Q52D", ("none", None),
           "The task ladder at the achieved consensus accuracy ACROSS THE "
           "BRACKET. Report the highest rung that clears at the WORST bracket "
           "endpoint -- that is what the device can honestly be sold as.",
           "every rung from Q46A scored per endpoint at the shallowest "
           "measured coverage meeting its required depth, on the +-2 sem rule. "
           "Because the thresholds are ASSUMED, every verdict is re-scored "
           "with the threshold moved +-0.02 and the rows whose verdict flips "
           "are named. The headline is the WORST-endpoint rung, not the best "
           "and not the mid.",
           {"consensus_curve": "MEASURED (Q52A)",
            "thresholds": "ASSUMED (Q46A), re-scored +-0.02",
            "endpoint_choice": "the WORST endpoint is the headline -- the "
                               "conservative choice, stated so it cannot be "
                               "quietly upgraded later"})
    prereg("Q52E", ("none", None),
           "Reference-guided resequencing, separately, at the solid-state "
           "bracket. The 0.996 figure was measured at the historic x3 anchor "
           "and cannot be carried across.",
           "run the reference-guided arm at the bracket endpoints and the same "
           "coverages, state exactly what it requires, and name which rungs it "
           "unlocks that de novo does not. The historic figure is reported "
           "beside it with its anchor named, never instead of it. The +0.063 "
           "de-novo leak that makes this route illegitimate as a de-novo "
           "number is restated on the row.",
           {"reference_guided": "SIMULATED; requires a known reference "
                                "sequence, which is a REQUIREMENT and not a "
                                "free improvement",
            "leak": "MEASURED at +0.063 (Q34) -- why it is reported "
                    "separately"})


# ---------------------------------------------------------------------------
def q52a():
    """The consensus curve to depth 100 at the bracket endpoints."""
    t0 = time.time()
    guard = assert_solid_state_matches_anchor()
    pts, src = _endpoints()
    table = []
    for b in pts:
        for c in COVERAGES + COVERAGES_DEEP:
            sites = SITES_DEEP if c in COVERAGES_DEEP else SITES
            jobs = jobs45(f"Q52A_b{b:g}_c{c}", dict(boost=float(b)), arm=ARM,
                          c=int(c), pools=POOLS, draws=DRAWS, sites=sites,
                          n_pores=1, classify=(c == max(COVERAGES)))
            rows = run45(jobs, f"Q52A b={b:g} c={c}")
            a = agg45(rows) or {}
            table.append({"boost": float(b), "s_b": s_b_of(float(b)),
                          "endpoint": ("LOW (worst)" if b == min(pts)
                                       else "HIGH (best)"),
                          "coverage": int(c), "n_sites": len(sites), **a,
                          "verdict_vs_090": verdict_vs_gate(
                              a.get("acc", 0.0),
                              max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
            checkpoint(f"Q52A_b{b:g}_c{c}", {"n": len(rows),
                                             "acc": a.get("acc")})
            log(f"      [Q52A] boost {b:g} c={c} -> "
                f"{a.get('acc', float('nan')):.4f} (single-read "
                f"{a.get('single_read_acc', float('nan')):.4f}, ctrl "
                f"{a.get('ctrl', float('nan')):.4f})")

    def at(b, c, key="acc"):
        return next((r.get(key) for r in table
                     if abs(r["boost"] - b) < 1e-6 and r["coverage"] == c),
                    None)

    q45 = _raw("Q45A") or {}
    detail = {
        "pore_builder_guard": guard, "arm": ARM,
        "bracket_boost": pts, "bracket_source": src,
        "bracket_s_b": [s_b_of(pts[0]), s_b_of(pts[-1])],
        "n_pools": len(POOLS), "n_draws": len(DRAWS),
        "coverages": list(COVERAGES + COVERAGES_DEEP),
        "rows": table,
        "single_read_at_each_endpoint": {f"{b:g}": at(b, 1, "single_read_acc")
                                         for b in pts},
        "consensus_at_100_at_each_endpoint": {f"{b:g}": at(b, 100)
                                              for b in pts},
        "gain_from_coverage_1_to_100": {
            f"{b:g}": (None if at(b, 100) is None or at(b, 1) is None
                       else float(at(b, 100) - at(b, 1))) for b in pts},
        "still_climbing_at_100": {
            f"{b:g}": (None if at(b, 100) is None or at(b, 50) is None
                       else bool(at(b, 100) - at(b, 50) > COMBINED_SD))
            for b in pts},
        "how_this_compares_to_Q45A": {
            "Q45A_anchors": (q45.get("anchors") or {}),
            "why_it_is_lower": "Q45A measured at boost 0.9518 (DERIVED) and at "
                               "Q44's corrected value. Q49A established both "
                               "lie ABOVE the solid-state bracket, i.e. they "
                               "are not supported by solid-state evidence. "
                               "This curve is the same measurement where the "
                               "device actually is.",
        },
        "no_reference_voting": "de-novo soft consensus only. The "
                               "reference-coordinate route leaks +0.063 (Q34) "
                               "and is Q52E.",
    }
    detail["reading"] = "; ".join(
        f"boost {r['boost']:g} c={r['coverage']} -> {r['acc']:.4f} +- "
        f"{r.get('sem_over_draws', 0.0):.4f} [{r['verdict_vs_090']}]"
        for r in table)
    deep = [r for r in table if r["coverage"] == max(COVERAGES_DEEP)]
    m = min(deep, key=lambda r: r["acc"]) if deep else {}
    record("Q52A", "Q52", m.get("acc"), m.get("ctrl"), detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           sd_pool=m.get("sd_over_pools"), sd_draw=m.get("sd_over_draws"),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q52b():
    """The systematic fraction and the ceiling, at each bracket endpoint."""
    t0 = time.time()
    guard = assert_solid_state_matches_anchor()
    pts, src = _endpoints()
    rows_curve = _curve_rows()
    out = []
    for b in pts:
        arms = {}
        for n_p in (1, len(DRAWS)):
            jobs = jobs45(f"Q52B_b{b:g}_np{n_p}", dict(boost=float(b)),
                          arm=ARM, c=C_DECOMP, pools=POOLS, draws=DRAWS,
                          sites=SITES, n_pores=n_p, classify=True,
                          n_draws_total=len(DRAWS))
            arms[n_p] = run45(jobs, f"Q52B b={b:g} n_pores={n_p}")
            checkpoint(f"Q52B_b{b:g}_np{n_p}",
                       {"n": len(arms[n_p]),
                        "acc": (agg45(arms[n_p]) or {}).get("acc")})
        a1 = agg45(arms[1]) or {}
        am = agg45(arms[len(DRAWS)]) or {}
        e_read = 1.0 - float(a1.get("single_read_acc") or np.nan)
        e_one = 1.0 - float(a1.get("acc") or np.nan)
        e_many = 1.0 - float(am.get("acc") or np.nan)
        syst_frac = float(e_one / max(e_read, 1e-12))
        pts_c = sorted({int(r["coverage"]): float(r["acc"])
                        for r in rows_curve
                        if abs(float(r["boost"]) - b) < 1e-4}.items())
        fit = (_fit_asymptote([p[0] for p in pts_c], [p[1] for p in pts_c])
               if len(pts_c) >= 4 else {})
        out.append({
            "boost": float(b), "s_b": s_b_of(float(b)),
            "endpoint": "LOW (worst)" if b == min(pts) else "HIGH (best)",
            "per_read_error": e_read,
            "consensus_error_one_pore_at_c30": e_one,
            "consensus_error_eight_pores_at_c30": e_many,
            "map_draw_component": float(e_one - e_many),
            "systematic_fraction_of_the_per_read_error": syst_frac,
            "systematic_fraction_excluding_the_map":
                float(e_many / max(e_read, 1e-12)),
            "stochastic_fraction": float(1.0 - syst_frac),
            "err_rate_hp3": a1.get("err_rate_hp3"),
            "err_rate_nonhp3": a1.get("err_rate_nonhp3"),
            "nn_mean_at_err": a1.get("nn_mean_at_err"),
            "nn_mean_at_ok": a1.get("nn_mean_at_ok"),
            "n_curve_points": len(pts_c), **fit,
            "asymptotic_error_floor": (None if not fit else
                                       float(1.0 - fit["fitted_asymptote"])),
            "deepest_measured": (None if not pts_c else
                                 {"coverage": pts_c[-1][0],
                                  "accuracy": pts_c[-1][1]}),
        })
    lo = next((r for r in out if r["endpoint"].startswith("LOW")), {})
    hi = next((r for r in out if r["endpoint"].startswith("HIGH")), {})
    ratio = (None if not (lo and hi) else
             float(lo["systematic_fraction_of_the_per_read_error"]
                   / max(hi["systematic_fraction_of_the_per_read_error"],
                         1e-12)))
    q45b = _raw("Q45B") or {}
    detail = {
        "pore_builder_guard": guard,
        "bracket_boost": pts, "bracket_source": src,
        "rows": out,
        "systematic_fraction_ratio_low_over_high": ratio,
        "does_the_ceiling_fall_faster_than_single_read_accuracy": (
            None if not (lo and hi) else {
                "single_read_ratio_low_over_high": float(
                    (1.0 - lo["per_read_error"])
                    / max(1.0 - hi["per_read_error"], 1e-12)),
                "asymptote_ratio_low_over_high": (
                    None if not (lo.get("fitted_asymptote")
                                 and hi.get("fitted_asymptote"))
                    else float(lo["fitted_asymptote"]
                               / max(hi["fitted_asymptote"], 1e-12))),
                "reading": "if the asymptote ratio is SMALLER than the "
                           "single-read ratio, the ceiling falls faster than "
                           "single-read accuracy as s_b drops -- which is what "
                           "the brief predicts and is the reason a low s_b is "
                           "worse than it looks."}),
        "comparison_at_the_derived_s_b_Q45B": {
            "systematic_fraction":
                q45b.get("systematic_fraction_of_the_per_read_error"),
            "map_draw_component": q45b.get("map_draw_component"),
            "boost": q45b.get("boost"),
            "note": "Q45B measured the same split at the DERIVED boost, which "
                    "Q49 has since placed above the solid-state bracket. The "
                    "two are reported side by side and the bracket rows are "
                    "the ones that describe the device."},
        "why_this_matters_more_than_the_single_read_number": (
            "coverage is free, so the single-read number is not the product. "
            "The pair that describes the device is (consensus at realistic "
            "depth, systematic ceiling), and a rising systematic fraction "
            "means depth buys less at exactly the point where more of it is "
            "needed."),
    }
    detail["reading"] = "; ".join(
        f"boost {r['boost']:g} (s_b {r['s_b']:.4f}): per-read error "
        f"{r['per_read_error']:.4f}, systematic fraction "
        f"{r['systematic_fraction_of_the_per_read_error']:.1%}, map component "
        f"{r['map_draw_component']:.4f}, fitted asymptote "
        f"{'-' if not r.get('fitted_asymptote') else format(r['fitted_asymptote'], '.4f')} "
        f"(error floor "
        f"{'-' if r.get('asymptotic_error_floor') is None else format(r['asymptotic_error_floor'], '.4f')})"
        for r in out)
    record("Q52B", "Q52",
           lo.get("systematic_fraction_of_the_per_read_error"),
           hi.get("systematic_fraction_of_the_per_read_error"), detail,
           rows=out, no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q52c():
    """Multi-pore averaging at the bracket."""
    t0 = time.time()
    guard = assert_solid_state_matches_anchor()
    pts, src = _endpoints()
    table = []
    for b in pts:
        arms = {}
        for n_p in MULTI_PORE:
            jobs = jobs45(f"Q52C_b{b:g}_np{n_p}", dict(boost=float(b)),
                          arm=ARM, c=C_MULTI, pools=POOLS, draws=DRAWS,
                          sites=SITES, n_pores=n_p, classify=False,
                          n_draws_total=len(DRAWS))
            arms[n_p] = run45(jobs, f"Q52C b={b:g} n_pores={n_p}")
            a = agg45(arms[n_p]) or {}
            table.append({"boost": float(b), "s_b": s_b_of(float(b)),
                          "endpoint": "LOW (worst)" if b == min(pts)
                                      else "HIGH (best)",
                          "n_pores": n_p, "total_coverage": C_MULTI,
                          "reads_per_pore": C_MULTI / n_p, **a})
            checkpoint(f"Q52C_b{b:g}_np{n_p}", {"n": len(arms[n_p]),
                                                "acc": a.get("acc")})
            log(f"      [Q52C] boost {b:g} {n_p} pore(s) -> "
                f"{a.get('acc', float('nan')):.4f}")
        for r in table:
            if abs(r["boost"] - b) < 1e-6 and r["n_pores"] in arms:
                p = paired(arms[1], arms[r["n_pores"]])
                r["paired_gain_vs_1_pore"] = None if p is None else p["mean"]
                r["paired_sem"] = None if p is None else p["sem_over_draws"]
                r["frac_cells_improved"] = (None if p is None
                                            else p["frac_cells_positive"])

    q45e = _raw("Q45E") or {}
    gain_derived = ((q45e.get("paired_gain_5_vs_1") or {}).get("mean"))
    gains = {}
    for b in pts:
        g = next((r["paired_gain_vs_1_pore"] for r in table
                  if abs(r["boost"] - b) < 1e-6
                  and r["n_pores"] == max(MULTI_PORE)), None)
        gains[f"{b:g}"] = g
    lo_g = gains.get(f"{min(pts):g}")
    hi_g = gains.get(f"{max(pts):g}")
    rises = (None if lo_g is None or hi_g is None else bool(lo_g > hi_g))
    detail = {
        "pore_builder_guard": guard,
        "bracket_boost": pts, "bracket_source": src,
        "total_coverage_held_fixed_at": C_MULTI,
        "pore_counts": list(MULTI_PORE),
        "rows": table,
        "paired_gain_5_vs_1_per_endpoint": gains,
        "paired_gain_5_vs_1_at_the_derived_s_b_Q45E": gain_derived,
        "does_the_gain_RISE_as_s_b_falls": rises,
        "the_mechanism_being_tested": (
            "a level-map draw is this project's model of per-pore "
            "idiosyncrasy, and it is SYSTEMATIC within one pore -- no depth "
            "averages it out. Reading through several pores does. At a LOW "
            "s_b the map draw is a larger share of a smaller signal, so the "
            "purchase should be worth MORE, not less. A gain that falls "
            "instead refutes that and is reported as such."),
        "what_it_is_NOT": (
            "this does not model a second pore's different geometry, noise or "
            "blockade -- only its different k-mer table, which is the term the "
            "averaging argument is about. A real second pore also differs in "
            "diameter, and that is a DIFFERENT and un-modelled effect."),
        "bom_consequence": (
            "if the gain rises at the bracket, a second pore is the only "
            "purchase that buys down a term coverage cannot touch, at exactly "
            "the operating point the device is actually at. Q53D ranks it."),
    }
    detail["reading"] = (
        f"At fixed total coverage {C_MULTI}, 5 pores against 1 gains "
        f"{lo_g if lo_g is None else format(lo_g, '+.4f')} at the LOW bracket "
        f"endpoint and {hi_g if hi_g is None else format(hi_g, '+.4f')} at the "
        f"HIGH one, against "
        f"{gain_derived if gain_derived is None else format(gain_derived, '+.4f')} "
        f"at the derived s_b (Q45E). The gain "
        f"{'RISES' if rises else 'does NOT rise'} as s_b falls, so the "
        f"map-averaging mechanism is "
        f"{'CONFIRMED' if rises else 'NOT confirmed'} at the operating point "
        f"the device is actually at.")
    record("Q52C", "Q52", lo_g, 0.0, detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _curve_at(b):
    """coverage -> (acc, sem) at one boost, from Q52A."""
    out = {}
    for r in _curve_rows():
        if abs(float(r["boost"]) - float(b)) < 1e-4:
            out[int(r["coverage"])] = (float(r["acc"]),
                                       float(r.get("sem_over_draws") or 0.0),
                                       int(r.get("n_draws_clearing_090") or 0),
                                       int(r.get("n_draws") or 0))
    return out


def q52d():
    """The task ladder across the bracket."""
    t0 = time.time()
    pts, src = _endpoints()
    per_endpoint = {}
    for b in pts:
        curve = _curve_at(b)
        rows = []
        for rung in LADDER:
            if rung["acc"] is None:
                rows.append({"rung": rung["rung"], "task": rung["task"],
                             "required_acc": None, "required_depth": None,
                             "achieved": None, "verdict": "OUT OF SCOPE",
                             "why": rung["basis"][:180], "mark": rung["mark"]})
                continue
            acc, sem, where = _at_depth(curve, rung["depth"])
            v = _verdict(acc, sem, rung["acc"])
            flips = []
            for d in (-THRESH_ROBUSTNESS, +THRESH_ROBUSTNESS):
                if _verdict(acc, sem, rung["acc"] + d) != v:
                    flips.append(round(rung["acc"] + d, 3))
            rows.append({
                "rung": rung["rung"], "task": rung["task"],
                "required_acc": rung["acc"], "required_depth": rung["depth"],
                "achieved": acc, "sem": sem, "measured_at": where,
                "verdict": v,
                "verdict_flips_if_threshold_moves_by_0.02": flips or None,
                "mark": rung["mark"]})
        clears = [r for r in rows if r["verdict"] == "CLEARS"]
        per_endpoint[f"{b:g}"] = {
            "boost": float(b), "s_b": s_b_of(float(b)),
            "endpoint": "LOW (worst)" if b == min(pts) else "HIGH (best)",
            "rows": rows,
            "highest_rung_clearing": (max(r["rung"] for r in clears)
                                      if clears else None),
            "highest_task_clearing": (max(clears,
                                          key=lambda r: r["rung"])["task"]
                                      if clears else None),
            "n_clears": len(clears),
            "n_marginal": sum(1 for r in rows if r["verdict"] == "MARGINAL"),
            "n_fails": sum(1 for r in rows if r["verdict"] == "FAILS"),
        }
    worst = per_endpoint.get(f"{min(pts):g}", {})
    best = per_endpoint.get(f"{max(pts):g}", {})
    detail = {
        "bracket_boost": pts, "bracket_source": src,
        "per_endpoint": per_endpoint,
        "THE_HEADLINE_RUNG": {
            "at_the_WORST_endpoint": worst.get("highest_rung_clearing"),
            "task": worst.get("highest_task_clearing"),
            "why_the_worst": "the bracket is what the published evidence "
                             "supports, and no measurement distinguishes a "
                             "point inside it. Quoting the best endpoint would "
                             "be choosing the convenient end of an interval "
                             "that exists precisely because the parameter is "
                             "not known.",
            "at_the_BEST_endpoint_for_comparison":
                best.get("highest_rung_clearing"),
        },
        "what_the_device_can_honestly_be_sold_as": (
            f"the highest rung that clears at the worst bracket endpoint: "
            f"{worst.get('highest_task_clearing') or 'NOTHING ON THE LADDER'}. "
            f"At the best endpoint it would be "
            f"{best.get('highest_task_clearing') or 'nothing'}, and the "
            f"difference between those two is the price of not having "
            f"measured s_b."),
        "threshold_caveat": (
            f"every required accuracy on the ladder is ASSUMED (Q46A). Each "
            f"verdict is re-scored with the threshold moved +-"
            f"{THRESH_ROBUSTNESS}, and the rows whose verdict flips are named "
            f"on the row. A ladder whose headline rung flips under that shift "
            f"is not a usable ladder."),
        "methylation_is_out_of_scope": (
            "rung 9 is structurally unreachable: this model has four bases and "
            "no fifth symbol, so no accuracy number on any curve can clear it. "
            "That is an answer, not a gap."),
    }
    w_task = worst.get("highest_task_clearing") or "NOTHING ON THE LADDER CLEARS"
    b_task = best.get("highest_task_clearing") or "nothing"
    detail["reading"] = (
        f"At the WORST solid-state bracket endpoint (boost {min(pts):g}, s_b "
        f"{s_b_of(min(pts)):.4f}) the highest clearing rung is "
        f"{worst.get('highest_rung_clearing')} -- {w_task}. At the best "
        f"endpoint it is {best.get('highest_rung_clearing')} -- {b_task}. "
        f"{worst.get('n_clears')} of {len(LADDER)} rungs clear at the worst "
        f"endpoint, {worst.get('n_marginal')} are marginal and "
        f"{worst.get('n_fails')} fail.")
    record("Q52D", "Q52",
           float(worst.get("highest_rung_clearing") or 0),
           float(best.get("highest_rung_clearing") or 0), detail,
           rows=(worst.get("rows") or []), no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q52e():
    """Reference-guided resequencing at the bracket, reported separately."""
    t0 = time.time()
    guard = assert_solid_state_matches_anchor()
    pts, src = _endpoints()
    table = []
    for b in pts:
        for c in REF_COVERAGES:
            jobs = jobs45(f"Q52E_b{b:g}_c{c}", dict(boost=float(b)),
                          arm=REF_ARM, c=int(c), pools=POOLS, draws=DRAWS,
                          sites=SITES, n_pores=1, classify=False)
            rows = run45(jobs, f"Q52E ref b={b:g} c={c}")
            a = agg45(rows) or {}
            table.append({"boost": float(b), "s_b": s_b_of(float(b)),
                          "endpoint": "LOW (worst)" if b == min(pts)
                                      else "HIGH (best)",
                          "coverage": int(c), "arm": REF_ARM, **a})
            checkpoint(f"Q52E_b{b:g}_c{c}", {"n": len(rows),
                                             "acc": a.get("acc")})
            log(f"      [Q52E] ref-guided boost {b:g} c={c} -> "
                f"{a.get('acc', float('nan')):.4f}")

    d52a = _raw("Q52A") or {}
    denovo = {}
    for r in (d52a.get("rows") or []):
        if r.get("coverage") in REF_COVERAGES:
            denovo[(round(float(r["boost"]), 4), int(r["coverage"]))] = \
                float(r["acc"])
    for r in table:
        dn = denovo.get((round(r["boost"], 4), r["coverage"]))
        r["denovo_at_the_same_point"] = dn
        r["lift_over_denovo"] = (None if dn is None
                                 else float(r["acc"] - dn))

    # which rungs the ref-guided accuracy unlocks that de novo does not
    d52d = _raw("Q52D") or {}
    unlocked = []
    for b in pts:
        acc20 = next((r["acc"] for r in table
                      if abs(r["boost"] - b) < 1e-6
                      and r["coverage"] == max(REF_COVERAGES)), None)
        sem20 = next((r.get("sem_over_draws") or 0.0 for r in table
                      if abs(r["boost"] - b) < 1e-6
                      and r["coverage"] == max(REF_COVERAGES)), 0.0)
        ep = (d52d.get("per_endpoint") or {}).get(f"{b:g}", {})
        dn_rung = ep.get("highest_rung_clearing")
        ref_rungs = [r["rung"] for r in LADDER
                     if r["acc"] is not None and r["depth"]
                     <= max(REF_COVERAGES)
                     and _verdict(acc20, sem20, r["acc"]) == "CLEARS"]
        unlocked.append({
            "boost": float(b),
            "denovo_highest_rung": dn_rung,
            "refguided_highest_rung": max(ref_rungs) if ref_rungs else None,
            "rungs_unlocked": [x for x in ref_rungs
                               if dn_rung is None or x > dn_rung],
            "refguided_accuracy_at_c20": acc20,
        })

    detail = {
        "pore_builder_guard": guard, "arm": REF_ARM,
        "bracket_boost": pts, "bracket_source": src,
        "rows": table,
        "what_it_REQUIRES": [
            "a KNOWN reference sequence for the region being read. This is not "
            "a free improvement -- it is a different product. It cannot "
            "discover a novel sequence, cannot assemble de novo, and its "
            "accuracy on a region that differs from the reference is "
            "systematically biased TOWARD the reference.",
            "an aligner and the reference in hand at run time.",
            "acceptance that the +0.063 lift (MEASURED, Q34) comes partly from "
            "the reference pinning the consensus LENGTH and repairing "
            "homopolymer miscounts -- i.e. the reference is doing some of the "
            "work the pore did not.",
        ],
        "the_historic_figure": {
            "value": 0.9957,
            "anchor": "the historic CHOSEN x3 boost -- s_b 0.1426, which Q49 "
                      "places FAR above the solid-state bracket (it is a "
                      "protein-class value)",
            "why_it_cannot_be_carried_across": "it was measured at an s_b the "
                                               "published solid-state evidence "
                                               "does not support. It is "
                                               "reported here only so the "
                                               "difference is visible.",
        },
        "rungs_unlocked_over_de_novo": unlocked,
        "the_honest_framing": (
            "reference-guided resequencing is a legitimate product and it is "
            "the STRONGEST thing this device can do. It is reported separately "
            "and never merged into a de-novo number, because merging them is "
            "how a +0.063 alignment artefact becomes a headline."),
    }
    detail["reading"] = "; ".join(
        f"boost {r['boost']:g} c={r['coverage']}: ref-guided {r['acc']:.4f} vs "
        f"de-novo "
        f"{'-' if r['denovo_at_the_same_point'] is None else format(r['denovo_at_the_same_point'], '.4f')} "
        f"(lift "
        f"{'-' if r['lift_over_denovo'] is None else format(r['lift_over_denovo'], '+.4f')})"
        for r in table)
    m = max((r for r in table), key=lambda r: r["coverage"], default={})
    record("Q52E", "Q52", m.get("acc"), m.get("denovo_at_the_same_point"),
           detail, rows=table, no_artefact_check=True,
           note=detail["reading"], n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q52A", what="the consensus curve to depth 100 AT THE "
                             "SOLID-STATE BRACKET endpoints",
             fn=q52a, register=register, max_reads=100, est_s=18000,
             gates=["Q52A"], needs=["Q49B"]),
        dict(id="Q52B", what="the systematic fraction and the ceiling at each "
                             "bracket endpoint",
             fn=q52b, register=register, max_reads=30, est_s=10800,
             gates=["Q52B"], needs=["Q52A"]),
        dict(id="Q52C", what="multi-pore averaging at the bracket -- worth "
                             "MORE at a low s_b?",
             fn=q52c, register=register, max_reads=20, est_s=10800,
             gates=["Q52C"], needs=["Q49B"]),
        dict(id="Q52D", what="the task ladder across the bracket, and the "
                             "highest rung clearing at the WORST endpoint",
             fn=q52d, register=register, max_reads=0, est_s=180,
             gates=["Q52D"], needs=["Q52A"]),
        dict(id="Q52E", what="reference-guided resequencing at the bracket, "
                             "separately",
             fn=q52e, register=register, max_reads=20, est_s=7200,
             gates=["Q52E"], needs=["Q52A"]),
    ]
