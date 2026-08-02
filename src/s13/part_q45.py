"""Q45 -- COVERAGE IS FREE, SO SWEEP IT TO EXHAUSTION.

Q34D measured that coverage substitutes for per-molecule re-reads at
-0.0017 +- 0.0018, i.e. free. Thirteen sessions asked whether SINGLE-READ
accuracy clears 0.90. With free coverage that is the wrong question: what
matters is where CONSENSUS plateaus, and that turns entirely on the fraction of
the per-read error that is SYSTEMATIC.

  Q45A  the de-novo consensus curve, coverage 1..30, at two s_b values
  Q45T  the deep tail, coverage 50 and 100
  Q45B  the stochastic / systematic split, and what the systematic part is made of
  Q45C  the asymptote no depth can pass, and the depth that gets within 0.01
  Q45D  whether the systematic floor differs across map draws -- a lottery on
        the CEILING rather than on single-read accuracy
  Q45E  multi-pore averaging: does a second pore average over the map draw?

NO REFERENCE-COORDINATE VOTING ANYWHERE IN Q45A-Q45E. That route leaks at
+0.063 (measured, Q34) because the reference pins the consensus length and
repairs homopolymer miscounts; it is the resequencing case and Q46C reports it
separately.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import assert_matches_anchor, boost_of, s_b_of
from src.s13.cell45 import agg45, jobs45, paired, run45
from src.s13.common13 import (RAW13, S13_MARKS, checkpoint, log, prereg,
                              record, verdict_vs_gate)

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(8))
SITES_TAIL = tuple(range(4))
# Measured before the item was queued: one cell costs about
# 0.15 + 0.11 * coverage core-seconds, so the whole Q45A grid is ~1.5 core-hours
# and the tail ~2. Sites are at part_q34's full 8 (4 in the tail) BECAUSE it is
# affordable, not because a smaller grid would not have fitted -- Q38D's 4-site
# reduction was a cost decision and this one is measured rather than inherited.
COVERAGES = (1, 2, 3, 5, 8, 10, 15, 20, 30)
COVERAGES_TAIL = (50, 100)
C_DECOMP = 30
MULTI_PORE = (1, 2, 3, 5)
C_MULTI = 20
DERIVED_BOOST_FALLBACK = 0.95177


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def anchors():
    """The two s_b values every Q45 curve is measured at.

    The DERIVED one (Q38C) and whatever Q44 corrected it to. If Q44 has not
    run, the second anchor degrades to the historic x3 rather than being
    dropped, so the curve always brackets something.
    """
    der = ((_raw("Q38C") or {}).get("central_order_free") or {})
    b_der = round(float(der.get("boost_equiv") or DERIVED_BOOST_FALLBACK), 4)
    out = {b_der: "DERIVED s_b (Q38C)"}
    f44 = _raw("Q44F") or {}
    b44 = _raw("Q44B") or {}
    corr = (f44.get("boost_corrected_central")
            or (b44.get("the_correction_factor") or {}).get("boost_corrected"))
    if corr:
        k = round(float(corr), 4)
        if k not in out:
            out[k] = ("CORRECTED s_b (Q44B k_hp leg + Q44F salt transfer; "
                      "FAVOURABLE direction, ASSUMED C*)")
    if len(out) == 1:
        out[3.0] = ("CHOSEN x3 (fallback -- Q44 had not produced a corrected "
                    "s_b when this item ran)")
    return out


def _curve_rows(rid_list=("Q45A", "Q45T")):
    """Every measured (boost, coverage) -> accuracy row on disk."""
    rows = []
    for rid in rid_list:
        for r in ((_raw(rid) or {}).get("rows") or []):
            if r.get("acc") is not None:
                rows.append(r)
    return rows


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q45A", ("ge", 0.90),
           "Coverage is free (Q34D), so the question is not single-read "
           "accuracy but where de-novo CONSENSUS gets to. Sweep coverage 1 to "
           "30 at the derived s_b and at Q44's corrected s_b, draw- and "
           "pool-averaged, with no reference-coordinate voting.",
           "the metric is the consensus accuracy at coverage 30 at the DERIVED "
           "s_b, gated at 0.90. Prediction: it clears -- the per-read error at "
           "the derived s_b is 0.2345 and most of that is stochastic -- but "
           "the curve PLATEAUS below 1.0 and the plateau, not the gate, is the "
           "result. All four variance components are reported per row.",
           {"accuracy": S13_MARKS["accuracy"], "decoder": S13_MARKS["decoder"],
            "molecule_pool": S13_MARKS["molecule_pool"],
            "s_b": "EXTERNAL-DERIVED (Q38C) and CORRECTED (Q44)",
            "coverage": "SIMULATED (independent molecules, cross-molecule "
                        "spanning offsets -- NOT re-reads of one molecule)"})
    prereg("Q45T", ("none", None),
           "The deep tail of the same curve: coverage 50 and 100, where the "
           "stochastic term is negligible and what is left is the systematic "
           "floor.",
           "measured at two sites rather than four to keep the cost of depth "
           "100 sane; the pool and draw grids stay at the session's full 8x8, "
           "which is where the headline variance requirement lives. Reported "
           "as part of one curve with Q45A and never as a separate headline.",
           {"accuracy": S13_MARKS["accuracy"],
            "n_sites": "2 of part_q34's 8 -- a stated cost reduction"})
    prereg("Q45B", ("none", None),
           "THE PROJECT'S CEILING. Decompose the per-read error into a "
           "STOCHASTIC part that averages out with depth and a SYSTEMATIC part "
           "that does not: k-mer degeneracy, homopolymer miscounts, and the "
           "map draw -- which is per-pore and therefore systematic within one "
           "pore for both routes.",
           "at coverage 30, compare a ONE-PORE arm against an EIGHT-PORE arm "
           "at the same total coverage: the difference is the map-draw "
           "component, because that is the only term the second arm averages "
           "over. Attribute the residual with per-position classification -- "
           "error rate inside homopolymer runs of >= 3 against outside, and "
           "the mean nearest-neighbour level distance at error positions "
           "against correct ones, which needs no degeneracy threshold to be "
           "chosen. Report the systematic FRACTION of the per-read error. This "
           "number has never been measured at the current anchor.",
           {"systematic_split": "MEASURED here",
            "map_draw": "SIMULATED (coh2 map_table draw = one pore's level "
                        "table)",
            "homopolymer_classification": "MEASURED on the target sequence",
            "degeneracy": "MEASURED as a nearest-neighbour level distance, "
                          "threshold-free"})
    prereg("Q45C", ("none", None),
           "The asymptotic consensus accuracy no depth can pass, and the depth "
           "at which the curve comes within 0.01 of it.",
           "fit acc(c) = A - K/c^p on the measured curve, report A with its "
           "fit residual, and report the MEASURED deepest point beside it so "
           "the fit can never be quoted alone. The crossing depth is read off "
           "the measured points, interpolated, not extrapolated.",
           {"asymptote": "FITTED (three-parameter, residual reported)",
            "deepest_measured_point": "MEASURED"})
    prereg("Q45D", ("none", None),
           "Does the systematic floor differ across map draws? If some pores "
           "have a much lower floor than others, that is a fabrication lottery "
           "on the CEILING rather than on single-read accuracy, and it must be "
           "priced as one.",
           "report the per-draw accuracy at the deepest measured coverage, its "
           "spread, the best and worst draw, and the fraction of draws whose "
           "own plateau clears 0.90 and 0.99. A ceiling lottery is worse than "
           "a single-read lottery because coverage cannot buy out of it.",
           {"per_draw_spread": "MEASURED (8 draws)"})
    prereg("Q45E", ("ge", 0.01),
           "MULTI-PORE AVERAGING. Reading one region through TWO different "
           "pores averages over the level-map draw, which re-reads through one "
           "pore cannot. If that works it converts the systematic map "
           "component into a stochastic one and a second pore becomes the "
           "highest-leverage purchase in the BOM.",
           "sweep 1, 2, 3 and 5 pores at FIXED TOTAL COVERAGE 20, so the "
           "comparison is not confounded with more reads. The metric is the "
           "paired gain of 5 pores over 1 pore at that fixed total, gated at "
           "+0.01. Prediction: it gains, because Q45B's map component is "
           "real; the gain should be close to that component and no larger.",
           {"multi_pore": "SIMULATED (one level-map draw per pore)",
            "total_coverage": "held FIXED across arms -- the whole point"})


# ---------------------------------------------------------------------------
def _sweep(rid, coverages, sites, label):
    guard = assert_matches_anchor()
    ancs = anchors()
    table, raw_by = [], {}
    for b, prov in sorted(ancs.items()):
        for c in coverages:
            jobs = jobs45(f"{rid}_b{b:g}_c{c}", dict(boost=float(b)), arm=ARM,
                          c=int(c), pools=POOLS, draws=DRAWS, sites=sites,
                          n_pores=1, classify=(int(c) == max(coverages)))
            rows = run45(jobs, f"{label} b={b:g} c={c}")
            a = agg45(rows) or {}
            table.append({"boost": float(b), "s_b": s_b_of(float(b)),
                          "provenance": prov, "coverage": int(c), **a,
                          "verdict_vs_090": verdict_vs_gate(
                              a.get("acc", 0.0),
                              max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
            raw_by[(b, c)] = rows
            checkpoint(f"{rid}_b{b:g}_c{c}", {"n": len(rows),
                                              "acc": a.get("acc")})
            log(f"      [{label}] boost {b:g} c={c} -> "
                f"{a.get('acc', float('nan')):.4f} "
                f"(single-read {a.get('single_read_acc', float('nan')):.4f}, "
                f"ctrl {a.get('ctrl', float('nan')):.4f})")
    return guard, ancs, table, raw_by


def q45a():
    """The consensus curve, coverage 1 to 30."""
    t0 = time.time()
    guard, ancs, table, _raw_by = _sweep("Q45A", COVERAGES, SITES, "Q45A")
    b_der = min(ancs)
    deep = [r for r in table
            if abs(r["boost"] - b_der) < 1e-4 and r["coverage"] == max(COVERAGES)]
    m = deep[0] if deep else {}
    detail = {
        "pore_builder_guard": guard, "arm": ARM,
        "no_reference_voting": "de-novo soft consensus only. The "
                               "reference-coordinate route leaks +0.063 "
                               "(Q34) and is reported separately in Q46C.",
        "anchors": {f"{b:g}": p for b, p in sorted(ancs.items())},
        "coverages": list(COVERAGES),
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "rows": table,
        "single_read_at_each_anchor": {
            f"{b:g}": next((r.get("single_read_acc") for r in table
                            if abs(r["boost"] - b) < 1e-4 and r["coverage"] == 1),
                           None) for b in sorted(ancs)},
        "gain_from_coverage_1_to_30": {
            f"{b:g}": (
                (next((r["acc"] for r in table if abs(r["boost"] - b) < 1e-4
                       and r["coverage"] == max(COVERAGES)), None) or 0.0)
                - (next((r["acc"] for r in table if abs(r["boost"] - b) < 1e-4
                         and r["coverage"] == 1), None) or 0.0))
            for b in sorted(ancs)},
    }
    detail["reading"] = "; ".join(
        f"boost {r['boost']:g} c={r['coverage']} -> {r['acc']:.4f} +- "
        f"{r.get('sem_over_draws', 0.0):.4f} [{r['verdict_vs_090']}, "
        f"{r.get('n_draws_clearing_090', 0)}/{r.get('n_draws', 0)} draws]"
        for r in table)
    record("Q45A", "Q45", m.get("acc"), m.get("ctrl"), detail, rows=table,
           note=detail["reading"], sd_pool=m.get("sd_over_pools"),
           sd_draw=m.get("sd_over_draws"), n_pools=len(POOLS),
           t_wall=time.time() - t0)
    return detail


def q45t():
    """The deep tail: coverage 50 and 100."""
    t0 = time.time()
    guard, ancs, table, _rb = _sweep("Q45T", COVERAGES_TAIL, SITES_TAIL, "Q45T")
    b_der = min(ancs)
    deep = [r for r in table if abs(r["boost"] - b_der) < 1e-4
            and r["coverage"] == max(COVERAGES_TAIL)]
    m = deep[0] if deep else {}
    detail = {
        "pore_builder_guard": guard, "arm": ARM,
        "anchors": {f"{b:g}": p for b, p in sorted(ancs.items())},
        "coverages": list(COVERAGES_TAIL),
        "n_pools": len(POOLS), "n_draws": len(DRAWS),
        "n_sites": len(SITES_TAIL),
        "site_reduction": f"{len(SITES_TAIL)} sites rather than {len(SITES)}, "
                          f"stated as a cost reduction. Pools and draws stay "
                          f"at 8x8.",
        "rows": table,
    }
    detail["reading"] = "; ".join(
        f"boost {r['boost']:g} c={r['coverage']} -> {r['acc']:.4f} +- "
        f"{r.get('sem_over_draws', 0.0):.4f} [{r['verdict_vs_090']}]"
        for r in table)
    record("Q45T", "Q45", m.get("acc"), m.get("ctrl"), detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           sd_pool=m.get("sd_over_pools"), sd_draw=m.get("sd_over_draws"),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q45b():
    """The stochastic / systematic split, and what the systematic part is."""
    t0 = time.time()
    guard = assert_matches_anchor()
    ancs = anchors()
    b_der = min(ancs)
    out_rows, arms = [], {}
    for n_p in (1, len(DRAWS)):
        jobs = jobs45(f"Q45B_np{n_p}", dict(boost=float(b_der)), arm=ARM,
                      c=C_DECOMP, pools=POOLS, draws=DRAWS, sites=SITES,
                      n_pores=n_p, classify=True, n_draws_total=len(DRAWS))
        rows = run45(jobs, f"Q45B n_pores={n_p}")
        arms[n_p] = rows
        a = agg45(rows) or {}
        out_rows.append({"n_pores": n_p, "coverage": C_DECOMP, **a})
        checkpoint(f"Q45B_np{n_p}", {"n": len(rows), "acc": a.get("acc")})

    one, many = arms[1], arms[len(DRAWS)]
    a1 = agg45(one) or {}
    am = agg45(many) or {}
    pr = paired(one, many) or {}
    e_read = 1.0 - float(a1.get("single_read_acc") or np.nan)
    e_one = 1.0 - float(a1.get("acc") or np.nan)
    e_many = 1.0 - float(am.get("acc") or np.nan)
    map_comp = float(e_one - e_many)
    detail = {
        "pore_builder_guard": guard, "arm": ARM, "coverage": C_DECOMP,
        "boost": float(b_der), "s_b": s_b_of(float(b_der)),
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "the_argument": [
            "At depth 30 the stochastic term is already suppressed ~30x, so "
            "what is left in the ONE-PORE arm is systematic WITHIN that pore.",
            "The EIGHT-PORE arm reads the same region at the same total "
            "coverage through eight level-map draws, which is the only term it "
            "averages over. Its residual error is therefore the systematic "
            "part that is NOT the map: k-mer degeneracy that survives "
            "averaging, homopolymer miscounts, and the decoder's own floor.",
            "The difference between the two is the MAP component -- "
            "systematic for one pore, stochastic across pores. That is the "
            "quantity Q45E prices as a second pore.",
        ],
        "rows": out_rows,
        "per_read_error_at_this_anchor": e_read,
        "consensus_error_one_pore_at_c30": e_one,
        "consensus_error_eight_pores_at_c30": e_many,
        "map_draw_component": map_comp,
        "paired_gain_8_pores_vs_1": pr,
        "systematic_fraction_of_the_per_read_error": (
            None if not np.isfinite(e_read) or e_read <= 0
            else float(e_one / e_read)),
        "systematic_fraction_excluding_the_map": (
            None if not np.isfinite(e_read) or e_read <= 0
            else float(e_many / e_read)),
        "stochastic_fraction": (
            None if not np.isfinite(e_read) or e_read <= 0
            else float(1.0 - e_one / e_read)),
        "what_the_systematic_part_is_made_of": {
            "one_pore": {
                "error_rate_in_homopolymer_runs_ge_3": a1.get("err_rate_hp3"),
                "error_rate_outside_them": a1.get("err_rate_nonhp3"),
                "homopolymer_enrichment": (
                    None if not (a1.get("err_rate_hp3")
                                 and a1.get("err_rate_nonhp3"))
                    else float(a1["err_rate_hp3"]
                               / max(a1["err_rate_nonhp3"], 1e-12))),
                "mean_nn_level_distance_at_error_positions":
                    a1.get("nn_mean_at_err"),
                "mean_nn_level_distance_at_correct_positions":
                    a1.get("nn_mean_at_ok"),
                "degeneracy_signal": (
                    None if not (a1.get("nn_mean_at_err")
                                 and a1.get("nn_mean_at_ok"))
                    else float(a1["nn_mean_at_ok"]
                               / max(a1["nn_mean_at_err"], 1e-12))),
                "counts": a1.get("counts"),
            },
            "eight_pores": {
                "error_rate_in_homopolymer_runs_ge_3": am.get("err_rate_hp3"),
                "error_rate_outside_them": am.get("err_rate_nonhp3"),
                "mean_nn_level_distance_at_error_positions":
                    am.get("nn_mean_at_err"),
                "mean_nn_level_distance_at_correct_positions":
                    am.get("nn_mean_at_ok"),
                "counts": am.get("counts"),
            },
            "how_to_read_the_degeneracy_signal": "a ratio above 1 means error "
                                                 "positions sit at k-mers with "
                                                 "CLOSER level neighbours than "
                                                 "correct positions do, i.e. "
                                                 "degeneracy is implicated. No "
                                                 "threshold is chosen "
                                                 "anywhere.",
            "the_nn_caveat": "the nearest-neighbour distance is computed on the "
                             "FIRST draw of each cell's pore set, so for the "
                             "eight-pore arm it describes only one of the "
                             "eight tables. It is a diagnostic there, not a "
                             "measurement.",
        },
        "why_this_is_the_ceiling": "no amount of depth removes the one-pore "
                                   "systematic term, and no amount of depth "
                                   "through ONE pore removes the map "
                                   "component. Q45C reads the asymptote off "
                                   "the curve; this item says what it is made "
                                   "of.",
    }
    sf = detail["systematic_fraction_of_the_per_read_error"]
    detail["reading"] = (
        f"At the derived s_b the per-read error is {e_read:.4f}. At coverage "
        f"{C_DECOMP} through ONE pore the consensus error is {e_one:.4f}, so "
        f"{(sf or 0.0):.1%} of the per-read error is systematic within a pore "
        f"and {1.0 - (sf or 0.0):.1%} averages out. Spreading the same total "
        f"coverage over {len(DRAWS)} pores leaves {e_many:.4f}, so the MAP "
        f"DRAW alone accounts for {map_comp:.4f} of error -- "
        f"{(map_comp / max(e_one, 1e-12)):.0%} of the one-pore floor and "
        f"{(map_comp / max(e_read, 1e-12)):.1%} of the per-read error. "
        f"Homopolymer runs of >= 3 carry an error rate of "
        f"{a1.get('err_rate_hp3')} against {a1.get('err_rate_nonhp3')} "
        f"outside them; error positions sit at k-mers whose nearest level "
        f"neighbour is {a1.get('nn_mean_at_err')} away against "
        f"{a1.get('nn_mean_at_ok')} at correct positions.")
    record("Q45B", "Q45", sf, None, detail, rows=out_rows,
           no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q45c():
    """The asymptote, and the depth that gets within 0.01 of it."""
    t0 = time.time()
    rows = _curve_rows()
    by_boost = {}
    for r in rows:
        by_boost.setdefault(round(float(r["boost"]), 4), []).append(r)
    out = []
    for b, rs in sorted(by_boost.items()):
        pts = sorted({int(r["coverage"]): float(r["acc"]) for r in rs}.items())
        if len(pts) < 4:
            out.append({"boost": b, "n_points": len(pts),
                        "verdict": "too few coverage points to fit"})
            continue
        c = np.array([p[0] for p in pts], dtype=float)
        a = np.array([p[1] for p in pts], dtype=float)
        # acc(c) = A - K c^-p, fitted by a grid on p and least squares on (A,K)
        best = None
        for p in np.linspace(0.2, 2.0, 91):
            X = np.column_stack([np.ones_like(c), -c ** (-p)])
            coef, *_ = np.linalg.lstsq(X, a, rcond=None)
            res = float(np.sqrt(np.mean((X @ coef - a) ** 2)))
            if best is None or res < best[0]:
                best = (res, float(p), float(coef[0]), float(coef[1]))
        res, p, A, K = best
        A = float(min(A, 1.0))
        # the depth that comes within 0.01 of the FITTED asymptote, read off the
        # measured points by interpolation and never extrapolated
        need = A - 0.01
        d_meas = None
        for i in range(len(c) - 1):
            if (a[i] < need <= a[i + 1]) or (a[i] >= need and i == 0):
                if a[i] >= need:
                    d_meas = float(c[i])
                else:
                    d_meas = float(np.interp(need, [a[i], a[i + 1]],
                                             [c[i], c[i + 1]]))
                break
        out.append({
            "boost": b, "s_b": s_b_of(b), "n_points": len(pts),
            "coverages": [int(x) for x in c],
            "accuracies": [float(x) for x in a],
            "fitted_asymptote": A, "fit_exponent_p": p, "fit_K": K,
            "fit_rms_residual": res,
            "deepest_measured_coverage": int(c[-1]),
            "deepest_measured_accuracy": float(a[-1]),
            "gap_from_deepest_measured_to_fitted_asymptote": float(A - a[-1]),
            "depth_within_0.01_of_the_asymptote": d_meas,
            "asymptotic_error_floor": float(1.0 - A),
            "clears_090_asymptotically": bool(A >= 0.90),
            "clears_099_asymptotically": bool(A >= 0.99),
        })
    b45 = _raw("Q45B") or {}
    detail = {
        "method": "acc(c) = A - K c^-p, p on a grid and (A, K) by least "
                  "squares. The FITTED asymptote is reported with its residual "
                  "and always beside the DEEPEST MEASURED point, because a "
                  "three-parameter fit extrapolated past its data is exactly "
                  "the kind of number this session has learned to distrust.",
        "rows": out,
        "cross_check_against_Q45B": {
            "systematic_fraction_from_the_ablation":
                b45.get("systematic_fraction_of_the_per_read_error"),
            "one_pore_consensus_error_at_c30":
                b45.get("consensus_error_one_pore_at_c30"),
            "note": "Q45B's one-pore error at coverage 30 and this item's "
                    "fitted error floor are two independent estimates of the "
                    "same ceiling. If they disagree by much, the fit is the "
                    "one to distrust.",
        },
    }
    der = min(by_boost) if by_boost else None
    row = next((r for r in out if der is not None
                and abs(r["boost"] - der) < 1e-4 and "fitted_asymptote" in r),
               None)
    detail["reading"] = ("; ".join(
        f"boost {r['boost']:g}: asymptote {r['fitted_asymptote']:.4f} "
        f"(error floor {r['asymptotic_error_floor']:.4f}, p={r['fit_exponent_p']:.2f}, "
        f"residual {r['fit_rms_residual']:.4f}); deepest measured "
        f"c={r['deepest_measured_coverage']} -> "
        f"{r['deepest_measured_accuracy']:.4f}; within 0.01 of the asymptote "
        f"at depth {r['depth_within_0.01_of_the_asymptote']}"
        for r in out if "fitted_asymptote" in r)
        or "no coverage curve on disk yet -- Q45A/Q45T have not run")
    record("Q45C", "Q45", (row or {}).get("fitted_asymptote"), None, detail,
           rows=out, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q45d():
    """Is the CEILING a lottery? Per-draw floors at the deepest coverage."""
    t0 = time.time()
    rows = _curve_rows()
    b45 = _raw("Q45B") or {}
    out = []
    by_boost = {}
    for r in rows:
        by_boost.setdefault(round(float(r["boost"]), 4), []).append(r)
    for b, rs in sorted(by_boost.items()):
        deepest = max(rs, key=lambda r: int(r["coverage"]))
        per = [float(x) for x in (deepest.get("per_draw_acc") or [])]
        if not per:
            continue
        pa = np.array(per)
        out.append({
            "boost": b, "s_b": s_b_of(b), "coverage": int(deepest["coverage"]),
            "n_draws": int(pa.size),
            "mean": float(pa.mean()), "sd_over_draws": float(pa.std(ddof=1))
            if pa.size > 1 else 0.0,
            "best_draw_acc": float(pa.max()), "worst_draw_acc": float(pa.min()),
            "spread_best_minus_worst": float(pa.max() - pa.min()),
            "frac_draws_clearing_090": float((pa >= 0.90).mean()),
            "frac_draws_clearing_095": float((pa >= 0.95).mean()),
            "frac_draws_clearing_099": float((pa >= 0.99).mean()),
            "per_draw_acc": per,
            "error_floor_best_draw": float(1.0 - pa.max()),
            "error_floor_worst_draw": float(1.0 - pa.min()),
            "worst_over_best_error_ratio": float((1.0 - pa.min())
                                                 / max(1.0 - pa.max(), 1e-12)),
        })
    detail = {
        "the_question": "a spread in single-read accuracy across map draws is "
                        "a lottery a buyer can average away with coverage. A "
                        "spread in the CEILING is not: no depth buys out of "
                        "it, so it has to be priced as a per-device property.",
        "rows": out,
        "map_component_from_Q45B": b45.get("map_draw_component"),
        "how_to_price_it": "if the worst draw's floor is materially worse than "
                           "the best draw's, then a fabricated device's "
                           "achievable accuracy is drawn from this "
                           "distribution at fabrication time and is fixed "
                           "thereafter -- unless Q45E's multi-pore averaging "
                           "works, which converts exactly this lottery into a "
                           "purchasable average.",
        "caveat": "eight draws is a small sample for a tail statement. The "
                  "fraction clearing a gate is reported as k/8, not as a "
                  "probability with a confidence interval it cannot support.",
    }
    detail["reading"] = ("; ".join(
        f"boost {r['boost']:g} at c={r['coverage']}: per-draw floor spans "
        f"{r['worst_draw_acc']:.4f} to {r['best_draw_acc']:.4f} "
        f"(sd {r['sd_over_draws']:.4f}), worst/best error ratio "
        f"{r['worst_over_best_error_ratio']:.2f}, "
        f"{r['frac_draws_clearing_090']:.0%} of draws clear 0.90 and "
        f"{r['frac_draws_clearing_099']:.0%} clear 0.99" for r in out)
        or "no per-draw rows on disk yet -- Q45A/Q45T have not run")
    metric = (max((r["spread_best_minus_worst"] for r in out), default=None))
    record("Q45D", "Q45", metric, None, detail, rows=out,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q45e():
    """Multi-pore averaging at FIXED total coverage."""
    t0 = time.time()
    guard = assert_matches_anchor()
    ancs = anchors()
    b_der = min(ancs)
    arms, table = {}, []
    for n_p in MULTI_PORE:
        jobs = jobs45(f"Q45E_np{n_p}", dict(boost=float(b_der)), arm=ARM,
                      c=C_MULTI, pools=POOLS, draws=DRAWS, sites=SITES,
                      n_pores=n_p, classify=False, n_draws_total=len(DRAWS))
        rows = run45(jobs, f"Q45E n_pores={n_p}")
        arms[n_p] = rows
        a = agg45(rows) or {}
        table.append({"n_pores": n_p, "total_coverage": C_MULTI,
                      "reads_per_pore": C_MULTI / n_p, **a})
        checkpoint(f"Q45E_np{n_p}", {"n": len(rows), "acc": a.get("acc")})
        log(f"      [Q45E] {n_p} pore(s) -> {a.get('acc', float('nan')):.4f}")
    base = arms[1]
    for r, n_p in zip(table, MULTI_PORE):
        p = paired(base, arms[n_p])
        r["paired_gain_vs_1_pore"] = None if p is None else p["mean"]
        r["paired_sem"] = None if p is None else p["sem_over_draws"]
        r["frac_cells_improved"] = None if p is None else p["frac_cells_positive"]
    top = paired(base, arms[max(MULTI_PORE)]) or {}
    b45 = _raw("Q45B") or {}
    map_comp = b45.get("map_draw_component")
    detail = {
        "pore_builder_guard": guard, "arm": ARM,
        "total_coverage_held_fixed_at": C_MULTI,
        "pore_counts": list(MULTI_PORE),
        "boost": float(b_der), "s_b": s_b_of(float(b_der)),
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "what_a_pore_is_here": "one level-map draw. This project's model of "
                               "per-pore idiosyncrasy IS the map draw, so "
                               "n pores = n draws sharing the total coverage. "
                               "It does NOT model a second pore's different "
                               "geometry, noise or blockade -- only its "
                               "different k-mer table, which is the term the "
                               "averaging argument is about.",
        "rows": table,
        "paired_gain_5_vs_1": top,
        "map_component_from_Q45B": map_comp,
        "gain_vs_map_component": (
            None if not (map_comp and top.get("mean"))
            else float(top["mean"] / max(float(map_comp), 1e-12))),
        "prediction_check": "the gain should be close to Q45B's map component "
                            "and no larger. A gain LARGER than that component "
                            "would mean the arms differ in something else too, "
                            "and this row would be an artefact rather than a "
                            "result.",
        "bom_consequence": "if this gains, a second pore buys down a term that "
                           "coverage cannot touch, and it is the first "
                           "hardware purchase that does something re-reads "
                           "cannot. Q48D ranks it.",
    }
    detail["reading"] = ("; ".join(
        f"{r['n_pores']} pore(s) ({r['reads_per_pore']:.1f} reads each) -> "
        f"{r['acc']:.4f} +- {r.get('sem_over_draws', 0.0):.4f}, paired gain "
        f"{'-' if r['paired_gain_vs_1_pore'] is None else format(r['paired_gain_vs_1_pore'], '+.4f')}"
        for r in table)
        + (f". The map component Q45B measured is {map_comp}."
           if map_comp is not None else ""))
    # no artefact check: a NEGATIVE gain here is a legitimate result -- it
    # would mean the map draw is not averageable -- not an artefact.
    record("Q45E", "Q45", top.get("mean"), 0.0, detail, rows=table,
           no_artefact_check=True, note=detail["reading"], n_pools=len(POOLS),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q45A", what="de-novo consensus vs coverage 1..30 at two s_b",
             fn=q45a, register=register, max_reads=30, est_s=14400,
             gates=["Q45A"]),
        dict(id="Q45B", what="the systematic / stochastic split -- the "
                             "project's ceiling",
             fn=q45b, register=register, max_reads=30, est_s=7200,
             gates=["Q45B"]),
        dict(id="Q45E", what="multi-pore averaging over the map draw at fixed "
                             "total coverage",
             fn=q45e, register=register, max_reads=20, est_s=7200,
             gates=["Q45E"]),
        dict(id="Q45T", what="the deep tail: coverage 50 and 100",
             fn=q45t, register=register, max_reads=100, est_s=14400,
             gates=["Q45T"]),
        dict(id="Q45C", what="the asymptote no depth can pass, and the depth "
                             "that reaches it",
             fn=q45c, register=register, max_reads=0, est_s=120,
             gates=["Q45C"], needs=["Q45A"]),
        dict(id="Q45D", what="does the CEILING differ across map draws -- a "
                             "lottery coverage cannot buy out of",
             fn=q45d, register=register, max_reads=0, est_s=120,
             gates=["Q45D"], needs=["Q45A"]),
    ]
