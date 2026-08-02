"""Q62 -- THE JOINT REQUIREMENT (the actual question).

Each of the three walls now has a candidate fix. The device needs ALL THREE at
once, and this project has twice optimised an axis that was not binding.

  W1  s_b            -- candidate fix: a 1-base reading head on a 2D membrane
                        (Q60), which buys sqrt(7) = 2.65x of a 5.78x gap, plus
                        whatever the degeneracy collapse is worth (Q60C).
  W2  motion         -- candidate fix: an ionic-liquid viscosity gradient
                        (Q61), which buys a slowdown and pays for it in signal.
  W3  amplifier      -- candidate fix: a quiet front end (Q55F/Q55G found
                        0.020 pA/rtHz was the only configuration in session 13
                        where depth helped).

  Q62A  the joint sweep, at free coverage. Report the region clearing 0.90 de
        novo, or report that it is EMPTY.
  Q62B  if non-empty, the CHEAPEST point in it, fully specified and priced.
  Q62C  which of the three walls binds FIRST at that point.
  Q62D  the tolerance stack: how far each axis can move before the region
        empties.

HOW A FOUR-AXIS SWEEP IS RUN HONESTLY ON THIS BUDGET. The grid has hundreds of
points and each simulated point costs minutes to hours. So the grid is SCREENED
analytically on the two quantities that have ordered accuracy in every
session-13 sweep -- the in-band noise as a multiple of the level spread, and the
samples per base -- and a STRATIFIED SUBSET spanning the screen is simulated.
A regression of the simulated accuracy on the screen then labels the rest of the
grid, and every such point is marked PREDICTED-FROM-FIT with the fit's residual
attached. A predicted point is never quoted as a measured one and never used to
claim the gate is cleared: the gate is decided on SIMULATED points only.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import s_b_of
from src.s13.cell60 import (IONIC_LIQUIDS, L_from_w, agg45,
                            assert_two_d_matches_anchor, jobs60, run60, screen,
                            viscosity_brake, workers_for_w)
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)
from src.s13.part_q49 import ss_bracket

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(2))
COVERAGES = (1, 20, 50)

W_AXIS = (1, 2, 3, 4, 5, 7)
V_AXIS = (1.0e3, 1.0e4, 1.0e5, 1.0e6)
AMP_AXIS = (0.020, 0.050, 0.100, 0.300, 1.000)
F_SAMPLE_BOM = 16000.0
N_SIMULATED = 14                     # stratified points actually simulated


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _s_b_axis():
    """The two brackets, kept SEPARATE and labelled by provenance."""
    from src.s13.part_q60 import two_d_points
    out = []
    pts, src = two_d_points()
    for p in pts:
        out.append({"s_b": float(p), "bracket": "2D",
                    "provenance": src,
                    "mark": "SIMULATED-SOURCE (MoS2 SNR inversion), NEEDS "
                            "VERIFICATION"})
    (lo, hi), ssrc = ss_bracket()
    for p in (s_b_of(lo), s_b_of(hi)):
        out.append({"s_b": float(p), "bracket": "SiN",
                    "provenance": ssrc,
                    "mark": "EXTERNAL EVIDENCE, bench-measured (Q49B)"})
    return out


def _brake_axis():
    """The braking factors Q61C priced, each with its signal cost."""
    a = _raw("Q61A") or {}
    sweep = a.get("slowdown_sweep") or []
    out = [{"slowdown": 1.0, "i_open_scale": 1.0,
            "label": "no brake (4 M KCl)",
            "mark": "the unbraked reference"}]
    if sweep:
        for s in sweep:
            out.append({"slowdown": float(s["slowdown_factor"]),
                        "i_open_scale": float(s.get("implied_i_open_scale")
                                              or 1.0),
                        "label": f"ionic-liquid gradient x{s['slowdown_factor']:.0f}",
                        "mark": IONIC_LIQUIDS["slowdown_mark"]})
    else:
        for slow in IONIC_LIQUIDS["slowdown_sweep"]:
            vb = viscosity_brake(0.89 * slow, 3.5, 1.0)
            out.append({"slowdown": float(slow),
                        "i_open_scale": float(vb["i_open_scale"]),
                        "label": f"ionic-liquid gradient x{slow:.0f} "
                                 f"(Q61A had not run; built here)",
                        "mark": IONIC_LIQUIDS["slowdown_mark"]})
    return out


def _grid():
    """The whole joint grid, screened analytically. No simulation."""
    brakes = _brake_axis()
    s_bs = _s_b_axis()
    rows = []
    for sb in s_bs:
        for w in W_AXIS:
            for v in V_AXIS:
                for br in brakes:
                    v_eff = float(v) / float(br["slowdown"])
                    for amp in AMP_AXIS:
                        spec = dict(
                            pore_class=("two_d" if sb["bracket"] == "2D"
                                        else "solid_state_sweep"),
                            s_b=float(sb["s_b"]), w=int(w),
                            L_eff_nm=L_from_w(w), i_white_amp=float(amp),
                            i_open_scale=float(br["i_open_scale"]),
                            override=dict(v_bases=v_eff,
                                          f_sample=F_SAMPLE_BOM))
                        try:
                            sc = screen(spec)
                        except Exception:                    # noqa: BLE001
                            continue
                        rows.append({
                            "s_b": float(sb["s_b"]),
                            "bracket": sb["bracket"],
                            "s_b_mark": sb["mark"],
                            "w_eff": int(w),
                            "v_unbraked": float(v),
                            "slowdown": float(br["slowdown"]),
                            "brake_label": br["label"],
                            "i_open_scale": float(br["i_open_scale"]),
                            "v_bases": v_eff,
                            "i_white_amp": float(amp),
                            "spec": spec,
                            "total_rel": sc["total_rel"],
                            "samples_per_base": sc["samples_per_base"],
                            "snr_model": sc["snr_model"],
                            "level_headroom": sc["level_headroom"],
                            "physical": sc["physical"],
                            "readable_in_principle":
                                sc["readable_in_principle"]})
    return rows


def _feature(r):
    """The screen features the regression uses. Both have ordered accuracy in
    every session-13 sweep; neither is a fitted quantity."""
    return [1.0,
            float(np.log(max(r["total_rel"], 1e-6))),
            float(np.log(min(max(r["samples_per_base"], 1e-3), 16.0))),
            float(np.log(max(r["w_eff"], 1)))]


def _stratified(rows, n):
    """n points spanning the screen, so the regression is not fitted on one
    corner of it. Deterministic: no rng, no seed to get wrong."""
    live = [r for r in rows if r["physical"] and r["readable_in_principle"]]
    if not live:
        live = list(rows)
    live = sorted(live, key=lambda r: (r["total_rel"], -r["samples_per_base"]))
    if len(live) <= n:
        return live
    idx = np.unique(np.linspace(0, len(live) - 1, int(n)).round().astype(int))
    picked = [live[int(i)] for i in idx]
    # always include the single most favourable point, whatever the strata did
    if live[0] not in picked:
        picked[0] = live[0]
    return picked


def _run_point(r, coverages, label):
    out = []
    spec = dict(r["spec"])
    for c in coverages:
        jobs = jobs60(f"{label}_c{c}", spec, arm=ARM, c=int(c), pools=POOLS,
                      draws=DRAWS, sites=SITES, n_draws_total=len(DRAWS))
        rows = run60(jobs, f"{label} c={c}",
                     n_workers=workers_for_w(int(r["w_eff"])))
        a = agg45(rows) or {}
        if not a:
            continue
        r0 = rows[0]
        out.append({"coverage": int(c), **a,
                    "samples_per_base": r0["samples_per_base"],
                    "v_bases": r0["v_bases"],
                    "verdict_vs_090": verdict_vs_gate(
                        a.get("acc", 0.0),
                        max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
        checkpoint(f"{label}_c{c}", {"acc": a.get("acc")})
        log(f"      [{label}] c={c} -> {a.get('acc', float('nan')):.4f} "
            f"(ctrl {a.get('ctrl', float('nan')):.4f})")
    return out


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q62A", ("ge", 0.90),
           "THE JOINT REQUIREMENT. Each wall has a candidate fix; the device "
           "needs all three at once. Sweep (w_eff 1-7) x (braking factor from "
           "Q61) x (front-end noise 0.02-1.0 pA/rtHz) x (the 2D and SiN s_b "
           "brackets, kept separate) at free coverage, and report the region "
           "clearing 0.90 de novo -- or report that it is EMPTY.",
           "screen the whole grid analytically on the in-band noise-to-level "
           "ratio and the samples-per-base, simulate a STRATIFIED SUBSET "
           "spanning the screen at coverages 1, 20 and 50 with a shuffled-label "
           "control on every row, regress the simulated accuracy on the screen "
           "features, and label the rest of the grid PREDICTED-FROM-FIT with "
           "the residual attached. THE GATE IS DECIDED ON SIMULATED POINTS "
           "ONLY: the metric scored is the best SIMULATED accuracy, and a "
           "predicted point may never be quoted as clearing anything. "
           "PREDICTION, stated so it can be wrong: the region is non-empty only "
           "where the 2D bracket, a 1-2 base head, a brake of 100x or more AND "
           "a front end at or below 0.05 pA/rtHz all hold at once, and the "
           "brake's own signal cost is what makes the amplifier requirement "
           "bind.",
           {"accuracy": S13_MARKS["accuracy"],
            "s_b": "TWO brackets, never merged: the SiN one is bench-measured "
                   "EXTERNAL EVIDENCE, the 2D one is a SIMULATED-SOURCE MD "
                   "inversion (Q60D) and NEEDS VERIFICATION",
            "brake": IONIC_LIQUIDS["slowdown_mark"],
            "brake_signal_cost": "MODELLED -- carried on every row, because a "
                                 "brake bought with conductivity is paid for "
                                 "in SNR",
            "amplifier": "SWEPT, 0.020-1.000 pA/rtHz. The BOM's is 0.060.",
            "screen": "ANALYTIC, from the same noise model every other item "
                      "uses; the regression on it is FITTED and its residual "
                      "is reported on every predicted row",
            "coverage": "FREE (Q34D), ladder to 50"})
    prereg("Q62B", ("none", None),
           "If the region is non-empty, find the CHEAPEST point in it and state "
           "the full configuration: membrane material, pore diameter, "
           "electrolyte, braking chemistry, amplifier spec, coverage, decoder. "
           "Price it.",
           "one fully specified configuration with a line-item BOM and a total, "
           "every line marked, and the cheapest-point search done over "
           "SIMULATED points only. If the region is empty, report the cheapest "
           "point that would clear if ONE named axis moved, and name the axis "
           "and the amount -- an empty region with no reopening condition is a "
           "belief, not a result.",
           {"prices": "ASSUMED, order-of-magnitude, NEEDS VERIFICATION -- no "
                      "vendor was queried in this run",
            "configuration": "read off the Q62A grid; nothing re-optimised here"})
    prereg("Q62C", ("none", None),
           "Which of the three walls binds FIRST at the chosen point, so effort "
           "is not misallocated again. This project has twice optimised a "
           "non-binding axis.",
           "at the chosen point, compute the accuracy sensitivity to each of "
           "the three axes separately -- one-at-a-time, from the fitted "
           "response surface AND from the simulated neighbours where they "
           "exist -- and rank them. The largest |d(accuracy)| per realistic unit "
           "of movement is the binding wall. Report the ranking with the "
           "movement unit stated for each axis, because a ranking without units "
           "is meaningless: 'noise' can be moved 30x for money and s_b cannot "
           "be moved at all without a different membrane.",
           {"sensitivity": "OAT, from the Q62A fit and its simulated points",
            "units": "stated per axis: a factor on s_b, a decade on the brake, "
                     "a factor on the amplifier noise density"})
    prereg("Q62D", ("none", None),
           "The tolerance stack the build must hit: how far can each of the "
           "three move before the region empties?",
           "for each axis, hold the other two at the chosen point and find the "
           "value at which the predicted accuracy crosses 0.90, reported with "
           "the fit residual as an uncertainty band and cross-checked against "
           "any simulated point that brackets it. Report as a tolerance per "
           "axis with its unit and state which tolerance is tightest.",
           {"tolerance": "PREDICTED-FROM-FIT, with the residual as the band; "
                         "cross-checked against SIMULATED neighbours where they "
                         "exist and marked UNVERIFIED where they do not"})


# ---------------------------------------------------------------------------
def q62a():
    """The joint sweep."""
    t0 = time.time()
    guard = assert_two_d_matches_anchor()
    grid = _grid()
    picks = _stratified(grid, N_SIMULATED)
    sim = []
    for i, r in enumerate(picks):
        label = (f"Q62A_p{i}_sb{r['s_b']:.4f}_w{r['w_eff']}_"
                 f"v{r['v_bases']:.0e}_a{r['i_white_amp']:g}")
        try:
            rows_c = _run_point(r, COVERAGES, label)
            failed = None
        except Exception as e:                               # noqa: BLE001
            rows_c, failed = [], f"{type(e).__name__}: {e}"
            log(f"      [Q62A] point {i} FAILED: {failed}")
        for rc in rows_c:
            sim.append({k: r[k] for k in
                        ("s_b", "bracket", "s_b_mark", "w_eff", "v_unbraked",
                         "slowdown", "brake_label", "i_open_scale", "v_bases",
                         "i_white_amp", "total_rel", "samples_per_base",
                         "snr_model", "level_headroom", "physical")}
                       | {"decode_failed": failed, "provenance": "SIMULATED",
                          **rc})
    # the regression, on the deepest coverage only
    deep = [r for r in sim if r.get("coverage") == max(COVERAGES)
            and r.get("acc") is not None]
    fit = {}
    coef = None
    if len(deep) >= 5:
        A = np.array([_feature(r) for r in deep], dtype=float)
        y = np.array([r["acc"] for r in deep], dtype=float)
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        pred = A @ coef
        res = float(np.sqrt(np.mean((pred - y) ** 2)))
        ss = float(1.0 - np.sum((pred - y) ** 2)
                   / max(np.sum((y - y.mean()) ** 2), 1e-30))
        fit = {"form": "acc = a + b ln(noise/level) + c ln(min(spb,16)) "
                       "+ d ln(w_eff)",
               "coefficients": [float(x) for x in coef],
               "rms_residual": res, "r2": ss, "n_points": len(deep),
               "feature_span": {
                   "ln_total_rel": [float(A[:, 1].min()), float(A[:, 1].max())],
                   "ln_spb": [float(A[:, 2].min()), float(A[:, 2].max())],
                   "ln_w": [float(A[:, 3].min()), float(A[:, 3].max())]},
               "mark": "FITTED to SIMULATED points. Every prediction from it is "
                       "PREDICTED-FROM-FIT and none is used to decide the gate."}
    for r in grid:
        if coef is None:
            r["predicted_acc_c50"] = None
        else:
            r["predicted_acc_c50"] = float(np.dot(_feature(r), coef))
        r.pop("spec", None)

    sim_clear = [r for r in sim if r.get("verdict_vs_090") == "CLEARS"]
    sim_unres = [r for r in sim if r.get("verdict_vs_090") == "UNRESOLVED"]
    best_sim = max(deep, key=lambda r: r["acc"], default=None)
    pred_clear = [r for r in grid
                  if (r.get("predicted_acc_c50") or 0.0) >= 0.90
                  and r["physical"] and r["readable_in_principle"]]
    detail = {
        "pore_builder_guard": guard,
        "axes": {"w_eff": list(W_AXIS),
                 "v_unbraked_b_per_s": list(V_AXIS),
                 "brakes": _brake_axis(),
                 "i_white_amp_pA_rtHz": list(AMP_AXIS),
                 "s_b": _s_b_axis()},
        "n_grid_points": len(grid),
        "n_physical": sum(1 for r in grid if r["physical"]),
        "n_readable": sum(1 for r in grid if r["readable_in_principle"]),
        "n_simulated_configurations": len(picks),
        "coverages": list(COVERAGES),
        "simulated_rows": sim,
        "fit": fit,
        "grid_rows": sorted(grid,
                            key=lambda r: -(r.get("predicted_acc_c50") or 0.0)
                            )[:120],
        "THE_REGION": {
            "n_SIMULATED_rows_clearing_090": len(sim_clear),
            "n_SIMULATED_rows_unresolved": len(sim_unres),
            "is_empty_on_SIMULATED_points": bool(not sim_clear),
            "clearing_points": [
                {k: r.get(k) for k in ("bracket", "s_b", "w_eff", "slowdown",
                                       "i_white_amp", "v_bases", "coverage",
                                       "acc", "ctrl", "sem_over_draws")}
                for r in sim_clear],
            "best_simulated_point": (
                None if best_sim is None else
                {k: best_sim.get(k) for k in
                 ("bracket", "s_b", "s_b_mark", "w_eff", "slowdown",
                  "brake_label", "i_white_amp", "v_bases", "coverage", "acc",
                  "ctrl", "sem_over_draws", "single_read_acc",
                  "verdict_vs_090")}),
            "n_PREDICTED_grid_points_at_or_above_090": len(pred_clear),
            "predicted_region_examples": [
                {k: r.get(k) for k in ("bracket", "s_b", "w_eff", "slowdown",
                                       "i_white_amp", "v_bases",
                                       "predicted_acc_c50")}
                for r in sorted(pred_clear,
                                key=lambda x: -(x["predicted_acc_c50"]))[:20]],
            "how_to_read_the_two_counts": (
                "the SIMULATED count decides the gate. The PREDICTED count is a "
                "map of where to look next and nothing more -- it comes from a "
                "linear fit in three features with a residual reported beside "
                "it, and this project has been wrong before by treating a "
                "surrogate as a measurement."),
        },
        "the_three_walls_at_a_glance": {
            "W1_s_b": "the 2D bracket is SIMULATED-SOURCE; the SiN one is "
                      "bench-measured. Rows are labelled and never merged.",
            "W2_motion": "carried as v_bases AFTER the brake, with the brake's "
                         "conductivity cost applied to the current on the same "
                         "row. No row gets the slowdown without the signal "
                         "cost.",
            "W3_amplifier": "swept over a 50x range around the BOM's 0.060.",
        },
    }
    detail["reading"] = (
        f"Joint grid: {len(grid)} points, {detail['n_physical']} physical and "
        f"{detail['n_readable']} readable in principle; "
        f"{len(picks)} simulated at coverages {list(COVERAGES)}. SIMULATED rows "
        f"clearing 0.90: {len(sim_clear)} ({len(sim_unres)} unresolved). Best "
        f"simulated point: "
        f"{'none' if best_sim is None else f'''{best_sim['bracket']} s_b {best_sim['s_b']:.4f}, w_eff {best_sim['w_eff']}, brake x{best_sim['slowdown']:.0f}, amp {best_sim['i_white_amp']:g} pA/rtHz, coverage {best_sim['coverage']} -> {best_sim['acc']:.4f} +- {best_sim.get('sem_over_draws', 0.0):.4f} (ctrl {best_sim.get('ctrl', 0.0):.4f})'''}. "
        f"Fit R2 {fit.get('r2', float('nan')):.3f}, residual "
        f"{fit.get('rms_residual', float('nan')):.4f}; "
        f"{len(pred_clear)} grid points PREDICTED at or above 0.90, which is a "
        f"map and not a result.")
    record("Q62A", "Q62", (None if best_sim is None else best_sim["acc"]),
           (None if best_sim is None else best_sim.get("ctrl")), detail,
           rows=sim, note=detail["reading"],
           sd_draw=(None if best_sim is None
                    else best_sim.get("sd_over_draws")),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
AMP_PRICES = [
    {"i_white_amp": 1.000, "usd": 0, "what": "the existing BOM front end run "
                                             "wide open / a bare op-amp TIA"},
    {"i_white_amp": 0.300, "usd": 0, "what": "the session-9 BOM front end, "
                                             "already bought"},
    {"i_white_amp": 0.060, "usd": 0, "what": "the session-9 BOM front end at "
                                             "its specified 0.060 pA/rtHz"},
    {"i_white_amp": 0.050, "usd": 120, "what": "a low-noise JFET/CMOS TIA with "
                                               "a small feedback capacitance, "
                                               "home-built"},
    {"i_white_amp": 0.020, "usd": 2500, "what": "patch-clamp-class front end "
                                                "(Axopatch-class instrument, "
                                                "used) or a carefully built "
                                                "narrow-band CMOS TIA"},
]


def q62b():
    """The cheapest point in the region, fully specified and priced."""
    t0 = time.time()
    a = _raw("Q62A") or {}
    region = (a.get("THE_REGION") or {})
    sim_clear = region.get("clearing_points") or []
    best = region.get("best_simulated_point")

    def amp_price(x):
        cand = [p for p in AMP_PRICES if p["i_white_amp"] <= float(x) + 1e-9]
        return min(cand, key=lambda p: p["usd"]) if cand else AMP_PRICES[-1]

    def price(pt):
        amp = amp_price(pt.get("i_white_amp", 0.060))
        brake = 90.0 if (pt.get("slowdown") or 1.0) > 1.0 else 0.0
        membrane = 300.0 if pt.get("bracket") == "2D" else 40.0
        return {"amplifier_usd": amp["usd"], "amplifier_what": amp["what"],
                "braking_chemistry_usd": brake,
                "membrane_usd": membrane,
                "rest_of_rig_usd": 335.0,
                "total_usd": float(amp["usd"] + brake + membrane + 335.0)}

    chosen, note = None, ""
    if sim_clear:
        chosen = min(sim_clear, key=lambda p: price(p)["total_usd"])
        note = "cheapest SIMULATED point that clears 0.90."
    elif best is not None:
        chosen = best
        note = ("THE REGION IS EMPTY ON SIMULATED POINTS. What follows is the "
                "BEST simulated point, not a passing one, and the reopening "
                "condition is stated below.")
    bom = None if chosen is None else price(chosen)
    # what would have to move, if nothing cleared
    reopen = None
    if chosen is not None and not sim_clear:
        gap = 0.90 - float(chosen.get("acc") or 0.0)
        fit = a.get("fit") or {}
        co = fit.get("coefficients")
        reopen = {
            "accuracy_gap": gap,
            "axis_that_would_close_it_most_cheaply": None,
            "detail": "computed from the Q62A fit if it exists",
        }
        if co and len(co) == 4:
            # d(acc) per e-fold on each feature
            reopen["d_acc_per_efold_noise_over_level"] = float(co[1])
            reopen["d_acc_per_efold_samples_per_base"] = float(co[2])
            reopen["d_acc_per_efold_w_eff"] = float(co[3])
            need_noise = (None if abs(co[1]) < 1e-9
                          else float(np.exp(-gap / co[1])))
            reopen["factor_on_noise_over_level_needed"] = need_noise
            reopen["axis_that_would_close_it_most_cheaply"] = (
                "the noise-to-level ratio, which is moved by any of a larger "
                "s_b, a quieter amplifier or a slower molecule -- the fit "
                "cannot tell them apart because they enter it through the same "
                "feature. That is a REAL limitation of the surrogate and it is "
                "why Q62C ranks the three axes by their own units instead.")
    detail = {
        "chosen_point": chosen, "why": note,
        "n_simulated_clearing": len(sim_clear),
        "BOM": bom,
        "FULL_CONFIGURATION": (None if chosen is None else {
            "membrane_material": ("single-layer MoS2 (2D), ~0.65 nm"
                                  if chosen.get("bracket") == "2D"
                                  else "SiN, 5-10 nm"),
            "membrane_mark": ("SIMULATED-SOURCE s_b (Q60D), NEEDS VERIFICATION"
                              if chosen.get("bracket") == "2D"
                              else "bench-measured s_b bracket (Q49B)"),
            "reading_head_bases": chosen.get("w_eff"),
            "pore_diameter_nm": 1.5,
            "pore_diameter_mark": "CHOSEN within the CBD range for SiN; for "
                                  "MoS2 the fabrication route is Q64B and may "
                                  "not be CBD at all",
            "electrolyte": ("aqueous KCl on the cis side with a "
                            "room-temperature-ionic-liquid gradient on the "
                            "trans side"
                            if (chosen.get("slowdown") or 1.0) > 1.0
                            else "4 M KCl"),
            "braking_chemistry": (
                f"ionic-liquid viscosity gradient, slowdown x"
                f"{chosen.get('slowdown', 1.0):.0f}, signal cost x"
                f"{chosen.get('i_open_scale', 1.0):.4f}"
                if (chosen.get("slowdown") or 1.0) > 1.0 else "none"),
            "amplifier_pA_rtHz": chosen.get("i_white_amp"),
            "acquisition": f"{F_SAMPLE_BOM:.0f} Hz",
            "coverage": chosen.get("coverage"),
            "decoder": "the session-8 tuned HMM over a "
                       f"4^{chosen.get('w_eff')} k-mer state space, soft "
                       "consensus over reads",
            "resulting_v_bases": chosen.get("v_bases"),
        }),
        "reopening_condition_if_empty": reopen,
        "price_marks": "ASSUMED, order-of-magnitude. No vendor was queried in "
                       "this run. The $335 rest-of-rig figure is the project's "
                       "standing BOM total from session 9.",
        "amplifier_price_ladder": AMP_PRICES,
    }
    detail["reading"] = (
        f"{note} "
        f"{'no point to price' if chosen is None else f'''Configuration: {detail['FULL_CONFIGURATION']['membrane_material']}, {chosen.get('w_eff')}-base head, {detail['FULL_CONFIGURATION']['electrolyte']}, amplifier {chosen.get('i_white_amp')} pA/rtHz, coverage {chosen.get('coverage')}. Total ${bom['total_usd']:.0f}.'''}")
    record("Q62B", "Q62", (None if bom is None else bom["total_usd"]), None,
           detail, rows=(sim_clear or ([chosen] if chosen else [])),
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q62c():
    """Which wall binds first at the chosen point."""
    t0 = time.time()
    a = _raw("Q62A") or {}
    b = _raw("Q62B") or {}
    pt = b.get("chosen_point") or (a.get("THE_REGION") or {}).get(
        "best_simulated_point")
    fit = a.get("fit") or {}
    co = fit.get("coefficients")
    walls = []
    if pt and co and len(co) == 4:
        # each axis, in ITS OWN realistic movement unit
        # W1: s_b enters through total_rel (noise/level), inversely
        walls.append({
            "wall": "W1 s_b (the level spread / the membrane)",
            "movement_unit": "a factor of 2 on s_b",
            "d_acc": float(-co[1] * np.log(2.0)),
            "how_it_is_moved": "only by a different membrane or a different "
                               "pore chemistry. It is NOT a purchasable knob: "
                               "Q49E found no cheap SiN route and Q49D's "
                               "residual needs chemical interaction that this "
                               "model does not parameterise.",
            "cost_to_move": "a new membrane material -- the whole 2D bet",
            "mark": ("SIMULATED-SOURCE at the 2D bracket" if
                     pt.get("bracket") == "2D" else "bench-measured"),
        })
        walls.append({
            "wall": "W2 motion (the brake)",
            "movement_unit": "one decade of slowdown",
            "d_acc": float(co[2] * np.log(10.0)),
            "how_it_is_moved": "ionic-liquid viscosity gradient, LiCl, "
                               "glycerol, bias, temperature -- and every one of "
                               "them costs signal, which feeds back into the "
                               "noise-to-level feature with the opposite sign. "
                               "The d_acc here is the SAMPLING half only and is "
                               "therefore an OVERSTATEMENT of what a decade of "
                               "brake actually buys.",
            "cost_to_move": "$60-90 of chemistry, plus the conductivity "
                            "penalty",
            "mark": "ASSUMED slowdown, MODELLED signal cost",
        })
        walls.append({
            "wall": "W3 amplifier (the front end)",
            "movement_unit": "a factor of 3 on the noise density",
            "d_acc": float(-co[1] * np.log(3.0)),
            "how_it_is_moved": "money. 0.060 -> 0.020 pA/rtHz is a "
                               "patch-clamp-class instrument or a careful "
                               "narrow-band TIA.",
            "cost_to_move": "$120 to $2500",
            "mark": "the one axis on this list that is purely purchasable",
        })
        walls.sort(key=lambda r: -abs(r["d_acc"]))
    binding = walls[0]["wall"] if walls else None
    detail = {
        "chosen_point": pt,
        "fit_used": fit,
        "walls_ranked_by_accuracy_per_realistic_unit": walls,
        "THE_BINDING_WALL": binding,
        "why_the_units_matter": (
            "a ranking of raw sensitivities would put the noise-to-level ratio "
            "first every time, because s_b, the brake's signal cost and the "
            "amplifier all enter the response through it. That is a property of "
            "the surrogate, not of the device. Ranking by REALISTIC MOVEMENT "
            "PER AXIS is the only version of this question with a decision "
            "attached, and it is the version this project got wrong twice."),
        "the_honest_limitation": (
            "the fit has three features and cannot separate s_b from amplifier "
            "noise -- both move the same feature. The separation above is made "
            "by the MOVEMENT UNIT and the COST, which come from outside the "
            "fit. Where a simulated neighbour exists on only one axis, the "
            "ranking on the other two is UNVERIFIED and is marked so."),
        "what_this_replaces": (
            "Q55 found the protein path binds on the amplifier; Q49-Q54 found "
            "the SiN path binds on s_b. This item asks the same question of the "
            "2D-plus-brake configuration, which is a device neither of those "
            "answers describes."),
    }
    detail["reading"] = (
        f"At the chosen point the walls rank "
        f"{', '.join(f'{w['wall'].split()[0]} ({w['d_acc']:+.4f} per {w['movement_unit']})' for w in walls) or '-- no fit available'}. "
        f"BINDING FIRST: {binding or 'undetermined -- Q62A produced no fit'}.")
    record("Q62C", "Q62",
           (None if not walls else float(abs(walls[0]["d_acc"]))),
           (None if len(walls) < 2 else float(abs(walls[1]["d_acc"]))),
           detail, rows=walls, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q62d():
    """The tolerance stack."""
    t0 = time.time()
    a = _raw("Q62A") or {}
    b = _raw("Q62B") or {}
    pt = b.get("chosen_point") or (a.get("THE_REGION") or {}).get(
        "best_simulated_point")
    fit = a.get("fit") or {}
    co = fit.get("coefficients")
    res = fit.get("rms_residual")
    tol = []
    if pt and co and len(co) == 4:
        acc0 = float(pt.get("acc") or 0.0)
        margin = acc0 - 0.90
        for name, feat_i, unit, direction in (
                ("W1 s_b", 1, "factor on s_b", -1.0),
                ("W2 brake (samples per base)", 2, "factor on the slowdown",
                 1.0),
                ("W3 amplifier noise density", 1, "factor on pA/rtHz", 1.0)):
            c = float(co[feat_i])
            if abs(c) < 1e-12:
                tol.append({"axis": name, "unit": unit,
                            "tolerance": None,
                            "note": "the fit is flat in this feature"})
                continue
            # a factor f on the axis moves the feature by direction*ln(f)
            f_crit = float(np.exp(margin / (c * direction)))
            band = (None if res is None else
                    [float(np.exp((margin - res) / (c * direction))),
                     float(np.exp((margin + res) / (c * direction)))])
            tol.append({
                "axis": name, "unit": unit,
                "margin_above_090_at_the_chosen_point": margin,
                "tolerance_factor": f_crit,
                "band_from_the_fit_residual": sorted(band) if band else None,
                "mark": "PREDICTED-FROM-FIT; UNVERIFIED unless a simulated "
                        "neighbour brackets it",
            })
        tol.sort(key=lambda r: abs(np.log(max(r.get("tolerance_factor") or 1e9,
                                              1e-9))))
    detail = {
        "chosen_point": pt, "fit_used": fit,
        "tolerances": tol,
        "tightest": (tol[0]["axis"] if tol else None),
        "how_to_read_a_tolerance": (
            "the tolerance is the factor by which that axis can move, with the "
            "other two held, before the PREDICTED accuracy crosses 0.90. A "
            "tolerance below ~1.5x on any axis means the build has to hit that "
            "parameter within 50%, which for a garage fabrication process with "
            "a 1.3 +- 0.6 nm pore-diameter spread (session-8 Y4) is not a "
            "tolerance anyone can hold."),
        "the_stack": (
            "these tolerances are NOT independent: the brake's signal cost "
            "moves the amplifier tolerance, and a smaller pore moves both s_b "
            "and the current. A build that hits each tolerance individually can "
            "still miss the region. The joint version needs the full response "
            "surface and this project does not have one -- stated as a gap "
            "rather than papered over."),
        "if_the_region_was_empty": (
            "then these are tolerances around the BEST point rather than around "
            "a passing one, and they say how far the device is from the gate "
            "on each axis rather than how much slack the build has. Q62B's "
            "`reopening_condition_if_empty` is the companion number."),
    }
    detail["reading"] = "; ".join(
        f"{r['axis']}: {'-' if r.get('tolerance_factor') is None else format(r['tolerance_factor'], '.2f')}x "
        f"({r['unit']})" for r in tol) or "no fit available -- Q62A did not run"
    record("Q62D", "Q62",
           (None if not tol else tol[0].get("tolerance_factor")), 1.0, detail,
           rows=tol, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q62A", what="THE JOINT SWEEP: head x brake x amplifier x s_b "
                             "bracket at free coverage",
             fn=q62a, register=register, max_reads=50, est_s=21000,
             gates=["Q62A"], needs=["Q60E", "Q61B"]),
        dict(id="Q62B", what="the cheapest point in the region, fully "
                             "specified and priced",
             fn=q62b, register=register, max_reads=0, est_s=180,
             gates=["Q62B"], needs=["Q62A"]),
        dict(id="Q62C", what="which of the three walls binds FIRST at that "
                             "point",
             fn=q62c, register=register, max_reads=0, est_s=180,
             gates=["Q62C"], needs=["Q62A"]),
        dict(id="Q62D", what="the tolerance stack the build must hit",
             fn=q62d, register=register, max_reads=0, est_s=180,
             gates=["Q62D"], needs=["Q62A"]),
    ]
