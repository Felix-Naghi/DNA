"""Q9 -- THE TOLERANCE, RE-DERIVED HONESTLY.

H3's tolerance is withdrawn: its rows beyond w = 6 decoded a w > 6 signal with a
w = 6 model and beat their shuffled controls by 0.035-0.049, which is not a
result. It is still the buy gate, because the first CBD pore either lands inside
the tolerance or the project stops.

  Y1   (9a/9b) the length sweep re-derived: decoder-EXACT at every w, the
       window set chosen by a MEASURED cost probe, 8 independent maps x 8 pools,
       and every row screened against 3x its applicable sd or logged ARTEFACT.
  Y1b  the same for pore diameter, because the yield question needs both.
  Y2   (9c/9d) the deliverable: maximum effective sensing length clearing 0.90
       draw- and pool-averaged, the CBD precision that implies, and the FRACTION
       OF FABRICATED PORES landing inside it. That fraction is the buy gate.
  Y3   (9e) a bench proxy for effective sensing length without an electron
       microscope: is open-pore conductance sharp enough, at what precision, and
       is the rig's own 1/f floor good enough to deliver it?

EVERY GATE PRE-REGISTERED BEFORE THE EXPERIMENT RUNS.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s11.geom11 import (BASE_RISE_NM, L_eff_double_cone, conductance_eff,
                            theta_for_L_eff)
from src.s12.coh2 import cells, map_spec, pore_for, run2
from src.s12.common12 import (POOL_IDS, RES12, S12_MARKS, SEED, log, prereg,
                              record)

N_GATE = 96
N_SWEEP = 48
W_PROBE = [3, 4, 5, 6, 7]
SEC_PER_READ_BUDGET = 4.0        # wall seconds per read, one worker; FIXED here
N_DRAWS = 8
N_DRAWS_D = 6
D_AXIS = [1.2, 1.5, 1.8, 2.2, 3.0]
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
STORE = RES12 / "store"

# EXTERNAL EVIDENCE, as supplied in the session brief: automated controlled
# dielectric breakdown in ~10 nm SiN lands at about 1.3 +- 0.6 nm diameter.
CBD_D_MEAN, CBD_D_SD = 1.3, 0.6
# ASSUMED: the smallest pore ssDNA will thread. Below this the pore is a wall.
D_MIN_THREAD = 1.2
# ASSUMED cone half-angle for a CBD pore in 10 nm SiN, and its spread.
THETA_MEAN, THETA_SD = 10.0, 3.0
MEMBRANE_NM = 10.0


def register():
    prereg("Y1", ("none", None),
           "9a/9b. On the historical map family, with an EXACT 4**w decoder at "
           "every point and averaged over maps, accuracy has a real dependence "
           "on effective sensing length -- and every row of it clears its "
           "shuffled control by at least 3x the applicable sd, which H3's "
           "withdrawn rows did not.",
           "sweep w over the windows whose MEASURED cost per read is under 4.0 "
           "s (probed, logged, not assumed), L_eff = w x 0.34 nm, at d = 1.5 "
           "nm, 4 M KCl, boost 3, 8 independent map draws x 8 pools x 96 reads. "
           "Every row carries acc, its shuffled control, the pool sd and the "
           "draw sd; a row whose margin over control is below 3x the larger of "
           "those two sds is logged ARTEFACT and is not used for any "
           "tolerance. No gate on the sweep itself.", S12_MARKS)
    prereg("Y1b", ("none", None),
           "The diameter tolerance is WIDER than the length tolerance in "
           "fractional terms, so the yield question is dominated by length.",
           "accuracy against pore diameter at 1.2, 1.5, 1.8, 2.2 and 3.0 nm, "
           "L_eff = 1.36 nm, 4 M, boost 3, 6 map draws x 8 pools x 48 reads, "
           "same 3x-control screen. Deliverable: the diameter window inside "
           "which the draw-averaged accuracy clears 0.90.", S12_MARKS)
    prereg("Y2", ("none", None),
           "9c/9d. The maximum effective sensing length clearing 0.90 is small "
           "enough that only a minority of CBD pores land inside it, and that "
           "yield -- not the tolerance -- is the buy gate.",
           "from Y1/Y1b: the interpolated crossing of 0.90 in L_eff and the "
           "diameter window, both draw- and pool-averaged, quoted with the "
           "single-pore criterion (fraction of individual maps clearing 0.90) "
           "beside the population mean. Then a Monte-Carlo yield over 200,000 "
           "fabricated pores with d ~ N(1.3, 0.6) nm (EXTERNAL EVIDENCE, as "
           "supplied) under THREE assumed d -> L_eff maps: the double-cone "
           "equivalent length with theta ~ N(10, 3) deg, L_eff = d, and an "
           "independent lognormal with the same median and cv 0.46. Report the "
           "yield under each and the spread between them. No gate: the yield "
           "figure is the deliverable.", S12_MARKS)
    prereg("Y3", ("none", None),
           "9e. Open-pore conductance can separate a 2 nm from a 6 nm effective "
           "sensing length, but only if the pore's own 1/f floor is below the "
           "required precision -- and the required precision must be stated as "
           "a number before the rig is bought.",
           "compute G(d, L_eff) over d in [1.2, 3.0] nm and L_eff in [1, 8] nm "
           "from the same conductance model the accuracy runs use; report the "
           "fractional difference between L_eff = 2 and 6 nm at fixed d, the "
           "precision needed to separate them at 3 sigma, the pore's own "
           "fractional 1/f noise floor (Hooge, alpha = 1.1e-4, EXTERNAL "
           "EVIDENCE) as the achievable precision, and whether the pair "
           "(G, blockade depth) breaks the d/L_eff degeneracy that G alone "
           "carries. Analytic -- no simulation, no gate.", S12_MARKS)


# ---------------------------------------------------------------------------
def _get(key):
    for base in (RES12 / "store2", STORE):
        p = base / f"{key}.json"
        if p.exists():
            try:
                return json.loads(p.read_text(encoding="utf-8"))
            except Exception:                                # noqa: BLE001
                pass
    return None


def _interp_cross(xs, ys, target=0.90):
    """First crossing of `target` in either direction, linear in x."""
    for i in range(1, len(xs)):
        y0, y1 = ys[i - 1], ys[i]
        if (y0 >= target > y1) or (y0 < target <= y1):
            return float(xs[i - 1] + (target - y0) / (y1 - y0)
                         * (xs[i] - xs[i - 1]))
    return None


def probe_cost(ws):
    out = {}
    for w in ws:
        L = w * BASE_RISE_NM
        kw, ww, _ = pore_for(WIN["d"], L, WIN["C"], WIN["boost"], w=w)
        t0 = time.time()
        run2([dict(tag=f"probe{w}", cellkey=w, pool=0, route="none",
                   pore=dict(kw), w_phys=ww, n_reads=2, seed=SEED,
                   map=map_spec("s10", 0, 0.55))], f"probe-w{w}", quiet=True)
        out[w] = (time.time() - t0) / 2.0
        log(f"      probe w={w}: {out[w]:.2f} s/read")
    return out


def _screen(rows, sd_draw_by_key, key):
    """9b: a row is a RESULT only if its margin over its own shuffled control
    is at least 3x the larger of (pool sd, draw sd at that point)."""
    for r in rows:
        sd_dr = float(sd_draw_by_key.get(r[key], 0.0))
        sd_app = max(r["sd_pool"], sd_dr)
        r["sd_draw_at_point"] = sd_dr
        r["sd_applicable"] = float(sd_app)
        r["margin_over_control"] = float(r["acc"] - r["ctrl"])
        r["margin_in_sd"] = float(r["margin_over_control"] / max(sd_app, 1e-12))
        r["screen"] = ("RESULT" if r["margin_over_control"] >= 3.0 * sd_app
                       else "ARTEFACT")
    return rows


def y1():
    t0 = time.time()
    cost = probe_cost(W_PROBE)
    ws = [w for w in W_PROBE if cost[w] <= SEC_PER_READ_BUDGET]
    log(f"    Y1 using w = {ws} (measured budget {SEC_PER_READ_BUDGET} s/read)")
    jobs, meta = [], {}
    for w in ws:
        L = round(w * BASE_RISE_NM, 4)
        for dr in range(N_DRAWS):
            kw, ww, dg = pore_for(WIN["d"], L, WIN["C"], WIN["boost"], w=w)
            ck = (w, dr)
            meta[ck] = (L, dg)
            for p in POOL_IDS:
                jobs.append(dict(tag=f"w{w}|d{dr}|p{p}", cellkey=ck, pool=p,
                                 route="none", pore=dict(kw), w_phys=ww,
                                 n_reads=N_GATE, seed=SEED,
                                 map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "Y1"))

    per_draw, by_w = [], {}
    for (w, dr), (L, dg) in meta.items():
        v = c[(w, dr)]
        per_draw.append({"w": w, "L_eff_nm": L, "draw": dr, "acc": v["acc"],
                         "sd_pool": v["sd_pool"], "sem_pool": v["sem_pool"],
                         "ctrl": v["ctrl"], "N_carriers": dg["N_carriers"],
                         "s_b": dg["spread_of_blocked"],
                         "I_open_pA": dg["I_open_pA"], "f_c_Hz": dg["f_c_Hz"],
                         "sigma_delta": dg["sigma_delta"],
                         "decoder_matched": True})
        by_w.setdefault(w, []).append(v["acc"])
    sd_draw_by_w = {w: float(np.std(a, ddof=1)) for w, a in by_w.items()}
    per_draw = _screen(per_draw, sd_draw_by_w, "w")

    rows = []
    for w in ws:
        a = np.array(by_w[w])
        rs = [r for r in per_draw if r["w"] == w]
        rows.append({
            "w": w, "L_eff_nm": round(w * BASE_RISE_NM, 4),
            "acc_draw_and_pool_averaged": float(a.mean()),
            "sd_over_draws": float(a.std(ddof=1)),
            "sem_over_draws": float(a.std(ddof=1) / np.sqrt(len(a))),
            "min_draw": float(a.min()), "max_draw": float(a.max()),
            "mean_sd_pool": float(np.mean([r["sd_pool"] for r in rs])),
            "ctrl": float(np.mean([r["ctrl"] for r in rs])),
            "margin_over_control": float(a.mean()
                                         - np.mean([r["ctrl"] for r in rs])),
            "sd_applicable": float(max(np.mean([r["sd_pool"] for r in rs]),
                                       a.std(ddof=1))),
            "screen": ("RESULT" if all(r["screen"] == "RESULT" for r in rs)
                       else "MIXED" if any(r["screen"] == "RESULT" for r in rs)
                       else "ARTEFACT"),
            "n_draws": len(a),
            "frac_draws_clearing_090": float(np.mean(a >= 0.90)),
            "population_clears_090": bool(a.mean() >= 0.90),
            "clears_090_at_lower_2sem":
                bool(a.mean() - 2 * a.std(ddof=1) / np.sqrt(len(a)) >= 0.90),
            "cost_s_per_read": cost[w]})
    good = [r for r in rows if r["screen"] == "RESULT"]
    xs = [r["L_eff_nm"] for r in good]
    ys = [r["acc_draw_and_pool_averaged"] for r in good]
    detail = {"rows": rows, "per_draw": per_draw, "w_used": ws,
              "probe_seconds_per_read": cost,
              "budget_seconds_per_read": SEC_PER_READ_BUDGET,
              "sd_draw_by_w": sd_draw_by_w,
              "n_rows_artefact": sum(1 for r in per_draw
                                     if r["screen"] == "ARTEFACT"),
              "n_rows_total": len(per_draw),
              "accuracy_direction":
                  ("RISES with length" if len(ys) > 1 and ys[-1] > ys[0]
                   else "FALLS with length" if len(ys) > 1 else "single point"),
              "crossing_of_0.90_nm": _interp_cross(xs, ys, 0.90),
              "max_L_eff_tested_nm": max(xs) if xs else None,
              "all_rows_decoder_exact": True,
              "contrast_with_H3":
                  "H3 swept to L_eff = 10 nm by decoding a w = 29 signal with a "
                  "w = 6 model; those rows beat their controls by 0.035-0.049 "
                  "and were withdrawn. Every row here is decoded by an exact "
                  "4**w HMM on its own window, so the sweep stops where the "
                  "MEASURED cost stops, not where the model breaks."}
    record("Y1", "Q9", None, None, detail, rows=rows, no_artefact_check=True,
           sd_pool=float(np.mean([r["mean_sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS),
           note="draw- and pool-averaged accuracy vs L_eff: "
                + "; ".join(f"{r['L_eff_nm']:.2f}nm "
                            f"{r['acc_draw_and_pool_averaged']:.4f}"
                            f"+-{r['sd_over_draws']:.4f}[{r['screen']}]"
                            for r in rows),
           t_wall=time.time() - t0)
    return detail


def y1b():
    t0 = time.time()
    jobs, meta = [], {}
    for d in D_AXIS:
        for dr in range(N_DRAWS_D):
            kw, ww, dg = pore_for(d, WIN["L"], WIN["C"], WIN["boost"], w=4)
            ck = (d, dr)
            meta[ck] = dg
            for p in POOL_IDS:
                jobs.append(dict(tag=f"d{d}|dr{dr}|p{p}", cellkey=ck, pool=p,
                                 route="none", pore=dict(kw), w_phys=ww,
                                 n_reads=N_SWEEP, seed=SEED,
                                 map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "Y1b"))
    by_d = {}
    per_draw = []
    for (d, dr), dg in meta.items():
        v = c[(d, dr)]
        by_d.setdefault(d, []).append(v["acc"])
        per_draw.append({"d_nm": d, "draw": dr, "acc": v["acc"],
                         "sd_pool": v["sd_pool"], "ctrl": v["ctrl"],
                         "blockade": dg["blockade"],
                         "area_ratio": dg["area_ratio"],
                         "s_b": dg["spread_of_blocked"]})
    sd_draw_by_d = {d: float(np.std(a, ddof=1)) for d, a in by_d.items()}
    per_draw = _screen(per_draw, sd_draw_by_d, "d_nm")
    rows = []
    for d in D_AXIS:
        a = np.array(by_d[d])
        rs = [r for r in per_draw if r["d_nm"] == d]
        rows.append({"d_nm": d, "acc_draw_and_pool_averaged": float(a.mean()),
                     "sd_over_draws": float(a.std(ddof=1)),
                     "sem_over_draws": float(a.std(ddof=1) / np.sqrt(len(a))),
                     "mean_sd_pool": float(np.mean([r["sd_pool"] for r in rs])),
                     "ctrl": float(np.mean([r["ctrl"] for r in rs])),
                     "frac_draws_clearing_090": float(np.mean(a >= 0.90)),
                     "population_clears_090": bool(a.mean() >= 0.90),
                     "screen": ("RESULT" if all(r["screen"] == "RESULT"
                                                for r in rs) else "MIXED"),
                     "blockade": rs[0]["blockade"],
                     "area_ratio": rs[0]["area_ratio"], "n_draws": len(a)})
    ok = [r for r in rows if r["population_clears_090"]]
    detail = {"rows": rows, "per_draw": per_draw,
              "diameter_window_clearing_090_nm":
                  [min(r["d_nm"] for r in ok), max(r["d_nm"] for r in ok)]
                  if ok else None,
              "sd_draw_by_d": sd_draw_by_d,
              "d_min_thread_assumed": D_MIN_THREAD,
              "note": "area_ratio saturates at d <= 2.2 nm (dsDNA cross "
                      "section), so the blockade -- and with it s_b -- is flat "
                      "below that and the diameter axis is nearly free inside "
                      "the window."}
    record("Y1b", "Q9", None, None, detail, rows=rows, no_artefact_check=True,
           sd_pool=float(np.mean([r["mean_sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS),
           note="; ".join(f"{r['d_nm']}nm {r['acc_draw_and_pool_averaged']:.4f}"
                          f"+-{r['sd_over_draws']:.4f}" for r in rows),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def y2(y1d=None, y1bd=None):
    t0 = time.time()
    y1d = y1d or _get("Y1")
    y1bd = y1bd or _get("Y1b")
    if y1d is None:
        raise RuntimeError("Y2 needs Y1")
    rows = [r for r in y1d["rows"] if r["screen"] == "RESULT"]
    pop_ok = [r for r in rows if r["population_clears_090"]]
    single_ok = [r for r in rows if r["frac_draws_clearing_090"] >= 0.5]
    strict_ok = [r for r in rows if r["clears_090_at_lower_2sem"]]
    L_max_pop = max((r["L_eff_nm"] for r in pop_ok), default=None)
    L_max_single = max((r["L_eff_nm"] for r in single_ok), default=None)
    L_max_strict = max((r["L_eff_nm"] for r in strict_ok), default=None)
    cross = y1d.get("crossing_of_0.90_nm")
    L_tol = cross if cross is not None else L_max_strict
    d_win = (y1bd or {}).get("diameter_window_clearing_090_nm")

    rng = np.random.default_rng(20260726)
    n = 200_000
    d = rng.normal(CBD_D_MEAN, CBD_D_SD, n)
    theta = np.clip(rng.normal(THETA_MEAN, THETA_SD, n), 2.0, 45.0)
    d_ok_lo = D_MIN_THREAD if not d_win else max(D_MIN_THREAD, 0.0)
    d_ok_hi = 2.2 if not d_win else max(d_win[1], 2.2)
    threads = (d >= d_ok_lo) & (d <= d_ok_hi)

    models = {}
    L_cone = np.array([L_eff_double_cone(max(dd, 0.3), th, MEMBRANE_NM)
                       for dd, th in zip(d[:20000], theta[:20000])])
    med = float(np.median(L_cone))
    models["double_cone_theta_N(10,3)deg"] = L_cone
    models["L_eff_equals_d"] = np.abs(d[:20000])
    cv = CBD_D_SD / CBD_D_MEAN
    sig = np.sqrt(np.log(1 + cv ** 2))
    models["independent_lognormal_median_of_cone_cv0.46"] = \
        med * np.exp(rng.normal(0.0, sig, 20000))

    yields = {}
    for name, Ls in models.items():
        dd = d[:len(Ls)]
        thr = threads[:len(Ls)]
        inside_L = (Ls <= (L_tol if L_tol is not None else -np.inf))
        yields[name] = {
            "n": int(len(Ls)),
            "median_L_eff_nm": float(np.median(Ls)),
            "p10_L_eff_nm": float(np.percentile(Ls, 10)),
            "p90_L_eff_nm": float(np.percentile(Ls, 90)),
            "frac_L_inside_tolerance": float(inside_L.mean()),
            "frac_d_inside_window": float(thr.mean()),
            "joint_yield": float((inside_L & thr).mean()),
            "pores_per_usable_pore": (None if (inside_L & thr).mean() == 0
                                      else float(1.0
                                                 / (inside_L & thr).mean()))}
    jy = [v["joint_yield"] for v in yields.values()]
    # what the SHAPE has to be, not just what the diameter has to be
    theta_req = (None if L_tol is None else
                 {f"d={dd}": float(theta_for_L_eff(L_tol, dd, MEMBRANE_NM))
                  for dd in (1.2, 1.3, 1.5, 2.0)})
    detail = {
        "required_cone_half_angle_deg": theta_req,
        "cone_angle_reading":
            (None if theta_req is None else
             f"holding L_eff below {L_tol:.2f} nm in a {MEMBRANE_NM:.0f} nm "
             f"membrane needs a cone half-angle of at least "
             f"{theta_req['d=1.3']:.1f} deg at d = 1.3 nm, against the "
             f"{THETA_MEAN:.0f} +- {THETA_SD:.0f} deg this session assumes for "
             f"CBD. THAT is the fabrication requirement: not a tighter "
             f"diameter, a STEEPER pore."),
        "tolerance_L_eff_nm_population_mean": L_max_pop,
        "tolerance_L_eff_nm_median_pore": L_max_single,
        "tolerance_L_eff_nm_strict_lower_2sem": L_max_strict,
        "interpolated_crossing_nm": cross,
        "tolerance_used_for_yield_nm": L_tol,
        "diameter_window_nm": d_win,
        "d_window_used_for_yield_nm": [d_ok_lo, d_ok_hi],
        "cbd_precision_external": f"{CBD_D_MEAN} +- {CBD_D_SD} nm diameter, "
                                  f"automated CBD in ~{MEMBRANE_NM:.0f} nm SiN "
                                  f"(EXTERNAL EVIDENCE, as supplied)",
        "cbd_precision_is_on_DIAMETER":
            "the quoted 1.3 +- 0.6 nm is a DIAMETER figure. No published "
            "precision on the effective SENSING LENGTH exists in this tree, so "
            "every d -> L_eff map below is ASSUMED and the yield is quoted as a "
            "RANGE across three of them rather than as one number.",
        "yield_models": yields,
        "joint_yield_min": float(min(jy)), "joint_yield_max": float(max(jy)),
        "joint_yield_median": float(np.median(jy)),
        "required_L_eff_precision_statement":
            (None if L_tol is None else
             f"to land inside {L_tol:.2f} nm with 90% probability the "
             f"fabrication process must hold the effective sensing length to a "
             f"90th percentile below {L_tol:.2f} nm; the double-cone model at "
             f"theta = 10 deg in a 10 nm membrane puts the MEDIAN at "
             f"{med:.2f} nm"),
        "buy_gate":
            "the buy gate is the JOINT YIELD, not the tolerance: a tolerance "
            "that only one pore in N meets is a cost multiplier on every "
            "downstream number.",
        "marks": {"tolerance": "MEASURED (draw- and pool-averaged, "
                               "decoder-exact rows only)",
                  "cbd_diameter_spread": "EXTERNAL EVIDENCE (as supplied)",
                  "d_to_L_eff_map": "ASSUMED (three variants)",
                  "theta": "ASSUMED N(10, 3) deg",
                  "d_min_thread": "ASSUMED 1.2 nm"}}
    record("Y2", "Q9", None if L_tol is None else float(L_tol), 0.0, detail,
           rows=[{"model": k, **v} for k, v in yields.items()],
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"tolerance (draw+pool averaged, decoder-exact) "
                f"{L_tol if L_tol is None else round(L_tol, 2)} nm; joint yield "
                f"over three assumed d->L_eff maps "
                f"{min(jy):.3f}..{max(jy):.3f} of fabricated pores",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def y3():
    t0 = time.time()
    C = WIN["C"]
    ds = [1.2, 1.5, 1.8, 2.2, 3.0]
    Ls = [1.0, 1.36, 2.0, 3.0, 4.0, 6.0, 8.0]
    grid = [[float(conductance_eff(d, L, C) * 1e9) for L in Ls] for d in ds]
    rows = []
    for i, d in enumerate(ds):
        _, _, dg = pore_for(d, 2.0, C, WIN["boost"], w=6)
        _, _, dg6 = pore_for(d, 6.0, C, WIN["boost"], w=6)
        g2 = conductance_eff(d, 2.0, C) * 1e9
        g6 = conductance_eff(d, 6.0, C) * 1e9
        frac = (g2 - g6) / g2
        rows.append({
            "d_nm": d, "G_L2_nS": g2, "G_L6_nS": g6,
            "fractional_difference": float(frac),
            "required_precision_pct_3sigma": float(100.0 * frac / 3.0),
            "sigma_delta_at_L2": float(dg["sigma_delta"]),
            "sigma_delta_at_L6": float(dg6["sigma_delta"]),
            "achievable_precision_pct": float(100.0 * dg["sigma_delta"]),
            "separable_at_3sigma":
                bool(dg["sigma_delta"] < frac / 3.0),
            "N_carriers_L2": dg["N_carriers"],
            "blockade": dg["blockade"]})
    # degeneracy: which (d, L) pairs give the same G as the winner
    g_win = conductance_eff(WIN["d"], 2.0, C) * 1e9
    deg = []
    for d in ds:
        f = [conductance_eff(d, L, C) * 1e9 - g_win for L in
             np.linspace(0.5, 12.0, 400)]
        xs = np.linspace(0.5, 12.0, 400)
        sign = np.sign(f)
        cross = None
        for i in range(1, len(xs)):
            if sign[i] != sign[i - 1]:
                cross = float(xs[i - 1] + (0 - f[i - 1])
                              / (f[i] - f[i - 1]) * (xs[i] - xs[i - 1]))
                break
        _, _, dg = pore_for(d, cross if cross else 2.0, C, WIN["boost"], w=6)
        deg.append({"d_nm": d, "L_eff_giving_same_G_nm": cross,
                    "blockade_at_this_d": dg["blockade"],
                    "area_ratio": dg["area_ratio"]})
    blk = {r["d_nm"]: r["blockade_at_this_d"] for r in deg}
    win_row = next(r for r in rows if r["d_nm"] == WIN["d"])
    detail = {
        "rows": rows, "degeneracy": deg,
        "G_grid_nS": {"d_nm": ds, "L_eff_nm": Ls, "G": grid},
        "at_the_winner": win_row,
        "verdict_separability":
            ("open-pore conductance separates 2 nm from 6 nm at 3 sigma: the "
             f"fractional difference is {100*win_row['fractional_difference']:.1f}%"
             f" and the pore's own 1/f floor is "
             f"{win_row['achievable_precision_pct']:.2f}%"
             if win_row["separable_at_3sigma"] else
             "the pore's own 1/f floor is larger than a third of the "
             "fractional difference: conductance alone cannot do it"),
        "degeneracy_verdict":
            "G is degenerate in (d, L_eff): a wider pore with a longer "
            "constriction has the same conductance. The blockade depth depends "
            "on d and NOT on L_eff (area_ratio saturates below 2.2 nm), so the "
            "PAIR (G, blockade) is the proxy -- but note the saturation cuts "
            "both ways: below 2.2 nm the blockade is flat, so the pair breaks "
            "the degeneracy only for pores WIDER than the dsDNA cross section.",
        "blockade_flat_below_nm": 2.2,
        "blockade_by_d": blk,
        "precision_needed_pct": win_row["required_precision_pct_3sigma"],
        "precision_achievable_pct": win_row["achievable_precision_pct"],
        "noise_model": "fractional precision floor = sigma_delta = "
                       "sqrt(alpha_H / N_c x ln(f_hi/f_lo)), Hooge with "
                       "alpha_H = 1.1e-4 (EXTERNAL EVIDENCE, Smeets PNAS 2008); "
                       "this is a FLOOR that averaging does not beat, which is "
                       "why it is the right number to compare against",
        "h6_prior": {"fractional_difference_2_vs_6_nm": 0.5573,
                     "required_precision_pct": 18.575,
                     "note": "H6 measured the same quantity at d = 1.5 nm; "
                             "this extends it across diameters and adds the "
                             "achievable floor"}}
    record("Y3", "Q9", float(win_row["fractional_difference"]),
           float(win_row["achievable_precision_pct"] / 100.0), detail,
           rows=rows, no_artefact_check=True,
           note=f"at d = {WIN['d']} nm, G falls "
                f"{100*win_row['fractional_difference']:.1f}% from L_eff 2 to "
                f"6 nm; 3-sigma separation needs "
                f"{win_row['required_precision_pct_3sigma']:.1f}% and the "
                f"pore's 1/f floor is "
                f"{win_row['achievable_precision_pct']:.2f}% -> "
                f"{'separable' if win_row['separable_at_3sigma'] else 'NOT separable'}",
           t_wall=time.time() - t0)
    return detail


def main():
    register()
    out = {}
    out["Y1"] = y1()
    out["Y1b"] = y1b()
    out["Y2"] = y2(out["Y1"], out["Y1b"])
    out["Y3"] = y3()
    return out


if __name__ == "__main__":
    main()
