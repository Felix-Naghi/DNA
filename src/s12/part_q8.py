"""Q8 -- THE FIFTH FAULT IS THE PROJECT'S BIGGEST UNMEASURED VARIANCE.

Every accuracy number in sessions 6 to 12 sits on ONE k-mer level map: the one
`levels.level_table` draws at seed 1337. Pool variance and seed variance are
MEASUREMENT noise and average away with more pools and more seeds. The level map
does not: it is a property of the fabricated pore. A device gets one map and
lives with it.

  W0  the copy is not a fork -- `coh2` must reproduce `coherent` bit-for-bit on
      the shared path before any Q8 number is scored.
  W1  (8d) the map's GENERATIVE PARAMETERS swept: idiosyncratic fraction,
      profile spread, position weighting. Which map properties predict a good
      pore, and what fraction of maps clear 0.90 -- the fabrication lottery.
  W2  (8a/8c) draw x seed x pool CROSSED, so all three variance components come
      out of one design instead of being compared across sessions.
  W3  (8e) the coherent ablation re-run across 8 maps: does geometry still
      dominate, or was that one map's opinion?
  W4  (8b/8c) is draw 0 -- the map every prior session used -- typical or
      favourable, and what twelve sessions' error bars should have said.

EVERY GATE PRE-REGISTERED BEFORE THE EXPERIMENT RUNS.
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np

from src.s12 import coh2
from src.s12.coh2 import (cells, map_properties, map_spec, map_table, pore_for,
                          run2, sigma_lv_of)
from src.s12.common12 import (POOL_IDS, RES12, S12_MARKS, SEED, log, prereg,
                              record)

N_GATE = 96
N_SWEEP = 48
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)      # L = 4 x 0.34 nm, w = 4
HEADLINE_OLD = 0.9097
SD_POOL_V1 = 0.0034
SD_SEED_V1 = 0.0014
N_DRAWS_VAR = 12
N_DRAWS_ABL = 8
SEEDS3 = [SEED, 60013, 70241]
STORE = RES12 / "store"

RHO_AXIS = [0.20, 0.35, 0.55, 0.70, 0.85]
SPREAD_AXIS = [0.5, 0.7, 0.9, 1.0, 1.4, 2.0]
WEIGHT_AXIS = [("gauss", 0.9, 0.5), ("gauss", 0.9, 0.25), ("uniform", None, 0.5),
               ("edge", 0.9, 0.5)]
N_DRAWS_MAP = 4

D_LEVELS = [1.5, 5.0]
L_LEVELS = [1.36, 2.04]          # w = 4 and w = 6, both decoder-EXACT
C_LEVELS = [1.0, 4.0]
B_LEVELS = [1.0, 3.0]


def register():
    prereg("W0", ("le", 0.0),
           "The generalised map runner `coh2._one2` is a copy of "
           "`coherent._one`, not a fork of it: on the shared path the two "
           "produce identical numbers, and the s10/draw-0 map is byte-identical "
           "to the table sessions 6-12 used.",
           "metric = max |accuracy difference| between `coherent.run` with "
           "level_spec ('s10', 0) and `coh2.run2` with the equivalent map spec, "
           "one pool, 16 reads, plus exact array equality of the level tables at "
           "w = 3, 4, 5. Gate 0.0 -- EXACT. Control 0.0. If this fails, no Q8 "
           "number is scored.", S12_MARKS)
    prereg("W1", ("none", None),
           "8d. Accuracy depends on the level map's GENERATIVE PARAMETERS "
           "(idiosyncratic fraction rho, constriction-profile spread, position "
           "weighting), and some maps clear 0.90 while others do not -- so a "
           "fabricated pore is a lottery ticket whose odds must be priced.",
           "sweep each of the three map axes at the winner (d = 1.5 nm, "
           "L_eff = 1.36 nm, 4 M, boost 3), 4 independent draws per point, 8 "
           "pools x 48 reads. Report (a) accuracy against each axis with the "
           "draw sd on every row, (b) the rank correlation between accuracy and "
           "each SIMULATION-FREE map property (cluster count, nearest-neighbour "
           "spacing over sigma, separable pair fraction, kurtosis), (c) the "
           "fraction of all maps measured clearing 0.90 at their own lower "
           "2-sem bound. Control = shuffled control on every row. No gate: the "
           "numbers are the finding.", S12_MARKS)
    prereg("W2", ("gt_control", 0.0),
           "8a/8c. The level-map draw is the LARGEST of the three variance "
           "components, larger than the pool component (0.0034) and the seed "
           "component (0.0014) measured in V1 -- and unlike those two it does "
           "not average away, because it is a property of the pore.",
           "one CROSSED design: 12 level-map draws x 3 seeds x 8 pools at the "
           "winner, 96 reads, s10 map family (the historical one). Variance "
           "components by the method of moments on the additive random-effects "
           "model. metric = sd_draw, gate: at or above the pool sd, expressed "
           "as gt_control with control = the V1 pool sd 0.0034. A result within "
           "2 sem of the gate is UNRESOLVED, not a pass.", S12_MARKS)
    prereg("W3", ("none", None),
           "8e. Geometry dominating the coherent ablation by 68 sem was ONE "
           "MAP's opinion. Averaged over 8 maps the ranking may change, and if "
           "the factor ordering is not stable across maps then Q1c's answer to "
           "the BUY question does not generalise.",
           "the 2x2x2x2 coherent ablation (d 5.0/1.5 nm, L_eff 2.04/1.36 nm, "
           "C 1/4 M, boost 1/3) re-run on 8 independent maps x 8 pools x 48 "
           "reads, every arm decoder-EXACT (w = 4 and w = 6, no mismatched "
           "rows). Report each main effect as mean +- sd ACROSS MAPS beside its "
           "pool sem, the per-map factor ranking, and the fraction of maps in "
           "which geometry ranks first. No gate: the deliverable is whether the "
           "ranking is a property of the spec or of the map.", S12_MARKS)
    prereg("W4", ("none", None),
           "8b/8c. Draw 0 -- the map every session from 6 to 12 used -- is "
           "FAVOURABLE rather than typical, as pool draw 0 was (87.5th "
           "percentile, session 11).",
           "report the percentile of draw 0 within the measured draw "
           "distribution for both map families, the re-anchored headline "
           "(pool-averaged AND draw-averaged AND seed-averaged) with all three "
           "variance components stated separately, and what the error bar on "
           "0.9097 should have been. No gate: the deliverable is the corrected "
           "headline.", S12_MARKS)


# ---------------------------------------------------------------------------
def _get(key):
    p = STORE / f"{key}.json"
    if p.exists():
        try:
            return json.loads(p.read_text(encoding="utf-8"))
        except Exception:                                    # noqa: BLE001
            return None
    return None


def _jobs_for(spec, n_reads, pools=None, label="", d=None, L=None, C=None,
              boost=None, w=None, cellkey=None):
    d = WIN["d"] if d is None else d
    L = WIN["L"] if L is None else L
    C = WIN["C"] if C is None else C
    boost = WIN["boost"] if boost is None else boost
    kw, ww, dg = pore_for(d, L, C, boost, w=w, rho=spec["rho"])
    ck = cellkey if cellkey is not None else label
    return [dict(tag=f"{label}|p{p}", cellkey=ck, pool=p, route="none",
                 pore=dict(kw), w_phys=ww, n_reads=n_reads, seed=SEED,
                 map=dict(spec)) for p in (pools or POOL_IDS)], dg, ww


# ---------------------------------------------------------------------------
def w0():
    from src.s12.coherent import run as run_ref
    t0 = time.time()
    eq = coh2.equivalence_check()
    kw, ww, _ = pore_for(WIN["d"], WIN["L"], WIN["C"], WIN["boost"])
    base = dict(pool=0, route="none", pore=dict(kw), n_reads=16, seed=SEED)
    a = run_ref([dict(base, tag="ref", cellkey="ref", w_phys=ww,
                      level_spec=("s10", 0))], "W0-ref", quiet=True)[0]
    b = run2([dict(base, tag="new", cellkey="new", w_phys=ww,
                   map=map_spec("s10", 0, 0.55))], "W0-new", quiet=True)[0]
    dacc = abs(a["acc"] - b["acc"])
    dctrl = abs(a["acc_shuffled_control"] - b["acc_shuffled_control"])
    detail = {"tables": eq, "acc_reference_path": a["acc"],
              "acc_new_path": b["acc"], "abs_delta_acc": float(dacc),
              "abs_delta_control": float(dctrl),
              "identical_bits": bool(f"{a['acc']:.17g}" == f"{b['acc']:.17g}"),
              "delegation_checked_on_source":
                  eq["no_map_delegates_to_coherent"]}
    record("W0", "Q8", float(max(dacc, dctrl)), 0.0, detail,
           lower_is_better=True, no_artefact_check=True,
           note=f"level tables identical at w=3,4,5: {eq['all_identical']}; "
                f"accuracy through the two runners "
                f"{a['acc']:.6f} vs {b['acc']:.6f} (|delta| {dacc:.2e})",
           t_wall=time.time() - t0)
    if not (eq["all_identical"] and dacc == 0.0):
        raise RuntimeError("W0 FAILED: coh2 is not equivalent to coherent on "
                           "the shared path. Refusing to score Q8.")
    return detail


# ---------------------------------------------------------------------------
def w1():
    t0 = time.time()
    configs = []
    for r in RHO_AXIS:
        configs.append(("rho", r, map_spec("custom", 0, r, "gauss", 1.0, 0.5)))
    for s in SPREAD_AXIS:
        configs.append(("spread_bases", s,
                        map_spec("custom", 0, 0.55, "gauss", s, 0.5)))
    for mode, sd, cf in WEIGHT_AXIS:
        configs.append(("weighting", f"{mode}|sd{sd}|c{cf}",
                        map_spec("custom", 0, 0.55, mode, sd, cf)))

    jobs, meta = [], {}
    for axis, val, spec in configs:
        for dr in range(N_DRAWS_MAP):
            s = dict(spec, draw=dr)
            ck = (axis, str(val), dr)
            js, dg, ww = _jobs_for(s, N_SWEEP, label=f"{axis}={val}|d{dr}",
                                   cellkey=ck)
            meta[ck] = (axis, val, s, dg, ww)
            jobs += js
    c = cells(run2(jobs, "W1"))

    rows = []
    for ck, (axis, val, s, dg, ww) in meta.items():
        v = c[ck]
        lv = map_table(ww, s)
        props = map_properties(lv, sigma_lv_of(dg))
        rows.append({"axis": axis, "value": val, "draw": s["draw"],
                     "rho": s["rho"], "mode": s["mode"],
                     "spread_bases": s["spread_bases"],
                     "center_frac": s["center_frac"], "w": ww,
                     "acc": v["acc"], "sd_pool": v["sd_pool"],
                     "sem_pool": v["sem_pool"], "ctrl": v["ctrl"],
                     "margin_over_control": v["acc"] - v["ctrl"],
                     "beats_control": v["beats_control"],
                     "clears_090_at_2sem":
                         bool(v["acc"] - 2 * v["sem_pool"] >= 0.90),
                     **{f"prop_{k}": val2 for k, val2 in props.items()}})

    # per-point: mean over draws, and the draw sd AT that point
    by_point = {}
    for r in rows:
        by_point.setdefault((r["axis"], str(r["value"])), []).append(r)
    points = []
    for (axis, val), rs in by_point.items():
        a = np.array([x["acc"] for x in rs])
        points.append({"axis": axis, "value": val, "n_draws": len(rs),
                       "acc_mean_over_draws": float(a.mean()),
                       "sd_over_draws": float(a.std(ddof=1)),
                       "sem_over_draws": float(a.std(ddof=1) / np.sqrt(len(a))),
                       "min": float(a.min()), "max": float(a.max()),
                       "mean_sd_pool": float(np.mean([x["sd_pool"]
                                                      for x in rs])),
                       "mean_ctrl": float(np.mean([x["ctrl"] for x in rs])),
                       "any_clears_090": bool(any(x["clears_090_at_2sem"]
                                                  for x in rs)),
                       "frac_clears_090":
                           float(np.mean([x["clears_090_at_2sem"]
                                          for x in rs]))})
    points.sort(key=lambda z: (z["axis"], z["value"]))

    # which SIMULATION-FREE map property predicts accuracy?
    def _spearman(x, y):
        rx = np.argsort(np.argsort(np.asarray(x, dtype=float)))
        ry = np.argsort(np.argsort(np.asarray(y, dtype=float)))
        rx, ry = rx - rx.mean(), ry - ry.mean()
        den = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
        return float((rx * ry).sum() / den) if den > 0 else 0.0

    props_keys = [k[5:] for k in rows[0] if k.startswith("prop_")]
    y = np.array([r["acc"] for r in rows])
    preds = []
    for k in props_keys:
        x = np.array([r[f"prop_{k}"] for r in rows], dtype=float)
        if not np.isfinite(x).all() or x.std() < 1e-12:
            continue
        rho_s = _spearman(x, y)
        A = np.c_[x, np.ones_like(x)]
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        resid = y - A @ coef
        r2 = 1.0 - float(resid.var() / max(y.var(), 1e-12))
        preds.append({"property": k, "spearman": rho_s, "r2_linear": r2,
                      "slope": float(coef[0])})
    preds.sort(key=lambda z: -abs(z["spearman"]))

    n_maps = len(rows)
    n_clear = sum(1 for r in rows if r["clears_090_at_2sem"])
    frac = n_clear / n_maps
    detail = {"rows": rows, "points": points, "predictors": preds,
              "best_predictor": preds[0] if preds else None,
              "n_maps_measured": n_maps, "n_maps_clearing_090": n_clear,
              "fraction_of_maps_clearing_090": float(frac),
              "expected_pores_per_success": (None if frac == 0
                                             else float(1.0 / frac)),
              "lottery":
                  "no map in this sweep clears 0.90 at its own lower 2-sem "
                  "bound" if n_clear == 0 else
                  f"{n_clear} of {n_maps} maps clear 0.90; at that hit rate a "
                  f"fabricator expects {1.0/frac:.1f} pores per usable one",
              "axes": {"rho": RHO_AXIS, "spread_bases": SPREAD_AXIS,
                       "weighting": [f"{m}|sd{s}|c{c}"
                                     for m, s, c in WEIGHT_AXIS]},
              "n_draws_per_point": N_DRAWS_MAP,
              "note_on_baseline":
                  "the spread axis contains BOTH historical values: 0.9 bases "
                  "is session 10's fixed profile and 1.0 is the session-12 "
                  "spanning profile at w = 4"}
    best = preds[0] if preds else {"property": "n/a", "spearman": 0.0}
    record("W1", "Q8", None, None, detail, rows=rows, no_artefact_check=True,
           sd_pool=float(np.mean([r["sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS),
           note=f"{n_maps} maps swept over rho / profile spread / weighting; "
                f"best simulation-free predictor of accuracy is "
                f"{best['property']} (Spearman {best['spearman']:+.3f}); "
                f"{n_clear}/{n_maps} clear 0.90 at their lower 2-sem bound",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _components(acc, draws, seeds, pools):
    """Method-of-moments variance components for a crossed, unreplicated
    additive random-effects model  y_ijk = mu + a_i + b_j + c_k + e_ijk."""
    A, B, C = len(draws), len(seeds), len(pools)
    y = np.zeros((A, B, C))
    for (i, j, k), v in acc.items():
        y[i, j, k] = v
    gm = y.mean()
    ss_a = B * C * ((y.mean(axis=(1, 2)) - gm) ** 2).sum()
    ss_b = A * C * ((y.mean(axis=(0, 2)) - gm) ** 2).sum()
    ss_c = A * B * ((y.mean(axis=(0, 1)) - gm) ** 2).sum()
    ss_t = ((y - gm) ** 2).sum()
    ss_e = ss_t - ss_a - ss_b - ss_c
    df_a, df_b, df_c = A - 1, B - 1, C - 1
    df_e = A * B * C - 1 - df_a - df_b - df_c
    ms_a, ms_b, ms_c = ss_a / df_a, ss_b / max(df_b, 1), ss_c / df_c
    ms_e = ss_e / max(df_e, 1)
    v_a = max((ms_a - ms_e) / (B * C), 0.0)
    v_b = max((ms_b - ms_e) / (A * C), 0.0)
    v_c = max((ms_c - ms_e) / (A * B), 0.0)
    return {"grand_mean": float(gm),
            "sd_draw": float(np.sqrt(v_a)), "sd_seed": float(np.sqrt(v_b)),
            "sd_pool": float(np.sqrt(v_c)), "sd_resid": float(np.sqrt(ms_e)),
            "var_draw": float(v_a), "var_seed": float(v_b),
            "var_pool": float(v_c), "var_resid": float(ms_e),
            "ms": {"draw": float(ms_a), "seed": float(ms_b), "pool": float(ms_c),
                   "resid": float(ms_e)},
            "df": {"draw": df_a, "seed": df_b, "pool": df_c, "resid": df_e},
            "n": {"draws": A, "seeds": B, "pools": C},
            "naive_sd_of_draw_means": float(y.mean(axis=(1, 2)).std(ddof=1)),
            "draw_means": [float(v) for v in y.mean(axis=(1, 2))],
            "seed_means": [float(v) for v in y.mean(axis=(0, 2))],
            "pool_means": [float(v) for v in y.mean(axis=(0, 1))]}


def w2():
    t0 = time.time()
    draws = list(range(N_DRAWS_VAR))
    jobs = []
    for dr in draws:
        s = map_spec("s10", dr, 0.55)
        kw, ww, dg = pore_for(WIN["d"], WIN["L"], WIN["C"], WIN["boost"])
        for sd_i, sdv in enumerate(SEEDS3):
            for p in POOL_IDS:
                jobs.append(dict(tag=f"d{dr}|s{sdv}|p{p}",
                                 cellkey=(dr, sd_i, p), pool=p, route="none",
                                 pore=dict(kw), w_phys=ww, n_reads=N_GATE,
                                 seed=sdv, map=dict(s)))
    raw = run2(jobs, "W2")
    acc = {r["cellkey"]: r["acc"] for r in raw}
    ctrl = float(np.mean([r["acc_shuffled_control"] for r in raw]))
    comp = _components(acc, draws, SEEDS3, POOL_IDS)

    # sem of sd_draw by a simple jackknife over draws
    jk = []
    for drop in draws:
        keep = [d for d in draws if d != drop]
        sub = {(keep.index(i), j, k): v for (i, j, k), v in acc.items()
               if i in keep}
        jk.append(_components(sub, keep, SEEDS3, POOL_IDS)["sd_draw"])
    jk = np.array(jk)
    sem_sd_draw = float(np.sqrt((len(jk) - 1) / len(jk)
                                * ((jk - jk.mean()) ** 2).sum()))
    rows = [{"draw": d, "acc_mean_over_seeds_and_pools": comp["draw_means"][d],
             "is_the_historical_map": bool(d == 0)} for d in draws]
    detail = {**comp, "rows": rows, "control": ctrl, "seeds": SEEDS3,
              "map_family": "s10 (the historical map family; draw 0 IS "
                            "levels.level_table at seed 1337)",
              "sem_sd_draw_jackknife": sem_sd_draw,
              "sd_pool_V1_prior": SD_POOL_V1, "sd_seed_V1_prior": SD_SEED_V1,
              "ratio_draw_over_pool":
                  float(comp["sd_draw"] / max(comp["sd_pool"], 1e-12)),
              "ratio_draw_over_seed":
                  float(comp["sd_draw"] / max(comp["sd_seed"], 1e-12)),
              "unresolved_against_gate":
                  bool(abs(comp["sd_draw"] - SD_POOL_V1) <= 2 * sem_sd_draw),
              "reading":
                  "pool and seed variance are MEASUREMENT noise: more pools "
                  "and more seeds shrink them as 1/sqrt(n). The draw component "
                  "is the pore's own k-mer map. Averaging over maps describes "
                  "a POPULATION of pores; it does not shrink the uncertainty "
                  "about the one pore on the bench."}
    record("W2", "Q8", comp["sd_draw"], SD_POOL_V1, detail, rows=rows,
           no_artefact_check=True, sd_pool=comp["sd_pool"],
           sd_seed=comp["sd_seed"], n_pools=len(POOL_IDS),
           note=f"crossed {N_DRAWS_VAR} draws x {len(SEEDS3)} seeds x "
                f"{len(POOL_IDS)} pools: sd_draw {comp['sd_draw']:.4f} "
                f"+-{sem_sd_draw:.4f} (jackknife), sd_pool "
                f"{comp['sd_pool']:.4f}, sd_seed {comp['sd_seed']:.4f}, "
                f"sd_resid {comp['sd_resid']:.4f}; grand mean "
                f"{comp['grand_mean']:.4f}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _main_effect_map(tab, axis, lo, hi):
    """Per-map main effect of one factor, averaged over the other three."""
    idx = {"d": 0, "L": 1, "C": 2, "b": 3}[axis]
    grids = {"d": D_LEVELS, "L": L_LEVELS, "C": C_LEVELS, "b": B_LEVELS}
    others = [k for k in ("d", "L", "C", "b") if k != axis]
    diffs = []
    for combo in itertools.product(*[grids[k] for k in others]):
        klo, khi = [None] * 4, [None] * 4
        klo[idx], khi[idx] = lo, hi
        for k, v in zip(others, combo):
            j = {"d": 0, "L": 1, "C": 2, "b": 3}[k]
            klo[j] = khi[j] = v
        diffs.append(tab[tuple(khi)] - tab[tuple(klo)])
    return float(np.mean(diffs))


def w3():
    t0 = time.time()
    jobs, meta = [], {}
    for dr in range(N_DRAWS_ABL):
        for d, L, C, b in itertools.product(D_LEVELS, L_LEVELS, C_LEVELS,
                                            B_LEVELS):
            s = map_spec("s10", dr, 0.55)
            kw, ww, dg = pore_for(d, L, C, b)
            ck = (dr, d, L, C, b)
            meta[ck] = dg
            for p in POOL_IDS:
                jobs.append(dict(tag=f"d{dr}|{d}|{L}|{C}|{b}|p{p}", cellkey=ck,
                                 pool=p, route="none", pore=dict(kw),
                                 w_phys=ww, n_reads=N_SWEEP, seed=SEED,
                                 map=dict(s)))
    c = cells(run2(jobs, "W3"))

    lv_lo_hi = {"d": (5.0, 1.5), "L": (2.04, 1.36), "C": (1.0, 4.0),
                "b": (1.0, 3.0)}
    names = {"d": "pore diameter 5.0 -> 1.5 nm",
             "L": "sensing length 2.04 -> 1.36 nm",
             "C": "salt 1 -> 4 M ($0.15)",
             "b": "s_b boost 1 -> 3 (ASSUMED)"}
    klass = {"d": "hard", "L": "hard", "C": "cheap", "b": "assumption"}
    per_map, cellrows = [], []
    for dr in range(N_DRAWS_ABL):
        tab = {(d, L, C, b): c[(dr, d, L, C, b)]["acc"]
               for d, L, C, b in itertools.product(D_LEVELS, L_LEVELS,
                                                   C_LEVELS, B_LEVELS)}
        eff = {ax: _main_effect_map(tab, ax, lo, hi)
               for ax, (lo, hi) in lv_lo_hi.items()}
        order = sorted(eff, key=lambda k: -eff[k])
        per_map.append({"draw": dr, **{f"eff_{k}": v for k, v in eff.items()},
                        "ranking": [names[k] for k in order],
                        "top": names[order[0]], "top_class": klass[order[0]],
                        "geometry_first": bool(order[0] in ("d", "L")),
                        "acc_at_winner": c[(dr, 1.5, 1.36, 4.0, 3.0)]["acc"]})
        for key in itertools.product(D_LEVELS, L_LEVELS, C_LEVELS, B_LEVELS):
            v = c[(dr, *key)]
            cellrows.append({"draw": dr, "d_nm": key[0], "L_eff_nm": key[1],
                             "c_molar": key[2], "boost": key[3],
                             "acc": v["acc"], "sd_pool": v["sd_pool"],
                             "sem_pool": v["sem_pool"], "ctrl": v["ctrl"],
                             "beats_control": v["beats_control"],
                             "physical": v["physical"],
                             "decoder_matched": True})

    summ = []
    for ax in ("d", "L", "C", "b"):
        a = np.array([m[f"eff_{ax}"] for m in per_map])
        summ.append({"factor": names[ax], "axis": ax, "class": klass[ax],
                     "effect_mean_over_maps": float(a.mean()),
                     "sd_over_maps": float(a.std(ddof=1)),
                     "sem_over_maps": float(a.std(ddof=1) / np.sqrt(len(a))),
                     "min": float(a.min()), "max": float(a.max()),
                     "n_maps": len(a)})
    summ.sort(key=lambda z: -z["effect_mean_over_maps"])
    top, second = summ[0], summ[1]
    sep = ((top["effect_mean_over_maps"] - second["effect_mean_over_maps"])
           / max(np.hypot(top["sem_over_maps"], second["sem_over_maps"]),
                 1e-12))
    geom_first = float(np.mean([m["geometry_first"] for m in per_map]))
    salt = next(s for s in summ if s["axis"] == "C")
    geom = (next(s for s in summ if s["axis"] == "d")["effect_mean_over_maps"]
            + next(s for s in summ if s["axis"] == "L")["effect_mean_over_maps"])
    detail = {"per_map": per_map, "summary": summ, "cells": cellrows,
              "dominant": top["factor"], "dominant_class": top["class"],
              "separation_from_second_in_sem_over_maps": float(sep),
              "fraction_of_maps_with_geometry_first": geom_first,
              "ranking_identical_across_all_maps":
                  bool(len({tuple(m["ranking"]) for m in per_map}) == 1),
              "distinct_rankings": sorted({tuple(m["ranking"])
                                           for m in per_map}),
              "salt_effect_over_maps": salt["effect_mean_over_maps"],
              "geometry_effect_d_plus_L": float(geom),
              "geometry_over_salt":
                  float(geom / max(salt["effect_mean_over_maps"], 1e-12)),
              "levels": {"d": D_LEVELS, "L_eff": L_LEVELS, "C": C_LEVELS,
                         "boost": B_LEVELS},
              "note": "every arm here is decoder-EXACT (w = 4 and w = 6 with a "
                      "4**w HMM on its own window), so no row is the "
                      "mismatched-decoder artefact that forced H3's "
                      "withdrawal. That also means the 3.4 nm arm that gave "
                      "Q1c its +0.3403 is NOT in this design: it cannot be "
                      "measured without a mismatched decoder.",
              "q1c_comparison": {
                  "q1c_dominant": "sensing length 3.4 -> 1.4 nm (+0.3403, "
                                  "decoder-MISMATCHED at the long end)",
                  "q1c_matched_length_effect": 0.02729,
                  "q1c_salt": 0.18808, "q1c_boost": 0.20201,
                  "q1c_diameter": 0.03443}}
    record("W3", "Q8", None, None, detail, rows=summ, no_artefact_check=True,
           sd_pool=float(np.mean([r["sd_pool"] for r in cellrows])),
           n_pools=len(POOL_IDS),
           note=f"ablation over {N_DRAWS_ABL} maps: dominant factor is "
                f"{top['factor']} at {top['effect_mean_over_maps']:+.4f} "
                f"+-{top['sem_over_maps']:.4f} (sd over maps "
                f"{top['sd_over_maps']:.4f}), {sep:.1f} sem clear of "
                f"{second['factor']}; geometry ranks first in "
                f"{100*geom_first:.0f}% of maps",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def w4(w2d=None, w1d=None):
    t0 = time.time()
    w2d = w2d or _get("W2")
    x5 = _get("X5")
    if w2d is None:
        raise RuntimeError("W4 needs W2's crossed design")
    dm = np.array(w2d["draw_means"], dtype=float)
    pct_s10 = float(100.0 * (dm < dm[0]).sum() / len(dm))
    out = {"s10_family": {
        "draw_means": [float(v) for v in dm],
        "draw0": float(dm[0]),
        "percentile_of_draw0": pct_s10,
        "mean": float(dm.mean()), "sd": float(dm.std(ddof=1)),
        "min": float(dm.min()), "max": float(dm.max()),
        "draw0_minus_mean": float(dm[0] - dm.mean()),
        "draw0_favourable": bool(pct_s10 >= 75.0)}}
    if x5 and x5.get("X5a"):
        a10 = np.array([r["acc_session10_path"] for r in x5["X5a"]["rows"]])
        asp = np.array([r["acc_spanning_path"] for r in x5["X5a"]["rows"]])
        for name, arr in (("s10_family_X5", a10), ("span_family_X5", asp)):
            out[name] = {
                "draw_means": [float(v) for v in arr], "draw0": float(arr[0]),
                "percentile_of_draw0":
                    float(100.0 * (arr < arr[0]).sum() / len(arr)),
                "mean": float(arr.mean()), "sd": float(arr.std(ddof=1)),
                "min": float(arr.min()), "max": float(arr.max())}
    sd_d, sd_s, sd_p = w2d["sd_draw"], w2d["sd_seed"], w2d["sd_pool"]
    tot = float(np.sqrt(sd_d ** 2 + sd_s ** 2 + sd_p ** 2
                        + w2d["var_resid"]))
    headline = float(w2d["grand_mean"])
    n_d, n_s, n_p = (w2d["n"]["draws"], w2d["n"]["seeds"], w2d["n"]["pools"])
    sem_headline = float(np.sqrt(sd_d ** 2 / n_d + sd_s ** 2 / n_s
                                 + sd_p ** 2 / n_p
                                 + w2d["var_resid"] / (n_d * n_s * n_p)))
    detail = {
        **out,
        "re_anchored_headline": headline,
        "re_anchored_sem": sem_headline,
        "components": {"sd_draw_level_map": sd_d, "sd_seed_channel": sd_s,
                       "sd_pool_molecules": sd_p,
                       "sd_residual_interaction": w2d["sd_resid"]},
        "total_sd_of_a_single_measurement": tot,
        "old_headline": HEADLINE_OLD,
        "old_error_bar_as_quoted": f"+-{SD_POOL_V1:.4f} (pool sd only)",
        "what_it_should_have_been":
            f"0.9097 +-{tot:.4f} for ONE pore's single measurement, of which "
            f"+-{sd_d:.4f} is the level-map draw that no session before this "
            f"one measured; the number quoted was +-{SD_POOL_V1:.4f}",
        "understatement_factor": float(tot / SD_POOL_V1),
        "single_pore_statement":
            "the honest statement about ONE fabricated pore is "
            f"{headline:.4f} +-{sd_d:.4f} (map) with a measurement error of "
            f"+-{sd_p/np.sqrt(n_p):.4f}; the map term does not shrink with "
            "more reads, more pools or more seeds",
        "lottery_from_W1": (w1d or _get("W1") or {}).get(
            "fraction_of_maps_clearing_090"),
    }
    record("W4", "Q8", headline, HEADLINE_OLD, detail,
           rows=[{"draw": i, "acc": float(v),
                  "historical": bool(i == 0)} for i, v in enumerate(dm)],
           no_artefact_check=True, sd_pool=sd_p, sd_seed=sd_s,
           n_pools=len(POOL_IDS),
           note=f"draw 0 (the map sessions 6-12 used) sits at the "
                f"{pct_s10:.0f}th percentile of {len(dm)} draws; re-anchored "
                f"headline {headline:.4f} +-{sem_headline:.4f} (sem over all "
                f"three components), single-measurement sd {tot:.4f} against "
                f"the +-{SD_POOL_V1:.4f} twelve sessions quoted",
           t_wall=time.time() - t0)
    return detail


def main():
    register()
    out = {}
    out["W0"] = w0()
    out["W1"] = w1()
    out["W2"] = w2()
    out["W3"] = w3()
    out["W4"] = w4(out["W2"], out["W1"])
    return out


if __name__ == "__main__":
    main()
