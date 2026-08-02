"""Q5 robustness, the anti-self-deception audits, Q6 staged plan, Q7 extras."""
from __future__ import annotations

import itertools
import time

import numpy as np

from src.s10.partB import sp
from src.s11.reads11 import pool as _pool
from src.s12.coherent import cells, coherent_pore, run
from src.s12.common12 import (POOL_IDS, N_POOLS, RES12, SEED, log, record,
                              wilson, write_json)
from src.s12.queue_impl import (ARCH_COST, BREAKTHROUGH_DELTA, N_GATE, WIN,
                                _arch_job, _interp_cross)

OAT_FACTORS = ["d", "L_eff", "C", "boost"]
OAT_LEDGER = ["i_open", "blockade", "spread_frac", "i_white", "f_c",
              "v_bases", "dwell_cv", "mult_frac", "nc_block_exp"]
LHS_LEDGER = {
    "mult_frac": (0.0, 1.0), "f_c_mult": (0.25, 4.0), "i_white": (0.04, 0.15),
    "blockade_mult": (0.5, 1.0), "nc_block_exp": (0.0, 1.0),
    "dwell_cv": (0.40, 1.40), "v_bases": (300.0, 3000.0),
    "d": (1.2, 3.0), "L_eff": (1.0, 4.0), "C": (1.0, 4.6),
}
SOBOL_KEYS = list(LHS_LEDGER) + ["pool", "dummy_inert"]


def _win_pore(**over):
    kw, w_phys, dg = coherent_pore(over.pop("d", WIN["d"]),
                                   over.pop("L_eff", WIN["L"]),
                                   over.pop("C", WIN["C"]),
                                   over.pop("boost", WIN["boost"]))
    kw.update(over)
    return kw, w_phys, dg


# ===========================================================================
# S1 -- OAT
# ===========================================================================
def s1():
    t0 = time.time()
    base_kw, base_w, _ = _win_pore()
    jobs = [dict(tag=f"base|p{p}", cellkey=("base", 1.0), pool=p,
                 route="none", pore=dict(base_kw), w_phys=base_w,
                 spanning=True, n_reads=N_GATE, seed=SEED) for p in POOL_IDS]
    for f in OAT_FACTORS:
        nominal = {"d": WIN["d"], "L_eff": WIN["L"], "C": WIN["C"],
                   "boost": WIN["boost"]}[f]
        for mult in (0.5, 1.5):
            kw, wp, _ = _win_pore(**{f: nominal * mult})
            for p in POOL_IDS:
                jobs.append(dict(tag=f"{f}x{mult}|p{p}", cellkey=(f, mult),
                                 pool=p, route="none", pore=dict(kw),
                                 w_phys=wp, spanning=True, n_reads=N_GATE,
                                 seed=SEED))
    for f in OAT_LEDGER:
        for mult in (0.5, 1.5):
            kw = dict(base_kw)
            v = kw[f] * mult
            if f == "mult_frac":
                v = float(np.clip(v, 0.0, 1.0))
            if f == "nc_block_exp":
                v = float(np.clip(kw[f] + (0.5 if mult > 1 else 0.0), 0, 1))
            if f == "blockade":
                v = float(np.clip(v, 0.02, 0.95))
            kw[f] = v
            for p in POOL_IDS:
                jobs.append(dict(tag=f"{f}x{mult}|p{p}", cellkey=(f, mult),
                                 pool=p, route="none", pore=dict(kw),
                                 w_phys=base_w, spanning=True,
                                 n_reads=N_GATE, seed=SEED))
    c = cells(run(jobs, "S1"))
    base = c[("base", 1.0)]["acc"]
    rows = []
    for key, v in c.items():
        f, mult = key
        rows.append({"parameter": f, "multiplier": mult, "acc": v["acc"],
                     "sem_pool": v["sem_pool"], "sd_pool": v["sd_pool"],
                     "delta_vs_base": v["acc"] - base,
                     "ctrl": v["ctrl"],
                     "beats_control": v["beats_control"]})
    rows.sort(key=lambda z: z["acc"])
    worst = rows[0]
    swings = {}
    for f in OAT_FACTORS + OAT_LEDGER:
        a = [r["acc"] for r in rows if r["parameter"] == f]
        if a:
            swings[f] = float(max(a) - min(a))
    detail = {"rows": rows, "base": base, "worst": worst,
              "swing_by_parameter": dict(sorted(swings.items(),
                                                key=lambda z: -z[1])),
              "n_below_0.90": sum(1 for r in rows if r["acc"] < 0.90),
              "n_arms": len(rows)}
    record("S1", "Q5", worst["acc"], base, detail, rows=rows,
           no_artefact_check=True, sd_pool=worst["sd_pool"],
           n_pools=len(POOL_IDS),
           note=f"worst OAT arm {worst['parameter']} x{worst['multiplier']} -> "
                f"{worst['acc']:.4f} (base {base:.4f}); "
                f"{detail['n_below_0.90']}/{len(rows)} arms fall below 0.90",
           t_wall=time.time() - t0)
    return detail


# ===========================================================================
# S2 -- Latin hypercube P(spec works)
# ===========================================================================
def _lhs(n, k, rng):
    u = np.empty((n, k))
    for j in range(k):
        u[:, j] = (rng.permutation(n) + rng.random(n)) / n
    return u


def s2(n_draws=1000, n_reads=16):
    t0 = time.time()
    keys = list(LHS_LEDGER)
    out = {}
    rows_all = []
    for boost in (3.0, 1.5):
        rng = np.random.default_rng(SEED + int(boost * 10))
        u = _lhs(n_draws, len(keys) + 1, rng)
        jobs = []
        for i in range(n_draws):
            p = {k: LHS_LEDGER[k][0] + u[i, j] * (LHS_LEDGER[k][1]
                                                  - LHS_LEDGER[k][0])
                 for j, k in enumerate(keys)}
            pid = int(min(N_POOLS - 1, np.floor(u[i, len(keys)] * N_POOLS)))
            kw, wp, _ = coherent_pore(p["d"], p["L_eff"], p["C"], boost)
            kw.update(mult_frac=p["mult_frac"], i_white=p["i_white"],
                      nc_block_exp=p["nc_block_exp"],
                      dwell_cv=p["dwell_cv"], v_bases=p["v_bases"],
                      f_c=kw["f_c"] * p["f_c_mult"],
                      blockade=float(np.clip(kw["blockade"]
                                             * p["blockade_mult"],
                                             0.02, 0.95)))
            jobs.append(dict(tag=f"b{boost}|{i}", cellkey=(boost, i),
                             pool=pid, route="none", pore=kw, w_phys=wp,
                             spanning=True, n_reads=n_reads, seed=SEED + i))
        rr = run(jobs, f"S2-boost{boost}")
        accs = np.array([x["acc"] for x in rr])
        ctrls = np.array([x["acc_shuffled_control"] for x in rr])
        res = {"n_draws": n_draws, "n_reads": n_reads,
               "median": float(np.median(accs)),
               "mean": float(accs.mean()),
               "mean_control": float(ctrls.mean()),
               "p05": float(np.percentile(accs, 5)),
               "p95": float(np.percentile(accs, 95))}
        for t in (0.70, 0.80, 0.90, 0.95):
            k = int((accs >= t).sum())
            lo, hi = wilson(k, len(accs))
            res[f"P_ge_{t}"] = k / len(accs)
            res[f"P_ge_{t}_ci"] = [lo, hi]
        out[f"boost_{boost}"] = res
        rows_all.append({"boost": boost, **{k: v for k, v in res.items()
                                            if not k.endswith("_ci")}})
    detail = {"cases": out, "ledger": {k: list(v) for k, v
                                       in LHS_LEDGER.items()},
              "pool_sampled_as_part_of_the_draw": True,
              "caveat": f"{n_reads} reads per draw, so each draw carries its "
                        f"own sampling noise on top of the ledger. The "
                        f"reported P is a statement about the ledger AND that "
                        f"noise, and is therefore a LOWER bound on P at "
                        f"infinite reads for thresholds above the median.",
              "rows": rows_all}
    record("S2", "Q5", out["boost_3.0"]["P_ge_0.9"],
           out["boost_1.5"]["P_ge_0.9"], detail, rows=rows_all,
           no_artefact_check=True, n_pools=N_POOLS,
           note=f"P(acc>=0.90) = {out['boost_3.0']['P_ge_0.9']:.3f} with the "
                f"x3 boost and {out['boost_1.5']['P_ge_0.9']:.3f} with x1.5; "
                f"medians {out['boost_3.0']['median']:.4f} / "
                f"{out['boost_1.5']['median']:.4f}",
           t_wall=time.time() - t0)
    return detail


# ===========================================================================
# S3 -- Sobol on the coherent parameterisation
# ===========================================================================
def _to_pore_s3(u):
    keys = list(LHS_LEDGER)
    p = {k: LHS_LEDGER[k][0] + u[j] * (LHS_LEDGER[k][1] - LHS_LEDGER[k][0])
         for j, k in enumerate(keys)}
    pool = int(min(N_POOLS - 1, np.floor(u[len(keys)] * N_POOLS)))
    kw, wp, _ = coherent_pore(p["d"], p["L_eff"], p["C"], WIN["boost"])
    kw.update(mult_frac=p["mult_frac"], i_white=p["i_white"],
              nc_block_exp=p["nc_block_exp"], dwell_cv=p["dwell_cv"],
              v_bases=p["v_bases"], f_c=kw["f_c"] * p["f_c_mult"],
              blockade=float(np.clip(kw["blockade"] * p["blockade_mult"],
                                     0.02, 0.95)))
    return kw, wp, pool


def s3(N=128, n_reads=16):
    t0 = time.time()
    k = len(SOBOL_KEYS)
    rng = np.random.default_rng(SEED)
    A, B = rng.random((N, k)), rng.random((N, k))
    mats = {"A": A, "B": B}
    for i in range(k):
        M = A.copy()
        M[:, i] = B[:, i]
        mats[f"AB{i}"] = M
    jobs = []
    for name, M in mats.items():
        for j in range(N):
            kw, wp, pool = _to_pore_s3(M[j])
            jobs.append(dict(tag=f"{name}|{j}", cellkey=(name, j), mat=name,
                             idx=j, pool=pool, route="none", pore=kw,
                             w_phys=wp, spanning=True, n_reads=n_reads,
                             seed=SEED + j))
    rr = run(jobs, "S3")
    Y = {}
    for x in rr:
        Y.setdefault(x["mat"], {})[x["idx"]] = x["acc"]
    yA = np.array([Y["A"][j] for j in range(N)])
    yB = np.array([Y["B"][j] for j in range(N)])
    varY = float(np.var(np.concatenate([yA, yB])))
    boot = np.random.default_rng(SEED + 5)
    rows = []
    for i in range(k):
        yAB = np.array([Y[f"AB{i}"][j] for j in range(N)])
        s1v = float(np.mean(yB * (yAB - yA)) / max(varY, 1e-12))
        st = float(np.mean((yA - yAB) ** 2) / (2 * max(varY, 1e-12)))
        bs = []
        for _ in range(400):
            ix = boot.integers(0, N, N)
            v = float(np.var(np.concatenate([yA[ix], yB[ix]])))
            bs.append(float(np.mean((yA[ix] - yAB[ix]) ** 2)
                            / (2 * max(v, 1e-12))))
        lo, hi = np.percentile(bs, [2.5, 97.5])
        rows.append({"parameter": SOBOL_KEYS[i], "S1_first_order": s1v,
                     "ST_total_effect": st, "ST_ci_lo": float(lo),
                     "ST_ci_hi": float(hi),
                     "interaction_share": float(max(st - s1v, 0.0))})
    rows.sort(key=lambda z: -z["ST_total_effect"])
    dummy = next(r for r in rows if r["parameter"] == "dummy_inert")
    for i, r in enumerate(rows):
        r["rank"] = i + 1
        r["above_noise_floor"] = bool(r["ST_ci_lo"] > dummy["ST_ci_hi"])
    poolr = next(r for r in rows if r["parameter"] == "pool")
    detail = {"rows": rows, "N": N, "n_reads": n_reads,
              "n_evaluations": (k + 2) * N, "var_Y": varY,
              "mean_acc": float(yA.mean()),
              "noise_floor_dummy_ST": dummy["ST_total_effect"],
              "noise_floor_dummy_ci": [dummy["ST_ci_lo"], dummy["ST_ci_hi"]],
              "pool_ST": poolr["ST_total_effect"], "pool_rank": poolr["rank"],
              "n_above_floor": sum(1 for r in rows if r["above_noise_floor"]
                                   and r["parameter"] != "dummy_inert")}
    record("S3", "Q5", None, None, detail, rows=rows, n_pools=N_POOLS,
           note=f"top: {rows[0]['parameter']} S_T={rows[0]['ST_total_effect']:.4f}; "
                f"pool rank {poolr['rank']} S_T={poolr['ST_total_effect']:.4f}; "
                f"floor (dummy) {dummy['ST_total_effect']:.4f}; "
                f"{detail['n_above_floor']} factors clear it",
           t_wall=time.time() - t0)
    return detail


MEASUREMENTS = {
    "d": ("open-pore conductance plus blocked-level depth on the fabricated "
          "pore (H6 shows G alone is degenerate with L_eff)",
          "pore + flow cell + TIA + ADC", 295, 4),
    "L_eff": ("same measurement as d -- the PAIR (G, blockade depth) resolves "
              "both; no electron microscope needed",
              "pore + flow cell + TIA + ADC", 295, 4),
    "boost": ("blocked-level histogram on a known template; s_b is its sd "
              "over its mean", "pore + flow cell + TIA + ADC + template",
              295, 6),
    "mult_frac": ("open-pore PSD at 2-3 bias voltages, fit n in S_I ~ V^n",
                  "+ settable bias DAC", 310, 4),
    "f_c_mult": ("open-pore noise PSD at the working bias",
                 "pore + flow cell + TIA + ADC", 295, 3),
    "C": ("none needed -- it is a knob, not an unknown", "-", 0, 0),
    "blockade_mult": ("blocked-level mean on a known template",
                      "pore + flow cell + TIA + ADC + template", 295, 6),
    "nc_block_exp": ("open-pore PSD against blocked-level PSD",
                     "pore + flow cell + TIA + ADC + template", 295, 6),
    "dwell_cv": ("dwell-time histogram from the same template run",
                 "pore + flow cell + TIA + ADC + template", 295, 6),
    "v_bases": ("event duration histogram from the same run",
                "pore + flow cell + TIA + ADC + template", 295, 6),
    "i_white": ("amplifier noise floor with the cell disconnected",
                "TIA + ADC only", 150, 1),
}
ASSUMED_PARAMS = {"boost", "mult_frac", "nc_block_exp", "d", "L_eff",
                  "blockade_mult", "f_c_mult", "dwell_cv"}


def s4(s3d):
    t0 = time.time()
    rows = []
    for r in s3d["rows"]:
        p = r["parameter"]
        if p in ("pool", "dummy_inert"):
            continue
        m = MEASUREMENTS.get(p, ("not enumerated", "-", 0, 0))
        rows.append({"parameter": p, "assumed": p in ASSUMED_PARAMS,
                     "ST_total_effect": r["ST_total_effect"],
                     "above_noise_floor": r["above_noise_floor"],
                     "measurement": m[0], "bom_subset": m[1], "usd": m[2],
                     "hours": m[3]})
    assumed = [r for r in rows if r["assumed"]]
    top3 = assumed[:3]
    detail = {"rows": rows, "top3_assumed": top3,
              "cheapest_resolving_all_top3":
                  max([r["usd"] for r in top3]) if top3 else None,
              "note": "ranking is S3's, restricted to parameters marked "
                      "ASSUMED; the cost column is the minimum BOM subset that "
                      "makes the measurement, not an incremental cost."}
    record("S4", "Q5", None, None, detail, rows=rows, n_pools=N_POOLS,
           note="; ".join(f"{r['parameter']} S_T={r['ST_total_effect']:.4f} "
                          f"(${r['usd']})" for r in top3),
           t_wall=time.time() - t0)
    return detail


# ===========================================================================
# AUDITS
# ===========================================================================
def x1(k3d=None):
    t0 = time.time()
    arms = {}
    kw, wp, _ = coherent_pore(WIN["d"], WIN["L"], WIN["C"], WIN["boost"])
    arms["winner"] = (dict(kw), wp, True)
    arms["session-8 spec"] = (sp(mult_frac=1.0), 4, False)
    if k3d is not None:
        from src.s12.queue_q34 import salt_pore
        b = k3d["best"]
        kw2, wp2, _ = salt_pore(b["d_nm"], b["L_eff_nm"], b["c_molar"],
                                b["salt"], WIN["boost"])
        arms["best joint point"] = (dict(kw2), wp2, True)
    jobs = []
    for name, (kwx, wpx, span) in arms.items():
        for blind in (False, True):
            for p in POOL_IDS:
                jobs.append(dict(tag=f"{name}|{blind}|p{p}",
                                 cellkey=(name, blind), pool=p, route="none",
                                 pore=dict(kwx), w_phys=wpx, spanning=span,
                                 n_reads=N_GATE, seed=SEED, blind=blind,
                                 detrend=True))
    c = cells(run(jobs, "X1"))
    rows = []
    for name in arms:
        o, b = c[(name, False)], c[(name, True)]
        rows.append({"configuration": name, "acc_oracle": o["acc"],
                     "acc_blind": b["acc"], "drop": o["acc"] - b["acc"],
                     "sem_pool_oracle": o["sem_pool"],
                     "sem_pool_blind": b["sem_pool"],
                     "ctrl_blind": b["ctrl"],
                     "blind_beats_its_control": b["beats_control"]})
    worst = max(rows, key=lambda z: z["drop"])
    detail = {"rows": rows, "worst": worst,
              "what_the_oracle_provides":
                  "`mchannel.prepare` -> `oracle_calibration(xn, clean)` gives "
                  "the decoder (sigma, scale, shift) fitted against the "
                  "simulator's TRUE clean level sequence, and "
                  "`prep_stats(oracle=True)` fits its noise model to the TRUE "
                  "residual. Sessions 6-12 all use it.",
              "blind_arm_is_generous":
                  "detrend + median/MAD, sigma clipped to [0.05, 0.95], scale "
                  "floored at 0.2 -- every choice made in the blind arm's "
                  "favour, so this UNDERSTATES the oracle's contribution.",
              "consequence":
                  "if the drop is large, every accuracy number in sessions "
                  "6-12 is conditional on a calibration a real instrument does "
                  "not get for free, and the headline should be quoted with "
                  "that condition attached."}
    record("X1", "audit", worst["drop"], 0.0, detail, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note="; ".join(f"{r['configuration']}: oracle {r['acc_oracle']:.4f} "
                          f"-> blind {r['acc_blind']:.4f} "
                          f"(drop {r['drop']:+.4f})" for r in rows),
           t_wall=time.time() - t0)
    return detail


def x2(configs):
    """configs: list of (name, pore_kw, w_phys, spanning, measured_acc)."""
    t0 = time.time()
    jobs = []
    for name, kwx, wpx, span, _ in configs:
        for p in POOL_IDS:
            jobs.append(dict(tag=f"{name}|p{p}", cellkey=name, pool=p,
                             route="none", pore=dict(kwx), w_phys=wpx,
                             spanning=span, n_reads=N_GATE, seed=SEED,
                             shuffle_truth=True))
    c = cells(run(jobs, "X2"))
    rows = []
    for name, _, _, _, acc in configs:
        v = c[name]
        rows.append({"configuration": name, "measured_acc": acc,
                     "acc_with_shuffled_truth": v["acc"],
                     "own_shuffled_control": v["ctrl"],
                     "excess_over_chance": v["acc"] - v["ctrl"],
                     "sem_pool": v["sem_pool"]})
    metric = float(max(r["excess_over_chance"] for r in rows))
    detail = {"rows": rows, "criterion": "decoding a trace built from a "
                                         "DIFFERENT sequence than the one "
                                         "scored against must collapse to "
                                         "chance",
              "audited": [r["configuration"] for r in rows]}
    record("X2", "audit", metric, 0.05, detail, rows=rows,
           lower_is_better=True, n_pools=len(POOL_IDS),
           note=f"max excess over chance with shuffled truth = {metric:.4f} "
                f"across {len(rows)} audited configurations",
           t_wall=time.time() - t0)
    return detail


def x3(g1d, s1d):
    t0 = time.time()
    flags = []
    cellrows = g1d["cells"]
    for f, (lo, hi) in (("c_molar", (1.0, 4.0)), ("boost", (1.0, 3.0)),
                        ("d_nm", (5.0, 1.5)), ("L_eff_nm", (2.0, 1.4))):
        others = [k for k in ("d_nm", "L_eff_nm", "c_molar", "boost")
                  if k != f]
        signs = []
        for r in cellrows:
            if r[f] != hi:
                continue
            match = [q for q in cellrows if q[f] == lo
                     and all(q[o] == r[o] for o in others)]
            if match:
                signs.append(np.sign(r["acc"] - match[0]["acc"]))
        if signs and abs(sum(signs)) == len(signs):
            flags.append({"factor": f, "n_cells": len(signs),
                          "direction": "helps" if signs[0] > 0 else "hurts",
                          "uniform": True})
    detail = {"uniform_factors": flags,
              "criterion": "same sign of effect in 100% of the factorial's "
                           "matched cell pairs",
              "reading": "a flag is a prompt to look, not a verdict: a factor "
                         "can be uniformly helpful over a range that simply "
                         "does not contain its saturation point. What it rules "
                         "OUT is the claim that the range explored has "
                         "captured the trade-off.",
              "oat_arms_below_base": s1d["n_below_0.90"]}
    record("X3", "audit", float(len(flags)), 0.0, detail, rows=flags,
           no_artefact_check=True,
           note=f"{len(flags)} factors help or hurt at EVERY setting of the "
                f"others: {[f['factor'] for f in flags]}",
           t_wall=time.time() - t0)
    return detail


def x4(sweeps):
    """sweeps: {name: (xs, ys, 'expected direction')}"""
    t0 = time.time()
    rows = []
    for name, (xs, ys, direction) in sweeps.items():
        d = np.diff(np.asarray(ys, dtype=float))
        mono_up = bool(np.all(d >= -1e-12))
        mono_dn = bool(np.all(d <= 1e-12))
        rows.append({"sweep": name, "n_points": len(xs),
                     "monotone_increasing": mono_up,
                     "monotone_decreasing": mono_dn,
                     "has_interior_turning_point":
                         bool(not mono_up and not mono_dn),
                     "range": [float(min(ys)), float(max(ys))],
                     "expected": direction,
                     "FLAG_missing_physics": bool((mono_up or mono_dn)
                                                  and direction == "expect a "
                                                                   "turning "
                                                                   "point")})
    flagged = [r["sweep"] for r in rows if r["FLAG_missing_physics"]]
    detail = {"rows": rows, "flagged": flagged,
              "rule": "a clean monotone win with no countervailing term is a "
                      "missing-physics bug until proven otherwise"}
    record("X4", "audit", float(len(flagged)), 0.0, detail, rows=rows,
           no_artefact_check=True,
           note=f"{len(flagged)} sweeps monotone where a turning point was "
                f"expected: {flagged}",
           t_wall=time.time() - t0)
    return detail


# ===========================================================================
# Q6 -- the plan
# ===========================================================================
def p1():
    t0 = time.time()
    detail = {
        "cbd_requirement": "up to +-20 V across the membrane with sub-nA "
                           "current sensing to detect the breakdown event "
                           "[EXTERNAL EVIDENCE: Kwok / Tabard-Cossa, PLoS ONE "
                           "2014 and follow-ups]",
        "sensing_requirement": "+-200 mV bias with pA-resolution, low-noise "
                               "transimpedance at ~0.06 pA/rtHz and 16 kS/s",
        "conflict": "the two jobs are at opposite ends of BOTH axes. A TIA "
                    "sized for pA resolution has a feedback resistor of order "
                    "500 M-1 G-ohm; 20 V across that path is far outside its "
                    "input range and would saturate or damage it. And a "
                    "20 V-capable driver cannot also present the low input "
                    "capacitance the pA path needs.",
        "resolution": "they do not need to be simultaneous. CBD happens once, "
                      "before any sequencing, in the same flow cell and the "
                      "same electrolyte. A relay or a manual 2-pole switch "
                      "between an HV source and the TIA input is sufficient, "
                      "with the TIA input clamped while the HV path is live.",
        "bom_delta": [
            {"item": "HV source, 0-30 V, current-limited (bench supply or a "
                     "boost module + op-amp buffer)", "usd": 25},
            {"item": "series resistor + sub-nA sensing (measure across a "
                     "1 M-ohm series resistor with the existing ADC)",
             "usd": 5},
            {"item": "DPDT relay or manual switch + TIA input clamp diodes",
             "usd": 10},
        ],
        "delta_usd_total": 40,
        "verdict": "ONE RIG, +$40. The $295 core rig cannot do CBD as-is, but "
                   "the addition is a switch and a bench supply, not a second "
                   "instrument. Prices ASSUMED, carried from session 9's BOM "
                   "conventions.",
        "revised_stage0_cost": 295 + 40 + 20}
    record("P1", "Q6", 40.0, 0.0, detail, rows=detail["bom_delta"],
           no_artefact_check=True,
           note="one rig can do both jobs sequentially with a +$40 HV path and "
                "a switch; simultaneous operation is impossible and "
                "unnecessary",
           t_wall=time.time() - t0)
    return detail


# ===========================================================================
# Q7 -- opportunistic
# ===========================================================================
def o1():
    t0 = time.time()
    cvs = [0.4, 0.6, 0.75, 1.0, 1.2, 1.4]
    jobs = []
    for cv in cvs:
        kw, wp, _ = _win_pore()
        kw["dwell_cv"] = cv
        for p in POOL_IDS:
            jobs.append(dict(tag=f"cv{cv}|p{p}", cellkey=cv, pool=p,
                             route="none", pore=dict(kw), w_phys=wp,
                             spanning=True, n_reads=N_GATE, seed=SEED))
    c = cells(run(jobs, "O1"))
    rows = [{"dwell_cv": cv, "acc": c[cv]["acc"], "sem_pool": c[cv]["sem_pool"],
             "ctrl": c[cv]["ctrl"]} for cv in cvs]
    slope = float(np.polyfit([r["dwell_cv"] for r in rows],
                             [r["acc"] for r in rows], 1)[0])
    detail = {"rows": rows, "slope_acc_per_unit_cv": slope,
              "cost_cv0.4_to_1.4": rows[0]["acc"] - rows[-1]["acc"],
              "reading": "the amplitude channel is unchanged across this "
                         "sweep, so any accuracy dependence is the dwell "
                         "channel acting through the decoder's duration model"}
    record("O1", "Q7", slope, 0.0, detail, rows=rows, no_artefact_check=True,
           n_pools=len(POOL_IDS),
           note=f"accuracy falls {slope:+.4f} per unit dwell_cv at the winner; "
                f"CV 0.4 -> 1.4 costs "
                f"{rows[0]['acc'] - rows[-1]['acc']:+.4f}",
           t_wall=time.time() - t0)
    return detail


def _homopolymer_fraction(read, min_run=3):
    r = np.asarray(read)
    runs, n = [], 1
    for i in range(1, len(r)):
        if r[i] == r[i - 1]:
            n += 1
        else:
            runs.append(n)
            n = 1
    runs.append(n)
    return float(sum(x for x in runs if x >= min_run) / max(len(r), 1)), \
        int(max(runs))


def o2():
    t0 = time.time()
    arms = {"winner": (_win_pore()[0], _win_pore()[1], True),
            "session-8 spec": (sp(mult_frac=1.0), 4, False)}
    jobs = []
    for name, (kw, wp, span) in arms.items():
        for p in POOL_IDS:
            jobs.append(dict(tag=f"{name}|p{p}", cellkey=name, pool=p,
                             route="none", pore=dict(kw), w_phys=wp,
                             spanning=span, n_reads=N_GATE, seed=SEED,
                             return_per_read=True))
    rr = run(jobs, "O2")
    rows = []
    for name in arms:
        xs = [x for x in rr if x["cellkey"] == name]
        fr, mx, ac = [], [], []
        for x in xs:
            reads = _pool(x["pool"])[:N_GATE]
            for read, a in zip(reads, x["per_read_acc"]):
                f, m = _homopolymer_fraction(read)
                fr.append(f)
                mx.append(m)
                ac.append(a)
        fr, mx, ac = np.array(fr), np.array(mx), np.array(ac)
        bins = [(0, 4), (4, 5), (5, 6), (6, 7), (7, 99)]
        per_bin = []
        for lo, hi in bins:
            m = (mx >= lo) & (mx < hi)
            if m.sum() >= 20:
                per_bin.append({"max_run_lo": lo, "max_run_hi": hi,
                                "n_reads": int(m.sum()),
                                "acc": float(ac[m].mean()),
                                "sem": float(ac[m].std(ddof=1)
                                             / np.sqrt(m.sum()))})
        slope = float(np.polyfit(fr, ac, 1)[0]) if len(fr) > 10 else None
        rows.append({"configuration": name, "n_reads_total": int(len(ac)),
                     "acc_overall": float(ac.mean()),
                     "slope_acc_per_homopolymer_fraction": slope,
                     "by_max_run_length": per_bin})
    detail = {"rows": rows,
              "definition": "homopolymer fraction = share of a read's bases "
                            "inside runs of length >= 3; reads binned by their "
                            "LONGEST run",
              "reading": "a steep negative slope means the homopolymer "
                         "ceiling, not the noise floor, is what limits this "
                         "operating point"}
    record("O2", "Q7", None, None, detail, rows=rows, n_pools=len(POOL_IDS),
           note="; ".join(f"{r['configuration']} slope "
                          f"{r['slope_acc_per_homopolymer_fraction']}"
                          for r in rows),
           t_wall=time.time() - t0)
    return detail


def o3(n1d):
    t0 = time.time()
    cands = []
    for r in n1d["rows"]:
        if r["acc"] - 2 * r["sem_pool"] >= 0.90:
            cands.append({"architecture": r["architecture"], "N": r["N"],
                          "acc": r["acc"], "sem_pool": r["sem_pool"],
                          "extra_usd": r["extra_usd"],
                          "total_usd": 295 + 40 + r["extra_usd"]})
    cands.sort(key=lambda z: (z["total_usd"], z["N"]))
    detail = {"candidates": cands,
              "cheapest": cands[0] if cands else None,
              "criterion": "pool-averaged accuracy minus 2 sem_pool >= 0.90, "
                           "i.e. the lower bound clears the bar, not the point "
                           "estimate",
              "base_rig_usd": 295, "hv_path_usd": 40}
    record("O3", "Q7", (cands[0]["total_usd"] if cands else None), 0.0,
           detail, rows=cands, no_artefact_check=True, n_pools=len(POOL_IDS),
           note=(f"cheapest configuration clearing 0.90 at its lower 2-sem "
                 f"bound: {cands[0]['architecture']} at N={cands[0]['N']} for "
                 f"${cands[0]['total_usd']}" if cands else
                 "no configuration clears 0.90 at its lower 2-sem bound"),
           t_wall=time.time() - t0)
    return detail
