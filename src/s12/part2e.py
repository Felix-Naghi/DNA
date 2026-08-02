"""PART 2e -- THE THREE ROWS SESSION 12 FLAGGED AGAINST ITSELF.

V2b listed B4 (FAIL, -2.4 sd from its gate), B4b (FAIL, -1.5 sd) and B4c
(ARTEFACT, 1.3 sd) as decided inside the noise floor, and Part 2 did not
re-run them. The stated reason was that re-running can only PROMOTE an
architecture report10 argued against buying -- i.e. the untested rows all lean
the way the session's own conclusion leans. That is the reason to run them,
not the reason to skip them.

Gates below are written in the ORIGINAL terms, pre-registered before any job
runs, and every cell is averaged over 8 fixed molecule pools at 96 reads.

WHAT IS AND IS NOT RE-RUN, AND WHY
  R-B4   re-run verbatim in structure: same four arms, same seven mult_frac
         points, same rho = 0.98, same lock-in parameters, N = 1.
  R-B4b  the ORIGINAL B4b implementation stays WITHDRAWN and is NOT re-run.
         Its defect is not a noise-scale question: its majority-vote consensus
         over calls of unequal length made accuracy FALL monotonically with N
         (0.88 -> 0.69), which no amount of pool averaging repairs. What IS
         re-run is the QUESTION B4b asked -- does adding re-reads lift the
         combined arm's whole mult_frac plateau over 0.90 -- with session 8's
         soft consensus, at 96 reads instead of B4b2's 32.
  R-B4c  re-run verbatim in structure, and additionally given a real control.
         B4c's ARTEFACT label is an artefact of its OWN control choice: it
         passed 0.90 as the `control` argument, so `artefact()` compared the
         measured 0.8898 against a target rather than against a baseline. That
         is the same fault B1b2 repaired for B1b. The control here is the
         sweep's own low-rho end, which the metric can actually beat.
"""
from __future__ import annotations

import sys
import time

import numpy as np

from src.s10.partB import LI_BUILDABLE, sp
from src.s12.common12 import (POOL_IDS, RES12, S12_MARKS, SEED, log, prereg,
                              record, write_json)
from src.s12.runner12 import run

N_GATE = 96
REF_KW = {"rho": 0.98}                      # B4's own value
MFS_B4 = [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]
MFS_3 = [0.0, 0.5, 1.0]
NS = [1, 3, 5, 10]
RHOS = [0.9, 0.95, 0.98, 0.99, 0.995, 0.999]

ARMS = {
    "none": dict(route="none", lockin=None),
    "lockin": dict(route="none", lockin=LI_BUILDABLE),
    "ratio": dict(route="refpore", route_kw=REF_KW, lockin=None),
    "lockin+ratio": dict(route="refpore", route_kw=REF_KW,
                         lockin=LI_BUILDABLE),
}


def register():
    prereg("R-B4", ("ge", 0.90),
           "B4's original claim, re-tested: the combined lock-in + ratiometric "
           "architecture is mult_frac-IMMUNE, i.e. its WORST accuracy anywhere "
           "on mult_frac in [0,1] clears 0.90, so the unmeasured parameter "
           "stops mattering. Report10 measured 0.8814 and FAILED. That is "
           "0.0186 below the gate against a pool sd of 0.0078 at 48 reads "
           "(-2.4 sd), so the FAIL was decided inside the noise.",
           "metric = the WORST pool-averaged accuracy over mult_frac in "
           "{0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0} for the 'lockin+ratio' arm at "
           "N = 1, rho = 0.98, LI_BUILDABLE lock-in, 96 reads, each cell the "
           "mean over 8 fixed pools. Gate: >= 0.90, B4's own gate. Control = "
           "the same worst-case for the best SINGLE-mechanism arm "
           "(max of lock-in-only and ratio-only), identically pooled -- B4's "
           "own control. PROMOTED only if the pool-averaged worst case is "
           ">= 0.90; if 0.90 lies inside the metric's own +-2 sem_pool the "
           "result is reported as UNRESOLVED, not as a pass.", S12_MARKS)
    prereg("R-B4b", ("ge", 0.90),
           "B4b's QUESTION, re-tested at 96 reads: do re-reads lift the "
           "combined arm's entire mult_frac plateau over 0.90? B4b's own "
           "implementation is withdrawn (majority vote over unequal-length "
           "calls; accuracy fell with N) and is NOT re-run -- that defect is "
           "established, not marginal. B4b2 repaired it and measured 0.9464 "
           "at 32 reads on one pool; V3 confirmed the immunity over 8 pools "
           "at 32 reads.",
           "metric = WORST pool-averaged accuracy over mult_frac in "
           "{0, 0.5, 1.0} for the combined arm at the best N in {1, 3, 5, 10}, "
           "session 8's soft_calls + soft_consensus, 96 reads, 8 pools. Gate: "
           ">= 0.90, B4b's own gate. Control = the same arm at N = 1, B4b's "
           "own control. Accuracy must also RISE with N and the mult_frac "
           "span must not grow -- if either fails, the repair has not held at "
           "96 reads and the row does not count.", S12_MARKS)
    prereg("R-B4c", ("ge", 0.90),
           "B4c's claim, re-tested: SOME reachable reference-channel "
           "correlation rho lifts the combined arm's mult_frac plateau over "
           "0.90 at N = 1. Report10 measured a best of 0.8898 at rho = 0.999 "
           "and its row was labelled ARTEFACT -- but that label came from "
           "passing the 0.90 TARGET as the `control` argument, so the row was "
           "scored against something it could not beat. The label reports the "
           "control choice, not a defect, exactly as B1b2 found for B1b.",
           "metric = max over rho in {0.9, 0.95, 0.98, 0.99, 0.995, 0.999} of "
           "the WORST pool-averaged accuracy over mult_frac in {0, 0.5, 1.0}, "
           "combined arm, N = 1, 96 reads, 8 pools. Gate: >= 0.90. Control = "
           "the same worst-case at the sweep's LOW-rho end (rho = 0.9), a "
           "baseline the metric can actually beat. Also report the "
           "interpolated rho at which the plateau reaches 0.90, and whether "
           "the plateau is additive-floor-limited (residual sd flat in "
           "mult_frac to within 5%), both as B4c defined them.", S12_MARKS)


def _cells(jobs, label):
    rr = run(jobs, label)
    cell = {}
    for x in rr:
        cell.setdefault(x["cellkey"], []).append(x)
    out = {}
    for k, xs in cell.items():
        a = np.array([x["acc"] for x in xs])
        out[k] = {"acc": float(a.mean()),
                  "sd_pool": float(a.std(ddof=1)),
                  "sem_pool": float(a.std(ddof=1) / np.sqrt(len(a))),
                  "ctrl": float(np.mean([x["acc_shuffled_control"]
                                         for x in xs])),
                  "resid": float(np.mean([x["resid_sd_pA"] for x in xs])),
                  "n_pools": len(a)}
    return out


def r_b4():
    t0 = time.time()
    jobs = []
    for m in MFS_B4:
        for a, spec in ARMS.items():
            for pid in POOL_IDS:
                jobs.append(dict(tag=f"{a}|m{m}|p{pid}", cellkey=(a, m),
                                 pool=pid, route=spec["route"],
                                 route_kw=spec.get("route_kw", {}),
                                 lockin=spec["lockin"], pore=sp(mult_frac=m),
                                 n_reads=N_GATE, seed=SEED))
    c = _cells(jobs, "R-B4")
    rows = [{"mult_frac": m,
             **{a: c[(a, m)]["acc"] for a in ARMS},
             **{f"sd_{a}": c[(a, m)]["sd_pool"] for a in ARMS}}
            for m in MFS_B4]
    worst = {a: min(c[(a, m)]["acc"] for m in MFS_B4) for a in ARMS}
    worst_m = {a: min(MFS_B4, key=lambda m: c[(a, m)]["acc"]) for a in ARMS}
    metric = worst["lockin+ratio"]
    sem = c[("lockin+ratio", worst_m["lockin+ratio"])]["sem_pool"]
    control = max(worst["lockin"], worst["ratio"])
    unresolved = bool(abs(metric - 0.90) < 2 * sem)
    detail = {"rows": rows, "worst_by_arm": worst,
              "worst_at_mult_frac": {a: worst_m[a] for a in ARMS},
              "sem_pool_at_worst": sem, "ref_kw": REF_KW,
              "lockin": LI_BUILDABLE,
              "report10_metric": 0.8814062500000001,
              "report10_control": 0.5786,
              "delta_vs_report10": metric - 0.8814062500000001,
              "unresolved_within_2sem": unresolved,
              "verdict_plain": ("PROMOTED" if metric >= 0.90 and not unresolved
                                else ("UNRESOLVED" if unresolved
                                      else "STILL FAILS")),
              "cells": {f"{a}|m{m}": c[(a, m)] for a in ARMS for m in MFS_B4}}
    record("R-B4", "2e", metric, control, detail, rows=rows,
           sd_pool=c[("lockin+ratio", worst_m["lockin+ratio"])]["sd_pool"],
           n_pools=len(POOL_IDS),
           note=f"worst pool-averaged accuracy over mult_frac for the "
                f"combined arm = {metric:.4f} +- {sem:.4f} (sem over 8 pools) "
                f"at mult_frac={worst_m['lockin+ratio']}; report10 had "
                f"{0.8814:.4f}; {detail['verdict_plain']}",
           t_wall=time.time() - t0)
    return detail


def r_b4b():
    t0 = time.time()
    jobs = []
    for m in MFS_3:
        for N in NS:
            for pid in POOL_IDS:
                jobs.append(dict(tag=f"m{m}|N{N}|p{pid}", cellkey=(N, m),
                                 pool=pid, route="refpore", route_kw=REF_KW,
                                 lockin=LI_BUILDABLE, pore=sp(mult_frac=m),
                                 n_reads=N_GATE, n_consensus=N, seed=SEED))
    c = _cells(jobs, "R-B4b")
    rows = []
    for N in NS:
        accs = [c[(N, m)]["acc"] for m in MFS_3]
        rows.append({"N": N, **{f"m{m}": c[(N, m)]["acc"] for m in MFS_3},
                     **{f"sd_m{m}": c[(N, m)]["sd_pool"] for m in MFS_3},
                     "worst": float(min(accs)),
                     "span": float(max(accs) - min(accs)),
                     "mean_cell_sd_pool": float(np.mean(
                         [c[(N, m)]["sd_pool"] for m in MFS_3]))})
    best = max(rows, key=lambda z: z["worst"])
    n1 = rows[0]
    monotone = all(rows[i]["worst"] >= rows[i - 1]["worst"] - 0.01
                   for i in range(1, len(rows)))
    span_ok = bool(best["span"] <= n1["span"] + 0.02)
    metric = best["worst"]
    sem = c[(best["N"], min(MFS_3, key=lambda m: c[(best["N"], m)]["acc"]))][
        "sem_pool"]
    detail = {"rows": rows, "best_N": best["N"],
              "accuracy_rises_with_N": monotone,
              "immunity_preserved": span_ok,
              "span_at_best_N": best["span"],
              "span_vs_cell_sd": float(best["span"]
                                       / max(best["mean_cell_sd_pool"], 1e-9)),
              "sem_pool_at_worst": sem,
              "original_b4b_withdrawn": True,
              "original_b4b_defect": "majority vote over unequal-length calls; "
                                     "accuracy fell 0.88 -> 0.69 with N",
              "b4b2_at_32_reads_one_pool": 0.9464,
              "v3_at_32_reads_8_pools_span": 0.0036,
              "verdict_plain": ("PROMOTED" if metric >= 0.90 and monotone
                                and span_ok else "STILL FAILS"),
              "cells": {f"N{N}|m{m}": c[(N, m)] for N in NS for m in MFS_3}}
    record("R-B4b", "2e", metric, n1["worst"], detail, rows=rows,
           sd_pool=best["mean_cell_sd_pool"], n_pools=len(POOL_IDS),
           note=f"worst pool-averaged accuracy over mult_frac at N="
                f"{best['N']} = {metric:.4f} +- {sem:.4f}; N=1 control "
                f"{n1['worst']:.4f}; rises with N: {monotone}; span "
                f"{best['span']:.4f}; {detail['verdict_plain']}",
           t_wall=time.time() - t0)
    return detail


def r_b4c():
    t0 = time.time()
    jobs = []
    for r in RHOS:
        for m in MFS_3:
            for pid in POOL_IDS:
                jobs.append(dict(tag=f"r{r}|m{m}|p{pid}", cellkey=(r, m),
                                 pool=pid, route="refpore",
                                 route_kw={"rho": r}, lockin=LI_BUILDABLE,
                                 pore=sp(mult_frac=m), n_reads=N_GATE,
                                 seed=SEED))
    c = _cells(jobs, "R-B4c")
    rows = []
    for r in RHOS:
        accs = {m: c[(r, m)]["acc"] for m in MFS_3}
        sds = {m: c[(r, m)]["resid"] for m in MFS_3}
        rows.append({"rho": r, **{f"acc_m{m}": accs[m] for m in MFS_3},
                     **{f"sd_m{m}": c[(r, m)]["sd_pool"] for m in MFS_3},
                     "worst": float(min(accs.values())),
                     "span": float(max(accs.values()) - min(accs.values())),
                     "resid_span_frac": float(
                         (max(sds.values()) - min(sds.values()))
                         / max(min(sds.values()), 1e-9))})
    metric = float(max(x["worst"] for x in rows))
    best = max(rows, key=lambda z: z["worst"])
    control = rows[0]["worst"]                       # the rho = 0.9 end
    req = None
    for i in range(1, len(rows)):
        if rows[i]["worst"] >= 0.90 > rows[i - 1]["worst"]:
            a0, a1 = rows[i - 1]["worst"], rows[i]["worst"]
            req = rows[i - 1]["rho"] + (0.90 - a0) / max(a1 - a0, 1e-9) * (
                rows[i]["rho"] - rows[i - 1]["rho"])
            break
    floor_limited = all(x["resid_span_frac"] < 0.05 for x in rows)
    sem = c[(best["rho"], min(MFS_3,
                              key=lambda m: c[(best["rho"], m)]["acc"]))][
        "sem_pool"]
    unresolved = bool(abs(metric - 0.90) < 2 * sem)
    detail = {"rows": rows, "best_rho": best["rho"],
              "rho_required_for_plateau_0.90": req,
              "plateau_is_additive_floor_limited": floor_limited,
              "sem_pool_at_worst": sem,
              "report10_metric": 0.8898, "report10_label": "ARTEFACT",
              "report10_label_cause": "0.90 was passed as the `control` "
                                      "argument, so artefact() compared the "
                                      "measurement against a target instead "
                                      "of a baseline",
              "delta_vs_report10": metric - 0.8898,
              "unresolved_within_2sem": unresolved,
              "verdict_plain": ("PROMOTED" if metric >= 0.90 and not unresolved
                                else ("UNRESOLVED" if unresolved
                                      else "STILL FAILS")),
              "cells": {f"r{r}|m{m}": c[(r, m)] for r in RHOS for m in MFS_3}}
    record("R-B4c", "2e", metric, control, detail, rows=rows,
           sd_pool=float(np.mean([x["sd_m1.0"] for x in rows])),
           n_pools=len(POOL_IDS),
           note=f"best pool-averaged plateau over rho = {metric:.4f} +- "
                f"{sem:.4f} at rho={best['rho']}; rho=0.9 control "
                f"{control:.4f}; rho required for 0.90: {req}; "
                f"{detail['verdict_plain']}",
           t_wall=time.time() - t0)
    return detail


def main():
    register()
    if "--register-only" in sys.argv:
        log("gates pre-registered; no jobs run")
        return {}
    out = {"R-B4": r_b4(), "R-B4b": r_b4b(), "R-B4c": r_b4c()}
    write_json(RES12 / "part2e_summary.json", out)
    log("Part 2e complete: " + "; ".join(
        f"{k} {v['verdict_plain']}" for k, v in out.items()))
    return out


if __name__ == "__main__":
    main()
