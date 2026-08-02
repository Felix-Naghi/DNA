"""V5 -- report10's Sobol decomposition, re-run on the fixed harness with the
molecule POOL as an explicit factor and an INERT DUMMY factor as the empirical
noise floor.

WHY IT MATTERS. F1 is the analysis that demoted mult_frac to S_T = 0.012 (8th
of 10), drove F3's EVI to 0.0000, and justified the BUY. It ran 2 304 real
evaluations at **8 reads each**. Three things could be wrong with it:

  (i)   the molecule pool. In session 10 every job in a `run()` batch shared
        one pool, so the pool was CONSTANT across the design, not varying --
        the brief's worry does not apply as stated. But that constant was a
        random draw, so F1 describes one pool's sensitivity surface and nobody
        knew how much that mattered. Here the pool is an explicit 11th factor,
        so its own S_T is measured instead of assumed away.
  (ii)  read noise. At 8 reads per evaluation the sampling noise is large, and
        Jansen's S_T estimator charges independent noise to EVERY parameter.
        A small S_T may be a noise floor rather than a small effect.
  (iii) the floor was never quantified. Fixed here by adding a 12th factor
        that is SAMPLED AND NEVER USED. Its measured S_T is the floor, with no
        theory in between. Any parameter whose S_T is not clear of the dummy's
        is not distinguishable from noise.

Run at 8 reads (F1's own budget) and at 32 reads, so the read-noise
explanation can be tested rather than argued.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import time

import numpy as np

from src.s10.partB import SPEC
from src.s10.partF import LEDGER
from src.s12.common12 import (N_POOLS, RES12, S12_MARKS, SEED, log, prereg,
                              record, write_json)
from src.s12.runner12 import run

KEYS12 = list(LEDGER) + ["pool", "dummy_inert"]
N_SALTELLI = 192


def _to_pore12(u):
    """Unit hypercube -> (pore kwargs, pool id, parameter dict).

    The first 10 coordinates are report10's ledger, mapped exactly as
    `partF._to_pore` maps them. Coordinate 10 selects the molecule pool.
    Coordinate 11 is sampled and NEVER USED -- it is the noise floor.
    """
    p = {}
    for i, k in enumerate(LEDGER):
        lo, hi = LEDGER[k]
        p[k] = lo + u[i] * (hi - lo)
    pool = int(min(N_POOLS - 1, np.floor(u[len(LEDGER)] * N_POOLS)))
    p["pool"] = pool
    p["dummy_inert"] = float(u[len(LEDGER) + 1])
    kw = dict(SPEC)
    kw.update(i_open=p["i_open"], blockade=p["blockade"],
              spread_frac=p["s_b"], spread_ref="blocked",
              i_white=p["i_white"], f_c=p["f_c"], mult_frac=p["mult_frac"],
              nc_block_exp=p["nc_block_exp"], dwell_cv=p["dwell_cv"],
              v_bases=p["v_bases"])
    return kw, pool, p


def register():
    prereg("V5", ("none", None),
           "Report10's F1 ranking -- mult_frac 8th of 10 at S_T = 0.012, the "
           "result that drove EVI to zero and justified the BUY -- is "
           "re-derived on the deterministic harness with the molecule pool as "
           "an explicit factor and an inert dummy factor as the empirical "
           "noise floor.",
           "Saltelli/Jansen at N = 192 over 12 factors (report10's 10, plus "
           "pool, plus a sampled-and-unused dummy): 14 x 192 = 2 688 real "
           "simulate-and-decode runs per read budget, at 8 reads (F1's own "
           "budget) and at 32. Report S_1 and S_T with bootstrap CIs for every "
           "factor, and the dummy's S_T as the floor. A parameter whose S_T "
           "CI overlaps the dummy's is NOT distinguishable from noise and its "
           "rank is not a finding. No gate: the deliverable is whether the "
           "RANKING survives, stated either way.", S12_MARKS)
    prereg("V5b", ("none", None),
           "How much of F1's answer was the pool it happened to draw.",
           "report S_T of the pool factor against S_T of every real "
           "parameter. If the pool ranks above any parameter report10 acted "
           "on, that parameter's rank was decided by an unmodelled nuisance.",
           S12_MARKS)


def _jansen(yA, yB, yABs, n_boot=400, rng=None):
    rng = rng or np.random.default_rng(SEED)
    N, k = yA.shape[0], len(yABs)
    varY = float(np.var(np.concatenate([yA, yB])))
    out = []
    for i in range(k):
        yAB = yABs[i]
        s1 = float(np.mean(yB * (yAB - yA)) / max(varY, 1e-12))
        st = float(np.mean((yA - yAB) ** 2) / (2 * max(varY, 1e-12)))
        bs = []
        for _ in range(n_boot):
            idx = rng.integers(0, N, N)
            v = float(np.var(np.concatenate([yA[idx], yB[idx]])))
            bs.append(float(np.mean((yA[idx] - yAB[idx]) ** 2)
                            / (2 * max(v, 1e-12))))
        lo, hi = np.percentile(bs, [2.5, 97.5])
        out.append({"parameter": KEYS12[i], "S1_first_order": s1,
                    "ST_total_effect": st, "ST_ci_lo": float(lo),
                    "ST_ci_hi": float(hi),
                    "interaction_share": float(max(st - s1, 0.0))})
    return out, varY


def sobol(n_reads, N=N_SALTELLI, label="V5"):
    t0 = time.time()
    k = len(KEYS12)
    rng = np.random.default_rng(SEED)
    A = rng.random((N, k))
    B = rng.random((N, k))
    mats = {"A": A, "B": B}
    for i in range(k):
        AB = A.copy()
        AB[:, i] = B[:, i]
        mats[f"AB{i}"] = AB
    jobs = []
    for name, M in mats.items():
        for j in range(N):
            kw, pool, _ = _to_pore12(M[j])
            jobs.append(dict(tag=f"{name}|{j}", mat=name, idx=j, pool=pool,
                             route="none", pore=kw, n_reads=n_reads,
                             seed=SEED + j))
    log(f"    [{label}@{n_reads}r] {len(jobs)} real simulate-and-decode runs")
    rr = run(jobs, f"{label}@{n_reads}r")
    Y = {}
    for x in rr:
        Y.setdefault(x["mat"], {})[x["idx"]] = x["acc"]
    yA = np.array([Y["A"][j] for j in range(N)])
    yB = np.array([Y["B"][j] for j in range(N)])
    yABs = [np.array([Y[f"AB{i}"][j] for j in range(N)]) for i in range(k)]
    rows, varY = _jansen(yA, yB, yABs)
    rows.sort(key=lambda z: -z["ST_total_effect"])
    return rows, varY, float(np.mean(yA)), time.time() - t0


def main():
    register()
    out = {}
    for n_reads in (8, 32):
        rows, varY, meanacc, wall = sobol(n_reads)
        dummy = [r for r in rows if r["parameter"] == "dummy_inert"][0]
        poolr = [r for r in rows if r["parameter"] == "pool"][0]
        for r in rows:
            r["rank"] = rows.index(r) + 1
            r["above_noise_floor"] = bool(r["ST_ci_lo"] > dummy["ST_ci_hi"])
            r["ST_minus_floor"] = r["ST_total_effect"] - dummy["ST_total_effect"]
        mf = [r for r in rows if r["parameter"] == "mult_frac"][0]
        detail = {
            "n_reads": n_reads, "N": N_SALTELLI,
            "n_evaluations": (len(KEYS12) + 2) * N_SALTELLI,
            "var_Y": varY, "mean_acc": meanacc,
            "noise_floor_dummy_ST": dummy["ST_total_effect"],
            "noise_floor_dummy_ci": [dummy["ST_ci_lo"], dummy["ST_ci_hi"]],
            "pool_ST": poolr["ST_total_effect"], "pool_rank": poolr["rank"],
            "mult_frac_ST": mf["ST_total_effect"],
            "mult_frac_rank": mf["rank"],
            "mult_frac_above_floor": mf["above_noise_floor"],
            "n_params_above_floor": sum(1 for r in rows
                                        if r["above_noise_floor"]
                                        and r["parameter"] != "dummy_inert"),
            "report10_F1": {"mult_frac_ST": 0.012, "mult_frac_rank": 8,
                            "top": "i_open", "top_ST": 0.446},
            "rows": rows}
        out[f"n{n_reads}"] = detail
        record("V5" if n_reads == 8 else "V5b", "2", None, None, detail,
               rows=rows,
               note=f"@{n_reads} reads: floor (inert dummy) S_T="
                    f"{dummy['ST_total_effect']:.4f}; pool S_T="
                    f"{poolr['ST_total_effect']:.4f} (rank {poolr['rank']}); "
                    f"mult_frac S_T={mf['ST_total_effect']:.4f} (rank "
                    f"{mf['rank']}, above floor: {mf['above_noise_floor']}); "
                    f"{detail['n_params_above_floor']}/{len(LEDGER)+1} factors "
                    f"clear the floor",
               t_wall=wall)
    write_json(RES12 / "v5_sobol.json", out)
    log("V5 complete")
    return out


if __name__ == "__main__":
    main()
