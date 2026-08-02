"""Q11 -- FINISH THE QUEUE, draw-averaged.

  R1  (11a) re-reads across ALL architectures, N = 1,3,5,10,20,50, draw- AND
      pool-averaged. Does the cheap arm gain what the combined arm gains? EVI
      recomputed at the N each architecture actually wants -- and recomputed
      against the uncertainty that matters, which is now the level-map draw.
  R2  (11b) LiCl to its real solubility limit, with the missing countervailing
      term identified and measured rather than asserted.
  R3  (11c) robustness: OAT draw-averaged, a Latin hypercube over the full
      ledger INCLUDING the level-map draw, and Sobol with pool AND draw as
      explicit factors beside an inert dummy. P(spec works) at boost x3 and
      x1.5.
  R4  (11d) the staged plan rebuilt around geometry, with Q9d's yield figure as
      the kill criterion.

EVERY GATE PRE-REGISTERED BEFORE THE EXPERIMENT RUNS.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s10.common10 import wilson
from src.s10.partB import sp
from src.s12.coh2 import cells, map_spec, pore_for, run2
from src.s12.common12 import (N_POOLS, POOL_IDS, RES12, S12_MARKS, SEED, log,
                              prereg, record)
from src.s12.queue_impl import ARCH, ARCH_COST, WIN

N_SWEEP = 48
N_DRAWS = 4
POOLS_R1 = [0, 1, 2, 3, 4, 5]
N_LADDER = [1, 3, 5, 10, 20, 50]
READS_FOR_N = {1: 96, 3: 96, 5: 96, 10: 64, 20: 24, 50: 12}
STORE = RES12 / "store"

# Q11c ledger. L_eff is capped at 2.04 nm (w = 6) because every point here is
# decoder-EXACT: H3's rows above that window were withdrawn for decoding a
# wider signal with a narrower model, and re-importing them into a Sobol index
# would put the artefact back into the robustness claim.
LEDGER = {
    "mult_frac": (0.0, 1.0), "f_c_mult": (0.25, 4.0), "i_white": (0.04, 0.15),
    "blockade_mult": (0.5, 1.0), "nc_block_exp": (0.0, 1.0),
    "dwell_cv": (0.40, 1.40), "v_bases": (300.0, 3000.0),
    "d": (1.2, 3.0), "L_eff": (1.02, 2.04), "C": (1.0, 4.6),
}
SOBOL_KEYS = list(LEDGER) + ["pool", "map_draw", "dummy_inert"]
N_MAPS_LEDGER = 16
OAT_FACTORS = ["d", "L_eff", "C", "boost"]
OAT_LEDGER = ["i_open", "blockade", "spread_frac", "i_white", "f_c",
              "v_bases", "dwell_cv", "mult_frac", "nc_block_exp"]

# ---- Q11b: LiCl -----------------------------------------------------------
LICL_C = [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 14.0, 18.0, 20.0]
LICL_SOLUBILITY_M = 19.9          # 84.5 g/100 mL at 25 C over M_r 42.39


def register():
    prereg("R1", ("none", None),
           "11a. The cheap arm's re-read gain (+0.115 on one map) survives "
           "draw-averaging and still exceeds the combined arm's, so the "
           "architecture ranking that drove EVI to zero is a property of the "
           "spec rather than of one level map.",
           "all five architectures x N in {1,3,5,10,20,50} x 4 independent map "
           "draws x 6 molecule pools. Reads per point FIXED HERE before "
           "running: 96 for N <= 5, 64 at N = 10, 24 at N = 20, 12 at N = 50, "
           "logged on every row. Report the N=1 -> N=10 gain per architecture "
           "as mean +- sd ACROSS MAPS, each architecture's own best N, and EVI "
           "recomputed as the expected value of resolving WHICH MAP the pore "
           "has: E_map[max_arch acc] - max_arch E_map[acc], in accuracy and in "
           "dollars. Control = shuffled control on every row.", S12_MARKS)
    prereg("R2", ("none", None),
           "11b. LiCl's accuracy advantage is NOT monotone to the solubility "
           "limit: with the dwell-time term included there is a turning point "
           "below 20 M, and a sweep that shows none is missing physics.",
           "LiCl from 0.5 M to 19.9 M (the real solubility limit, 84.5 g/100 mL "
           "at 25 C) at the winner geometry, 4 map draws x 8 pools x 48 reads, "
           "run TWICE: once with session 12's conductivity+viscosity model, and "
           "once with the missing term added -- Li+ binds DNA phosphates, so "
           "the dwell-time CV rises with concentration. Report the turning "
           "point in each, and if the first is monotone say plainly that the "
           "monotone version was a modelling artefact.", S12_MARKS)
    prereg("R3", ("none", None),
           "11c. With the level-map draw entered as an explicit factor it "
           "outranks most of the physics ledger, and P(spec works) falls once "
           "the map is treated as unknown rather than fixed at draw 0.",
           "three analyses, all decoder-exact (L_eff capped at 2.04 nm): (a) "
           "OAT at +-50% on 4 coherent factors and 9 ledger fields, 4 map draws "
           "x 8 pools x 48 reads; (b) a Latin hypercube of 1000 draws over the "
           "full ledger INCLUDING the map draw, at boost x3 and x1.5, 16 reads "
           "each, reporting P(acc >= 0.90) with Wilson intervals; (c) Sobol "
           "with pool, map_draw and an inert dummy as explicit factors, N = "
           "128, bootstrap CIs on S_T, and the dummy as the noise floor. A "
           "factor is above the floor only if its S_T CI clears the dummy's.",
           S12_MARKS)
    prereg("R4", ("none", None),
           "11d. Rebuilt around geometry, the staged plan's first decision is a "
           "yield test rather than a performance test, and it is cheaper than "
           "the plan built around reagent cost.",
           "assemble the staged plan from THIS session's measurements: the "
           "dominant factor from W3, the tolerance from Y1/Y2, the yield from "
           "Y2, the boost threshold from Z2 and the bench proxy from Y3. State "
           "the kill criterion as the Q9d yield figure. No gate: the plan is "
           "the deliverable.", S12_MARKS)


def _get(key):
    for base in (STORE, RES12 / "store2"):
        p = base / f"{key}.json"
        if p.exists():
            try:
                return json.loads(p.read_text(encoding="utf-8"))
            except Exception:                                # noqa: BLE001
                pass
    return None


# ---------------------------------------------------------------------------
def _arch_job2(name, pool, n_reads, n_cons, draw):
    """`queue_impl._arch_job` on the map path: every architecture, including the
    session-8 spec pore and the reference-channel routes, reads the SAME level
    map draw, so the architecture comparison is paired within a map."""
    a = ARCH[name]
    if a["kind"] == "coherent":
        kw, ww, _ = pore_for(WIN["d"], 1.36, WIN["C"], WIN["boost"], w=4)
        kw["mult_frac"] = 1.0
        return dict(pool=pool, route="none", pore=dict(kw), w_phys=ww,
                    n_reads=n_reads, n_consensus=n_cons, seed=SEED,
                    map=dict(map_spec("s10", draw, 0.55)))
    kw = sp(mult_frac=1.0)
    return dict(pool=pool, route=a["route"],
                route_kw=dict(a.get("route_kw", {})), lockin=a["lockin"],
                pore=kw, w_phys=int(kw.get("w", 4)), n_reads=n_reads,
                n_consensus=n_cons, seed=SEED,
                map=dict(map_spec("s10", draw, 0.55)))


def r1():
    t0 = time.time()
    jobs = []
    for name in ARCH:
        for N in N_LADDER:
            nr = READS_FOR_N[N]
            for dr in range(N_DRAWS):
                for p in POOLS_R1:
                    j = _arch_job2(name, p, nr, N, dr)
                    j.update(tag=f"{name}|N{N}|d{dr}|p{p}",
                             cellkey=(name, N, dr))
                    jobs.append(j)
    c = cells(run2(jobs, "R1"))

    per_draw, rows = [], []
    for name in ARCH:
        for N in N_LADDER:
            a = np.array([c[(name, N, dr)]["acc"] for dr in range(N_DRAWS)])
            ct = np.array([c[(name, N, dr)]["ctrl"] for dr in range(N_DRAWS)])
            sdp = np.mean([c[(name, N, dr)]["sd_pool"]
                           for dr in range(N_DRAWS)])
            for dr in range(N_DRAWS):
                v = c[(name, N, dr)]
                per_draw.append({"architecture": name, "N": N, "draw": dr,
                                 "acc": v["acc"], "sd_pool": v["sd_pool"],
                                 "ctrl": v["ctrl"],
                                 "n_reads": READS_FOR_N[N]})
            rows.append({"architecture": name, "N": N,
                         "n_reads": READS_FOR_N[N],
                         "extra_usd": ARCH_COST[name],
                         "acc_draw_and_pool_averaged": float(a.mean()),
                         "sd_over_draws": float(a.std(ddof=1)),
                         "sem_over_draws": float(a.std(ddof=1)
                                                 / np.sqrt(len(a))),
                         "mean_sd_pool": float(sdp),
                         "ctrl": float(ct.mean()),
                         "margin_over_control": float(a.mean() - ct.mean()),
                         "clears_090_population": bool(a.mean() >= 0.90),
                         "clears_090_at_lower_2sem":
                             bool(a.mean() - 2 * a.std(ddof=1)
                                  / np.sqrt(len(a)) >= 0.90),
                         "frac_draws_clearing_090": float(np.mean(a >= 0.90)),
                         "n_draws": N_DRAWS, "n_pools": len(POOLS_R1)})

    by = {(r["architecture"], r["N"]): r for r in rows}
    # the two rungs the report quotes, taken from the ladder rather than
    # hard-coded, so changing N_LADDER cannot silently KeyError after an hour
    N_MID = 10 if 10 in N_LADDER else N_LADDER[len(N_LADDER) // 2]
    N_HI = max(N_LADDER)
    gains = []
    for name in ARCH:
        g_draws = np.array([c[(name, N_MID, dr)]["acc"] - c[(name, 1, dr)]["acc"]
                            for dr in range(N_DRAWS)])
        g50 = np.array([c[(name, N_HI, dr)]["acc"] - c[(name, 1, dr)]["acc"]
                        for dr in range(N_DRAWS)])
        best_N = max(N_LADDER,
                     key=lambda N: by[(name, N)]["acc_draw_and_pool_averaged"])
        gains.append({
            "architecture": name, "extra_usd": ARCH_COST[name],
            "acc_N1": by[(name, 1)]["acc_draw_and_pool_averaged"],
            "N_mid": N_MID, "N_hi": N_HI,
            "acc_N10": by[(name, N_MID)]["acc_draw_and_pool_averaged"],
            "acc_N50": by[(name, N_HI)]["acc_draw_and_pool_averaged"],
            "gain_N1_to_N10_mean": float(g_draws.mean()),
            "gain_N1_to_N10_sd_over_maps": float(g_draws.std(ddof=1)),
            "gain_N1_to_N50_mean": float(g50.mean()),
            "best_N": best_N,
            "acc_at_best_N": by[(name, best_N)]["acc_draw_and_pool_averaged"],
            "sem_at_best_N": by[(name, best_N)]["sem_over_draws"]})
    gains.sort(key=lambda z: -z["gain_N1_to_N10_mean"])
    cheap = next(r for r in gains if r["architecture"].startswith("cheap"))
    comb = next(r for r in gains if r["architecture"] == "lock-in + ratio")

    # ---- EVI against the uncertainty that matters: WHICH MAP the pore has
    # For each architecture, its own best N (chosen on the population mean).
    bestN = {g["architecture"]: g["best_N"] for g in gains}
    per_map_best, chosen_under_uncertainty = [], None
    means = {a: by[(a, bestN[a])]["acc_draw_and_pool_averaged"] for a in ARCH}
    chosen_under_uncertainty = max(means, key=lambda a: means[a])
    for dr in range(N_DRAWS):
        vals = {a: c[(a, bestN[a], dr)]["acc"] for a in ARCH}
        top = max(vals, key=lambda a: vals[a])
        per_map_best.append({"draw": dr, "best_architecture": top,
                             "acc_of_best": vals[top],
                             "acc_of_prior_choice":
                                 vals[chosen_under_uncertainty],
                             "regret": vals[top]
                                       - vals[chosen_under_uncertainty],
                             "cost_of_best": ARCH_COST[top]})
    evi_acc = float(np.mean([r["regret"] for r in per_map_best]))
    cost_delta = float(np.mean([r["cost_of_best"] for r in per_map_best])
                       - ARCH_COST[chosen_under_uncertainty])
    detail = {
        "rows": rows, "per_draw": per_draw, "gains": gains,
        "read_count_rule": READS_FOR_N,
        "cheap_gain_mean": cheap["gain_N1_to_N10_mean"],
        "cheap_gain_sd_over_maps": cheap["gain_N1_to_N10_sd_over_maps"],
        "combined_gain_mean": comb["gain_N1_to_N10_mean"],
        "combined_gain_sd_over_maps": comb["gain_N1_to_N10_sd_over_maps"],
        "cheap_gains_at_least_as_much":
            bool(cheap["gain_N1_to_N10_mean"] >= comb["gain_N1_to_N10_mean"]),
        "cheap_beats_combined_at_N10":
            bool(cheap["acc_N10"] > comb["acc_N10"]),
        "one_map_prior": {"N2_cheap_gain": 0.11520, "N2_combined_gain": 0.06252,
                          "report12_2e_combined_gain": 0.0589},
        "evi": {"uncertainty": "WHICH LEVEL MAP the fabricated pore has -- the "
                               "one uncertainty that no amount of re-reading "
                               "resolves",
                "architecture_chosen_under_uncertainty":
                    chosen_under_uncertainty,
                "best_N_per_architecture": bestN,
                "per_map": per_map_best,
                "evi_accuracy": evi_acc,
                "evi_usd_of_switching": cost_delta,
                "n_maps_where_prior_choice_is_wrong":
                    int(sum(1 for r in per_map_best
                            if r["best_architecture"]
                            != chosen_under_uncertainty)),
                "reading":
                    ("EVI is zero to the resolution of this design: the same "
                     "architecture is best on every map drawn, so knowing the "
                     "map in advance would not change the purchase"
                     if evi_acc <= 1e-9 else
                     f"knowing the map in advance is worth {evi_acc:+.4f} "
                     f"accuracy and would change the architecture on "
                     f"{sum(1 for r in per_map_best if r['best_architecture'] != chosen_under_uncertainty)}"
                     f" of {N_DRAWS} maps")},
        "caveat": "reads per point fall with N (96 -> 12) so the high-N rows "
                  "carry wider per-read error bars; the count is on every row "
                  "and the rule was fixed before running.",
    }
    record("R1", "Q11", cheap["gain_N1_to_N10_mean"],
           comb["gain_N1_to_N10_mean"], detail, rows=rows,
           no_artefact_check=True,
           sd_pool=float(np.mean([r["mean_sd_pool"] for r in rows])),
           n_pools=len(POOLS_R1),
           note=f"draw-averaged: cheap arm gains "
                f"{cheap['gain_N1_to_N10_mean']:+.4f} "
                f"+-{cheap['gain_N1_to_N10_sd_over_maps']:.4f} (sd over maps) "
                f"from N=1 to 10, combined arm "
                f"{comb['gain_N1_to_N10_mean']:+.4f}; EVI of knowing the map "
                f"= {evi_acc:+.4f} accuracy",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def licl_dwell_cv(c, base=0.6, k=0.035):
    """THE MISSING TERM. Li+ binds DNA phosphates far more strongly than K+,
    which is exactly why LiCl slows translocation -- and the same binding makes
    the motion more irregular, not less. A brake that only lengthens the mean
    dwell and never widens its distribution is a brake with no friction.

    dwell_cv(c) = base + k * c, ASSUMED, linear, and NOT fitted to any accuracy
    number here: k = 0.035 per molar takes the CV from 0.62 at 0.5 M to 1.30 at
    20 M, i.e. to the top of the range S1/S3 already sweep as a sensitivity.
    """
    return float(np.clip(base + k * c, 0.4, 1.6))


def r2():
    t0 = time.time()
    from src.s12.queue_q34 import licl_sigma, salt_pore
    jobs, meta = [], {}
    for arm in ("session12_model", "plus_dwell_term"):
        for cm in LICL_C:
            for dr in range(N_DRAWS):
                kw, _, dg = salt_pore(WIN["d"], 1.36, cm, "LiCl", WIN["boost"])
                kw["w"] = 4
                if arm == "plus_dwell_term":
                    kw["dwell_cv"] = licl_dwell_cv(cm)
                ck = (arm, cm, dr)
                meta[ck] = (dg, kw.get("dwell_cv"))
                for p in POOL_IDS:
                    jobs.append(dict(tag=f"{arm}|{cm}|d{dr}|p{p}", cellkey=ck,
                                     pool=p, route="none", pore=dict(kw),
                                     w_phys=4, n_reads=N_SWEEP, seed=SEED,
                                     map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "R2"))
    rows = []
    for arm in ("session12_model", "plus_dwell_term"):
        for cm in LICL_C:
            a = np.array([c[(arm, cm, dr)]["acc"] for dr in range(N_DRAWS)])
            dg, dcv = meta[(arm, cm, 0)]
            rows.append({"arm": arm, "c_molar": cm,
                         "acc_draw_and_pool_averaged": float(a.mean()),
                         "sd_over_draws": float(a.std(ddof=1)),
                         "sem_over_draws": float(a.std(ddof=1)
                                                 / np.sqrt(len(a))),
                         "ctrl": float(np.mean([c[(arm, cm, dr)]["ctrl"]
                                                for dr in range(N_DRAWS)])),
                         "mean_sd_pool": float(np.mean(
                             [c[(arm, cm, dr)]["sd_pool"]
                              for dr in range(N_DRAWS)])),
                         "dwell_cv": dcv,
                         "sigma_S_per_m": float(licl_sigma(cm)),
                         "I_open_pA": dg["I_open_pA"],
                         "v_bases": dg["v_bases"],
                         "s_b": dg["spread_of_blocked"],
                         "N_carriers": dg["N_carriers"],
                         "f_c_Hz": dg["f_c_Hz"],
                         "tia_saturated": bool(dg.get("tia_saturated", False))})
    out = {}
    for arm in ("session12_model", "plus_dwell_term"):
        rs = [r for r in rows if r["arm"] == arm]
        ys = [r["acc_draw_and_pool_averaged"] for r in rs]
        xs = [r["c_molar"] for r in rs]
        i_best = int(np.argmax(ys))
        monotone = bool(all(ys[i] <= ys[i + 1] + 1e-12
                            for i in range(len(ys) - 1)))
        out[arm] = {"best_c_molar": xs[i_best], "best_acc": float(ys[i_best]),
                    "acc_at_limit": float(ys[-1]),
                    "monotone_to_the_limit": monotone,
                    "turning_point_c_molar": (None if monotone else xs[i_best]),
                    "drop_from_peak_to_limit": float(ys[i_best] - ys[-1])}
    sig = [float(licl_sigma(cm)) for cm in LICL_C]
    i_sig = int(np.argmax(sig))
    detail = {
        "rows": rows, "arms": out, "solubility_M": LICL_SOLUBILITY_M,
        "conductivity_peak_c_molar": LICL_C[i_sig],
        "conductivity_S_per_m": dict(zip(map(str, LICL_C), sig)),
        "missing_term": {
            "what": "dwell-time CV rising with LiCl concentration",
            "why": "Li+ binds DNA phosphates strongly -- that binding IS the "
                   "brake session 10 credited for the win. A brake that only "
                   "lengthens the mean dwell and never widens its distribution "
                   "is friction with no noise, which is not a physical brake.",
            "form": "dwell_cv(c) = 0.6 + 0.035 c, clipped to [0.4, 1.6]",
            "mark": "ASSUMED (not fitted to any accuracy number here; the "
                    "coefficient puts 20 M at the top of the CV range S1 and "
                    "S3 already sweep)",
            "already_present_in_session12":
                "the viscosity roll-off exp(-0.09 c) on the conductivity was "
                "added in session 12 and is NOT the missing term: it reduces "
                "the signal but also the noise, and the sweep stayed monotone "
                "with it."},
        "verdict": (
            "with the dwell term the sweep turns over at "
            f"{out['plus_dwell_term']['turning_point_c_molar']} M and loses "
            f"{out['plus_dwell_term']['drop_from_peak_to_limit']:.4f} by the "
            f"solubility limit"
            if not out["plus_dwell_term"]["monotone_to_the_limit"] else
            "even with the dwell term the sweep is monotone to the solubility "
            "limit: either the term is too weak at this coefficient or the "
            "countervailing physics is elsewhere. Stated as an OPEN item, not "
            "as a win."),
        "monotone_before": out["session12_model"]["monotone_to_the_limit"],
        "monotone_after": out["plus_dwell_term"]["monotone_to_the_limit"],
    }
    record("R2", "Q11",
           float(out["plus_dwell_term"]["best_c_molar"]),
           float(out["session12_model"]["best_c_molar"]), detail, rows=rows,
           no_artefact_check=True,
           sd_pool=float(np.mean([r["mean_sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS),
           note=f"LiCl to {LICL_SOLUBILITY_M} M: session-12 model peaks at "
                f"{out['session12_model']['best_c_molar']} M "
                f"(monotone {out['session12_model']['monotone_to_the_limit']}); "
                f"with the dwell-CV term it peaks at "
                f"{out['plus_dwell_term']['best_c_molar']} M "
                f"(monotone {out['plus_dwell_term']['monotone_to_the_limit']})",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _ledger_pore(p, boost, draw):
    kw, ww, _ = pore_for(p["d"], p["L_eff"], p["C"], boost,
                         w=int(np.clip(round(p["L_eff"] / 0.34), 2, 6)))
    kw.update(mult_frac=p["mult_frac"], i_white=p["i_white"],
              nc_block_exp=p["nc_block_exp"], dwell_cv=p["dwell_cv"],
              v_bases=p["v_bases"], f_c=kw["f_c"] * p["f_c_mult"],
              blockade=float(np.clip(kw["blockade"] * p["blockade_mult"],
                                     0.02, 0.95)))
    return kw, ww, map_spec("s10", int(draw), 0.55)


def _lhs(n, k, rng):
    u = np.empty((n, k))
    for j in range(k):
        u[:, j] = (rng.permutation(n) + rng.random(n)) / n
    return u


def r3(n_lhs=1000, n_reads=16, n_sobol=128):
    t0 = time.time()
    keys = list(LEDGER)

    # ---- (a) OAT, draw-averaged
    base_kw, base_w, _ = pore_for(WIN["d"], 1.36, WIN["C"], WIN["boost"], w=4)
    oat_specs = [("base", 1.0, dict(base_kw), 4)]
    for f in OAT_FACTORS:
        nom = {"d": WIN["d"], "L_eff": 1.36, "C": WIN["C"],
               "boost": WIN["boost"]}[f]
        for mult in (0.5, 1.5):
            v = nom * mult
            kw, ww, _ = pore_for(v if f == "d" else WIN["d"],
                                 v if f == "L_eff" else 1.36,
                                 float(np.clip(v, 0.05, 4.6)) if f == "C"
                                 else WIN["C"],
                                 v if f == "boost" else WIN["boost"],
                                 w=int(np.clip(round((v if f == "L_eff"
                                                      else 1.36) / 0.34), 2, 6)))
            oat_specs.append((f, mult, dict(kw), ww))
    for f in OAT_LEDGER:
        for mult in (0.5, 1.5):
            kw = dict(base_kw)
            if f not in kw:
                continue
            kw[f] = kw[f] * mult
            oat_specs.append((f, mult, kw, 4))
    jobs = []
    for f, mult, kw, ww in oat_specs:
        for dr in range(N_DRAWS):
            for p in POOL_IDS:
                jobs.append(dict(tag=f"{f}x{mult}|d{dr}|p{p}",
                                 cellkey=(f, mult, dr), pool=p, route="none",
                                 pore=dict(kw), w_phys=ww, n_reads=N_SWEEP,
                                 seed=SEED, map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "R3-OAT"))
    base_mean = float(np.mean([c[("base", 1.0, dr)]["acc"]
                               for dr in range(N_DRAWS)]))
    oat_rows = []
    seen = set()
    for f, mult, kw, ww in oat_specs:
        if f == "base" or (f, mult) in seen:
            continue
        seen.add((f, mult))
        a = np.array([c[(f, mult, dr)]["acc"] for dr in range(N_DRAWS)])
        oat_rows.append({"factor": f, "mult": mult,
                         "acc": float(a.mean()),
                         "delta_vs_base": float(a.mean() - base_mean),
                         "sd_over_draws": float(a.std(ddof=1)),
                         "ctrl": float(np.mean([c[(f, mult, dr)]["ctrl"]
                                                for dr in range(N_DRAWS)]))})
    swing = {}
    for r in oat_rows:
        swing.setdefault(r["factor"], []).append(r["delta_vs_base"])
    oat_swing = sorted(({"factor": k, "swing": float(max(v) - min(v)),
                         "worst": float(min(v)), "best": float(max(v))}
                        for k, v in swing.items()),
                       key=lambda z: -z["swing"])

    # ---- (b) Latin hypercube including the map draw
    lhs_out, lhs_rows = {}, []
    for boost in (3.0, 1.5):
        rng = np.random.default_rng(SEED + int(boost * 10) + 7)
        u = _lhs(n_lhs, len(keys) + 2, rng)
        jobs = []
        for i in range(n_lhs):
            p = {k: LEDGER[k][0] + u[i, j] * (LEDGER[k][1] - LEDGER[k][0])
                 for j, k in enumerate(keys)}
            pid = int(min(N_POOLS - 1, np.floor(u[i, len(keys)] * N_POOLS)))
            dr = int(min(N_MAPS_LEDGER - 1,
                         np.floor(u[i, len(keys) + 1] * N_MAPS_LEDGER)))
            kw, ww, spec = _ledger_pore(p, boost, dr)
            jobs.append(dict(tag=f"b{boost}|{i}", cellkey=(boost, i), pool=pid,
                             route="none", pore=kw, w_phys=ww,
                             n_reads=n_reads, seed=SEED + i, map=spec,
                             map_draw=dr))
        rr = run2(jobs, f"R3-LHS-b{boost}")
        accs = np.array([x["acc"] for x in rr])
        ctrls = np.array([x["acc_shuffled_control"] for x in rr])
        res = {"n_draws": n_lhs, "n_reads": n_reads,
               "median": float(np.median(accs)), "mean": float(accs.mean()),
               "mean_control": float(ctrls.mean()),
               "p05": float(np.percentile(accs, 5)),
               "p95": float(np.percentile(accs, 95))}
        for t in (0.70, 0.80, 0.90, 0.95):
            k = int((accs >= t).sum())
            lo, hi = wilson(k, len(accs))
            res[f"P_ge_{t}"] = k / len(accs)
            res[f"P_ge_{t}_ci"] = [lo, hi]
        # how much of the spread is the map?
        by_draw = {}
        for x in rr:
            by_draw.setdefault(x["map_draw"], []).append(x["acc"])
        res["sd_of_map_means"] = float(np.std([np.mean(v) for v
                                               in by_draw.values()], ddof=1))
        lhs_out[f"boost_{boost}"] = res
        lhs_rows.append({"boost": boost,
                         **{k: v for k, v in res.items()
                            if not k.endswith("_ci")}})

    # ---- (c) Sobol with pool, map_draw and a dummy
    k = len(SOBOL_KEYS)
    rng = np.random.default_rng(SEED + 11)
    A, B = rng.random((n_sobol, k)), rng.random((n_sobol, k))
    mats = {"A": A, "B": B}
    for i in range(k):
        M = A.copy()
        M[:, i] = B[:, i]
        mats[f"AB{i}"] = M
    jobs = []
    for name, M in mats.items():
        for j in range(n_sobol):
            uu = M[j]
            p = {kk: LEDGER[kk][0] + uu[jj] * (LEDGER[kk][1] - LEDGER[kk][0])
                 for jj, kk in enumerate(keys)}
            pid = int(min(N_POOLS - 1, np.floor(uu[len(keys)] * N_POOLS)))
            dr = int(min(N_MAPS_LEDGER - 1,
                         np.floor(uu[len(keys) + 1] * N_MAPS_LEDGER)))
            kw, ww, spec = _ledger_pore(p, WIN["boost"], dr)
            jobs.append(dict(tag=f"{name}|{j}", cellkey=(name, j), mat=name,
                             idx=j, pool=pid, route="none", pore=kw,
                             w_phys=ww, n_reads=n_reads, seed=SEED + j,
                             map=spec))
    rr = run2(jobs, "R3-Sobol")
    Y = {}
    for x in rr:
        Y.setdefault(x["mat"], {})[x["idx"]] = x["acc"]
    yA = np.array([Y["A"][j] for j in range(n_sobol)])
    yB = np.array([Y["B"][j] for j in range(n_sobol)])
    varY = float(np.var(np.concatenate([yA, yB])))
    boot = np.random.default_rng(SEED + 13)
    srows = []
    for i in range(k):
        yAB = np.array([Y[f"AB{i}"][j] for j in range(n_sobol)])
        s1v = float(np.mean(yB * (yAB - yA)) / max(varY, 1e-12))
        st = float(np.mean((yA - yAB) ** 2) / (2 * max(varY, 1e-12)))
        bs = []
        for _ in range(400):
            ix = boot.integers(0, n_sobol, n_sobol)
            v = float(np.var(np.concatenate([yA[ix], yB[ix]])))
            bs.append(float(np.mean((yA[ix] - yAB[ix]) ** 2)
                            / (2 * max(v, 1e-12))))
        lo, hi = np.percentile(bs, [2.5, 97.5])
        srows.append({"parameter": SOBOL_KEYS[i], "S1_first_order": s1v,
                      "ST_total_effect": st, "ST_ci_lo": float(lo),
                      "ST_ci_hi": float(hi),
                      "interaction_share": float(max(st - s1v, 0.0))})
    srows.sort(key=lambda z: -z["ST_total_effect"])
    dummy = next(r for r in srows if r["parameter"] == "dummy_inert")
    for i, r in enumerate(srows):
        r["rank"] = i + 1
        r["above_noise_floor"] = bool(r["ST_ci_lo"] > dummy["ST_ci_hi"])
    mapr = next(r for r in srows if r["parameter"] == "map_draw")
    poolr = next(r for r in srows if r["parameter"] == "pool")
    detail = {
        "oat": {"base_acc_draw_averaged": base_mean, "rows": oat_rows,
                "swing_ranking": oat_swing},
        "lhs": {"cases": lhs_out, "rows": lhs_rows,
                "ledger": {kk: list(v) for kk, v in LEDGER.items()},
                "map_draw_in_ledger": True, "n_maps": N_MAPS_LEDGER,
                "P_spec_works_boost3": lhs_out["boost_3.0"]["P_ge_0.9"],
                "P_spec_works_boost1.5": lhs_out["boost_1.5"]["P_ge_0.9"],
                "s2_prior_comparison":
                    "S2 ran the same ledger with L_eff to 4.0 nm and the map "
                    "fixed at draw 0; this run caps L_eff at 2.04 nm so every "
                    "point is decoder-exact and samples the map, so the two "
                    "P values are NOT interchangeable."},
        "sobol": {"rows": srows, "N": n_sobol, "n_reads": n_reads,
                  "n_evaluations": (k + 2) * n_sobol, "var_Y": varY,
                  "noise_floor_dummy_ST": dummy["ST_total_effect"],
                  "noise_floor_dummy_ci": [dummy["ST_ci_lo"],
                                           dummy["ST_ci_hi"]],
                  "map_draw_ST": mapr["ST_total_effect"],
                  "map_draw_rank": mapr["rank"],
                  "map_draw_above_floor": mapr["above_noise_floor"],
                  "pool_ST": poolr["ST_total_effect"],
                  "pool_rank": poolr["rank"],
                  "n_above_floor": sum(1 for r in srows
                                       if r["above_noise_floor"]
                                       and r["parameter"] != "dummy_inert")},
        "scope_restriction":
            "L_eff capped at 2.04 nm (w = 6) so every evaluation is decoded by "
            "an exact 4**w HMM on its own window. H3's wider rows were "
            "withdrawn; importing them here would have put the artefact into a "
            "Sobol index.",
    }
    record("R3", "Q11", lhs_out["boost_3.0"]["P_ge_0.9"],
           lhs_out["boost_1.5"]["P_ge_0.9"], detail, rows=srows,
           no_artefact_check=True, n_pools=N_POOLS,
           note=f"P(acc>=0.90) = {lhs_out['boost_3.0']['P_ge_0.9']:.3f} at "
                f"boost x3 and {lhs_out['boost_1.5']['P_ge_0.9']:.3f} at x1.5, "
                f"map draw sampled; Sobol: map_draw S_T="
                f"{mapr['ST_total_effect']:.4f} (rank {mapr['rank']}, above "
                f"floor {mapr['above_noise_floor']}), pool rank "
                f"{poolr['rank']}, dummy floor "
                f"{dummy['ST_total_effect']:.4f}; top factor "
                f"{srows[0]['parameter']}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def r4():
    t0 = time.time()
    w3, y1, y2, z2, z4, y3, r1d, w2 = (_get("W3"), _get("Y1"), _get("Y2"),
                                       _get("Z2"), _get("Z4"), _get("Y3"),
                                       _get("R1"), _get("W2"))
    dom = (w3 or {}).get("dominant", "UNKNOWN")
    dom_class = (w3 or {}).get("dominant_class", "UNKNOWN")
    tol = (y2 or {}).get("tolerance_used_for_yield_nm")
    ylo = (y2 or {}).get("joint_yield_min")
    yhi = (y2 or {}).get("joint_yield_max")
    thr = (z2 or {}).get("boost_at_0.90_draw_averaged")
    sep_row = next((r for r in (y3 or {}).get("rows", [])
                    if r.get("d_nm") == 1.5), {})
    sep_ok = sep_row.get("separable_at_3sigma")
    sep_frac = sep_row.get("fractional_difference")
    proxy = (
        f"open-pore conductance is sharp enough: G falls "
        f"{100 * sep_frac:.0f}% between L_eff = 2 and 6 nm against a 1/f floor "
        f"of {sep_row.get('achievable_precision_pct', float('nan')):.2f}%"
        if sep_ok else
        "open-pore conductance alone is NOT sharp enough at the pore's own 1/f "
        "floor -- the pair with blocked-level depth is mandatory"
        if sep_frac is not None else
        "Y3 has not run: the bench proxy is unresolved")
    stages = [
        {"stage": 0, "usd": 335, "hours": 4,
         "what": "core rig plus the HV path for CBD; fabricate pores and "
                 "measure the PAIR (open-pore G, blocked-level depth) on each",
         "measures": "the yield question, not the performance question: what "
                     "fraction of fabricated pores have an effective sensing "
                     "length inside tolerance",
         "decision": (f"PASS if at least 1 pore in "
                      f"{'n/a' if not yhi else round(1.0/max(yhi,1e-9))} lands "
                      f"with inferred L_eff <= "
                      f"{'n/a' if tol is None else round(tol, 2)} nm. The "
                      f"predicted joint yield is "
                      f"{'n/a' if ylo is None else f'{ylo:.1%}-{yhi:.1%}'}; if "
                      f"the observed hit rate is materially below that, the "
                      f"d -> L_eff mapping is wrong and every downstream number "
                      f"is priced on the wrong geometry."),
         "kill": "no pore inside tolerance after 20 fabrications -> the route "
                 "is dead on THIS membrane thickness, whatever the electronics",
         "proxy": proxy},
        {"stage": 1, "usd": 0, "hours": 6,
         "what": "same rig, same pore, one known template",
         "measures": "s_b from the blocked-level histogram",
         "decision": (f"PASS if the implied boost is at or above "
                      f"{'n/a' if thr is None else round(thr, 2)} (Z2's "
                      f"draw-averaged threshold). "
                      + ((z4 or {}).get("rig_verdict", "")[:200])),
         "kill": "implied boost below the threshold -> the spec does not reach "
                 "0.90 at any N on an average map"},
        {"stage": 2, "usd": 20, "hours": 3,
         "what": "two buffers on the same pore",
         "measures": "open-pore noise PSD at 1 M and 4 M",
         "decision": "sigma_delta must fall as 1/sqrt(C). Flat -> the noise is "
                     "not carrier-number fluctuation and the salt lever is "
                     "worth nothing",
         "kill": "the salt lever only"},
        {"stage": 3, "usd": 0, "hours": 8,
         "what": "re-reads on one molecule",
         "measures": "accuracy against N on R1's ladder",
         "decision": (f"the cheap arm gains "
                      f"{(r1d or {}).get('cheap_gain_mean', float('nan')):+.4f} "
                      f"from N=1 to N=10 draw-averaged; EVI of knowing the map "
                      f"in advance is "
                      f"{((r1d or {}).get('evi') or {}).get('evi_accuracy', float('nan')):+.4f} "
                      f"accuracy, so the architecture choice does not wait on "
                      f"this stage"),
         "kill": "none -- this stage prices N, it does not gate the project"},
    ]
    kill = {
        "rank1": {
            "criterion": (f"the fraction of CBD pores with inferred effective "
                          f"sensing length <= "
                          f"{'n/a' if tol is None else round(tol, 2)} nm is "
                          f"below the predicted "
                          f"{'n/a' if ylo is None else f'{ylo:.1%}-{yhi:.1%}'}"),
            "why": "Q9d: the yield, not the tolerance, is the buy gate. A "
                   "tolerance one pore in N meets is a cost multiplier on "
                   "every number downstream of it.",
            "measurement": "open-pore G + blocked-level depth per pore (Y3: "
                           "the PAIR, because G alone is degenerate in "
                           "(d, L_eff))",
            "usd": 335, "hours": 4},
        "rank2": {
            "criterion": f"implied boost < {'n/a' if thr is None else round(thr, 2)}",
            "why": "Z1: the x3 is CHOSEN, and Z2 puts the 0.90 crossing at "
                   f"{'n/a' if thr is None else round(thr, 2)} on an average map",
            "measurement": "blocked-level histogram, same pore, same afternoon",
            "usd": 0, "hours": 6},
        "rank3": {
            "criterion": "the level map of the pore you got is worse than the "
                         "map every prior session assumed",
            "why": f"W2: sd over level maps is "
                   f"{(w2 or {}).get('sd_draw', float('nan')):.4f}, and it does "
                   f"not average away with reads, pools or seeds",
            "measurement": "NONE AVAILABLE before fabrication. This is the one "
                           "risk on the list with no pre-purchase test, which "
                           "is why it is priced as yield rather than measured.",
            "usd": 0, "hours": 0},
    }
    detail = {"dominant_factor": dom, "dominant_class": dom_class,
              "framing": ("the plan is built around FABRICATION RISK"
                          if dom_class in ("hard", "assumption")
                          else "the plan is built around REAGENT COST"),
              "stages": stages, "kill_criteria": kill,
              "total_to_first_decision_usd": 335,
              "tolerance_nm": tol, "joint_yield_range": [ylo, yhi],
              "boost_threshold": thr,
              "what_changed_from_P2":
                  "P2's stage 0 was a PERFORMANCE test on one pore. This "
                  "stage 0 is a YIELD test over many pores, because Q9d shows "
                  "the binding number is the fraction of fabrications that "
                  "land inside tolerance, and because W2 shows the map -- the "
                  "one thing no bench test resolves before fabrication -- "
                  "carries the largest variance component in the project."}
    record("R4", "Q11", None, None, detail, rows=stages,
           no_artefact_check=True,
           note=f"staged plan around {dom} ({dom_class}); first decision $335 "
                f"and it is a YIELD test: predicted joint yield "
                f"{'n/a' if ylo is None else f'{ylo:.1%}-{yhi:.1%}'} at a "
                f"tolerance of {'n/a' if tol is None else round(tol, 2)} nm",
           t_wall=time.time() - t0)
    return detail


def main():
    register()
    out = {}
    out["R1"] = r1()
    out["R2"] = r2()
    out["R3"] = r3()
    out["R4"] = r4()
    return out


if __name__ == "__main__":
    main()
