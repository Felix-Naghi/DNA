"""Q3 -- re-reads across architectures. Q4 -- LiCl."""
from __future__ import annotations

import time

import numpy as np

from src.s10.partC import sigma_kcl, spread_of_blocked
from src.s11.geom11 import n_carriers_sensing
from src.s12.coherent import cells, coherent_pore, run
from src.s12.common12 import POOL_IDS, log, record
from src.s12.queue_impl import (ARCH, ARCH_COST, BREAKTHROUGH_DELTA, N_GATE,
                                N_LADDER, N_SWEEP, SEED, WIN, _arch_job)


# ===========================================================================
# Q3
# ===========================================================================
def n1():
    t0 = time.time()
    jobs = []
    for name in ARCH:
        for N in N_LADDER:
            nr = N_GATE if N <= 10 else 32
            for pid in POOL_IDS:
                j = _arch_job(name, pid, nr, N)
                j.update(tag=f"{name}|N{N}|p{pid}", cellkey=(name, N))
                jobs.append(j)
    c = cells(run(jobs, "N1"))
    rows = []
    for name in ARCH:
        for N in N_LADDER:
            v = c[(name, N)]
            rows.append({"architecture": name, "N": N,
                         "n_reads": N_GATE if N <= 10 else 32,
                         "extra_usd": ARCH_COST[name],
                         "acc": v["acc"], "sd_pool": v["sd_pool"],
                         "sem_pool": v["sem_pool"], "ctrl": v["ctrl"],
                         "beats_control": v["beats_control"],
                         "clears_090_at_2sem":
                             bool(v["acc"] - 2 * v["sem_pool"] >= 0.90)})
    detail = {"rows": rows, "N_ladder": N_LADDER,
              "read_count_rule": "96 reads for N <= 10, 32 for N in {20, 50}; "
                                 "fixed before running and on every row",
              "architectures": list(ARCH)}
    record("N1", "Q3", None, None, detail, rows=rows, n_pools=len(POOL_IDS),
           note="; ".join(f"{n}@N{N_LADDER[-2]} "
                          f"{c[(n, N_LADDER[-2])]['acc']:.4f}" for n in ARCH),
           t_wall=time.time() - t0)
    return detail


def n2(n1d):
    t0 = time.time()
    by = {(r["architecture"], r["N"]): r for r in n1d["rows"]}
    rows = []
    for name in ARCH:
        n_hi = 10 if (name, 10) in by else max(k[1] for k in by if k[0] == name)
        g = by[(name, n_hi)]["acc"] - by[(name, 1)]["acc"]
        rows.append({"architecture": name, "acc_N1": by[(name, 1)]["acc"],
                     "acc_N10": by[(name, n_hi)]["acc"],
                     "gain_N1_to_N10": g, "N_hi": n_hi,
                     "sem_pool_N10": by[(name, n_hi)]["sem_pool"],
                     "extra_usd": ARCH_COST[name]})
    rows.sort(key=lambda z: -z["gain_N1_to_N10"])
    cheap = next(r for r in rows if r["architecture"].startswith("cheap"))
    comb = next(r for r in rows if r["architecture"] == "lock-in + ratio")
    detail = {"rows": rows, "cheap_gain": cheap["gain_N1_to_N10"],
              "combined_gain": comb["gain_N1_to_N10"],
              "report12_2e_combined_gain_measured": 0.0589,
              "cheap_gains_at_least_as_much":
                  bool(cheap["gain_N1_to_N10"] >= comb["gain_N1_to_N10"]),
              "cheap_beats_combined_at_N10":
                  bool(cheap["acc_N10"] > comb["acc_N10"]),
              "margin_at_N10": cheap["acc_N10"] - comb["acc_N10"]}
    record("N2", "Q3", cheap["gain_N1_to_N10"], comb["gain_N1_to_N10"], detail,
           rows=rows, no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"cheap arm gains {cheap['gain_N1_to_N10']:+.4f} from N=1 to "
                f"N=10, combined arm {comb['gain_N1_to_N10']:+.4f}; at N=10 "
                f"cheap {cheap['acc_N10']:.4f} vs combined "
                f"{comb['acc_N10']:.4f} (margin "
                f"{detail['margin_at_N10']:+.4f})",
           t_wall=time.time() - t0)
    return detail


def n3(n1d):
    t0 = time.time()
    by = {}
    for r in n1d["rows"]:
        by.setdefault(r["architecture"], []).append(r)
    rows = []
    for name, rs in by.items():
        best = max(rs, key=lambda z: z["acc"])
        at10 = max(rs, key=lambda z: z["N"])
        rows.append({"architecture": name, "best_N": best["N"],
                     "acc_at_best_N": best["acc"],
                     "sem_pool": best["sem_pool"],
                     "acc_at_N10": at10["acc"],
                     "extra_usd": ARCH_COST[name],
                     "acc_per_100usd": ((best["acc"] - 0.5938)
                                        / max(ARCH_COST[name], 1) * 100)})
    rows.sort(key=lambda z: -z["acc_at_best_N"])
    cheap_rank = 1 + [r["architecture"] for r in rows].index(
        "cheap (salt+geometry)")
    detail = {"rows": rows,
              "ranking_by_accuracy": [r["architecture"] for r in rows],
              "cheap_rank_at_own_best_N": cheap_rank,
              "report10_F3_ranking": "A4 salt+thin membrane dominated every "
                                     "stratum at $20, computed at N = 1",
              "ranking_changed_vs_report10": bool(cheap_rank != 1),
              "baseline_used_for_per_dollar": 0.5938}
    record("N3", "Q3", None, None, detail, rows=rows, n_pools=len(POOL_IDS),
           note=f"at each architecture's own best N: "
                f"{' > '.join(r['architecture'] for r in rows)}; cheap arm "
                f"ranks {cheap_rank}",
           t_wall=time.time() - t0)
    return detail


def n4(n1d):
    t0 = time.time()
    by = {}
    for r in n1d["rows"]:
        by.setdefault(r["architecture"], []).append(r)
    rows = []
    for name, rs in by.items():
        rs = sorted(rs, key=lambda z: z["N"])
        Ns = np.array([r["N"] for r in rs], dtype=float)
        ys = np.array([r["acc"] for r in rs], dtype=float)
        best = {"ceiling": float(ys.max()), "a": 0.0, "b": 0.5, "resid": 9e9}
        for b in np.linspace(0.1, 1.5, 29):
            X = np.stack([np.ones_like(Ns), Ns ** (-b)], axis=1)
            coef, *_ = np.linalg.lstsq(X, ys, rcond=None)
            r2 = float(np.sqrt(np.mean((X @ coef - ys) ** 2)))
            if r2 < best["resid"]:
                best = {"ceiling": float(coef[0]), "a": float(-coef[1]),
                        "b": float(b), "resid": r2}
        rows.append({"architecture": name, "ceiling": best["ceiling"],
                     "fit_a": best["a"], "fit_b": best["b"],
                     "fit_rms_resid": best["resid"],
                     "acc_N1": rs[0]["acc"], "acc_N50": rs[-1]["acc"],
                     "stochastic_share": best["ceiling"] - rs[0]["acc"],
                     "systematic_share": 1.0 - best["ceiling"]})
    rows.sort(key=lambda z: -z["ceiling"])
    detail = {"rows": rows,
              "model": "acc(N) = ceiling - a * N^(-b); b scanned on a grid, "
                       "ceiling and a by least squares at each b",
              "reading": "stochastic share = what averaging can still buy; "
                         "systematic share = what no N ever removes"}
    record("N4", "Q3", None, None, detail, rows=rows, n_pools=len(POOL_IDS),
           note="; ".join(f"{r['architecture']} ceiling {r['ceiling']:.4f} "
                          f"(sys {r['systematic_share']:.4f})" for r in rows),
           t_wall=time.time() - t0)
    return detail


# ===========================================================================
# Q4 -- LiCl
# ===========================================================================
LICL = {"mobility_ratio": 0.52, "visc_coeff": 0.09, "brake_ref_C": 4.0,
        "brake_at_ref": 10.0, "solubility_M": 20.0}
LICL_C = [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 14.0, 20.0]
KCL_C = [0.5, 1.0, 2.0, 4.0, 4.6]


def licl_sigma(c):
    """LiCl conductivity, S/m: session 10's activity roll-off, times the Li+
    mobility ratio, times a viscosity factor exp(-k C).

    The viscosity term is the countervailing physics session 10 did not model.
    LiCl thickens steeply above ~8 M and ionic mobility goes as 1/eta.
    k = 0.09 per molar is ASSUMED -- chosen so 20 M carries about a sixth of
    dilute LiCl's mobility, the right order for a near-saturated solution --
    and is NOT fitted to any accuracy number here.
    """
    return (sigma_kcl(c, "KCl") * LICL["mobility_ratio"]
            * float(np.exp(-LICL["visc_coeff"] * c)))


def licl_v_bases(c, v0=1000.0):
    """Translocation speed under LiCl braking, concentration dependent.
    Normalised so 4 M reproduces session 10's flat 10x brake. ASSUMED."""
    k = (LICL["brake_at_ref"] - 1.0) / LICL["brake_ref_C"]
    return float(v0 / (1.0 + k * c))


def salt_pore(d, L, c, salt, boost):
    """`coherent_pore` with the LiCl conductivity, brake and thermal floor
    substituted in. KCl is returned untouched."""
    kw, w_phys, dg = coherent_pore(d, L, c, boost, salt="KCl")
    if salt != "LiCl":
        return kw, w_phys, dg
    from src.s10.partA import K_B, T_K
    from src.s10.partC import ALPHA_H, I_MAX_TIA_PA, V_BIAS
    dd, LL = d * 1e-9, L * 1e-9
    G = licl_sigma(c) / (4 * LL / (np.pi * dd ** 2) + 1.0 / dd)
    I = G * V_BIAS * 1e12
    N = n_carriers_sensing(d, L, c)
    i_th = np.sqrt(4 * K_B * T_K * G) * 1e12
    i_w = float(np.sqrt(i_th ** 2 + 0.060 ** 2))
    coeff = ALPHA_H / max(N, 1e-9)
    f_c = float(I ** 2 * coeff / max(kw["mult_frac"] * i_w ** 2, 1e-30))
    v = licl_v_bases(c)
    sb = spread_of_blocked(c, dg["s0"])
    kw.update(i_open=float(I), i_white=i_w, f_c=f_c, v_bases=v, spread_frac=sb)
    dg.update(G_nS=G * 1e9, I_open_pA=I, N_carriers=N, f_c_Hz=f_c, v_bases=v,
              salt="LiCl", c_molar=c, i_white_pA=i_w, spread_of_blocked=sb,
              sigma_delta=float(np.sqrt(coeff * np.log(
                  max(kw["f_sample"] / 2, 2) / max(v / 200, 1e-3)))),
              tia_saturated=bool(I > I_MAX_TIA_PA))
    return kw, w_phys, dg


def k1():
    t0 = time.time()
    jobs, meta = [], {}
    for salt, Cs in (("LiCl", LICL_C), ("KCl", KCL_C)):
        for c in Cs:
            kw, w_phys, dg = salt_pore(WIN["d"], WIN["L"], c, salt,
                                       WIN["boost"])
            meta[(salt, c)] = dg
            for pid in POOL_IDS:
                jobs.append(dict(tag=f"{salt}{c}|p{pid}", cellkey=(salt, c),
                                 pool=pid, route="none", pore=dict(kw),
                                 w_phys=w_phys, spanning=True,
                                 n_reads=N_GATE, seed=SEED))
    cc = cells(run(jobs, "K1"))
    rows = []
    for (salt, c), v in sorted(cc.items()):
        dg = meta[(salt, c)]
        rows.append({"salt": salt, "c_molar": c, "acc": v["acc"],
                     "sd_pool": v["sd_pool"], "sem_pool": v["sem_pool"],
                     "ctrl": v["ctrl"], "beats_control": v["beats_control"],
                     "N_carriers": dg["N_carriers"],
                     "sigma_S_per_m": (licl_sigma(c) if salt == "LiCl"
                                       else sigma_kcl(c, "KCl")),
                     "I_open_pA": dg["I_open_pA"],
                     "s_b": dg["spread_of_blocked"],
                     "sigma_delta": dg["sigma_delta"],
                     "v_bases": dg["v_bases"], "f_c_Hz": dg["f_c_Hz"],
                     "physical": v["physical"],
                     "tia_saturated": dg["tia_saturated"]})
    li = sorted([r for r in rows if r["salt"] == "LiCl"],
                key=lambda z: z["c_molar"])
    kc = sorted([r for r in rows if r["salt"] == "KCl"],
                key=lambda z: z["c_molar"])
    la = [r["acc"] for r in li]
    monotone = all(la[i] >= la[i - 1] - 1e-12 for i in range(1, len(la)))
    best_li = max(li, key=lambda z: z["acc"])
    best_kc = max(kc, key=lambda z: z["acc"])
    detail = {
        "rows": rows, "licl_monotone_to_solubility": bool(monotone),
        "licl_best": best_li, "kcl_best": best_kc,
        "licl_interior_optimum": bool(not monotone),
        "missing_physics_flag": bool(monotone),
        "missing_physics_note": (
            "LiCl accuracy rises monotonically to 20 M with every modelled "
            "countervailing term on. Per the standing rule this is a "
            "MISSING-PHYSICS BUG, not a discovery. Candidate missing terms: "
            "DNA condensation/aggregation at very high ionic strength; pore "
            "wetting failure; Li+ site-binding saturating the blockade; "
            "electrode polarisation at multi-molar chloride; the "
            "Debye length falling below the ion radius so continuum "
            "conductivity stops applying."
            if monotone else
            "LiCl shows an interior optimum, so the mobility and viscosity "
            "terms do bound the high end without an extra mechanism."),
        "model_terms": {
            "mobility_ratio": LICL["mobility_ratio"],
            "viscosity": f"exp(-{LICL['visc_coeff']} C) on the mobility",
            "brake": f"v = v0 / (1 + {(LICL['brake_at_ref'] - 1) / LICL['brake_ref_C']:.3f} C)",
            "marks": "mobility ratio EXTERNAL EVIDENCE (UNVERIFIED); "
                     "viscosity coefficient and brake law ASSUMED"}}
    record("K1", "Q4", best_li["acc"], best_kc["acc"], detail, rows=rows,
           no_artefact_check=True,
           sd_pool=float(np.mean([r["sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS),
           note=f"best LiCl {best_li['acc']:.4f} at {best_li['c_molar']} M vs "
                f"best KCl {best_kc['acc']:.4f} at {best_kc['c_molar']} M; "
                f"LiCl monotone to solubility: {monotone}",
           t_wall=time.time() - t0)
    return detail


def k2(k1d):
    t0 = time.time()
    rows = k1d["rows"]
    li = sorted([r for r in rows if r["salt"] == "LiCl"],
                key=lambda z: z["c_molar"])
    detail = {"rows": rows,
              "carrier_gain_0.5_to_20M": li[-1]["N_carriers"] / li[0]["N_carriers"],
              "conductivity_ratio_0.5_to_20M": li[-1]["sigma_S_per_m"] / li[0]["sigma_S_per_m"],
              "sigma_delta_ratio": li[-1]["sigma_delta"] / li[0]["sigma_delta"],
              "s_b_ratio": li[-1]["s_b"] / max(li[0]["s_b"], 1e-9),
              "v_bases_ratio": li[-1]["v_bases"] / li[0]["v_bases"],
              "accuracy_0.5M": li[0]["acc"], "accuracy_20M": li[-1]["acc"],
              "reading": "N_c rises linearly in C and sigma_delta falls as "
                         "1/sqrt(N_c); conductivity rises sub-linearly then "
                         "falls as viscosity bites; the brake lowers f_lo and "
                         "admits more 1/f. Net accuracy is the only number "
                         "that settles which wins."}
    record("K2", "Q4", None, None, detail, rows=rows, n_pools=len(POOL_IDS),
           note=f"LiCl 0.5 -> 20 M: N_c x{detail['carrier_gain_0.5_to_20M']:.0f}, "
                f"conductivity x{detail['conductivity_ratio_0.5_to_20M']:.2f}, "
                f"sigma_delta x{detail['sigma_delta_ratio']:.2f}, speed "
                f"x{detail['v_bases_ratio']:.2f}, accuracy "
                f"{li[0]['acc']:.4f} -> {li[-1]['acc']:.4f}",
           t_wall=time.time() - t0)
    return detail


def k3():
    t0 = time.time()
    grid = []
    for salt, Cs in (("KCl", [1.0, 2.0, 4.0, 4.6]),
                     ("LiCl", [2.0, 4.0, 8.0, 14.0, 20.0])):
        for c in Cs:
            for d in (1.2, 1.5, 2.0):
                for L in (1.0, 1.4, 2.0):
                    grid.append((salt, c, d, L))
    jobs, meta = [], {}
    for key in grid:
        salt, c, d, L = key
        kw, w_phys, dg = salt_pore(d, L, c, salt, WIN["boost"])
        meta[key] = dg
        for pid in POOL_IDS:
            jobs.append(dict(tag=f"{salt}|{c}|{d}|{L}|p{pid}", cellkey=key,
                             pool=pid, route="none", pore=dict(kw),
                             w_phys=w_phys, spanning=True, n_reads=N_SWEEP,
                             seed=SEED))
    cc = cells(run(jobs, "K3-screen"))
    scr = []
    for key, v in cc.items():
        salt, c, d, L = key
        dg = meta[key]
        scr.append({"salt": salt, "c_molar": c, "d_nm": d, "L_eff_nm": L,
                    "acc48": v["acc"], "sem_pool": v["sem_pool"],
                    "ctrl": v["ctrl"], "physical": v["physical"],
                    "beats_control": v["beats_control"],
                    "tia_saturated": dg["tia_saturated"],
                    "is_a_result": bool(v["physical"] and v["beats_control"]
                                        and not dg["tia_saturated"])})
    ok = sorted([r for r in scr if r["is_a_result"]],
                key=lambda z: -z["acc48"])
    top = ok[:4]
    jobs2 = []
    for i, r in enumerate(top):
        kw, w_phys, _ = salt_pore(r["d_nm"], r["L_eff_nm"], r["c_molar"],
                                  r["salt"], WIN["boost"])
        for pid in POOL_IDS:
            jobs2.append(dict(tag=f"top{i}|p{pid}", cellkey=("top", i),
                              pool=pid, route="none", pore=dict(kw),
                              w_phys=w_phys, spanning=True, n_reads=N_GATE,
                              seed=SEED))
    kwc, wpc, _ = coherent_pore(WIN["d"], WIN["L"], WIN["C"], WIN["boost"])
    for pid in POOL_IDS:
        jobs2.append(dict(tag=f"c5b|p{pid}", cellkey=("ctrl", 0), pool=pid,
                          route="none", pore=dict(kwc), w_phys=wpc,
                          spanning=True, n_reads=N_GATE, seed=SEED))
    c2 = cells(run(jobs2, "K3-confirm"))
    conf = []
    for i, r in enumerate(top):
        v = c2[("top", i)]
        conf.append({**r, "acc96": v["acc"], "sd_pool96": v["sd_pool"],
                     "sem_pool96": v["sem_pool"], "ctrl96": v["ctrl"]})
    ctrl = c2[("ctrl", 0)]
    best = max(conf, key=lambda z: z["acc96"])
    detail = {"screen": scr, "confirmed": conf,
              "c5b_control_same_batch": ctrl, "best": best,
              "delta_vs_c5b": best["acc96"] - ctrl["acc"],
              "breakthrough": bool(best["acc96"]
                                   >= ctrl["acc"] + BREAKTHROUGH_DELTA),
              "n_screened": len(scr), "n_valid": len(ok)}
    record("K3", "Q4", best["acc96"], ctrl["acc"], detail, rows=conf,
           sd_pool=best["sd_pool96"], n_pools=len(POOL_IDS),
           note=f"joint optimum {best['salt']} {best['c_molar']} M, d="
                f"{best['d_nm']} nm, L_eff={best['L_eff_nm']} nm -> "
                f"{best['acc96']:.4f} +-{best['sem_pool96']:.4f} against the "
                f"C5b point at {ctrl['acc']:.4f} in the same batch "
                f"(delta {best['acc96'] - ctrl['acc']:+.4f})",
           t_wall=time.time() - t0)
    return detail


def k4(k3d):
    t0 = time.time()
    cvs = [0.4, 0.6, 0.75, 1.0, 1.2, 1.4]
    b = k3d["best"]
    points = {"KCl winner": (WIN["d"], WIN["L"], WIN["C"], "KCl"),
              "best joint point": (b["d_nm"], b["L_eff_nm"], b["c_molar"],
                                   b["salt"])}
    jobs = []
    for name, (d, L, c, salt) in points.items():
        for cv in cvs:
            kw, w_phys, _ = salt_pore(d, L, c, salt, WIN["boost"])
            kw["dwell_cv"] = cv
            for pid in POOL_IDS:
                jobs.append(dict(tag=f"{name}|cv{cv}|p{pid}",
                                 cellkey=(name, cv), pool=pid, route="none",
                                 pore=dict(kw), w_phys=w_phys, spanning=True,
                                 n_reads=N_GATE, seed=SEED))
    cc = cells(run(jobs, "K4"))
    rows = [{"point": n, "dwell_cv": cv, "acc": cc[(n, cv)]["acc"],
             "sem_pool": cc[(n, cv)]["sem_pool"], "ctrl": cc[(n, cv)]["ctrl"]}
            for n in points for cv in cvs]
    cost = {}
    for n in points:
        a = [cc[(n, cv)]["acc"] for cv in cvs]
        cost[n] = {"acc_at_cv0.4": a[0], "acc_at_cv1.4": a[-1],
                   "cost_of_high_cv": a[0] - a[-1],
                   "value_of_halving_cv_1.4_to_0.7":
                       float(np.interp(0.7, cvs, a) - a[-1])}
    detail = {"rows": rows, "cost_of_cv": cost,
              "points": {k: list(v) for k, v in points.items()},
              "HONEST_LIMITATION":
                  "This model does NOT couple the LiCl brake to dwell_cv: "
                  "v_bases and dwell_cv are independent inputs and the brake "
                  "changes only v_bases. What is measured here is the VALUE of "
                  "a dwell-CV improvement at each operating point. Whether "
                  "LiCl delivers one is UNMEASURED and must not be reported as "
                  "if it were.",
              "pricing": "IF LiCl halved the CV from 1.4 to 0.7, the accuracy "
                         "that buys is `value_of_halving_cv_1.4_to_0.7`, for "
                         "the same $0.15 of reagent that buys the SNR."}
    record("K4", "Q4", None, None, detail, rows=rows, n_pools=len(POOL_IDS),
           note="; ".join(f"{k}: CV 0.4->1.4 costs {v['cost_of_high_cv']:+.4f}"
                          for k, v in cost.items())
                + " -- brake-to-CV coupling UNMEASURED",
           t_wall=time.time() - t0)
    return detail
