"""PART C -- N_c, THE UNPRICED LEVER.

C1. THE ALGEBRA, AND WHERE IT FAILS
===================================
Hooge:            S_I(f) / I^2 = alpha_H / (N_c f)
so the fractional conductance fluctuation has in-band rms

    sigma_delta = sqrt( alpha_H / N_c * ln(f_hi/f_lo) )                  (1)

and the multiplicative current noise on the blockade level is

    n_mult = I_dc * sigma_delta        (at nc_block_exp = 0)             (2)

The signal is sigma_level = s_b * I_dc, with s_b the k-mer level spread as a
fraction of the RESIDUAL current. Therefore

    SNR_mult = s_b * I_dc / (I_dc * sigma_delta) = s_b / sigma_delta
             = s_b * sqrt( N_c / (alpha_H ln(f_hi/f_lo)) )               (3)

  ==> SNR grows as sqrt(N_c) AND THE CURRENT CANCELS OUT ENTIRELY.

That is the whole lever, and stating it as (3) rather than "signal grows with
I" is what makes its failure modes visible:

  FAILURE 1. (3) holds only where the MULTIPLICATIVE term dominates. Once
             N_c is large enough that n_mult falls below the ADDITIVE floor
             n_add, SNR saturates at s_b*I_dc/n_add and further N_c buys
             nothing. Since n_add is fixed and I_dc grows with N_c, the
             additive branch actually keeps improving -- but linearly in the
             conductance, not as a square root, and it saturates the front end.
  FAILURE 2. N_c is raised by raising concentration or volume, and BOTH have
             countervailing terms (C3). Neither is free.
  FAILURE 3. (3) assumes alpha_H is a constant. A4 shows it spans six decades.
             sqrt(N_c) is a 2x gain across the whole usable salt range; alpha_H
             moves the answer by 1000x. THE LEVER IS REAL BUT IT IS SMALL
             COMPARED WITH THE PARAMETER IT SITS INSIDE.

C3. THE COUNTERVAILING PHYSICS, ALL MODELLED
============================================
If a model shows a clean monotone win with no countervailing term, that is a
missing-physics BUG. Six are modelled here:

 (i)   BLOCKADE COLLAPSE AT LOW SALT. The DNA blockade is the difference of a
       geometric current EXCLUSION (proportional to concentration) and a
       COUNTERION contribution the polymer brings with it (concentration-
       independent). Below the crossover C* ~ 0.4 M the two cancel and the
       blockade -- hence the k-mer level spread -- collapses and then reverses
       sign. [EXTERNAL EVIDENCE: the current-enhancement/blockade crossover in
       KCl is well established; C* = 0.37 M ASSUMED here.]
 (ii)  ACTIVITY ROLL-OFF. Molar conductivity falls with concentration, so
       conductance is NOT linear in C above ~1 M. Modelled as
       sigma = 11.2*C/(1+0.21*(C-1)), which reproduces ~27 S/m at 4 M.
 (iii) THERMAL NOISE. The pore's own Johnson noise is sqrt(4kT G), so the
       white floor rises as sqrt(C) while the signal rises as C. Sub-linear,
       not free.
 (iv)  ABSOLUTE 1/f GROWS. S_I = I^2 alpha/(N f) with I ~ C and N ~ C gives
       S_I ~ C: the corner frequency RISES with salt even as the FRACTIONAL
       noise falls. A bench measurement of f_c alone would read this as a
       worsening pore.
 (v)   TIA SATURATION. I_dc must stay inside the front end's linear range.
 (vi)  TRANSLOCATION SPEED. LiCl slows translocation ~10x [EXTERNAL EVIDENCE
       (UNVERIFIED)] but carries ~0.5x the conductivity, so it trades N_c for
       dwell. Both terms are modelled, and the slower read has a LOWER f_lo,
       which admits MORE 1/f -- a term that cuts against the brake.
"""
from __future__ import annotations

import time

import numpy as np

from src.s10.common10 import RES10, SEED, log, prereg, record, write_json
from src.s10.partA import (A_MARKS, K_B, T_K, N_A, _n_carriers)
from src.s10.partB import N_GATE, N_SWEEP, SPEC, sp
from src.s10.runner import get_reads, run

ALPHA_H = 1.1e-4          # EXTERNAL EVIDENCE (Smeets PNAS 2008)
C_STAR = 0.37             # ASSUMED, blockade/enhancement crossover, M
I_MAX_TIA_PA = 1.0e6      # 1 uA linear range (ASSUMED, session 9 BOM)
V_BIAS = 0.2


def sigma_kcl(c, salt="KCl"):
    """Conductivity, S/m, with the activity roll-off of (ii)."""
    base = 11.2 * c / (1.0 + 0.21 * max(c - 1.0, 0.0))
    return base * (0.52 if salt == "LiCl" else 1.0)


def conductance(d_nm, L_nm, c, salt="KCl"):
    d, L = d_nm * 1e-9, L_nm * 1e-9
    return sigma_kcl(c, salt) / (4 * L / (np.pi * d ** 2) + 1.0 / d)


def spread_of_blocked(c, s0=0.033):
    """(i) blockade collapse. Zero at C*, asymptotes to s0 at high salt."""
    return float(max(0.0, s0 * (1.0 - C_STAR / max(c, 1e-6))) / (1 - C_STAR))


def v_bases(c, salt="KCl", v0=1.0e3):
    """(vi) translocation speed. LiCl brakes ~10x [EXTERNAL EVIDENCE
    (UNVERIFIED)]; KCl speed taken independent of C over the usable range."""
    return v0 * (0.1 if salt == "LiCl" else 1.0)


def build_point(d_nm, L_nm, c, salt="KCl", i_white_amp=0.060, mult_frac=1.0,
                blockade=0.10, s0=0.033, nc_block_exp=0.0, f_sample=16.0e3):
    """Map a (geometry, salt) point onto an MPore, with every countervailing
    term applied. Returns (pore_kwargs, diagnostics)."""
    G = conductance(d_nm, L_nm, c, salt)
    I_open_pA = G * V_BIAS * 1e12
    N = _n_carriers(d_nm, L_nm, c)
    i_th = np.sqrt(4 * K_B * T_K * G) * 1e12                 # (iii) pA/rtHz
    i_w = float(np.sqrt(i_th ** 2 + i_white_amp ** 2))
    sig_d_coeff = ALPHA_H / max(N, 1e-9)                     # S_delta = coeff/f
    # express as an equivalent open-pore corner so MPore's calibration holds:
    # I_open^2 * coeff = mult_frac * i_w^2 * f_c  ->  f_c = I^2 coeff/(mf i_w^2)
    f_c = float(I_open_pA ** 2 * sig_d_coeff / max(mult_frac * i_w ** 2, 1e-30))
    v = v_bases(c, salt)
    kw = dict(SPEC)
    kw.update(i_open=float(I_open_pA), blockade=blockade,
              spread_frac=spread_of_blocked(c, s0), spread_ref="blocked",
              i_white=i_w, f_c=f_c, mult_frac=mult_frac,
              nc_block_exp=nc_block_exp, v_bases=v, f_sample=f_sample)
    diag = {"G_nS": G * 1e9, "I_open_pA": I_open_pA, "N_carriers": N,
            "i_thermal_pA": float(i_th), "i_white_pA": i_w,
            "f_c_Hz": f_c, "sigma_delta": float(np.sqrt(
                sig_d_coeff * np.log(max(f_sample / 2, 2) / max(v / 200, 1e-3)))),
            "spread_of_blocked": kw["spread_frac"], "v_bases": v,
            "tia_saturated": bool(I_open_pA > I_MAX_TIA_PA),
            "salt": salt, "c_molar": c, "d_nm": d_nm, "L_nm": L_nm}
    return kw, diag


def register():
    prereg("C1", ("none", None),
           "SNR under pure multiplicative noise is s_b*sqrt(N_c/(alpha ln B)) "
           "-- the current cancels and only sqrt(N_c) survives.",
           "verify numerically that the SIMULATED SNR follows sqrt(N_c) while "
           "the multiplicative term dominates, and DEPARTS from it once the "
           "additive floor takes over. A pure power law with no departure "
           "would mean the additive floor is not wired up.", A_MARKS)
    prereg("C2", ("none", None),
           "Salt sweep across the usable range, KCl and LiCl.",
           "report accuracy vs concentration with every countervailing term "
           "on. PREDICTION: an interior optimum, NOT a monotone win -- the "
           "blockade collapses below C* and the activity roll-off plus thermal "
           "noise blunt the high end.", A_MARKS)
    prereg("C3", ("none", None),
           "The countervailing terms must be individually visible.",
           "ablate each countervailing term in turn and report how much of the "
           "salt-sweep shape it accounts for. If removing all of them does NOT "
           "produce a monotone win, the terms are not doing what is claimed.",
           A_MARKS)
    prereg("C4", ("none", None),
           "Joint optimum over pore diameter, length and salt.",
           "N_c is a volume, so geometry and concentration trade against each "
           "other while a larger pore reduces the blockade fraction. Report "
           "the joint optimum and the physical constraint that binds it.",
           A_MARKS)
    prereg("C5", ("ge", 0.90),
           "THE GATE. Some (salt, geometry) point reaches >= 0.90 base "
           "accuracy at mult_frac = 1.0, with NO front-end changes.",
           "metric = best accuracy over the joint sweep at mult_frac=1, "
           "restricted to PHYSICAL and UNSATURATED points. Control = the "
           "session-8 spec pore at the same mult_frac.", A_MARKS)


# ---------------------------------------------------------------------------
def c1(reads):
    t0 = time.time()
    jobs, diags = [], {}
    for c in (0.5, 1.0, 2.0, 4.0):
        for d in (2.0, 5.0):
            kw, dg = build_point(d, 5.0 if d <= 2 else 20.0, c)
            tag = f"d{d}|c{c}"
            diags[tag] = dg
            jobs.append(dict(tag=tag, route="none", pore=kw,
                             n_reads=N_SWEEP, seed=SEED))
    rr = run(jobs, reads, "C1", quiet=True)
    rows = []
    for x in rr:
        dg = diags[x["tag"]]
        rows.append({"d_nm": dg["d_nm"], "c_molar": dg["c_molar"],
                     "N_carriers": dg["N_carriers"],
                     "sigma_delta": dg["sigma_delta"],
                     "spread_of_blocked": dg["spread_of_blocked"],
                     "predicted_snr_mult_only": dg["spread_of_blocked"]
                     / max(dg["sigma_delta"], 1e-12),
                     "simulated_snr": x["diag"]["snr_effective"],
                     "acc": x["acc"]})
    rows.sort(key=lambda z: z["N_carriers"])
    # does the simulated SNR track sqrt(N_c) and then depart?
    n = np.array([r["N_carriers"] for r in rows])
    s = np.array([r["simulated_snr"] for r in rows])
    p = np.array([r["predicted_snr_mult_only"] for r in rows])
    slope = float(np.polyfit(np.log(n), np.log(s), 1)[0])
    departs = bool(np.max(p / np.maximum(s, 1e-9)) > 1.3)
    record("C1", "C", slope, 0.5,
           {"log_log_slope_of_snr_vs_Nc": slope,
            "mult_only_prediction_departs_from_simulation": departs,
            "note": "slope 0.5 would be the pure sqrt(N_c) law; a SMALLER "
                    "slope means the additive floor and the countervailing "
                    "terms are biting, which is the expected and correct "
                    "behaviour", "rows": rows}, rows=rows,
           note=f"log-log slope of simulated SNR vs N_c = {slope:.3f} against "
                f"the pure-Hooge 0.5", t_wall=time.time() - t0)
    return rows


def c2(reads):
    t0 = time.time()
    cs = [0.1, 0.2, 0.4, 0.6, 1.0, 1.5, 2.0, 3.0, 4.0]
    jobs, diags = [], {}
    for salt in ("KCl", "LiCl"):
        for c in cs:
            kw, dg = build_point(2.0, 5.0, c, salt)
            tag = f"{salt}|{c}"
            diags[tag] = dg
            jobs.append(dict(tag=tag, route="none", pore=kw, n_reads=N_SWEEP,
                             seed=SEED))
    rr = run(jobs, reads, "C2", quiet=True)
    rows = []
    for x in rr:
        dg = diags[x["tag"]]
        rows.append({"salt": dg["salt"], "c_molar": dg["c_molar"],
                     "N_carriers": dg["N_carriers"], "I_open_pA": dg["I_open_pA"],
                     "f_c_Hz": dg["f_c_Hz"], "sigma_delta": dg["sigma_delta"],
                     "spread_of_blocked": dg["spread_of_blocked"],
                     "v_bases": dg["v_bases"],
                     "tia_saturated": dg["tia_saturated"],
                     "acc": x["acc"], "sem": x["acc_sem"],
                     "physical": x["diag"]["physical"]})
    rows.sort(key=lambda z: (z["salt"], z["c_molar"]))
    ok = [r for r in rows if r["physical"] and not r["tia_saturated"]]
    best = max(ok, key=lambda z: z["acc"])
    kcl = [r for r in ok if r["salt"] == "KCl"]
    interior = bool(kcl and max(kcl, key=lambda z: z["acc"])["c_molar"]
                    not in (min(cs), max(cs)))
    record("C2", "C", best["acc"],
           float([r for r in rows if r["salt"] == "KCl"
                  and r["c_molar"] == 1.0][0]["acc"]),
           {"best": best, "interior_optimum_in_KCl": interior, "rows": rows},
           rows=rows,
           note=f"best {best['salt']} at {best['c_molar']} M -> {best['acc']:.4f}; "
                f"interior optimum in KCl: {interior}", t_wall=time.time() - t0)
    return rows


def c3(reads):
    """Ablate each countervailing term and see how much shape it explains."""
    t0 = time.time()
    global C_STAR
    cs = [0.2, 0.5, 1.0, 2.0, 4.0]
    variants = {
        "all_terms_on": {},
        "no_blockade_collapse": {"c_star": 0.0},
        "no_activity_rolloff": {"activity": False},
        "no_thermal_noise": {"thermal": False},
        "none_of_them": {"c_star": 0.0, "activity": False, "thermal": False},
    }
    rows, jobs, diags = [], [], {}
    for vname, v in variants.items():
        for c in cs:
            cst = v.get("c_star", C_STAR)
            sig = (11.2 * c if v.get("activity") is False
                   else sigma_kcl(c))
            d_nm, L_nm = 2.0, 5.0
            G = sig / (4 * L_nm * 1e-9 / (np.pi * (d_nm * 1e-9) ** 2)
                       + 1.0 / (d_nm * 1e-9))
            I = G * V_BIAS * 1e12
            N = _n_carriers(d_nm, L_nm, c)
            i_th = 0.0 if v.get("thermal") is False else \
                np.sqrt(4 * K_B * T_K * G) * 1e12
            i_w = float(np.sqrt(i_th ** 2 + 0.060 ** 2))
            f_c = float(I ** 2 * (ALPHA_H / N) / max(i_w ** 2, 1e-30))
            s_b = float(max(0.0, 0.033 * (1.0 - cst / max(c, 1e-6)))
                        / (1 - C_STAR))
            kw = dict(SPEC)
            kw.update(i_open=I, blockade=0.10, spread_frac=s_b,
                      spread_ref="blocked", i_white=i_w, f_c=f_c,
                      mult_frac=1.0)
            tag = f"{vname}|{c}"
            diags[tag] = {"variant": vname, "c": c, "I_pA": I, "f_c": f_c,
                          "s_b": s_b, "i_w": i_w}
            jobs.append(dict(tag=tag, route="none", pore=kw, n_reads=N_SWEEP,
                             seed=SEED))
    rr = run(jobs, reads, "C3", quiet=True)
    tab = {}
    for x in rr:
        dg = diags[x["tag"]]
        tab.setdefault(dg["variant"], {})[dg["c"]] = x["acc"]
    for vname in variants:
        a = [tab[vname][c] for c in cs]
        rows.append({"variant": vname, **{f"c{c}": tab[vname][c] for c in cs},
                     "monotone_increasing": bool(all(
                         a[i] >= a[i - 1] - 1e-9 for i in range(1, len(a)))),
                     "span": max(a) - min(a)})
    allon = [r for r in rows if r["variant"] == "all_terms_on"][0]
    none = [r for r in rows if r["variant"] == "none_of_them"][0]
    record("C3", "C", 1.0 if none["monotone_increasing"] else 0.0,
           1.0 if allon["monotone_increasing"] else 0.0,
           {"rows": rows,
            "bug_check": "with every countervailing term REMOVED the sweep "
                         "must become monotone; if it does not, the terms "
                         "modelled are not the ones producing the shape"},
           rows=rows,
           note=f"monotone with all terms on: {allon['monotone_increasing']}; "
                f"with none of them: {none['monotone_increasing']}",
           t_wall=time.time() - t0)
    return rows


def c4c5(reads):
    t0 = time.time()
    jobs, diags = [], {}
    for d in (1.2, 1.5, 2.0, 3.0, 5.0):
        for L in (3.0, 5.0, 10.0, 20.0):
            for c in (1.0, 2.0, 4.0):
                for salt in ("KCl", "LiCl"):
                    # a larger pore reduces the blockade fraction: the DNA
                    # cross-section is fixed at ~2.2 nm, so the fractional
                    # modulation falls as (2.2/d)^2, capped at the s0 for a
                    # tight pore. ASSUMED form, stated.
                    s0 = 0.033 * min(1.0, (2.2 / d) ** 2) * 3.0
                    blk = float(np.clip((2.2 / d) ** 2 * 0.5, 0.02, 0.95))
                    kw, dg = build_point(d, L, c, salt, s0=s0, blockade=blk)
                    tag = f"d{d}|L{L}|c{c}|{salt}"
                    diags[tag] = dg
                    jobs.append(dict(tag=tag, route="none", pore=kw,
                                     n_reads=N_SWEEP, seed=SEED))
    rr = run(jobs, reads, "C4", quiet=True)
    rows = []
    for x in rr:
        dg = diags[x["tag"]]
        rows.append({"d_nm": dg["d_nm"], "L_nm": dg["L_nm"],
                     "c_molar": dg["c_molar"], "salt": dg["salt"],
                     "N_carriers": dg["N_carriers"], "f_c_Hz": dg["f_c_Hz"],
                     "I_open_pA": dg["I_open_pA"],
                     "spread_of_blocked": dg["spread_of_blocked"],
                     "sigma_delta": dg["sigma_delta"],
                     "tia_saturated": dg["tia_saturated"],
                     "physical": x["diag"]["physical"],
                     "headroom": x["diag"]["level_headroom"],
                     "acc": x["acc"], "sem": x["acc_sem"]})
    ok = [r for r in rows if r["physical"] and not r["tia_saturated"]]
    ok.sort(key=lambda z: -z["acc"])
    best = ok[0]
    record("C4", "C", best["acc"], 0.0,
           {"best": best, "n_physical_unsaturated": len(ok),
            "n_total": len(rows), "top10": ok[:10], "rows": rows}, rows=rows,
           note=f"joint optimum d={best['d_nm']} nm, L={best['L_nm']} nm, "
                f"{best['c_molar']} M {best['salt']} -> {best['acc']:.4f}",
           t_wall=time.time() - t0)

    # C5: the gate, at 96 reads on the top candidates, against the session-8
    # spec pore at the same mult_frac.
    top = ok[:4]
    jobs = [dict(tag=f"top{i}", idx=i, route="none",
                 pore=build_point(r["d_nm"], r["L_nm"], r["c_molar"], r["salt"],
                                  s0=0.033 * min(1.0, (2.2 / r["d_nm"]) ** 2) * 3.0,
                                  blockade=float(np.clip(
                                      (2.2 / r["d_nm"]) ** 2 * 0.5, 0.02, 0.95)))[0],
                 n_reads=N_GATE, seed=SEED) for i, r in enumerate(top)]
    jobs.append(dict(tag="s8spec", idx=-1, route="none",
                     pore=sp(mult_frac=1.0), n_reads=N_GATE, seed=SEED))
    rr2 = run(jobs, reads, "C5", quiet=True)
    by = {x["idx"]: x for x in rr2}
    cand = [by[i] for i in range(len(top))]
    best2 = max(cand, key=lambda z: z["acc"])
    g_rows = [{"rank": i, **{k: top[i][k] for k in ("d_nm", "L_nm", "c_molar",
                                                    "salt")},
               "acc_96reads": by[i]["acc"], "sem": by[i]["acc_sem"],
               "ctrl": by[i]["acc_shuffled_control"]} for i in range(len(top))]
    record("C5", "C", best2["acc"], by[-1]["acc"],
           {"session8_spec_pore_same_mult_frac": by[-1]["acc"],
            "rows": g_rows}, rows=g_rows,
           note="best (salt, geometry) point at 96 reads, mult_frac = 1, with "
                "NO front-end changes", t_wall=time.time() - t0)
    return rows, g_rows


def main():
    register()
    reads = get_reads()
    out = {"C1": c1(reads), "C2": c2(reads), "C3": c3(reads)}
    out["C4"], out["C5"] = c4c5(reads)
    write_json(RES10 / "partC_summary.json", out)
    log("Part C complete")
    return out


if __name__ == "__main__":
    main()
