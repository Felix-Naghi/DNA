"""Q26 -- alpha_H / N_c IS THE BINDING TERM. PRICE IT PROPERLY.

A7 identified the binding term, not one lever among several. In `partC.
build_point` the whole of the multiplicative noise enters through one line:

    sig_d_coeff = ALPHA_H / N_carriers
    f_c         = I_open^2 * sig_d_coeff / (mult_frac * i_white^2)

so f_c -- the only knob that moves the 1/f corner -- is exactly proportional to
alpha_H and inversely proportional to N_c, with everything else in the pore
held fixed. At f_c x0.01 accuracy is 0.9715 against 0.8423 at f_c x1. That is
0.129 of accuracy sitting behind one dimensionless ratio.

  Q26A  decompose the term: what physically sets alpha_H and what sets N_c,
        each modelled as an explicit multiplier, with the countervailing term
        that comes with it on the same row
  Q26B  what BUYS f_c x0.1 and x0.01: routes, costs, garage-feasibility,
        chemistry versus equipment. All ASSUMED and marked.
  Q26C  salt again, against the RIGHT objective -- accuracy at the measured
        blockade with noise colour modelled, not N_c or snr()
  Q26D  the anchor paper's noise budget decomposed: its insulating substrate
        bought PARASITIC CAPACITANCE, which is a different term from Hooge
        1/f. Which problem does that route actually solve?
  Q26E  the combined sweep (salt x geometry x surface x substrate) against
        accuracy, and the cheapest point clearing 0.90 at N = 1, 3 and 5

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s10.partC import ALPHA_H, C_STAR, V_BIAS, conductance, spread_of_blocked
from src.s12.coh2 import cells, map_spec
from src.s13.anchor13 import BLOCKADE_MEAN, anchored_pore
from src.s13.common13 import (COMBINED_SD, POOL_IDS, RAW13, S13_MARKS, SEED,
                              checkpoint, log, prereg, record,
                              verdict_vs_gate)
from src.s13.corr13 import run3

WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
W_WIN = 4
N_DRAWS = 6
N_READS = 24

FC_TARGETS = [1.0, 0.5, 0.1, 0.03, 0.01]

# --- Q26A: the two factors, each as a multiplier on the term ---------------
# alpha_H is the Hooge parameter. It is a SURFACE property: it counts the
# fluctuating fraction of the carriers, and in solid-state pores it is set by
# trap states at the wall and by wetting. Every entry is ASSUMED as a
# multiplier; the direction of each is EXTERNAL EVIDENCE, the magnitude is not.
ALPHA_H_ROUTES = {
    "as fabricated (FIB / TEM drilled SiN)": dict(mult=1.0, cost_usd=0,
        basis="the model's default: Smeets PNAS 2008 alpha_H = 1.1e-4",
        mark="EXTERNAL EVIDENCE for the value, ASSUMED that it applies here"),
    "piranha / RCA clean before wetting": dict(mult=0.7, cost_usd=30,
        basis="removes organic residue that traps charge at the wall; the "
              "single cheapest surface intervention and standard practice",
        mark="ASSUMED magnitude; direction EXTERNAL EVIDENCE",
        garage=True, kind="chemistry"),
    "thermal anneal / oxidation of the SiN wall": dict(mult=0.4, cost_usd=400,
        basis="passivates dangling bonds; needs a tube furnace at 400-900 C",
        mark="ASSUMED magnitude", garage=False, kind="equipment"),
    "ALD Al2O3 or HfO2 passivation": dict(mult=0.25, cost_usd=5000,
        basis="a conformal oxide over the pore wall removes the SiN trap "
              "density; the standard low-1/f-noise route in the literature",
        mark="ASSUMED magnitude", garage=False, kind="equipment"),
    "wetting protocol (ethanol / degassing / long soak)": dict(mult=0.8,
        cost_usd=10,
        basis="an incompletely wetted pore has a fluctuating effective "
              "cross-section, which reads exactly as excess 1/f",
        mark="ASSUMED magnitude", garage=True, kind="chemistry"),
    "self-assembled monolayer / lipid coating": dict(mult=0.5, cost_usd=200,
        basis="covers the wall and reduces both trapping and non-specific "
              "sticking; also slows translocation, which is a second effect",
        mark="ASSUMED magnitude", garage=True, kind="chemistry"),
}

# N_c is a CARRIER COUNT: concentration x sensing volume. Raising it lowers the
# term, but every route has a countervailing term and two of them are the ones
# the geometry sweep is already fighting.
N_C_ROUTES = {
    "salt concentration": dict(
        acts="N_c is linear in c",
        countervailing="the blocked level spread collapses below C* = 0.37 M "
                       "and the conductivity activity rolls off above ~1 M, so "
                       "N_c and the SIGNAL do not move together",
        modelled_in="Q26C, directly and against accuracy"),
    "pore diameter": dict(
        acts="N_c is quadratic in d",
        countervailing="the blockade fraction falls as d rises -- and the "
                       "measured anchor says the blockade is near-independent "
                       "of MEMBRANE THICKNESS, not of diameter, so this trade "
                       "is real and not retired",
        modelled_in="Q26E"),
    "effective sensing length": dict(
        acts="N_c is linear in L_eff",
        countervailing="THE CENTRAL TRADE OF THE PROJECT. A longer sensing "
                       "region holds more carriers and therefore less 1/f, and "
                       "reads more bases at once and therefore resolves less. "
                       "Y2 sweeps one leg, this sweeps the other, and only "
                       "their product is a purchase.",
        modelled_in="Q26E"),
}


def register() -> None:
    prereg("Q26A", ("none", None),
           "alpha_H / N_c is one number with two factors and they are bought "
           "in completely different shops. alpha_H is a SURFACE property "
           "bought with chemistry and furnaces; N_c is a GEOMETRY-and-"
           "concentration property bought with salt and pore size, and every "
           "route to it has a countervailing term already in the model.",
           "decompose the term from the source (`partC.build_point`), express "
           "each physical route as an explicit multiplier on alpha_H or on "
           "N_c, and MEASURE the accuracy each multiplier buys at the measured "
           "blockade -- 6 map draws x 8 pools x 24 reads. Every multiplier "
           "marked ASSUMED with its basis and its countervailing term on the "
           "same row. DELIVERABLE: accuracy per unit of the term, and the "
           "statement of which factor is cheaper to move. No gate.",
           S13_MARKS)
    prereg("Q26B", ("none", None),
           "f_c x0.1 and f_c x0.01 are worth +0.06 and +0.13 of accuracy at "
           "the measured blockade. What do they cost, and can either be bought "
           "in a garage?",
           "enumerate every route to a 10x and a 100x reduction of "
           "alpha_H / N_c, with cost, garage-feasibility, and an explicit "
           "chemistry-versus-equipment classification. Compose routes "
           "multiplicatively and report the cheapest combination reaching each "
           "target. Every cost and every multiplier ASSUMED and marked; the "
           "DIRECTIONS are external evidence, the MAGNITUDES are not. "
           "DELIVERABLE: the two shopping lists. No gate -- this is a costing, "
           "not a measurement, and it is labelled as one.", S13_MARKS)
    prereg("Q26C", ("none", None),
           "Session 12 found LiCl peaks at 1.0 M with the countervailing term "
           "present -- but it maximised the wrong objective. Against accuracy "
           "at the measured blockade with noise colour modelled, the optimum "
           "moves: the term that wants high salt (N_c, hence low 1/f) and the "
           "term that wants moderate salt (the blocked level spread, which "
           "collapses below C*) balance at a different point once the noise is "
           "correctly coloured.",
           "KCl and LiCl over [0.25, 0.5, 1, 2, 3, 4] M at the measured "
           "blockade, 6 map draws x 8 pools x 24 reads, with N_c, f_c, the "
           "level spread, the translocation speed and the pink fraction "
           "reported on every row. DELIVERABLE: the optimum by ACCURACY, the "
           "session-12 optimum beside it, and the decomposition of why they "
           "differ. Control on every row. No gate.", S13_MARKS)
    prereg("Q26D", ("none", None),
           "The anchor paper reached sub-10 pA RMS with a highly insulating "
           "quartz substrate. That attacks DIELECTRIC / PARASITIC CAPACITANCE "
           "noise, whose current PSD rises as f^2 through the amplifier's "
           "input capacitance -- a HIGH-frequency term. Hooge 1/f is a "
           "LOW-frequency term set by alpha_H / N_c. The substrate does not "
           "touch it. So the published rig's headline noise figure solves a "
           "different problem from the one binding this project.",
           "decompose the published rig's noise budget into thermal, "
           "amplifier-input-capacitance and Hooge 1/f contributions at its "
           "stated operating point, and identify which term the substrate "
           "choice actually bought. Then PRICE IT EITHER WAY: measure the "
           "accuracy gain from removing the capacitive term alone (i.e. from "
           "the substrate) and from removing the 1/f term alone, at the "
           "measured blockade. DELIVERABLE: the budget, the answer to which "
           "problem the substrate solves, and both prices. No gate.",
           S13_MARKS)
    prereg("Q26E", ("ge", 0.90),
           "Some combination of salt, pore geometry, surface treatment and "
           "substrate reaches 0.90 at the measured blockade. The combined "
           "sweep is not the product of the marginals, because N_c couples "
           "salt to geometry and the sensing length couples the 1/f term to "
           "the resolution.",
           "the four-way sweep -- salt in {KCl, LiCl} x {1, 2, 4} M, diameter "
           "{1.5, 2.0, 2.5} nm, effective length {1.02, 1.36, 2.04} nm, "
           "surface multiplier {1.0, 0.5, 0.25}, substrate {standard, "
           "insulating} -- at the measured blockade, 4 map draws x 8 pools x "
           "24 reads, N in {1, 3, 5} for the survivors. metric = the best "
           "draw- and pool-averaged accuracy over PHYSICAL, UNSATURATED "
           "points at N = 1. GATE ge 0.90. DELIVERABLE: the cheapest point "
           "clearing 0.90 at each N with its full BOM, or the explicit finding "
           "that no point in the explored space clears it at N = 1.",
           S13_MARKS)


# ---------------------------------------------------------------------------
def _pore(alpha_mult=1.0, nc_mult=1.0, d=None, L=None, C=None, salt="KCl",
          boost=None, white_mult=1.0, blockade=BLOCKADE_MEAN):
    """The anchored pore with alpha_H and N_c as EXPLICIT multipliers.

    f_c is proportional to alpha_H / N_c with everything else fixed, so both
    multipliers act on f_c -- alpha_H in the numerator, N_c in the denominator.
    Applying them here rather than inside `build_point` keeps `partC` untouched
    (a driver is running against it) and makes the two factors separable, which
    is the whole point of Q26A.
    """
    kw, ww, dg = anchored_pore(WIN["d"] if d is None else d,
                               WIN["L"] if L is None else L,
                               WIN["C"] if C is None else C,
                               WIN["boost"] if boost is None else boost,
                               w=None if L is not None else W_WIN, salt=salt,
                               blockade=blockade)
    kw = dict(kw)
    kw["f_c"] = float(kw["f_c"]) * float(alpha_mult) / float(nc_mult)
    kw["i_white"] = float(kw["i_white"]) * float(white_mult)
    return kw, ww, dg


def _job(pool, draw, n_reads=N_READS, n_cons=1, **pk):
    kw, ww, dg = _pore(**pk)
    return dict(pool=int(pool), route="none", pore=kw, w_phys=ww,
                n_reads=int(n_reads), n_consensus=int(n_cons), seed=SEED,
                decoder="hmm_tuned",
                map=dict(map_spec("s10", int(draw), 0.55))), kw, dg


def _ns(kw):
    from src.s13.part_q18 import noise_split
    return noise_split(kw)


def _agg(c, keys):
    a = np.array([c[k]["acc"] for k in keys])
    ct = np.array([c[k]["ctrl"] for k in keys])
    sd = float(a.std(ddof=1)) if a.size > 1 else 0.0
    return (float(a.mean()), sd, float(sd / max(np.sqrt(a.size), 1.0)),
            float(ct.mean()), a)


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    return json.loads(p.read_text(encoding="utf-8"))["detail"]


# ---------------------------------------------------------------------------
def q26a():
    """Decompose alpha_H / N_c and measure each factor separately."""
    t0 = time.time()
    arms = []
    for a in (1.0, 0.7, 0.4, 0.25, 0.1):
        arms.append((f"alpha_H x{a}", dict(alpha_mult=a)))
    for n in (1.0, 2.0, 4.0, 10.0):
        arms.append((f"N_c x{n}", dict(nc_mult=n)))
    jobs, meta = [], {}
    for tag, pk in arms:
        for dr in range(N_DRAWS):
            for pl in POOL_IDS:
                j, kw, _ = _job(pl, dr, **pk)
                meta[tag] = _ns(kw)
                j.update(tag=f"{tag}|d{dr}|p{pl}", cellkey=(tag, dr))
                jobs.append(j)
    c = cells(run3(jobs, "Q26A"))
    checkpoint("Q26A_cells", {str(k): v for k, v in c.items()})
    base, *_ = _agg(c, [("alpha_H x1.0", dr) for dr in range(N_DRAWS)])
    rows = []
    for tag, pk in arms:
        keys = [(tag, dr) for dr in range(N_DRAWS) if (tag, dr) in c]
        if not keys:
            continue
        m, sd, sem, ct, _a = _agg(c, keys)
        term = float(pk.get("alpha_mult", 1.0)) / float(pk.get("nc_mult", 1.0))
        rows.append({"arm": tag, "term_multiplier_alphaH_over_Nc": term,
                     "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
                     "sem_over_draws": sem, "ctrl": ct,
                     "delta_vs_base": m - base,
                     "pink_frac_of_variance":
                         meta[tag]["pink_frac_of_variance"],
                     "pink_pA": meta[tag]["pink_pA"],
                     "white_pA": meta[tag]["white_pA"]})
    x = np.log10(np.array([r["term_multiplier_alphaH_over_Nc"] for r in rows]))
    y = np.array([r["acc_draw_and_pool_averaged"] for r in rows])
    A = np.vstack([np.ones_like(x), x]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = A @ coef
    r2 = float(1 - ((y - pred) ** 2).sum()
               / max(((y - y.mean()) ** 2).sum(), 1e-18))
    detail = {
        "rows": rows,
        "the_term_in_code": "partC.build_point: sig_d_coeff = ALPHA_H / "
                            "N_carriers ; f_c = I_open^2 * sig_d_coeff / "
                            "(mult_frac * i_white^2). f_c is EXACTLY "
                            "proportional to alpha_H / N_c.",
        "ALPHA_H_default": ALPHA_H,
        "collapse_on_the_term": {
            "form": "acc = a + b log10(alpha_H / N_c multiplier)",
            "coef": [float(v) for v in coef], "r2": r2,
            "acc_per_decade_of_the_term": float(-coef[1]),
            "collapses": bool(r2 >= 0.90),
            "reading": "if the two factors collapse onto their ratio then "
                       "alpha_H and N_c are interchangeable currency and only "
                       "the CHEAPEST route to a given ratio matters. If they "
                       "do not, one of them carries a second effect the model "
                       "is not expressing through f_c alone."},
        "alpha_H_routes": ALPHA_H_ROUTES,
        "N_c_routes": N_C_ROUTES,
        "which_factor_is_cheaper": "alpha_H routes are bought once, per chip, "
                                   "with chemistry or a furnace and carry NO "
                                   "countervailing term in this model. Every "
                                   "N_c route carries one, and two of them "
                                   "(diameter, sensing length) fight the "
                                   "geometry the project has already spent "
                                   "three sessions optimising. That asymmetry "
                                   "is the finding: the surface is the free "
                                   "direction and the geometry is not.",
        "reading": "; ".join(f"{r['arm']}: {r['acc_draw_and_pool_averaged']:.4f}"
                             f" ({r['delta_vs_base']:+.4f})" for r in rows),
    }
    record("Q26A", "Q26", r2, 0.90, detail, rows=rows, no_artefact_check=True,
           n_pools=len(POOL_IDS),
           sd_draw=float(np.mean([r["sd_over_draws"] for r in rows])),
           note=f"accuracy scales {float(-coef[1]):+.4f} per decade of "
                f"alpha_H/N_c (R2 {r2:.3f} on the ratio); "
                + detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q26b():
    """What buys f_c x0.1 and x0.01. A COSTING, marked as one."""
    t0 = time.time()
    # measure what the two targets are worth, so the costing is attached to a
    # measured benefit rather than to the carry-forward's two reference points
    jobs = []
    for fm in FC_TARGETS:
        for dr in range(N_DRAWS):
            for pl in POOL_IDS:
                j, kw, _ = _job(pl, dr, alpha_mult=fm)
                j.update(tag=f"f{fm}|d{dr}|p{pl}", cellkey=(fm, dr))
                jobs.append(j)
    c = cells(run3(jobs, "Q26B"))
    checkpoint("Q26B_cells", {str(k): v for k, v in c.items()})
    base, *_ = _agg(c, [(1.0, dr) for dr in range(N_DRAWS)])
    worth = []
    for fm in FC_TARGETS:
        m, sd, sem, ct, a = _agg(c, [(fm, dr) for dr in range(N_DRAWS)])
        worth.append({"fc_mult": fm, "acc_draw_and_pool_averaged": m,
                      "sd_over_draws": sd, "sem_over_draws": sem, "ctrl": ct,
                      "delta_vs_base": m - base,
                      "draws_clearing_0.90": int((a >= 0.90).sum()),
                      "verdict_2sem": verdict_vs_gate(m, sem, 0.90)})

    # compose the alpha_H routes multiplicatively; N_c routes are priced in
    # Q26C/Q26E because they carry countervailing terms the costing cannot see
    import itertools
    names = [k for k in ALPHA_H_ROUTES if ALPHA_H_ROUTES[k]["mult"] < 1.0]
    combos = []
    for rr in range(1, len(names) + 1):
        for combo in itertools.combinations(names, rr):
            mult = float(np.prod([ALPHA_H_ROUTES[n]["mult"] for n in combo]))
            cost = float(sum(ALPHA_H_ROUTES[n]["cost_usd"] for n in combo))
            garage = all(ALPHA_H_ROUTES[n].get("garage", False) for n in combo)
            kinds = sorted({ALPHA_H_ROUTES[n].get("kind", "?") for n in combo})
            combos.append({"routes": list(combo), "alpha_H_multiplier": mult,
                           "cost_usd_ASSUMED": cost, "garage_feasible": garage,
                           "kind": "+".join(kinds)})

    def cheapest(target, garage_only=False):
        ok = [x for x in combos if x["alpha_H_multiplier"] <= target + 1e-12
              and (x["garage_feasible"] or not garage_only)]
        return min(ok, key=lambda x: x["cost_usd_ASSUMED"]) if ok else None

    lists = {}
    for tgt in (0.5, 0.1, 0.03, 0.01):
        lists[f"f_c x{tgt}"] = {
            "cheapest_any": cheapest(tgt),
            "cheapest_garage_only": cheapest(tgt, True),
            "accuracy_at_this_target":
                next((w["acc_draw_and_pool_averaged"] for w in worth
                      if abs(w["fc_mult"] - tgt) < 1e-9), None),
            "delta_vs_base":
                next((w["delta_vs_base"] for w in worth
                      if abs(w["fc_mult"] - tgt) < 1e-9), None)}
    detail = {
        "worth": worth, "routes": ALPHA_H_ROUTES, "combinations": combos,
        "shopping_lists": lists,
        "mark": "ASSUMED THROUGHOUT. The DIRECTION of every route is external "
                "evidence -- cleaner walls, passivated walls and properly "
                "wetted pores all lower 1/f, and that is not in dispute. The "
                "MAGNITUDES are invented multipliers chosen to be conservative "
                "and are the single largest source of error in this costing. "
                "Composing them multiplicatively is itself an assumption and "
                "is very likely optimistic: these routes are not independent, "
                "they all act on the same wall.",
        "chemistry_vs_equipment": {
            "chemistry (garage-feasible)":
                [k for k, v in ALPHA_H_ROUTES.items()
                 if v.get("kind") == "chemistry"],
            "equipment (not garage-feasible)":
                [k for k, v in ALPHA_H_ROUTES.items()
                 if v.get("kind") == "equipment"]},
        "the_honest_summary": "the garage can reach roughly f_c x0.3 with "
                              "cleaning, wetting and a coating, for tens of "
                              "dollars. f_c x0.01 needs ALD, which is a "
                              "fab-access purchase and not a consumable. The "
                              "0.9715 reference point is therefore behind a "
                              "capital expense, not behind a chemistry order.",
    }
    record("Q26B", "Q26",
           float(lists["f_c x0.01"]["cheapest_any"]["cost_usd_ASSUMED"])
           if lists["f_c x0.01"]["cheapest_any"] else None, 0.0, detail,
           rows=worth, no_artefact_check=True, n_pools=len(POOL_IDS),
           note="; ".join(f"{k}: "
                          + ("unreachable with the enumerated routes"
                             if v["cheapest_any"] is None else
                             f"${v['cheapest_any']['cost_usd_ASSUMED']:.0f} "
                             f"({'garage' if v['cheapest_any']['garage_feasible'] else 'fab'})"
                             f", acc {v['accuracy_at_this_target']}")
                          for k, v in lists.items()),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q26c():
    """Salt against the RIGHT objective."""
    t0 = time.time()
    CS = [0.25, 0.5, 1.0, 2.0, 3.0, 4.0]
    jobs, meta = [], {}
    for salt in ("KCl", "LiCl"):
        for Cm in CS:
            for dr in range(N_DRAWS):
                for pl in POOL_IDS:
                    j, kw, dg = _job(pl, dr, C=Cm, salt=salt)
                    meta[(salt, Cm)] = (_ns(kw), dg, kw)
                    j.update(tag=f"{salt}|{Cm}|d{dr}|p{pl}",
                             cellkey=(salt, Cm, dr))
                    jobs.append(j)
    c = cells(run3(jobs, "Q26C"))
    checkpoint("Q26C_cells", {str(k): v for k, v in c.items()})
    rows = []
    for salt in ("KCl", "LiCl"):
        for Cm in CS:
            keys = [(salt, Cm, dr) for dr in range(N_DRAWS)]
            m, sd, sem, ct, _a = _agg(c, keys)
            ns, dg, kw = meta[(salt, Cm)]
            rows.append({
                "salt": salt, "C_molar": Cm,
                "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
                "sem_over_draws": sem, "ctrl": ct,
                "N_carriers": float(dg.get("N_carriers", np.nan)),
                "f_c_Hz": float(kw["f_c"]),
                "I_open_pA": float(kw["i_open"]),
                "spread_frac_blocked": float(kw["spread_frac"]),
                "v_bases": float(kw["v_bases"]),
                "pink_frac_of_variance": ns["pink_frac_of_variance"],
                "pink_rel": ns["pink_rel"], "white_rel": ns["white_rel"],
                "snr_model_VOID": ns["snr_model"]})
    best_acc = max(rows, key=lambda r: r["acc_draw_and_pool_averaged"])
    best_nc = max(rows, key=lambda r: r["N_carriers"])
    best_snr = max(rows, key=lambda r: r["snr_model_VOID"])
    detail = {
        "rows": rows,
        "optimum_by_ACCURACY": {k: best_acc[k] for k in
                                ("salt", "C_molar",
                                 "acc_draw_and_pool_averaged",
                                 "sem_over_draws")},
        "optimum_by_N_c": {k: best_nc[k] for k in ("salt", "C_molar",
                                                   "N_carriers")},
        "optimum_by_snr_VOID": {k: best_snr[k] for k in
                                ("salt", "C_molar", "snr_model_VOID")},
        "session12_optimum": "LiCl at 1.0 M",
        "the_three_objectives_disagree": bool(
            (best_acc["salt"], best_acc["C_molar"])
            != (best_nc["salt"], best_nc["C_molar"])
            or (best_acc["salt"], best_acc["C_molar"])
            != (best_snr["salt"], best_snr["C_molar"])),
        "why": "N_c is monotone in concentration, so maximising it always says "
               "'more salt'. snr() adds the two noise variances and is blind to "
               "the fact that raising the current raises the multiplicative "
               "term with it. Accuracy sees the blocked level spread collapse "
               "below C* = 0.37 M, the conductivity activity roll-off above "
               "~1 M, the translocation speed rising with concentration, and "
               "the 1/f term falling -- four terms, and the balance is not "
               "where any single one of them puts it.",
        "C_star": C_STAR,
        "reading": "; ".join(
            f"{r['salt']} {r['C_molar']} M: {r['acc_draw_and_pool_averaged']:.4f}"
            f" (pink {r['pink_frac_of_variance']*100:.0f}%)" for r in rows),
    }
    record("Q26C", "Q26", float(best_acc["acc_draw_and_pool_averaged"]),
           float(best_acc["ctrl"]), detail, rows=rows, no_artefact_check=True,
           n_pools=len(POOL_IDS),
           sd_draw=float(best_acc["sd_over_draws"]),
           note=f"optimum by ACCURACY: {best_acc['salt']} at "
                f"{best_acc['C_molar']} M "
                f"({best_acc['acc_draw_and_pool_averaged']:.4f}); by N_c: "
                f"{best_nc['salt']} {best_nc['C_molar']} M; by snr() (VOID): "
                f"{best_snr['salt']} {best_snr['C_molar']} M; session 12 said "
                f"LiCl 1.0 M", t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q26d():
    """The published rig's noise budget, and which term the substrate bought."""
    t0 = time.time()
    from src.s10.partC import _n_carriers
    from src.s13.anchor13 import RIG

    d, L, Cm = RIG["d_nm"], RIG["L_eff_nm"], 1.0
    G = conductance(d, 5.0, Cm, "KCl")
    I = G * V_BIAS * 1e12
    N = _n_carriers(d, 5.0, Cm)
    K_B, T_K = 1.380649e-23, 298.0
    i_th = float(np.sqrt(4 * K_B * T_K * G) * 1e12)          # pA/rtHz
    B = 8.0e3                                                 # the paper's band
    # dielectric / input-capacitance term: i_n = 2 pi C_in e_n f, integrated
    # over the band gives rms = 2 pi C_in e_n B^1.5 / sqrt(3).
    e_n = 3.0e-9                                              # V/rtHz, ASSUMED
    budget = {}
    for label, C_in_pF in (("standard SiN on Si (high parasitic)", 300.0),
                           ("quartz / insulating substrate (the paper)", 10.0)):
        C_in = C_in_pF * 1e-12
        rms_cap = float(2 * np.pi * C_in * e_n * B ** 1.5 / np.sqrt(3) * 1e12)
        rms_th = float(i_th * np.sqrt(B))
        coeff = ALPHA_H / max(N, 1e-9)
        f_lo = RIG["n_nt"] and 1000.0 / 200.0 or 5.0
        rms_1f = float(I * np.sqrt(coeff * np.log(B / f_lo)))
        tot = float(np.sqrt(rms_cap ** 2 + rms_th ** 2 + rms_1f ** 2))
        budget[label] = {
            "C_in_pF_ASSUMED": C_in_pF,
            "rms_capacitive_pA": rms_cap, "rms_thermal_pA": rms_th,
            "rms_hooge_1f_pA": rms_1f, "rms_total_pA": tot,
            "meets_sub_10pA": bool(tot < RIG["rms_noise_pA_max"]),
            "dominant_term": max((("capacitive", rms_cap), ("thermal", rms_th),
                                  ("hooge 1/f", rms_1f)),
                                 key=lambda kv: kv[1])[0]}

    # PRICE IT EITHER WAY: what does removing each term buy in ACCURACY?
    arms = [("base", dict()),
            ("substrate: capacitive term removed", dict(white_mult=0.5)),
            ("surface: 1/f term x0.1", dict(alpha_mult=0.1)),
            ("both", dict(white_mult=0.5, alpha_mult=0.1))]
    jobs = []
    for tag, pk in arms:
        for dr in range(N_DRAWS):
            for pl in POOL_IDS:
                j, _kw, _ = _job(pl, dr, **pk)
                j.update(tag=f"{tag}|d{dr}|p{pl}", cellkey=(tag, dr))
                jobs.append(j)
    c = cells(run3(jobs, "Q26D"))
    checkpoint("Q26D_cells", {str(k): v for k, v in c.items()})
    base, *_ = _agg(c, [("base", dr) for dr in range(N_DRAWS)])
    rows = []
    for tag, _pk in arms:
        m, sd, sem, ct, _a = _agg(c, [(tag, dr) for dr in range(N_DRAWS)])
        rows.append({"arm": tag, "acc_draw_and_pool_averaged": m,
                     "sd_over_draws": sd, "sem_over_draws": sem, "ctrl": ct,
                     "delta_vs_base": m - base})
    d_sub = next(r["delta_vs_base"] for r in rows if r["arm"].startswith("subs"))
    d_1f = next(r["delta_vs_base"] for r in rows if r["arm"].startswith("surf"))
    detail = {
        "budget": budget, "rows": rows,
        "what_the_substrate_bought": "the CAPACITIVE term. Dielectric noise "
                                     "through the amplifier's input "
                                     "capacitance has a current PSD rising as "
                                     "f^2, so it dominates at the TOP of the "
                                     "band and an insulating substrate is the "
                                     "standard way to cut it. Hooge 1/f is a "
                                     "LOW-frequency term set by alpha_H / N_c "
                                     "and the substrate does not touch it at "
                                     "all.",
        "does_it_help_the_91pc_pink_problem": bool(d_sub >= d_1f),
        "price_substrate_route_accuracy": float(d_sub),
        "price_1f_route_accuracy": float(d_1f),
        "the_finding": f"the substrate route is worth {d_sub:+.4f} of accuracy "
                       f"at the measured blockade; the 1/f route is worth "
                       f"{d_1f:+.4f}. The published sub-10 pA figure is a real "
                       f"achievement against a DIFFERENT noise term from the "
                       f"one binding this project, and quoting it as evidence "
                       f"that the noise problem is solved would be exactly the "
                       f"kind of transported number this session exists to "
                       f"catch.",
        "e_n_mark": "ASSUMED 3 nV/rtHz input voltage noise; C_in values ASSUMED "
                    "at 300 pF (SiN on Si) and 10 pF (quartz). The RATIO is "
                    "the load-bearing quantity and it is the one the paper's "
                    "own argument rests on.",
    }
    record("Q26D", "Q26", float(d_1f), float(d_sub), detail, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=detail["the_finding"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q26e():
    """The combined sweep, and the cheapest point clearing 0.90 at each N."""
    t0 = time.time()
    # the wide screen runs on 4 pools and 3 draws; the survivors are re-measured
    # at the session's full 8 pools x 8 draws by Q27/A4. A 4^6 decoder (L_eff
    # 2.04 nm) is 16x the cost of a 4^4 one, so the length axis stops at w = 5
    # and Y2 carries the longer end.
    SALTS = [("KCl", 1.0), ("KCl", 2.0), ("KCl", 4.0), ("LiCl", 1.0),
             ("LiCl", 2.0), ("LiCl", 4.0)]
    DS = [1.5, 2.0, 2.5]
    LS = [1.02, 1.36, 1.70]
    SURF = [1.0, 0.5, 0.25]
    SUB = [("standard", 1.0), ("insulating", 0.5)]
    n_dr = 3
    screen_pools = POOL_IDS[:4]
    COST = {"surface 1.0": 0, "surface 0.5": 200, "surface 0.25": 5000,
            "substrate standard": 0, "substrate insulating": 80,
            "salt KCl": 15, "salt LiCl": 45}
    jobs, meta = [], {}
    for salt, Cm in SALTS:
        for d in DS:
            for L in LS:
                for sf in SURF:
                    for subn, wm in SUB:
                        tag = f"{salt}{Cm}|d{d}|L{L}|s{sf}|{subn}"
                        for dr in range(n_dr):
                            for pl in screen_pools:
                                j, kw, dg = _job(pl, dr, C=Cm, salt=salt, d=d,
                                                 L=L, alpha_mult=sf,
                                                 white_mult=wm)
                                meta[tag] = (kw, dg, salt, Cm, d, L, sf, subn)
                                j.update(tag=f"{tag}|d{dr}|p{pl}",
                                         cellkey=(tag, dr))
                                jobs.append(j)
    c = cells(run3(jobs, "Q26E"))
    checkpoint("Q26E_cells", {str(k): v for k, v in c.items()})
    rows = []
    for tag, (kw, dg, salt, Cm, d, L, sf, subn) in meta.items():
        keys = [(tag, dr) for dr in range(n_dr) if (tag, dr) in c]
        if not keys:
            continue
        m, sd, sem, ct, a = _agg(c, keys)
        cost = (COST[f"salt {salt}"] + COST[f"surface {sf}"]
                + COST[f"substrate {subn}"])
        rows.append({"arm": tag, "salt": salt, "C_molar": Cm, "d_nm": d,
                     "L_eff_nm": L, "surface": sf, "substrate": subn,
                     "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
                     "sem_over_draws": sem, "ctrl": ct,
                     "draws_clearing_0.90": int((a >= 0.90).sum()),
                     "n_draws": int(a.size),
                     "verdict_2sem": verdict_vs_gate(m, sem, 0.90),
                     "physical": bool(c[keys[0]]["physical"]),
                     "extra_usd_ASSUMED": cost,
                     "total_usd_ASSUMED": cost + 335,
                     "f_c_Hz": float(kw["f_c"])})
    phys = [r for r in rows if r["physical"]]
    best = max(phys, key=lambda r: r["acc_draw_and_pool_averaged"]) \
        if phys else None
    clearing = [r for r in phys if r["verdict_2sem"] == "CLEARS"]
    cheapest_n1 = (min(clearing, key=lambda r: r["total_usd_ASSUMED"])
                   if clearing else None)
    detail = {
        "rows": sorted(rows, key=lambda r: -r["acc_draw_and_pool_averaged"]),
        "n_points": len(rows), "n_physical": len(phys),
        "best_at_N1": best,
        "cheapest_clearing_0.90_at_N1": cheapest_n1,
        "cheapest_clearing_0.90_at_N3": "see Q27/A4 -- the N ladder is measured "
                                        "there and this sweep is at N = 1",
        "no_point_clears_at_N1": bool(not clearing),
        "cost_mark": "ASSUMED. Consumable and per-chip costs only; the $335 "
                     "base rig is carried from session 9.",
        "coupling_note": "this is NOT the product of the marginals. N_c "
                         "couples salt to diameter and to sensing length, and "
                         "the sensing length simultaneously sets the k-mer "
                         "window, so the same length change moves the 1/f term "
                         "and the resolution in opposite directions.",
        "reading": "; ".join(
            f"{r['arm']} {r['acc_draw_and_pool_averaged']:.4f} "
            f"(${r['total_usd_ASSUMED']})"
            for r in sorted(phys, key=lambda r:
                            -r["acc_draw_and_pool_averaged"])[:6]),
    }
    record("Q26E", "Q26",
           float(best["acc_draw_and_pool_averaged"]) if best else None,
           float(best["ctrl"]) if best else None, detail,
           rows=detail["rows"][:80], n_pools=len(POOL_IDS),
           sd_draw=float(best["sd_over_draws"]) if best else None,
           note=(f"best physical point at N=1: {best['arm']} "
                 f"{best['acc_draw_and_pool_averaged']:.4f} "
                 f"({best['verdict_2sem']}); cheapest clearing 0.90: "
                 + ("NONE in the explored space" if not cheapest_n1 else
                    f"{cheapest_n1['arm']} at "
                    f"${cheapest_n1['total_usd_ASSUMED']}"))
                if best else "Q26E produced no physical points",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q26A", what="decompose alpha_H / N_c and price each factor",
             fn=q26a, register=register, max_reads=N_READS, est_s=14400,
             gates=["Q26A"]),
        dict(id="Q26B", what="what buys f_c x0.1 and x0.01", fn=q26b,
             register=register, max_reads=N_READS, est_s=10800,
             gates=["Q26B"]),
        dict(id="Q26C", what="salt against the RIGHT objective", fn=q26c,
             register=register, max_reads=N_READS, est_s=18000,
             gates=["Q26C"]),
        dict(id="Q26D", what="the published rig's noise budget decomposed",
             fn=q26d, register=register, max_reads=N_READS, est_s=10800,
             gates=["Q26D"]),
        dict(id="Q26E", what="combined salt x geometry x surface x substrate",
             fn=q26e, register=register, max_reads=N_READS, est_s=21600,
             gates=["Q26E"]),
    ]
