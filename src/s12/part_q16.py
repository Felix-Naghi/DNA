"""Q16 supplement -- the tolerance AT THE OPERATING POINT THAT ACTUALLY CLEARS.

WHY THIS EXISTS. Y1, Y2 and E1 all measured the effective-sensing-length
tolerance at N = 1, where nothing clears 0.90 under either blockade convention,
so the fabrication yield they report is 0.000 by construction. C3 then measured
the thing the BUY now rests on: with the read budget held at 96 and three
re-reads, the cheap arm reaches 0.9078 +- 0.0014 and clears 0.90 on 8 of 8
level-map draws -- at the CONSERVATIVE blockade convention.

That makes every tolerance number in this session an answer to a question the
buyer no longer asks. F1 re-measures the length sweep at N = 3, and F2 turns it
into the joint fabrication + map yield at the operating point that clears.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s11.geom11 import BASE_RISE_NM
from src.s12.coh2 import cells, map_spec, pore_for, run2
from src.s12.common12 import (POOL_IDS, RAW12, S12_MARKS, SEED, log, prereg,
                              record, wilson)

N_GATE = 96
N_DRAWS = 6
N_CONS = 3
W_SWEEP = [3, 4, 5, 6]
WIN = dict(d=1.5, C=4.0, boost=3.0)


def register() -> None:
    prereg("F1", ("none", None),
           "The effective-sensing-length tolerance measured at N = 1 is not "
           "the tolerance the buyer faces. At N = 3 -- the operating point C3 "
           "showed clears 0.90 on every level-map draw -- a RANGE of lengths "
           "clears, and that range is the real fabrication specification.",
           "length sweep w in {3,4,5,6} (L_eff 1.02-2.04 nm), decoder-exact at "
           "every point, at N = 3 re-reads with the read budget held at 96, "
           "6 level-map draws x 8 pools, session-12 (conservative) blockade "
           "convention. DELIVERABLE: draw-averaged accuracy vs L_eff, the "
           "fraction of draws clearing 0.90 at each length, and the WIDTH of "
           "the length window that clears on the mean and at the strict lower "
           "2-sem bound. Control = the shuffled control on every row. No gate: "
           "the window is the finding, and if no length clears, that is the "
           "answer.", S12_MARKS)
    prereg("F2", ("none", None),
           "THE BUY GATE. The joint yield -- a fabricated pore landing inside "
           "the F1 length window AND drawing a level map that clears 0.90 at "
           "N = 3 -- is the number the decision turns on, and it is materially "
           "larger than the 0.000-0.103 measured at N = 1.",
           "combine F1's per-length clearing fraction with the three ASSUMED "
           "d -> L_eff maps over CBD's 1.3 +- 0.6 nm diameter precision, "
           "20 000 simulated pores per model, exactly as E2 did at N = 1. "
           "DELIVERABLE: P(inside the window), P(map clears | inside), the "
           "product, and pores-per-usable-pore, as a range across the three "
           "assumed maps. Report it beside E2's N = 1 number so the value of "
           "re-reads to the YIELD, not just to the accuracy, is visible. No "
           "gate.", S12_MARKS)


# ---------------------------------------------------------------------------
def f1():
    t0 = time.time()
    jobs, meta = [], {}
    for w in W_SWEEP:
        L = round(w * BASE_RISE_NM, 4)
        for dr in range(N_DRAWS):
            kw, ww, dg = pore_for(WIN["d"], L, WIN["C"], WIN["boost"], w=w)
            kw["mult_frac"] = 1.0
            meta[(w, dr)] = (L, dg)
            for p in POOL_IDS:
                jobs.append(dict(tag=f"w{w}|d{dr}|p{p}", cellkey=(w, dr),
                                 pool=p, route="none", pore=dict(kw),
                                 w_phys=ww, n_reads=N_GATE,
                                 n_consensus=N_CONS, seed=SEED,
                                 map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "F1"))

    rows = []
    for w in W_SWEEP:
        L = meta[(w, 0)][0]
        a = np.array([c[(w, dr)]["acc"] for dr in range(N_DRAWS)])
        ct = np.array([c[(w, dr)]["ctrl"] for dr in range(N_DRAWS)])
        k = int((a >= 0.90).sum())
        lo, hi = wilson(k, N_DRAWS)
        sem = float(a.std(ddof=1) / np.sqrt(N_DRAWS))
        rows.append({
            "w": w, "L_eff_nm": L, "N": N_CONS, "n_reads": N_GATE,
            "acc_draw_and_pool_averaged": float(a.mean()),
            "sd_over_draws": float(a.std(ddof=1)), "sem_over_draws": sem,
            "lower_2sem": float(a.mean() - 2 * sem), "ctrl": float(ct.mean()),
            "beats_control": bool(a.mean() - ct.mean() >= 0.05),
            "mean_sd_pool": float(np.mean([c[(w, dr)]["sd_pool"]
                                           for dr in range(N_DRAWS)])),
            "n_draws_clearing_090": k, "n_draws": N_DRAWS,
            "frac_draws_clearing_090": float(k / N_DRAWS),
            "wilson_95": [float(lo), float(hi)],
            "clears_on_mean": bool(a.mean() >= 0.90),
            "clears_at_lower_2sem": bool(a.mean() - 2 * sem >= 0.90)})

    cl = [r for r in rows if r["clears_on_mean"]]
    st = [r for r in rows if r["clears_at_lower_2sem"]]
    width = (max(r["L_eff_nm"] for r in cl) - min(r["L_eff_nm"] for r in cl)
             if cl else 0.0)
    detail = {
        "rows": rows, "N": N_CONS,
        "blockade_convention": "session-12 (0.50) -- the CONSERVATIVE one",
        "lengths_clearing_on_mean": [r["L_eff_nm"] for r in cl],
        "lengths_clearing_strict": [r["L_eff_nm"] for r in st],
        "window_width_nm_on_mean": float(width),
        "window_width_nm_strict": float(
            max(r["L_eff_nm"] for r in st) - min(r["L_eff_nm"] for r in st)
            if st else 0.0),
        "sweep_is_truncated_at": f"w = {max(W_SWEEP)} (L_eff "
                                 f"{round(max(W_SWEEP)*BASE_RISE_NM,2)} nm); "
                                 f"w = 7 was dropped from this sweep for cost "
                                 f"(2.97 s/read against 1.35 at w = 6, "
                                 f"MEASURED), so a window extending past the "
                                 f"top of the sweep is reported as OPEN rather "
                                 f"than closed",
        "window_open_at_top": bool(cl and max(r["L_eff_nm"] for r in cl)
                                   == max(r["L_eff_nm"] for r in rows)),
        "n1_comparison": "at N = 1 the same sweep (Y1, conservative "
                         "convention) cleared 0.90 nowhere; E1 at the "
                         "session-10 convention also cleared nowhere",
    }
    best = max(rows, key=lambda r: r["acc_draw_and_pool_averaged"])
    record("F1", "Q16", best["acc_draw_and_pool_averaged"], 0.90, detail,
           rows=rows, no_artefact_check=True, sd_pool=best["mean_sd_pool"],
           n_pools=len(POOL_IDS),
           note="; ".join(f"{r['L_eff_nm']}nm {r['acc_draw_and_pool_averaged']:.4f}"
                          f"+-{r['sd_over_draws']:.4f} "
                          f"[{r['n_draws_clearing_090']}/{N_DRAWS}]"
                          for r in rows)
                + f"; at N={N_CONS} the lengths clearing 0.90 on the mean are "
                  f"{[r['L_eff_nm'] for r in cl] or 'NONE'} (window "
                  f"{width:.2f} nm"
                  f"{', OPEN at the top of the sweep' if detail['window_open_at_top'] else ''})",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def f2():
    t0 = time.time()
    from src.s12.part_q14 import _pore_population
    d1 = json.loads((RAW12 / "F1.json").read_text(encoding="utf-8"))["detail"]
    rows = d1["rows"]
    Ls = np.array([r["L_eff_nm"] for r in rows])
    fr = np.array([r["frac_draws_clearing_090"] for r in rows])
    d_lo, d_hi = 1.2, 2.2
    rng = np.random.default_rng(SEED)
    n = 20000

    def clear_frac_at(L):
        out = np.zeros_like(L)
        inside = (L >= Ls.min() - 0.17) & (L <= Ls.max() + 0.17)
        idx = np.abs(L[inside, None] - Ls[None, :]).argmin(axis=1)
        out[inside] = fr[idx]
        return out

    models = {}
    for m in ("double_cone_theta_N(10,3)deg", "L_eff_equals_d",
              "independent_lognormal_median_of_cone_cv0.46"):
        d, L = _pore_population(m, n, rng)
        in_d = (d >= d_lo) & (d <= d_hi)
        p_map = clear_frac_at(L)
        in_L = p_map > 0
        joint = float(np.mean(in_d * in_L * p_map))
        models[m] = {"n": n, "median_L_eff_nm": float(np.median(L)),
                     "frac_d_inside_window": float(in_d.mean()),
                     "frac_L_inside_measured_window": float(in_L.mean()),
                     "mean_P_map_clears_given_L": (float(p_map[in_L].mean())
                                                   if in_L.any() else 0.0),
                     "joint_yield": joint,
                     "pores_per_usable_pore": (float(1.0 / joint) if joint > 0
                                               else None)}
    js = [v["joint_yield"] for v in models.values()]
    e2 = None
    p = RAW12 / "E2.json"
    if p.exists():
        e2 = json.loads(p.read_text(encoding="utf-8"))["detail"]
    detail = {
        "yield_models": models, "N": N_CONS,
        "joint_yield_min": float(min(js)), "joint_yield_max": float(max(js)),
        "joint_yield_median": float(np.median(js)),
        "e2_at_N1": (None if e2 is None else
                     {"min": e2["joint_yield_min"], "max": e2["joint_yield_max"],
                      "median": e2["joint_yield_median"]}),
        "what_re_reads_buy_the_yield":
            "re-reads do not widen the geometric tolerance by themselves -- "
            "they raise the accuracy at every length, which moves lengths from "
            "outside the clearing window to inside it. The yield gain is "
            "therefore real but bounded by the d -> L_eff map, which is the "
            "ASSUMED quantity in the whole calculation.",
        "still_assumed": "the d -> L_eff map. CBD's 1.3 +- 0.6 nm is a "
                         "DIAMETER precision; no published effective-sensing-"
                         "length precision exists in this tree.",
    }
    record("F2", "Q16", float(np.median(js)), 0.0, detail,
           rows=[{"model": k, **v} for k, v in models.items()],
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"joint fabrication+map yield at N={N_CONS}: "
                f"{min(js):.4f}-{max(js):.4f} across three assumed d->L_eff "
                f"maps (median {np.median(js):.4f})"
                + ("" if e2 is None else
                   f", against {e2['joint_yield_min']:.4f}-"
                   f"{e2['joint_yield_max']:.4f} at N=1"),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="F1", what="length tolerance at N=3, the point that clears",
             fn=f1, register=register, max_reads=N_GATE, est_s=9000,
             gates=["F1"]),
        dict(id="F2", what="joint yield at N=3 against E2's N=1 number",
             fn=f2, register=register, max_reads=0, est_s=180, gates=["F2"]),
    ]
