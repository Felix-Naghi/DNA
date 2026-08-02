"""W5/W6 -- G0's gap was MIS-DIAGNOSED, and the level map is not what it was.

WHAT X5 PRE-REGISTERED. "Two things differ between those paths, and the
pre-registration blamed the wrong one. ... What else differs is the K-MER LEVEL
MAP ITSELF." X5 was written before W2 ran and it named the map as the cause of
G0's 0.0647.

WHAT W2 MEASURED. On the historical map (s10 family, draw 0) the coherent winner
scores 0.8489. The same map through the session-10 path scores 0.9097. The map
is held FIXED across those two numbers, so the map is not what separates them.
Decomposition of G0's 0.0647:

    session-10 pore + s10 map draw 0            0.9097   (G0's session10 arm)
    coherent pore   + s10 map draw 0            0.8489   (W2, draw 0)
    coherent pore   + spanning on-demand map    0.8449   (G0's spanning arm)
                                                ------
    attributable to the PORE                   +0.0608
    attributable to the MAP and the PROFILE    +0.0040

ONE FIELD DIFFERS between the two pores:

    src/s11/part1.blk_of      clip((2.2/d)**2 * 0.5, 0.02, 0.95)  -> 0.95
    src/s12/coherent          clip(min(1,(2.2/d)**2) * 0.5, ...)  -> 0.50

i.e. whether the DNA-cross-section-over-pore-area ratio is capped at 1 BEFORE it
is multiplied by 0.5, or after. At d = 1.5 nm that is a blockade of 0.50 against
0.95, a blocked-pore DC current of 1884 pA against 188 pA, and -- because the 1/f
term scales with I^2 -- a completely different noise floor. Neither form is
derived; both are ASSUMED, and 0.06 of accuracy rides on the clip.

  W5   reproduce the historical headline through the map path with the
       session-10 blockade, as a verification gate.
  W5b  the two conventions, paired across 8 maps: how much is the clip worth?
  W6   blockade swept 0.30 to 0.95, draw-averaged: the sensitivity curve, so the
       report can say what a MEASURED blockade would have to be to matter.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import time

import numpy as np

from src.s11.part1 import blk_of, s0_of
from src.s12.coh2 import cells, map_spec, pore_for, run2
from src.s12.common12 import POOL_IDS, S12_MARKS, SEED, log, prereg, record

N_GATE = 96
N_SWEEP = 48
N_DRAWS = 8
N_DRAWS_SWEEP = 6
BLOCKADES = [0.30, 0.50, 0.70, 0.85, 0.95]
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
HEADLINE_OLD = 0.9097


def register():
    prereg("W5", ("le", 0.005),
           "The map path reproduces the historical headline once the pore is "
           "the session-10 pore: 0.9097 is a property of that pore on that map, "
           "and every stage-2 number sits 0.06 below it because of one clipping "
           "decision in the blockade formula, not because of the level map.",
           "metric = |accuracy(session-10 blockade convention, s10 map draw 0, "
           "8 pools x 96 reads) - 0.9097|. Gate 0.005. Control = 0.9097. A PASS "
           "means the 0.0647 that G0 measured, and that X5 attributed to the "
           "level map, is attributable to the pore instead -- and X5's stated "
           "diagnosis is withdrawn.", S12_MARKS)
    prereg("W5b", ("none", None),
           "The blockade clipping convention is worth more accuracy than the "
           "level-map draw, the molecule pool and the channel seed combined.",
           "the two conventions run PAIRED on the same 8 map draws x 8 pools x "
           "96 reads: blockade = clip((2.2/d)^2 x 0.5, 0.02, 0.95) = 0.95 "
           "(session 10) against clip(min(1,(2.2/d)^2) x 0.5, ...) = 0.50 "
           "(session 12 coherent). Report the paired difference with its sd "
           "across maps, beside W2's three variance components. No gate: the "
           "comparison is the finding.", S12_MARKS)
    prereg("W6", ("none", None),
           "Accuracy depends steeply on the assumed blockade, so a MEASURED "
           "blocked-level depth is a first-order input to the spec and not a "
           "detail -- it is the same $335 measurement the boost needs.",
           "blockade swept over [0.30, 0.50, 0.70, 0.85, 0.95] at the winner "
           "geometry with everything else held, 6 map draws x 8 pools x 48 "
           "reads, decoder-exact. Report accuracy against blockade, the local "
           "slope in accuracy per 0.1 of blockade, and the blockade at which "
           "the draw-averaged accuracy crosses 0.90. Control = the shuffled "
           "control on every row.", S12_MARKS)


def _pore(blockade=None, boost=None, d=None, L=None, C=None):
    d = WIN["d"] if d is None else d
    L = WIN["L"] if L is None else L
    C = WIN["C"] if C is None else C
    boost = WIN["boost"] if boost is None else boost
    kw, ww, dg = pore_for(d, L, C, boost, w=4)
    if blockade is not None:
        kw["blockade"] = float(blockade)
        dg["blockade"] = float(blockade)
    return kw, ww, dg


def w5():
    t0 = time.time()
    arms = {
        "session10_blockade_0.95": blk_of(WIN["d"]),
        "coherent_blockade_0.50": None,
    }
    jobs = []
    for name, blk in arms.items():
        for dr in range(N_DRAWS):
            kw, ww, _ = _pore(blockade=blk)
            for p in POOL_IDS:
                jobs.append(dict(tag=f"{name}|d{dr}|p{p}", cellkey=(name, dr),
                                 pool=p, route="none", pore=dict(kw),
                                 w_phys=ww, n_reads=N_GATE, seed=SEED,
                                 map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "W5"))
    a10 = np.array([c[("session10_blockade_0.95", dr)]["acc"]
                    for dr in range(N_DRAWS)])
    a12 = np.array([c[("coherent_blockade_0.50", dr)]["acc"]
                    for dr in range(N_DRAWS)])
    d0 = float(a10[0])
    err = abs(d0 - HEADLINE_OLD)
    rows = [{"draw": dr, "acc_session10_blockade": float(a10[dr]),
             "acc_coherent_blockade": float(a12[dr]),
             "paired_delta": float(a10[dr] - a12[dr]),
             "ctrl": c[("session10_blockade_0.95", dr)]["ctrl"],
             "sd_pool": c[("session10_blockade_0.95", dr)]["sd_pool"]}
            for dr in range(N_DRAWS)]
    detail = {
        "rows": rows,
        "acc_session10_blockade_draw0": d0,
        "historical_headline": HEADLINE_OLD,
        "abs_error_vs_headline": err,
        "reproduces_headline": bool(err <= 0.005),
        "blockade_session10": blk_of(WIN["d"]),
        "blockade_coherent": 0.5,
        "s0_identical": bool(abs(s0_of(WIN["d"], WIN["boost"])
                                 - 0.033 * min(1.0, (2.2 / WIN["d"]) ** 2)
                                 * WIN["boost"]) < 1e-12),
        "g0_decomposition": {
            "g0_gap": 0.0647,
            "session10_pore_s10_map": HEADLINE_OLD,
            "coherent_pore_s10_map_draw0": float(a12[0]),
            "coherent_pore_span_map": 0.8449,
            "attributable_to_pore": float(HEADLINE_OLD - a12[0]),
            "attributable_to_map_and_profile": float(a12[0] - 0.8449),
            "x5_diagnosis": "X5 pre-registered the level map as the cause. "
                            "That is WITHDRAWN: with the map held fixed at s10 "
                            "draw 0, the two pores still differ by "
                            f"{HEADLINE_OLD - a12[0]:.4f}, and the map and "
                            f"profile together account for "
                            f"{a12[0] - 0.8449:.4f}.",
        },
        "the_one_field": "blockade. src/s11/part1.blk_of clips the area ratio "
                         "AFTER multiplying by 0.5 (giving 0.95 at d = 1.5 nm); "
                         "src/s12/coherent.coherent_pore clips it BEFORE "
                         "(giving 0.50). Every other pore field is identical to "
                         "the last bit.",
        "why_it_matters_physically":
            "spread_ref is 'blocked', so the level spread is referenced to the "
            "blocked current; and the 1/f term scales with I^2. A blockade of "
            "0.95 leaves 188 pA flowing where 0.50 leaves 1884 pA, so the two "
            "conventions are not a cosmetic difference in a plot -- they are a "
            "ten-fold difference in the current whose fluctuations set the "
            "noise floor.",
        "which_is_right": "NEITHER IS DERIVED. Both are ASSUMED. At d = 1.5 nm "
                          "the dsDNA cross section (2.2 nm) does not fit the "
                          "pore at all, so the area ratio exceeds 1 and the two "
                          "forms are two different guesses about what a pore "
                          "narrower than its analyte does. The spec is being "
                          "evaluated outside the regime where either heuristic "
                          "is defined, and that is the finding.",
        "marks": {"blockade": "ASSUMED (two incompatible conventions in one "
                              "tree; 0.06 of accuracy between them)"},
    }
    record("W5", "Q8", err, HEADLINE_OLD, detail, rows=rows,
           lower_is_better=True, no_artefact_check=True,
           sd_pool=float(np.mean([r["sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS),
           note=f"session-10 blockade on the historical map, draw 0: "
                f"{d0:.4f} against the reported {HEADLINE_OLD} "
                f"(|error| {err:.4f}); G0's 0.0647 splits into "
                f"{HEADLINE_OLD - a12[0]:+.4f} pore and "
                f"{a12[0] - 0.8449:+.4f} map+profile -- X5's diagnosis is "
                f"withdrawn",
           t_wall=time.time() - t0)

    dpair = a10 - a12
    detail_b = {
        "rows": rows,
        "mean_session10_blockade": float(a10.mean()),
        "mean_coherent_blockade": float(a12.mean()),
        "paired_delta_mean": float(dpair.mean()),
        "paired_delta_sd_over_maps": float(dpair.std(ddof=1)),
        "paired_delta_sem": float(dpair.std(ddof=1) / np.sqrt(len(dpair))),
        "sd_draw_W2": 0.0031, "sd_pool_W2": 0.0007, "sd_seed_W2": 0.0008,
        "ratio_to_all_three_components":
            float(abs(dpair.mean())
                  / max(np.sqrt(0.0031 ** 2 + 0.0007 ** 2 + 0.0008 ** 2),
                        1e-12)),
        "reading": "the clip is worth "
                   f"{dpair.mean():+.4f}, which is "
                   f"{abs(dpair.mean())/max(np.sqrt(0.0031**2+0.0007**2+0.0008**2),1e-12):.0f}x "
                   "the quadrature sum of the level-map, pool and seed "
                   "components. The variance audit was looking in the right "
                   "place with the wrong instrument: the biggest unreported "
                   "term in this project is not a variance at all, it is a "
                   "fork in a formula.",
    }
    record("W5b", "Q8", float(dpair.mean()), 0.0, detail_b, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"paired over {N_DRAWS} maps: session-10 blockade "
                f"{a10.mean():.4f} vs coherent blockade {a12.mean():.4f}, "
                f"delta {dpair.mean():+.4f} +-{dpair.std(ddof=1):.4f} (sd over "
                f"maps)",
           t_wall=time.time() - t0)
    return {"W5": detail, "W5b": detail_b}


def w6():
    t0 = time.time()
    jobs, meta = [], {}
    for b in BLOCKADES:
        for dr in range(N_DRAWS_SWEEP):
            kw, ww, dg = _pore(blockade=b)
            meta[(b, dr)] = dg
            for p in POOL_IDS:
                jobs.append(dict(tag=f"blk{b}|d{dr}|p{p}", cellkey=(b, dr),
                                 pool=p, route="none", pore=dict(kw),
                                 w_phys=ww, n_reads=N_SWEEP, seed=SEED,
                                 map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "W6"))
    rows = []
    for b in BLOCKADES:
        a = np.array([c[(b, dr)]["acc"] for dr in range(N_DRAWS_SWEEP)])
        rows.append({"blockade": b,
                     "acc_draw_and_pool_averaged": float(a.mean()),
                     "sd_over_draws": float(a.std(ddof=1)),
                     "sem_over_draws": float(a.std(ddof=1) / np.sqrt(len(a))),
                     "ctrl": float(np.mean([c[(b, dr)]["ctrl"]
                                            for dr in range(N_DRAWS_SWEEP)])),
                     "mean_sd_pool": float(np.mean([c[(b, dr)]["sd_pool"]
                                                    for dr in
                                                    range(N_DRAWS_SWEEP)])),
                     "frac_draws_clearing_090": float(np.mean(a >= 0.90)),
                     "i_dc_pA": float(meta[(b, 0)]["I_open_pA"] * (1 - b))})
    xs = [r["blockade"] for r in rows]
    ys = [r["acc_draw_and_pool_averaged"] for r in rows]
    cross = None
    for i in range(1, len(xs)):
        if ys[i - 1] < 0.90 <= ys[i]:
            cross = float(xs[i - 1] + (0.90 - ys[i - 1]) / (ys[i] - ys[i - 1])
                          * (xs[i] - xs[i - 1]))
            break
    slope = float((ys[-1] - ys[0]) / (xs[-1] - xs[0]) * 0.1)
    detail = {"rows": rows, "blockade_at_0.90": cross,
              "accuracy_per_0.1_blockade": slope,
              "acc_at_0.50_coherent": ys[xs.index(0.50)],
              "acc_at_0.95_session10": ys[xs.index(0.95)],
              "measurement": "blocked-level depth on a known template -- the "
                             "SAME $335 measurement that resolves the s_b "
                             "boost, on the same afternoon, from the same "
                             "histogram (its mean instead of its sd).",
              "reading": f"accuracy rises {slope:+.4f} per 0.1 of blockade "
                         f"across this range; the draw-averaged sweep crosses "
                         f"0.90 at a blockade of "
                         f"{cross if cross is None else round(cross, 3)}"}
    record("W6", "Q8", None if cross is None else float(cross), 0.0, detail,
           rows=rows, no_artefact_check=True,
           sd_pool=float(np.mean([r["mean_sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS),
           note="; ".join(f"blk {r['blockade']} "
                          f"{r['acc_draw_and_pool_averaged']:.4f}"
                          f"+-{r['sd_over_draws']:.4f}" for r in rows)
                + f"; crosses 0.90 at {cross if cross is None else round(cross, 3)}",
           t_wall=time.time() - t0)
    return detail


def main():
    register()
    out = {}
    out["W5"] = w5()
    out["W6"] = w6()
    return out


if __name__ == "__main__":
    main()
