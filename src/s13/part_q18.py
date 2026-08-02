"""Q18 -- RE-ANCHOR THE BLOCKADE TO THE MEASURED VALUE. Blocking; everything
else in session 13 waits on these numbers.

Session 12's G0 ladder attributed 89.4% of a 0.0647 gap to the blockade moving
from 0.50 to 0.95. Both endpoints are wrong: Lee et al. (Sci Rep 4:7448, 2014)
MEASURE 0.25 +- 0.045 for 40 nt ssDNA through ~2.5 nm pores, near-independent
of membrane thickness over 5-20 nm. The favourable convention is 3.8x that; the
conservative one is 2.0x it.

  A1  the anchor itself: record it, retire both conventions, and PROVE the
      field reaches the simulator (a re-anchoring that did not propagate would
      be fault #8).
  A2  THE LIVE CLAIM. Session 12's surviving BUY row -- cheap $20 arm, N = 3
      re-reads, 96 reads, 8 map draws x 8 pools -- scored 0.9078 +- 0.0014 with
      8/8 draws clearing. Re-run it at blockade 0.25. Gate: ge 0.90. This gate
      is written to be FAILED if the spec fails.
  A3  the blockade sweep over the MEASURED envelope 0.15-0.40, at N = 1 and
      N = 3, draw- and pool-averaged.
  A4  the N ladder at measured blockade: the maximum achievable accuracy and
      the N required for 0.90 / 0.95 / 0.99.
  A5  P(spec works) from the draw distribution at measured blockade, at
      boost x3 and x1.5.
  A6  does Q1c/Z3 survive -- are s_b boost and sensing length one scalar?
  A7  WHY THE BLOCKADE CURVE POINTS THE WAY IT DOES. Found while pre-flighting
      A2, and it inverts the session-12 reading of W6.

A7 -- THE INVERSION. Session 12's W6 measured accuracy RISING with blockade
(0.8378 at 0.30, 0.9246 at 0.85) and read it as "a deeper blockade is a bigger
signal". It is not. The model's own SNR moves the OTHER WAY across that sweep:

    blockade  I_dc(pA)  sigma_level(pA)  in-band noise(pA)  SNR   accuracy
      0.15      3253         463.9            21.42        21.66   0.8409
      0.25      2870         409.3            19.08        21.45   0.8428
      0.50      1914         272.9            13.39        20.39   0.8525
      0.85       574          81.9             6.68        12.26   0.9244
      0.95       191          27.3             5.73         4.77   0.9047

The RELATIVE noise at blockade 0.95 is 0.216 of the level spread against 0.061
at 0.25 -- 3.5x WORSE -- and it decodes 0.06 BETTER. A decoder that does better
with three and a half times the relative noise is either a bug or a mechanism,
and it is a mechanism: NOISE COLOUR.

The multiplicative 1/f term scales with I_dc (it is a fractional conductance
fluctuation), so it shrinks as the pore blocks. The additive white floor is
FIXED by the front end. Deep blockade therefore trades a 1/f-dominated read for
a white-dominated one, and the two are not worth the same:

    blockade 0.25, f_c x1     rel-noise 0.0466  91% pink   acc 0.8423
    blockade 0.25, f_c x0.01  rel-noise 0.0144  10% pink   acc 0.9715
    blockade 0.95, f_c x1     rel-noise 0.2098   5% pink   acc 0.9124

Killing the 1/f at blockade 0.25 buys +0.129 of accuracy while cutting the
total relative noise by only 3.2x; a white-dominated read at 15x that relative
noise still decodes better. The tuned HMM has an iid Gaussian emission model,
so correlated low-frequency drift is MODEL MISMATCH, not just variance.

THREE CONSEQUENCES, and they reframe the project:

 1. `MPore.snr()` -- which adds the two variances -- is the WRONG figure of
    merit, and every place the project ranked configurations by it ranked them
    by a quantity that does not order accuracy.
 2. The MEASURED blockade of 0.25 puts the spec in the 1/f-dominated regime.
    That, not "less signal", is why re-anchoring costs so much accuracy.
 3. The binding constraint is the 1/f term, i.e. alpha_H / N_carriers -- and
    the paper the anchor comes from is a LOW-NOISE PLATFORM paper whose whole
    contribution is holding ionic-current RMS below 10 pA on an insulating
    substrate. The external evidence and the model agree on the lever, which
    is the first time in thirteen sessions those two have agreed on anything.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import time

import numpy as np

from src.s11.geom11 import BASE_RISE_NM
from src.s12.coh2 import cells, map_spec, run2
from src.s13.anchor13 import (BLOCKADE_MEAN, BLOCKADE_SWEEP, RETIRED,
                              anchor_record, anchored_pore, assert_not_retired)
from src.s13.common13 import (COMBINED_SD, POOL_IDS, SD_CORPUS, SD_DRAW,
                              SD_POOL, SD_SEED, S13_MARKS, SEED, checkpoint,
                              log, prereg, record, verdict_vs_gate, wilson)

N_GATE = 96
N_SWEEP = 48
N_DRAWS = 8
N_DRAWS_WIDE = 24
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
W_WIN = 4
N_LADDER = [1, 3, 5, 10, 20, 50]
BOOST_GRID = [1.0, 1.5, 2.0, 3.0, 4.0]
L_GRID = [1.02, 1.36, 1.70, 2.04]

S12_LIVE_CLAIM = 0.9078059895833334      # session-12 C3, cheap arm N=3
S12_LIVE_CLAIM_SEM = 0.0014


def register() -> None:
    prereg("A1", ("none", None),
           "The blockade fraction is no longer a convention. Lee et al. 2014 "
           "MEASURE 0.25 +- 0.045 for 40 nt ssDNA through ~2.5 nm pores, and "
           "both conventions carried in this tree (0.50 and 0.95) are outside "
           "the measured envelope. They are retired.",
           "record the anchor, the retirement of both prior conventions, and "
           "three propagation assertions that the corrected field actually "
           "reaches the simulator: (i) the pore's blocked DC current equals "
           "I_open x (1 - 0.25); (ii) the level spread is referenced to the "
           "BLOCKED current, so changing the blockade changes the noise the "
           "levels are read through; (iii) `assert_not_retired` raises on both "
           "retired constants. No gate -- the anchor is the finding, and the "
           "assertions are structural.", S13_MARKS)
    prereg("A2", ("ge", 0.90),
           "THE PROJECT'S SURVIVING LIVE CLAIM, RE-ANCHORED. Session 12's BUY "
           "rests on the cheap $20 arm reaching 0.9078 +- 0.0014 at N = 3 with "
           "8/8 level-map draws clearing 0.90 -- measured at a blockade of "
           "0.50, twice the measured value. At the measured blockade it will "
           "not clear.",
           "the cheap (salt+geometry) arm at d = 1.5 nm, L_eff = 1.36 nm, "
           "4 M KCl, boost x3, blockade 0.25 MEASURED, N in {1,3,5}, read "
           "budget held at 96, 8 level-map draws x 8 pools, decoder-exact at "
           "w = 4. metric = the draw- and pool-averaged accuracy at N = 3. "
           "GATE ge 0.90. Control = the shuffled control on every row, and "
           "the session-12 number 0.9078 is carried on the row for the paired "
           "comparison. A FAIL is the deliverable, not a failure of the run.",
           S13_MARKS)
    prereg("A3", ("none", None),
           "Accuracy over the MEASURED blockade envelope (0.15-0.40, i.e. the "
           "reported spread across 5, 10 and 20 nm membranes) is flat and low: "
           "nowhere in the envelope the measurement actually supports does the "
           "spec reach 0.90 at N = 1, and the envelope's top edge is not "
           "enough to rescue it at N = 3 either.",
           "blockade swept over [0.15, 0.20, 0.25, 0.30, 0.35, 0.40] at the "
           "winner geometry, N in {1, 3}, 8 map draws x 8 pools x 48 reads, "
           "decoder-exact. Report the draw-averaged accuracy, the fraction of "
           "draws clearing 0.90, the local slope per 0.1 of blockade, and the "
           "blockade at which the curve would cross 0.90 (extrapolated, and "
           "flagged as outside the measured envelope if it is). Control on "
           "every row. No gate: the curve is the finding.", S13_MARKS)
    prereg("A4", ("none", None),
           "Re-reads cannot average over the level-map draw, so at measured "
           "blockade there is a CEILING that no N passes, and 0.90 is either "
           "reached at an N the read budget cannot afford or not reached at "
           "all.",
           "N in {1,3,5,10,20,50} at blockade 0.25, cheap arm, 96 reads, "
           "8 map draws x 8 pools. DELIVERABLE: accuracy vs N, the fitted "
           "asymptote acc(N) = A - B N^-p with its residual, the N at which "
           "the fit crosses 0.90 / 0.95 / 0.99 (or NOT REACHABLE), and the "
           "per-draw ceiling spread that no N can average away. Control on "
           "every row. No gate.", S13_MARKS)
    prereg("A5", ("none", None),
           "P(spec works) -- the probability that a fabricated pore draws a "
           "level map clearing 0.90 -- collapses at measured blockade from the "
           "0.070 (boost x3) and 0.007 (boost x1.5) session 12 reported under "
           "a 0.95 blockade.",
           "24 level-map draws x 8 pools x 96 reads at blockade 0.25, N = 3, "
           "at boost x3 and boost x1.5. DELIVERABLE: the empirical fraction of "
           "draws clearing 0.90 with its Wilson interval, and a Gaussian-tail "
           "estimate from the draw mean and sd for resolution below 1/24. "
           "Control on every row. No gate.", S13_MARKS)
    prereg("A6", ("none", None),
           "Q1c / Z3 found that the s_b boost and the effective sensing length "
           "act through ONE scalar (R^2 0.945). That collapse is a property of "
           "the model, not of the blockade, so it survives re-anchoring -- and "
           "the scalar is the number of independent level-resolution units the "
           "read carries, boost x sqrt(w).",
           "a boost x length factorial at blockade 0.25: boost in "
           "[1,1.5,2,3,4] x L_eff in [1.02,1.36,1.70,2.04] nm, 6 map draws x "
           "8 pools x 48 reads, decoder-exact. Fit accuracy against each "
           "candidate scalar (boost, boost x w, boost x sqrt(w), s0 x sqrt(w), "
           "the model's own snr_effective) and report R^2 for each. "
           "DELIVERABLE: which scalar collapses the 20-cell surface, its R^2, "
           "and what it is physically. Control on every row. No gate.",
           S13_MARKS)
    prereg("A7", ("none", None),
           "THE INVERSION. Accuracy is not ordered by the model's own SNR. "
           "Multiplicative 1/f noise costs far more accuracy per unit rms than "
           "the additive white floor, because the tuned HMM's emission model "
           "is iid Gaussian and low-frequency correlated drift is model "
           "mismatch rather than variance. Session 12's W6 blockade curve "
           "rises for that reason and NOT because a deeper blockade is a "
           "bigger signal: over W6's sweep the model's SNR falls from 21.7 to "
           "4.8 while accuracy rises.",
           "a blockade x 1/f-corner factorial at the winner geometry: "
           "blockade in [0.25, 0.50, 0.95] x f_c multiplier in [1, 0.1, 0.01], "
           "6 map draws x 8 pools x 48 reads, decoder-exact. For every cell "
           "record the white and pink in-band rms separately, the model SNR, "
           "and the accuracy. DELIVERABLES: (i) the Spearman correlation "
           "between model SNR and accuracy across the grid -- if it is not "
           "strongly positive, snr() does not order accuracy and every ranking "
           "that used it is void; (ii) a two-term fit of accuracy on "
           "(white/sigma_level, pink/sigma_level) giving the EXCHANGE RATE, "
           "how many pA of white noise cost as much accuracy as one pA of "
           "pink; (iii) the f_c reduction the published sub-10 pA RMS figure "
           "implies at the rig's operating current. Control on every row. "
           "No gate: the mechanism is the finding.", S13_MARKS)


# ---------------------------------------------------------------------------
def _job(pool, draw, n_cons, blockade=BLOCKADE_MEAN, boost=None, L=None,
         w=W_WIN, n_reads=N_GATE, d=None, C=None):
    boost = WIN["boost"] if boost is None else boost
    L = WIN["L"] if L is None else L
    d = WIN["d"] if d is None else d
    C = WIN["C"] if C is None else C
    kw, ww, dg = anchored_pore(d, L, C, boost, w=w, blockade=blockade)
    return dict(pool=pool, route="none", pore=dict(kw), w_phys=ww,
                n_reads=n_reads, n_consensus=n_cons, seed=SEED,
                map=dict(map_spec("s10", draw, 0.55))), dg


def _mpore(kw):
    from src.s10.mchannel import MPore
    return MPore(**{k: v for k, v in kw.items()
                    if k in MPore.__dataclass_fields__})


def _snr_of(kw):
    return float(_mpore(kw).snr(200))


def noise_split(kw, n_bases=200):
    """In-band white and pink rms SEPARATELY, in pA and in level units.

    `MPore.noise_sigma_in_band` returns only their quadrature sum, which is the
    quantity A7 shows does not order accuracy. Splitting them is the whole
    point, so it is done here from the same two terms that function uses.
    """
    from src.s10.mchannel import pink_var_in_band
    p = _mpore(kw)
    f_lo, f_hi = p.band(n_bases)
    v_white = float(p.add_psd().var_in_band(f_lo, f_hi))
    i_eff = p.i_dc() * p.delta_gain_blocked()
    v_pink = float(i_eff ** 2 * pink_var_in_band(p.delta_coeff(), p.alpha,
                                                 f_lo, f_hi))
    sl = float(p.sigma_level())
    return {"white_pA": float(np.sqrt(v_white)),
            "pink_pA": float(np.sqrt(v_pink)),
            "total_pA": float(np.sqrt(v_white + v_pink)),
            "white_rel": float(np.sqrt(v_white) / max(sl, 1e-12)),
            "pink_rel": float(np.sqrt(v_pink) / max(sl, 1e-12)),
            "total_rel": float(np.sqrt(v_white + v_pink) / max(sl, 1e-12)),
            "pink_frac_of_variance": float(v_pink / max(v_white + v_pink,
                                                        1e-30)),
            "sigma_level_pA": sl, "i_dc_pA": float(p.i_dc()),
            "snr_model": float(p.snr(n_bases))}


def _agg(c, keys, n_draws, gate=0.90):
    """(mean, sd_over_draws, sem, ctrl, n_clearing) for one cell family."""
    a = np.array([c[k]["acc"] for k in keys])
    ct = np.array([c[k]["ctrl"] for k in keys])
    sd = float(a.std(ddof=1)) if len(a) > 1 else 0.0
    sem = sd / max(np.sqrt(len(a)), 1.0)
    return (float(a.mean()), sd, float(sem), float(ct.mean()),
            int((a >= gate).sum()), a)


# ---------------------------------------------------------------------------
def a1():
    """The anchor, its retirements, and three propagation assertions."""
    t0 = time.time()
    rec = anchor_record()

    kw, ww, dg = anchored_pore(WIN["d"], WIN["L"], WIN["C"], WIN["boost"],
                               w=W_WIN)
    i_open = float(dg["I_open_pA"])
    i_blocked = float(kw["i_open"] * (1.0 - kw["blockade"]))
    prop_i = abs(i_blocked - i_open * (1.0 - BLOCKADE_MEAN)) < 1e-6

    # (ii) the level spread is referenced to the BLOCKED current, so the
    # blockade sets the current whose fluctuations the levels are read through.
    spread_ref_blocked = (kw.get("spread_ref") == "blocked")
    from src.s10.mchannel import MPore
    p25 = MPore(**kw)
    kw95 = dict(kw)
    kw95["blockade"] = 0.95
    p95 = MPore(**kw95)
    sig25 = float(p25.sigma_level())
    sig95 = float(p95.sigma_level())
    prop_sigma = abs(sig25 - sig95) > 1e-12

    # (iii) the retired constants are refused
    refused = {}
    for b in RETIRED:
        try:
            assert_not_retired(b)
            refused[str(b)] = False
        except RuntimeError:
            refused[str(b)] = True
    try:
        assert_not_retired(BLOCKADE_MEAN)
        measured_allowed = True
    except RuntimeError:
        measured_allowed = False

    detail = {
        "anchor": rec,
        "pore_at_anchor": {"I_open_pA": i_open, "I_blocked_pA": i_blocked,
                           "blockade": kw["blockade"],
                           "spread_frac": kw["spread_frac"],
                           "spread_ref": kw["spread_ref"],
                           "f_c_Hz": kw["f_c"], "i_white_pA": kw["i_white"],
                           "sigma_level_pA_at_0.25": sig25,
                           "sigma_level_pA_at_0.95": sig95,
                           "w": ww},
        "propagation_assertions": {
            "blocked_current_is_I_open_x_(1-b)": bool(prop_i),
            "spread_referenced_to_blocked_current": bool(spread_ref_blocked),
            "changing_blockade_changes_level_sigma": bool(prop_sigma),
            "retired_constants_refused": refused,
            "measured_value_allowed": bool(measured_allowed),
            "all_pass": bool(prop_i and spread_ref_blocked and prop_sigma
                             and all(refused.values()) and measured_allowed)},
        "what_the_correction_costs_the_prior_headlines":
            "every accuracy number in sessions 6-12 was measured at a blockade "
            "of either 0.50 or 0.95. Neither is inside the measured envelope "
            "0.15-0.40. The session-12 blockade sweep (W6) put accuracy at "
            "0.8378 at blockade 0.30 and 0.8482 at 0.50, so the direction of "
            "the correction is DOWNWARD and A2 is expected to fail its gate.",
        "marks": {"blockade": "MEASURED", "prior_conventions": "RETIRED"},
    }
    record("A1", "Q18", None, None, detail, no_artefact_check=True,
           note=f"blockade anchored at {BLOCKADE_MEAN} +- 0.045 MEASURED "
                f"(Lee 2014); conventions 0.50 and 0.95 RETIRED "
                f"({0.95/BLOCKADE_MEAN:.1f}x and {0.50/BLOCKADE_MEAN:.1f}x the "
                f"measured value); propagation assertions "
                f"{'ALL PASS' if detail['propagation_assertions']['all_pass'] else 'FAILED'}; "
                f"I_blocked {i_blocked:.0f} pA vs {i_open*0.05:.0f} pA under "
                f"the retired 0.95",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def a2():
    """THE LIVE CLAIM, re-anchored. Gate ge 0.90 on the N = 3 row."""
    t0 = time.time()
    ns = [1, 3, 5]
    jobs = []
    for N in ns:
        for dr in range(N_DRAWS):
            for p in POOL_IDS:
                j, _ = _job(p, dr, N)
                j.update(tag=f"N{N}|d{dr}|p{p}", cellkey=(N, dr))
                jobs.append(j)
    c = cells(run2(jobs, "A2"))
    checkpoint("A2_cells", {str(k): v for k, v in c.items()})

    rows = []
    for N in ns:
        keys = [(N, dr) for dr in range(N_DRAWS)]
        m, sd, sem, ct, k, a = _agg(c, keys, N_DRAWS)
        lo, hi = wilson(k, N_DRAWS)
        rows.append({
            "N": N, "n_reads": N_GATE, "blockade": BLOCKADE_MEAN,
            "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
            "sem_over_draws": sem, "ctrl": ct,
            "beats_control_by": m - ct,
            "mean_sd_pool": float(np.mean([c[(N, dr)]["sd_pool"]
                                           for dr in range(N_DRAWS)])),
            "n_draws_clearing_090": k, "n_draws": N_DRAWS,
            "frac_draws_clearing_090": float(k / N_DRAWS),
            "wilson_95": [float(lo), float(hi)],
            "margin_over_090": float(m - 0.90),
            "margin_over_combined_sd": float((m - 0.90) / COMBINED_SD),
            "verdict": verdict_vs_gate(m, sem),
            "per_draw_acc": [float(x) for x in a]})

    n3 = next(r for r in rows if r["N"] == 3)
    n1 = next(r for r in rows if r["N"] == 1)
    detail = {
        "rows": rows,
        "variance_components": {"pool": SD_POOL, "seed": SD_SEED,
                                "draw": SD_DRAW, "corpus": SD_CORPUS,
                                "combined_sd": COMBINED_SD},
        "session12_claim": {"acc": S12_LIVE_CLAIM, "sem": S12_LIVE_CLAIM_SEM,
                            "blockade": 0.50,
                            "draws_clearing": "8/8"},
        "delta_vs_session12": float(n3["acc_draw_and_pool_averaged"]
                                    - S12_LIVE_CLAIM),
        "cheap_gain_N1_to_N3": float(n3["acc_draw_and_pool_averaged"]
                                     - n1["acc_draw_and_pool_averaged"]),
        "answer": (f"the cheap $20 arm at N = 3 scores "
                   f"{n3['acc_draw_and_pool_averaged']:.4f} "
                   f"+-{n3['sem_over_draws']:.4f} at the MEASURED blockade of "
                   f"0.25, against {S12_LIVE_CLAIM:.4f} at the retired 0.50. "
                   f"It "
                   f"{'STILL CLEARS' if n3['verdict'] == 'CLEARS' else 'DOES NOT CLEAR'} "
                   f"0.90 ({n3['n_draws_clearing_090']}/{N_DRAWS} draws clear; "
                   f"{n3['margin_over_combined_sd']:+.1f} combined sd from the "
                   f"gate)."),
    }
    record("A2", "Q18", n3["acc_draw_and_pool_averaged"], n3["ctrl"], detail,
           rows=rows, no_artefact_check=True,
           sd_pool=n3["mean_sd_pool"], sd_draw=n3["sd_over_draws"],
           n_pools=len(POOL_IDS),
           note="; ".join(f"N{r['N']} {r['acc_draw_and_pool_averaged']:.4f}"
                          f"+-{r['sem_over_draws']:.4f} "
                          f"[{r['n_draws_clearing_090']}/{N_DRAWS}] "
                          f"{r['verdict']}" for r in rows)
                + f"; session-12 claim was {S12_LIVE_CLAIM:.4f} at the retired "
                  f"blockade 0.50, delta {detail['delta_vs_session12']:+.4f}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def a3():
    """The sweep over the MEASURED blockade envelope, N = 1 and N = 3."""
    t0 = time.time()
    ns = [1, 3]
    jobs, meta = [], {}
    for b in BLOCKADE_SWEEP:
        for N in ns:
            for dr in range(N_DRAWS):
                j, dg = _job(0, dr, N, blockade=b, n_reads=N_SWEEP)
                meta[b] = dg
                for p in POOL_IDS:
                    jj = dict(j)
                    jj.update(pool=p, tag=f"b{b}|N{N}|d{dr}|p{p}",
                              cellkey=(b, N, dr))
                    jobs.append(jj)
    c = cells(run2(jobs, "A3"))
    checkpoint("A3_cells", {str(k): v for k, v in c.items()})

    rows = []
    for b in BLOCKADE_SWEEP:
        for N in ns:
            keys = [(b, N, dr) for dr in range(N_DRAWS)]
            m, sd, sem, ct, k, a = _agg(c, keys, N_DRAWS)
            rows.append({
                "blockade": b, "N": N, "n_reads": N_SWEEP,
                "inside_measured_envelope": bool(0.15 <= b <= 0.40),
                "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
                "sem_over_draws": sem, "ctrl": ct,
                "beats_control_by": m - ct,
                "mean_sd_pool": float(np.mean([c[(b, N, dr)]["sd_pool"]
                                               for dr in range(N_DRAWS)])),
                "n_draws_clearing_090": k,
                "frac_draws_clearing_090": float(k / N_DRAWS),
                "verdict": verdict_vs_gate(m, sem),
                "I_blocked_pA": float(meta[b]["I_open_pA"] * (1 - b))})

    out = {}
    for N in ns:
        rr = [r for r in rows if r["N"] == N]
        xs = [r["blockade"] for r in rr]
        ys = [r["acc_draw_and_pool_averaged"] for r in rr]
        slope = float(np.polyfit(xs, ys, 1)[0] * 0.1)
        cross = None
        for i in range(1, len(xs)):
            if ys[i - 1] < 0.90 <= ys[i]:
                cross = float(xs[i - 1] + (0.90 - ys[i - 1])
                              / (ys[i] - ys[i - 1]) * (xs[i] - xs[i - 1]))
        extrap = None
        if cross is None and slope > 1e-9:
            a_, b_ = np.polyfit(xs, ys, 1)
            extrap = float((0.90 - b_) / a_)
        out[f"N{N}"] = {"slope_per_0.1_blockade": slope,
                        "crossing_inside_sweep": cross,
                        "linear_extrapolated_crossing": extrap,
                        "extrapolation_outside_measured_envelope":
                            bool(extrap is not None and not (0.15 <= extrap
                                                             <= 0.40)),
                        "max_acc_in_envelope": float(max(ys)),
                        "acc_at_measured_mean": float(
                            ys[xs.index(BLOCKADE_MEAN)])}

    detail = {
        "rows": rows, "by_N": out,
        "measured_envelope": [0.15, 0.40],
        "reading": "; ".join(
            f"N={N}: max {out[f'N{N}']['max_acc_in_envelope']:.4f} across the "
            f"whole measured envelope, "
            f"{out[f'N{N}']['acc_at_measured_mean']:.4f} at the measured mean; "
            f"slope {out[f'N{N}']['slope_per_0.1_blockade']:+.4f} per 0.1 "
            f"blockade; 0.90 crossing "
            f"{out[f'N{N}']['crossing_inside_sweep'] or 'NOT INSIDE THE SWEEP'}"
            for N in ns),
    }
    record("A3", "Q18", float(out["N3"]["max_acc_in_envelope"]),
           float(np.mean([r["ctrl"] for r in rows if r["N"] == 3])), detail,
           rows=rows, no_artefact_check=True,
           sd_pool=float(np.mean([r["mean_sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS),
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _fit_asymptote(ns, ys):
    """acc(N) = A - B N^-p, least squares over a grid of p. Returns the fit."""
    ns = np.asarray(ns, dtype=float)
    ys = np.asarray(ys, dtype=float)
    best = None
    for p in np.linspace(0.1, 2.0, 191):
        x = ns ** (-p)
        A = np.vstack([np.ones_like(x), -x]).T
        coef, res, *_ = np.linalg.lstsq(A, ys, rcond=None)
        pred = A @ coef
        ss = float(((ys - pred) ** 2).sum())
        if best is None or ss < best[0]:
            best = (ss, float(coef[0]), float(coef[1]), float(p), pred)
    ss, A_, B_, p_, pred = best
    sstot = float(((ys - ys.mean()) ** 2).sum())
    return {"asymptote_A": A_, "B": B_, "p": p_,
            "rss": ss, "r2": float(1 - ss / max(sstot, 1e-18)),
            "pred": [float(v) for v in pred]}


def _n_for(fit, target):
    """N at which A - B N^-p = target, or None if the asymptote is below it."""
    A_, B_, p_ = fit["asymptote_A"], fit["B"], fit["p"]
    if A_ <= target or B_ <= 0:
        return None
    return float(((A_ - target) / B_) ** (-1.0 / p_))


def a4():
    """The N ladder at measured blockade: the ceiling, and the N for each
    target."""
    t0 = time.time()
    jobs = []
    for N in N_LADDER:
        for dr in range(N_DRAWS):
            for p in POOL_IDS:
                j, _ = _job(p, dr, N)
                j.update(tag=f"N{N}|d{dr}|p{p}", cellkey=(N, dr))
                jobs.append(j)
    c = cells(run2(jobs, "A4"))
    checkpoint("A4_cells", {str(k): v for k, v in c.items()})

    rows, per_draw = [], {}
    for N in N_LADDER:
        keys = [(N, dr) for dr in range(N_DRAWS)]
        m, sd, sem, ct, k, a = _agg(c, keys, N_DRAWS)
        per_draw[N] = a
        rows.append({
            "N": N, "n_reads": N_GATE, "blockade": BLOCKADE_MEAN,
            "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
            "sem_over_draws": sem, "ctrl": ct, "beats_control_by": m - ct,
            "mean_sd_pool": float(np.mean([c[(N, dr)]["sd_pool"]
                                           for dr in range(N_DRAWS)])),
            "n_draws_clearing_090": k,
            "frac_draws_clearing_090": float(k / N_DRAWS),
            "verdict": verdict_vs_gate(m, sem)})

    ys = [r["acc_draw_and_pool_averaged"] for r in rows]
    fit = _fit_asymptote(N_LADDER, ys)
    targets = {}
    for tgt in (0.90, 0.95, 0.99):
        n = _n_for(fit, tgt)
        targets[str(tgt)] = {
            "N_required": None if n is None else round(n, 1),
            "reachable": n is not None,
            "why": ("the fitted asymptote is "
                    f"{fit['asymptote_A']:.4f}, below {tgt}: NO N REACHES IT"
                    if n is None else
                    f"fitted N = {n:.1f} re-reads")}

    # the ceiling no N can pass: the per-draw spread at the top of the ladder
    top = per_draw[N_LADDER[-1]]
    detail = {
        "rows": rows, "fit": fit, "targets": targets,
        "ceiling_estimate": fit["asymptote_A"],
        "ceiling_note": "acc(N) = A - B N^-p fitted over the whole ladder; A "
                        "is the ceiling re-reads approach. Re-reads average "
                        "over the CHANNEL realisation, not over the level-map "
                        "draw, so the draw-to-draw spread at the top of the "
                        "ladder is an irreducible term: sd "
                        f"{float(top.std(ddof=1)):.4f} at N = "
                        f"{N_LADDER[-1]}, against "
                        f"{float(per_draw[1].std(ddof=1)):.4f} at N = 1.",
        "draw_sd_at_N1": float(per_draw[1].std(ddof=1)),
        "draw_sd_at_Nmax": float(top.std(ddof=1)),
        "draw_sd_not_averaged_away": bool(
            top.std(ddof=1) > 0.5 * per_draw[1].std(ddof=1)),
        "max_measured_acc": float(max(ys)),
        "max_measured_at_N": int(N_LADDER[int(np.argmax(ys))]),
    }
    record("A4", "Q18", float(fit["asymptote_A"]),
           float(np.mean([r["ctrl"] for r in rows])), detail, rows=rows,
           no_artefact_check=True,
           sd_pool=float(np.mean([r["mean_sd_pool"] for r in rows])),
           sd_draw=float(np.mean([r["sd_over_draws"] for r in rows])),
           n_pools=len(POOL_IDS),
           note="; ".join(f"N{r['N']} {r['acc_draw_and_pool_averaged']:.4f}"
                          f"+-{r['sem_over_draws']:.4f} "
                          f"[{r['n_draws_clearing_090']}/{N_DRAWS}]"
                          for r in rows)
                + f"; fitted ceiling {fit['asymptote_A']:.4f} (p={fit['p']:.2f},"
                  f" R2={fit['r2']:.3f}); "
                + "; ".join(f"{t}: {v['why']}" for t, v in targets.items()),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def a5():
    """P(spec works) from the draw distribution at measured blockade."""
    t0 = time.time()
    from scipy.stats import norm
    boosts = [3.0, 1.5]
    jobs = []
    for bo in boosts:
        for dr in range(N_DRAWS_WIDE):
            for p in POOL_IDS:
                j, _ = _job(p, dr, 3, boost=bo)
                j.update(tag=f"bo{bo}|d{dr}|p{p}", cellkey=(bo, dr))
                jobs.append(j)
    c = cells(run2(jobs, "A5"))
    checkpoint("A5_cells", {str(k): v for k, v in c.items()})

    rows = []
    for bo in boosts:
        keys = [(bo, dr) for dr in range(N_DRAWS_WIDE)]
        m, sd, sem, ct, k, a = _agg(c, keys, N_DRAWS_WIDE)
        lo, hi = wilson(k, N_DRAWS_WIDE)
        z = (m - 0.90) / max(sd, 1e-12)
        rows.append({
            "boost": bo, "N": 3, "n_reads": N_GATE,
            "blockade": BLOCKADE_MEAN, "n_draws": N_DRAWS_WIDE,
            "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
            "sem_over_draws": sem, "ctrl": ct, "beats_control_by": m - ct,
            "n_draws_clearing_090": k,
            "p_spec_works_empirical": float(k / N_DRAWS_WIDE),
            "wilson_95": [float(lo), float(hi)],
            "p_spec_works_gaussian_tail": float(norm.sf(-z)),
            "z_to_gate": float(z),
            "mean_sd_pool": float(np.mean([c[(bo, dr)]["sd_pool"]
                                           for dr in range(N_DRAWS_WIDE)])),
            "verdict": verdict_vs_gate(m, sem)})

    detail = {
        "rows": rows,
        "session12_values": {"boost_x3": 0.070, "boost_x1.5": 0.007,
                             "measured_at_blockade": 0.95},
        "gaussian_tail_note": "the empirical fraction cannot resolve below "
                              f"1/{N_DRAWS_WIDE} = "
                              f"{1/N_DRAWS_WIDE:.3f}; the Gaussian tail from "
                              "the draw mean and sd is quoted beside it and is "
                              "ASSUMED normal in the draw distribution.",
        "reading": "; ".join(
            f"boost x{r['boost']}: acc {r['acc_draw_and_pool_averaged']:.4f} "
            f"+-{r['sd_over_draws']:.4f} over {N_DRAWS_WIDE} draws, "
            f"P(spec works) = {r['p_spec_works_empirical']:.3f} empirical / "
            f"{r['p_spec_works_gaussian_tail']:.2e} Gaussian tail"
            for r in rows),
    }
    record("A5", "Q18", float(rows[0]["p_spec_works_empirical"]), 0.070,
           detail, rows=rows, no_artefact_check=True,
           sd_pool=float(rows[0]["mean_sd_pool"]),
           sd_draw=float(rows[0]["sd_over_draws"]),
           n_pools=len(POOL_IDS),
           note=detail["reading"] + "; session 12 reported 0.070 (x3) and "
                                    "0.007 (x1.5) at the retired blockade 0.95",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def a6():
    """Do boost and sensing length collapse onto one scalar at blockade 0.25?"""
    t0 = time.time()
    n_dr = 6
    jobs, meta = [], {}
    for bo in BOOST_GRID:
        for L in L_GRID:
            w = int(round(L / BASE_RISE_NM))
            for dr in range(n_dr):
                j, dg = _job(0, dr, 1, boost=bo, L=L, w=w, n_reads=N_SWEEP)
                meta[(bo, L)] = dg
                for p in POOL_IDS:
                    jj = dict(j)
                    jj.update(pool=p, tag=f"bo{bo}|L{L}|d{dr}|p{p}",
                              cellkey=(bo, L, dr))
                    jobs.append(jj)
    c = cells(run2(jobs, "A6"))
    checkpoint("A6_cells", {str(k): v for k, v in c.items()})

    rows = []
    for bo in BOOST_GRID:
        for L in L_GRID:
            keys = [(bo, L, dr) for dr in range(n_dr)]
            m, sd, sem, ct, k, a = _agg(c, keys, n_dr)
            dg = meta[(bo, L)]
            w = int(round(L / BASE_RISE_NM))
            kw, _, _ = anchored_pore(WIN["d"], L, WIN["C"], bo, w=w)
            rows.append({
                "boost": bo, "L_eff_nm": L, "w": w,
                "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
                "sem_over_draws": sem, "ctrl": ct, "beats_control_by": m - ct,
                "s0": float(dg.get("s0", np.nan)),
                "snr_effective": _snr_of(kw),
                "spread_frac": float(dg.get("spread_of_blocked", np.nan))})

    y = np.array([r["acc_draw_and_pool_averaged"] for r in rows])
    cands = {
        "boost": np.array([r["boost"] for r in rows]),
        "w": np.array([float(r["w"]) for r in rows]),
        "boost_x_w": np.array([r["boost"] * r["w"] for r in rows]),
        "boost_x_sqrt_w": np.array([r["boost"] * np.sqrt(r["w"])
                                    for r in rows]),
        "s0_x_sqrt_w": np.array([r["s0"] * np.sqrt(r["w"]) for r in rows]),
        "snr_effective": np.array([r["snr_effective"] for r in rows]),
        "log_boost_x_sqrt_w": np.array([np.log(r["boost"] * np.sqrt(r["w"]))
                                        for r in rows]),
    }
    fits = {}
    for name, x in cands.items():
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() < 4:
            fits[name] = {"r2": None, "note": "not enough finite points"}
            continue
        xx, yy = x[ok], y[ok]
        # a monotone saturating form: acc = a + b * log(x), which is what a
        # resolution-limited decoder gives, plus the plain linear fit
        best = None
        for lab, xt in (("linear", xx), ("log", np.log(np.maximum(xx, 1e-12)))):
            A = np.vstack([np.ones_like(xt), xt]).T
            coef, *_ = np.linalg.lstsq(A, yy, rcond=None)
            pred = A @ coef
            r2 = float(1 - ((yy - pred) ** 2).sum()
                       / max(((yy - yy.mean()) ** 2).sum(), 1e-18))
            if best is None or r2 > best[1]:
                best = (lab, r2, [float(v) for v in coef])
        fits[name] = {"form": best[0], "r2": best[1], "coef": best[2],
                      "n": int(ok.sum())}

    order = sorted((k for k in fits if fits[k].get("r2") is not None),
                   key=lambda k: -fits[k]["r2"])
    win = order[0] if order else None
    detail = {
        "rows": rows, "fits": fits, "ranked": order,
        "best_scalar": win,
        "best_r2": None if win is None else fits[win]["r2"],
        "session12_z3_r2": 0.945,
        "survives": bool(win is not None and fits[win]["r2"] >= 0.90),
        "physical_reading":
            "boost x sqrt(w) is the number of independent level-resolution "
            "units a read carries: the boost scales the fractional level "
            "spread s_b directly, and a window of w bases contributes w "
            "quasi-independent samples of it, so the decoder's discriminating "
            "power grows as sqrt(w). If that is the collapsing scalar, then "
            "buying sensing length and buying level spread are the SAME "
            "purchase and only their product can be specified.",
        "blockade": BLOCKADE_MEAN,
    }
    record("A6", "Q18", None if win is None else float(fits[win]["r2"]), 0.945,
           detail, rows=rows, no_artefact_check=True,
           sd_draw=float(np.mean([r["sd_over_draws"] for r in rows])),
           n_pools=len(POOL_IDS),
           note=f"best collapsing scalar at blockade 0.25: {win} "
                f"(R2 {None if win is None else round(fits[win]['r2'], 3)}, "
                f"{None if win is None else fits[win]['form']} form); "
                + "; ".join(f"{k} {fits[k]['r2']:.3f}" for k in order[:5]),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
BLK_A7 = [0.25, 0.50, 0.95]
FC_MULT_A7 = [1.0, 0.1, 0.01]
RMS_PUBLISHED_PA = 10.0


def a7():
    """THE INVERSION: does the model's SNR order accuracy, and what is the
    white-vs-pink exchange rate?"""
    t0 = time.time()
    n_dr = 6
    jobs, meta = [], {}
    for b in BLK_A7:
        for fm in FC_MULT_A7:
            kw, ww, dg = anchored_pore(WIN["d"], WIN["L"], WIN["C"],
                                       WIN["boost"], w=W_WIN, blockade=b,
                                       check_retired=False)
            kw["f_c"] = float(kw["f_c"]) * fm
            meta[(b, fm)] = (dict(kw), noise_split(kw))
            for dr in range(n_dr):
                for p in POOL_IDS:
                    jobs.append(dict(
                        tag=f"b{b}|fc{fm}|d{dr}|p{p}", cellkey=(b, fm, dr),
                        pool=p, route="none", pore=dict(kw), w_phys=ww,
                        n_reads=N_SWEEP, n_consensus=1, seed=SEED,
                        map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "A7"))
    checkpoint("A7_cells", {str(k): v for k, v in c.items()})

    rows = []
    for b in BLK_A7:
        for fm in FC_MULT_A7:
            keys = [(b, fm, dr) for dr in range(n_dr)]
            m, sd, sem, ct, k, a = _agg(c, keys, n_dr)
            ns = meta[(b, fm)][1]
            rows.append({"blockade": b, "f_c_multiplier": fm,
                         "acc_draw_and_pool_averaged": m,
                         "sd_over_draws": sd, "sem_over_draws": sem,
                         "ctrl": ct, "beats_control_by": m - ct, **ns})

    y = np.array([r["acc_draw_and_pool_averaged"] for r in rows])
    snr = np.array([r["snr_model"] for r in rows])
    wr = np.array([r["white_rel"] for r in rows])
    pr = np.array([r["pink_rel"] for r in rows])

    def _spearman(x, z):
        rx = np.argsort(np.argsort(x)).astype(float)
        rz = np.argsort(np.argsort(z)).astype(float)
        return float(np.corrcoef(rx, rz)[0, 1])

    rho_snr = _spearman(snr, y)
    rho_pink = _spearman(-pr, y)
    rho_tot = _spearman(-np.array([r["total_rel"] for r in rows]), y)

    # accuracy ~ a0 - a1*white_rel - a2*pink_rel. The exchange rate is a2/a1:
    # how many pA of white cost as much accuracy as one pA of pink.
    A = np.vstack([np.ones_like(wr), wr, pr]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = A @ coef
    r2 = float(1 - ((y - pred) ** 2).sum()
               / max(((y - y.mean()) ** 2).sum(), 1e-18))
    exch = (float(coef[2] / coef[1]) if abs(coef[1]) > 1e-12 else None)

    # what the published sub-10 pA RMS implies for the 1/f term at the rig
    rig_kw, _, _ = anchored_pore(1.5, 2.4, WIN["C"], WIN["boost"], w=7)
    rn = noise_split(rig_kw)
    need_pink2 = RMS_PUBLISHED_PA ** 2 - rn["white_pA"] ** 2
    if need_pink2 <= 0:
        fc_needed = 0.0
        implied = ("the white floor alone already exceeds the published "
                   "sub-10 pA figure -- the front end, not the pore, is then "
                   "the binding term")
    else:
        # pink rms scales as sqrt(f_c) at alpha = 1
        ratio = float(np.sqrt(need_pink2) / max(rn["pink_pA"], 1e-12))
        fc_needed = float(min(1.0, ratio ** 2))
        implied = (f"the model's 1/f term at the rig configuration is "
                   f"{rn['pink_pA']:.1f} pA against a published TOTAL below "
                   f"{RMS_PUBLISHED_PA:.0f} pA, so the real device's 1/f is at "
                   f"most {ratio:.2f}x the model's -- i.e. the model's f_c is "
                   f"at least {1/max(fc_needed,1e-9):.1f}x too high, and the "
                   f"model UNDER-PREDICTS the hardware")

    detail = {
        "rows": rows,
        "spearman_snr_vs_acc": rho_snr,
        "spearman_minus_pink_rel_vs_acc": rho_pink,
        "spearman_minus_total_rel_vs_acc": rho_tot,
        "snr_orders_accuracy": bool(rho_snr >= 0.7),
        "fit": {"form": "acc = a0 - a1 white_rel - a2 pink_rel",
                "a0": float(coef[0]), "a1": float(-coef[1]),
                "a2": float(-coef[2]), "r2": r2},
        "exchange_rate_pink_over_white": exch,
        "exchange_reading":
            (None if exch is None else
             f"one unit of PINK relative noise costs {exch:.1f}x the accuracy "
             f"of one unit of WHITE relative noise"),
        "published_rms_implication": {
            "rig_white_pA": rn["white_pA"], "rig_pink_pA": rn["pink_pA"],
            "rig_total_pA": rn["total_pA"],
            "published_rms_pA_max": RMS_PUBLISHED_PA,
            "model_exceeds_published": bool(rn["total_pA"]
                                            > RMS_PUBLISHED_PA),
            "f_c_multiplier_needed": fc_needed,
            "reading": implied,
            "bandwidth_mark": "ASSUMED -- the paper's RMS figure is quoted "
                              "without the bandwidth this comparison needs; "
                              "the model's own 5 Hz - 8 kHz band is used, and "
                              "a narrower measurement band would make the "
                              "model look worse still, not better"},
        "consequences": [
            "MPore.snr() adds the two noise variances and therefore does not "
            "order accuracy; any ranking of configurations by snr() is void",
            "the measured blockade of 0.25 puts the spec in the 1/f-dominated "
            "regime, which is why re-anchoring is expensive",
            "the binding constraint is alpha_H / N_carriers, not signal size, "
            "so the lever is the substrate and the carrier count -- exactly "
            "what the low-noise-platform paper the anchor comes from bought",
        ],
    }
    record("A7", "Q18", rho_snr, 0.7, detail, rows=rows,
           no_artefact_check=True,
           sd_draw=float(np.mean([r["sd_over_draws"] for r in rows])),
           n_pools=len(POOL_IDS),
           note=f"Spearman(model SNR, accuracy) = {rho_snr:+.3f} over the "
                f"{len(rows)}-cell grid -- snr() "
                f"{'orders' if rho_snr >= 0.7 else 'DOES NOT ORDER'} accuracy; "
                f"Spearman(-pink_rel, accuracy) = {rho_pink:+.3f}; exchange "
                f"rate pink:white = "
                f"{'n/a' if exch is None else round(exch, 1)} (fit R2 "
                f"{r2:.3f}); {implied}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="A1", what="the measured blockade anchor + retirements",
             fn=a1, register=register, max_reads=0, est_s=60, gates=["A1"]),
        dict(id="A2", what="THE LIVE CLAIM re-run at measured blockade",
             fn=a2, register=register, max_reads=N_GATE, est_s=1800,
             gates=["A2"]),
        dict(id="A3", what="blockade sweep over the measured envelope",
             fn=a3, register=register, max_reads=N_SWEEP, est_s=3600,
             gates=["A3"]),
        dict(id="A4", what="N ladder at measured blockade: ceiling and N*",
             fn=a4, register=register, max_reads=N_GATE, est_s=10800,
             gates=["A4"]),
        dict(id="A5", what="P(spec works) from 24 draws at measured blockade",
             fn=a5, register=register, max_reads=N_GATE, est_s=7200,
             gates=["A5"]),
        dict(id="A6", what="boost x length collapse at measured blockade",
             fn=a6, register=register, max_reads=N_SWEEP, est_s=5400,
             gates=["A6"]),
        dict(id="A7", what="THE INVERSION: noise colour, not SNR, orders "
                           "accuracy",
             fn=a7, register=register, max_reads=N_SWEEP, est_s=5400,
             gates=["A7"]),
    ]
