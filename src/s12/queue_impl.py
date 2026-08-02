"""Session-12 autonomous queue: Q2 (geometry), Q3 (re-reads), Q4 (LiCl),
Q5 (robustness), Q6 (staged plan), Q7 (opportunistic), plus the
anti-self-deception audits and the fixed breakthrough protocol.

Every function here takes no runtime judgement: gates are pre-registered in
`register_all()` before the driver runs anything, thresholds are module
constants, and each function returns a dict that the driver serialises. Any
fork the code cannot resolve is appended to results/s12/blocked.jsonl and the
driver continues.
"""
from __future__ import annotations

import itertools
import json
import time

import numpy as np

from src.s10.partB import LI_BUILDABLE, SPEC, sp
from src.s11.geom11 import (BASE_RISE_NM, L_eff_double_cone, MEMBRANE_NM,
                            conductance_eff, d_of_z, n_carriers_lumen,
                            n_carriers_sensing, profile_sd, selfcheck as
                            geom_selfcheck, theta_for_L_eff)
from src.s12.coherent import W_DEC_MAX, cells, coherent_pore, run
from src.s12.common12 import (N_POOLS, POOL_IDS, RES12, S12_MARKS, SEED, log,
                              prereg, record, write_json)

N_GATE = 96
N_SWEEP = 48
WIN = dict(d=1.5, L=1.4, C=4.0, boost=3.0)
HEADLINE = 0.9097                 # report11 P1f / session-12 V1
BREAKTHROUGH_DELTA = 0.02
FRESH_SEEDS = [60013, 70241, 80809]

L_SWEEP = [1.0, 1.4, 1.7, 2.0, 2.4, 3.0, 3.4, 4.0, 5.0, 6.0, 8.0, 10.0]
BOOST_GRID = [1.0, 1.5, 2.0, 3.0, 4.0]
L_GRID = [1.0, 1.4, 2.0, 3.0, 4.0]
N_LADDER = [1, 3, 5, 10, 20, 50]
LICL_C = [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 14.0, 20.0]
KCL_C = [0.5, 1.0, 2.0, 4.0, 4.6]

ARCH = {
    "cheap (salt+geometry)": dict(kind="coherent"),
    "session-8 spec": dict(kind="spec", route="none", lockin=None),
    "lock-in only": dict(kind="spec", route="none", lockin=LI_BUILDABLE),
    "ratio only": dict(kind="spec", route="refpore", route_kw={"rho": 0.98},
                       lockin=None),
    "lock-in + ratio": dict(kind="spec", route="refpore",
                            route_kw={"rho": 0.98}, lockin=LI_BUILDABLE),
}
ARCH_COST = {"cheap (salt+geometry)": 20, "session-8 spec": 0,
             "lock-in only": 95, "ratio only": 185, "lock-in + ratio": 280}


# ---------------------------------------------------------------------------
def _arch_job(name, pool, n_reads, n_cons, seed=SEED, mult_frac=1.0):
    a = ARCH[name]
    if a["kind"] == "coherent":
        kw, w_phys, _ = coherent_pore(WIN["d"], WIN["L"], WIN["C"],
                                      WIN["boost"])
        kw["mult_frac"] = mult_frac
        return dict(pool=pool, route="none", pore=dict(kw), w_phys=w_phys,
                    spanning=True, n_reads=n_reads, n_consensus=n_cons,
                    seed=seed)
    return dict(pool=pool, route=a["route"], route_kw=dict(a.get("route_kw",
                                                                {})),
                lockin=a["lockin"], pore=sp(mult_frac=mult_frac), w_phys=4,
                spanning=False, n_reads=n_reads, n_consensus=n_cons,
                seed=seed)


def _interp_cross(xs, ys, target=0.90, descending=True):
    """First crossing of `target`, linear in x. `descending` = y falls with x."""
    for i in range(1, len(xs)):
        y0, y1 = ys[i - 1], ys[i]
        if (descending and y0 >= target > y1) or (
                not descending and y0 < target <= y1):
            return float(xs[i - 1] + (target - y0) / (y1 - y0)
                         * (xs[i] - xs[i - 1]))
    return None


# ===========================================================================
# PRE-REGISTRATION -- all of it, before the driver runs anything
# ===========================================================================
def register_all():
    # ---- Q2 geometry ----
    prereg("H1", ("none", None),
           "The model's 1.4 nm is an EFFECTIVE SENSING LENGTH set by the "
           "constriction profile, not a physical membrane thickness, and w was "
           "derived from it correctly.",
           "code trace: report which quantity L_nm enters in conductance(), "
           "_n_carriers() and w_of_length(), and compute what a 10 nm "
           "CYLINDRICAL pore would imply for w. No gate -- this is a record.",
           S12_MARKS)
    prereg("H2", ("le", 1e-3),
           "An hourglass/double-cone pore through a 10 nm membrane has a "
           "closed-form effective sensing length, defined as the length of a "
           "d_min cylinder carrying the same channel resistance.",
           "metric = max relative error between the closed form "
           "L_eff = H/(1 + H tan(theta)/d_min) and a 200 001-point numerical "
           "integral of (d_min/d(z))^2, over three (d_min, theta) points. "
           "Gate 1e-3. Control = 1e-3. Profile ASSUMED; the integral is exact "
           "given the profile.", S12_MARKS)
    prereg("H3", ("none", None),
           "THE FABRICATION TOLERANCE. Accuracy falls with effective sensing "
           "length once the constriction profile spans the window, and there "
           "is a maximum L_eff at which the spec still clears 0.90.",
           "sweep L_eff over 1.0-10.0 nm at d = 1.5 nm, 4 M KCl, boost 3, "
           "96 reads x 8 pools, w_phys = round(L_eff/0.34) = 3..29, decoder at "
           "w = min(w_phys, 6). DELIVERABLE = the interpolated L_eff at which "
           "the pool-averaged accuracy crosses 0.90, bracketed by the +-1 "
           "sem_pool envelope. Rows beyond w = 6 are decoder-MISMATCHED and "
           "are a LOWER bound; they are flagged and the tolerance is reported "
           "separately for the matched region. Control = the shuffled control "
           "at each point.", S12_MARKS)
    prereg("H4", ("none", None),
           "report10's C4b conclusion -- 'length is close to neutral; "
           "concentration is the real lever' -- is an ARTEFACT of "
           "constriction_profile's fixed 0.9-base width, which makes extra "
           "window positions carry ~0.9% weight each however long the pore is.",
           "re-run C4b's own geometry grid (d in {1.2,1.5,2.0,3.0,4.0} x L in "
           "{0.7,1.0,1.4,1.7,2.0} at 4 M) TWICE: once with the fixed-width "
           "profile (session 10's code path) and once with the spanning "
           "profile. Report the accuracy span across L for each. PREDICTION: "
           "the fixed-width span is < 0.05 (C4b measured 0.025 across w=3..6) "
           "and the spanning span is at least 2x larger. If the spanning span "
           "is NOT larger, the fixed-width width was not the cause and C4b's "
           "conclusion stands -- report that outcome just as loudly.",
           S12_MARKS)
    prereg("H5", ("none", None),
           "The fabrication tolerance (H3) and the s_b boost (G3) are or are "
           "not the same underlying risk.",
           "measure accuracy on the full (L_eff x boost) grid, 5 x 5, 96 reads "
           "x 8 pools. Compute the 0.90 iso-contour and the two-factor "
           "interaction as a fraction of the smaller main effect. RULE, fixed "
           "before running: if |interaction| >= 0.5 x min(|main effect|) the "
           "two are ONE parameter and must be treated as one; if < 0.5 they "
           "are two parameters that both bind independently.", S12_MARKS)
    prereg("H6", ("none", None),
           "Open-pore conductance is or is not a sharp enough bench proxy for "
           "effective sensing length to replace an electron microscope.",
           "compute G(d_min, L_eff, C) over the relevant ranges. Report (i) "
           "G at L_eff = 2 vs 6 nm at fixed d, as a fractional difference, "
           "(ii) the (d, L_eff) locus of constant G, i.e. the degeneracy, and "
           "(iii) whether adding the measured BLOCKADE DEPTH breaks it. "
           "DELIVERABLE = the conductance-measurement precision, in per cent, "
           "needed to separate 2 nm from 6 nm. No gate.", S12_MARKS)
    # ---- Q3 re-reads ----
    prereg("N1", ("none", None),
           "Re-reads are worth a different amount to different architectures, "
           "and report10's EVI comparison -- run at N = 1 -- may therefore be "
           "answering the wrong question.",
           "sweep N in {1,3,5,10,20,50} with session 8's soft consensus across "
           "five architectures (cheap salt+geometry, session-8 spec, lock-in "
           "only, ratio only, lock-in+ratio), 8 pools. 96 reads for N <= 10 "
           "and 32 reads for N in {20,50} -- fixed before running, to keep the "
           "N=50 cells affordable; the read count is on every row. Control = "
           "the shuffled control at each cell.", S12_MARKS)
    prereg("N2", ("none", None),
           "The cheap arm gains at least as much from re-reads as the "
           "combined arm's measured +0.059.",
           "metric = accuracy(N=10) - accuracy(N=1) per architecture, "
           "pool-averaged, with the paired per-pool sd. Report all five. No "
           "gate -- the deliverable is the comparison.", S12_MARKS)
    prereg("N3", ("none", None),
           "report10's A4-vs-A1/A2/A3 EVI comparison, recomputed at the N each "
           "architecture actually wants rather than at N = 1.",
           "for each architecture take its best N from N1, then rank by "
           "accuracy and by accuracy per extra dollar. Report whether the "
           "ranking differs from report10's F3 (A4 salt+membrane dominating "
           "at $20).", S12_MARKS)
    prereg("N4", ("none", None),
           "Each architecture has an accuracy ceiling that no amount of "
           "averaging passes, because part of its error is systematic.",
           "fit acc(N) = ceiling - a * N^(-b) per architecture on the six-point "
           "ladder; report the ceiling, the stochastic share (ceiling - acc(1)) "
           "and the systematic share (1 - ceiling). Report the fit residual so "
           "a bad fit is visible.", S12_MARKS)
    # ---- Q4 LiCl ----
    prereg("K1", ("none", None),
           "LiCl to its real solubility limit (~20 M) does NOT keep buying "
           "accuracy: the carrier gain is cancelled by mobility loss and by "
           "the viscosity roll-off, so the sweep has an interior optimum.",
           "sweep C for LiCl over 0.5-20 M and KCl over 0.5-4.6 M at the "
           "winning geometry, 96 reads x 8 pools. Report net ACCURACY, not "
           "N_c. RULE fixed before running: if the LiCl sweep is monotone "
           "increasing to 20 M with no turning point, that is a MISSING-PHYSICS "
           "BUG and is reported as one, not as a discovery -- the report must "
           "then name the term that is missing.", S12_MARKS)
    prereg("K2", ("none", None),
           "Whether mobility loss cancels the carrier gain, stated as the two "
           "competing quantities rather than as an accuracy alone.",
           "report N_c, conductivity, sigma_delta, s_b, v_bases and accuracy "
           "at each concentration for both salts, so the cancellation is "
           "visible term by term.", S12_MARKS)
    prereg("K3", ("gt_control", 0.0),
           "The joint optimum over (species, concentration, diameter, "
           "effective sensing length) may or may not sit where C5b put it.",
           "grid over salt in {KCl, LiCl} x C (species-appropriate) x d in "
           "{1.2, 1.5, 2.0} x L_eff in {1.0, 1.4, 2.0}, 48 reads x 8 pools to "
           "rank, then the top 4 re-run at 96 reads x 8 pools. metric = best "
           "pool-averaged accuracy among PHYSICAL, unsaturated, "
           "control-beating points. Control = the C5b operating point "
           "(d=1.5, L_eff=1.4, 4 M KCl, boost 3) measured in the same batch. "
           "BREAKTHROUGH GATE: metric >= control + 0.02 triggers the full "
           "protocol.", S12_MARKS)
    prereg("K4", ("none", None),
           "LiCl's translocation brake also serves session 8's dwell-CV "
           "requirement, so one reagent buys SNR and dwell control together.",
           "sweep dwell_cv over 0.4-1.4 at the best LiCl point and at the KCl "
           "winner, 96 reads x 8 pools, and report the accuracy cost of high "
           "CV at each. STATE EXPLICITLY: this model does NOT couple the brake "
           "to the CV -- v_bases and dwell_cv are independent inputs -- so "
           "what is measured is the VALUE of a CV improvement, and whether "
           "LiCl delivers one is UNMEASURED. Do not report it as if it were "
           "measured.", S12_MARKS)
    # ---- Q5 robustness ----
    prereg("S1", ("none", None),
           "One-at-a-time robustness of the winning configuration at +-50%.",
           "for every parameter of the winner (d, L_eff, C, boost, i_open, "
           "blockade, s_b, i_white, f_c, v_bases, dwell_cv, mult_frac, "
           "nc_block_exp), move it to 0.5x and 1.5x its value with everything "
           "else held, 96 reads x 8 pools. metric = the WORST accuracy "
           "anywhere in the sweep. Coherent factors re-derive their "
           "dependents; ledger parameters are set directly.", S12_MARKS)
    prereg("S2", ("none", None),
           "P(spec works) over the whole assumption ledger, with the pool "
           "component included, stated separately for boost x3 and boost x1.5.",
           "Latin hypercube, 1000 draws per boost case over the ledger "
           "(mult_frac, f_c, i_white, blockade, nc_block_exp, dwell_cv, "
           "v_bases, d, L_eff, C), 16 reads per draw with the POOL sampled as "
           "part of the draw so pool variance enters the distribution. Report "
           "P(acc >= t) for t in {0.7, 0.8, 0.9, 0.95} with Wilson intervals, "
           "and the median. 16 reads is a deliberate trade -- it widens each "
           "draw's own noise, so the reported P is a statement about the "
           "ledger AND that noise, and the report must say so.", S12_MARKS)
    prereg("S3", ("none", None),
           "Sobol on the COHERENT parameterisation, with pool as an explicit "
           "factor and a sampled-never-used dummy as the empirical floor.",
           "Saltelli/Jansen, N = 128 over 12 factors (d, L_eff, C, boost, "
           "mult_frac, f_c-offset, i_white, nc_block_exp, dwell_cv, v_bases, "
           "pool, dummy), 16 reads. Report S_1, S_T and bootstrap CIs. A "
           "factor whose S_T CI overlaps the dummy's is NOT distinguishable "
           "from noise.", S12_MARKS)
    prereg("S4", ("none", None),
           "Rank every ASSUMED parameter by variance contribution and name the "
           "cheapest bench measurement for the top three.",
           "take S3's ranking restricted to parameters marked ASSUMED, and "
           "attach the measurement, the minimum BOM subset and the cost. No "
           "gate.", S12_MARKS)
    # ---- audits ----
    prereg("X1", ("none", None),
           "THE FIFTH-FAULT CHECK. Every accuracy number in sessions 6-12 is "
           "produced with ORACLE CALIBRATION: `prepare` regresses the trace on "
           "the simulator's true clean level sequence to get (sigma, scale, "
           "shift), and `prep_stats(oracle=True)` fits the decoder's noise "
           "model to the true residual. That has never been priced at the "
           "current operating point.",
           "re-run the winner, the session-8 spec pore and the best LiCl point "
           "with a BLIND calibrator (detrend + median/MAD, sigma from the "
           "lag-1 MAD, scale from the remainder, floor 0.2 -- all generous to "
           "the blind arm), 96 reads x 8 pools. metric = the accuracy DROP. "
           "Control = the oracle arm on the same pools. No gate: the number is "
           "the finding, whichever way it falls.", S12_MARKS)
    prereg("X2", ("le", 0.05),
           "LEAKAGE AUDIT. No configuration reaches its accuracy through a "
           "path that sees the ground truth: decoding a trace built from a "
           "DIFFERENT sequence than the one scored against must collapse to "
           "chance.",
           "metric = max over audited configurations of (accuracy with "
           "shuffled truth - that configuration's own shuffled control). Gate "
           "0.05. Control = 0.05. Run on every configuration whose measured "
           "accuracy exceeds 0.98, plus the current winner unconditionally.",
           S12_MARKS)
    prereg("X3", ("none", None),
           "UNIFORM-WINNER FLAG. A real mechanism has a regime where it does "
           "nothing. Any factor that helps at EVERY setting of every other "
           "factor is suspicious.",
           "from the G1 factorial and the S1 OAT, flag any factor whose effect "
           "has the same sign in 100% of cells. Report the flagged list; a "
           "flag is a prompt to look, not a verdict.", S12_MARKS)
    prereg("X4", ("none", None),
           "MONOTONE-SWEEP FLAG. A clean monotone win with no countervailing "
           "term is a missing-physics bug until proven otherwise.",
           "test every sweep run this session (L_eff, boost, salt for both "
           "species, N ladder, dwell_cv) for strict monotonicity over its "
           "whole range, and report which are monotone with no interior "
           "turning point.", S12_MARKS)
    # ---- Q6 plan ----
    prereg("P1", ("none", None),
           "One ~$295 rig can or cannot do both CBD fabrication (+-20 V, "
           "sub-nA sensing) and translocation sensing (pA, low-noise TIA).",
           "state the requirement of each job, identify the conflict if any, "
           "and price the delta. EXTERNAL EVIDENCE for the CBD requirement; "
           "prices ASSUMED and carried from session 9's BOM.", S12_MARKS)
    prereg("P2", ("none", None),
           "The staged plan, rebuilt around whichever factor G2 names as "
           "dominant rather than around reagent cost.",
           "stages, each with its cost, its measurement and its decision rule; "
           "the Q2c fabrication tolerance as a pass/fail on the first pore.",
           S12_MARKS)
    prereg("P3", ("none", None),
           "The kill criterion: the single cheapest measurement whose result "
           "should end the project.",
           "state the number, the instrument, the cost and the hours.",
           S12_MARKS)
    # ---- Q7 opportunistic ----
    prereg("O1", ("none", None),
           "Dwell time is an independent information channel at the new "
           "operating point.",
           "measure accuracy against dwell_cv at the winner and report the "
           "slope; a channel that is independent should show accuracy "
           "degrading with CV even when the amplitude channel is unchanged.",
           S12_MARKS)
    prereg("O2", ("none", None),
           "The homopolymer ceiling at the winning configuration.",
           "measure per-base accuracy inside homopolymer runs of length 1-8 at "
           "the winner, 96 reads x 8 pools, against the same at the session-8 "
           "spec pore.", S12_MARKS)
    prereg("O3", ("none", None),
           "The minimum viable BOM that still reaches 0.90.",
           "over the architectures and N ladder measured in N1, find the "
           "cheapest (architecture, N) pair whose pool-averaged accuracy "
           "clears 0.90 with its lower 2-sem bound above 0.90.", S12_MARKS)


# ===========================================================================
# Q2 -- GEOMETRY
# ===========================================================================
def h1():
    t0 = time.time()
    detail = {
        "L_nm_enters": [
            "src/s10/partC.py:89 conductance(d,L,c) -- 4L/(pi d^2) + 1/d, the "
            "resistance of a CYLINDER of length L plus the access term",
            "src/s10/partA.py:146 _n_carriers(d,L,c) -- pi/4 d^2 L + pi/6 d^3",
            "src/s10/partC2.py:47 w_of_length(L) = clip(round(L/0.34), 2, 6)"],
        "reading": "All three use L as the length of the CONDUCTING CHANNEL. "
                   "Under the session-10 reading that is the physical "
                   "membrane thickness, and a 1.4 nm free-standing SiN film is "
                   "not a thing anyone fabricates. Under the session-12 "
                   "reading -- forced by the CBD literature's 10 nm membranes "
                   "-- L is the EFFECTIVE SENSING LENGTH of the constriction, "
                   "and the same three formulas are the right ones evaluated "
                   "at that length. The equations do not change; what changes "
                   "is what has to be true of the fabricated pore.",
        "w_of_1.4nm": int(round(1.4 / BASE_RISE_NM)),
        "w_of_10nm_cylinder": int(round(MEMBRANE_NM / BASE_RISE_NM)),
        "bases_in_a_10nm_cylinder": MEMBRANE_NM / BASE_RISE_NM,
        "membrane_thickness_external": "CBD is done in ~10 nm SiN "
                                       "(Kwok/Tabard-Cossa, PLoS ONE 2014 and "
                                       "follow-ups) -- EXTERNAL EVIDENCE",
        "consequence": "a 10 nm CYLINDRICAL pore holds ~29 bases in the "
                       "sensing volume and has no base resolution at all. The "
                       "spec is buildable only if the constriction confines "
                       "the sensing region to a small fraction of the "
                       "membrane, which is what an hourglass profile does.",
        "w_correct": bool(int(round(1.4 / BASE_RISE_NM)) == 4)}
    record("H1", "Q2", None, None, detail,
           note=f"1.4 nm -> w = {detail['w_of_1.4nm']}; a 10 nm cylinder would "
                f"be w = {detail['w_of_10nm_cylinder']} and unusable. L is "
                f"read as EFFECTIVE SENSING LENGTH from here on.",
           t_wall=time.time() - t0)
    return detail


def h2():
    t0 = time.time()
    ok, o = geom_selfcheck()
    metric = float(max(v for k, v in o.items() if k.startswith("Leff")))
    tab = []
    for d_min in (1.2, 1.5, 2.0, 3.0):
        for th in (0, 5, 10, 15, 20, 25, 30, 35, 45):
            Le = L_eff_double_cone(d_min, th)
            tab.append({"d_min_nm": d_min, "theta_deg": th, "L_eff_nm": Le,
                        "w_phys": int(np.clip(round(Le / BASE_RISE_NM), 2, 64)),
                        "mouth_d_nm": float(d_of_z(MEMBRANE_NM / 2, d_min, th)),
                        "N_c_sensing_4M": n_carriers_sensing(d_min, Le, 4.0),
                        "N_c_lumen_4M": n_carriers_lumen(d_min, th, 4.0)})
    detail = {"selfcheck": o, "selfcheck_ok": ok, "table": tab,
              "closed_form": "L_eff = H / (1 + H tan(theta) / d_min)",
              "definition": "the length of a d_min cylinder carrying the same "
                            "channel resistance as the real profile, i.e. "
                            "int (d_min/d(z))^2 dz over the membrane",
              "profile": "ASSUMED: symmetric double cone through H = 10 nm, "
                         "waist d_min, half-angle theta. TEM tomography of "
                         "solid-state pores shows an hourglass rather than a "
                         "cylinder; the specific angle is not measured here.",
              "N_c_convention": "ASSUMED: Hooge noise taken from the SENSING "
                                "region (d_min x L_eff plus access "
                                "hemispheres), not the whole lumen, because "
                                "that is where the resistance is. The lumen "
                                "count is reported alongside as the "
                                "alternative."}
    record("H2", "Q2", metric, 1e-3, detail, rows=tab, lower_is_better=True,
           no_artefact_check=True,
           note=f"closed form matches the numerical integral to "
                f"{metric:.2e}; theta 45 deg gives L_eff 1.30 nm, 15 deg "
                f"gives 3.59 nm, 5 deg gives 6.32 nm at d_min = 1.5 nm",
           t_wall=time.time() - t0)
    return detail


def h3():
    t0 = time.time()
    jobs = []
    meta = {}
    for L in L_SWEEP:
        kw, w_phys, dg = coherent_pore(WIN["d"], L, WIN["C"], WIN["boost"])
        meta[L] = dg
        for pid in POOL_IDS:
            jobs.append(dict(tag=f"L{L}|p{pid}", cellkey=L, pool=pid,
                             route="none", pore=dict(kw), w_phys=w_phys,
                             spanning=True, n_reads=N_GATE, seed=SEED))
    c = cells(run(jobs, "H3"))
    rows = []
    for L in L_SWEEP:
        v, dg = c[L], meta[L]
        rows.append({"L_eff_nm": L, "w_phys": dg["w_phys"],
                     "w_dec": dg["w_dec"],
                     "decoder_matched": dg["decoder_matched"],
                     "theta_deg_for_this_L_at_d1.5":
                         theta_for_L_eff(L, WIN["d"]),
                     "N_carriers": dg["N_carriers"], "s_b": dg["spread_of_blocked"],
                     "f_c_Hz": dg["f_c_Hz"], "I_open_pA": dg["I_open_pA"],
                     "acc": v["acc"], "sd_pool": v["sd_pool"],
                     "sem_pool": v["sem_pool"], "ctrl": v["ctrl"],
                     "beats_control": v["beats_control"],
                     "physical": v["physical"]})
    xs = [r["L_eff_nm"] for r in rows]
    ys = [r["acc"] for r in rows]
    lo = [r["acc"] - r["sem_pool"] for r in rows]
    hi = [r["acc"] + r["sem_pool"] for r in rows]
    tol = _interp_cross(xs, ys)
    matched = [r for r in rows if r["decoder_matched"]]
    tol_matched = _interp_cross([r["L_eff_nm"] for r in matched],
                                [r["acc"] for r in matched])
    detail = {"rows": rows, "tolerance_L_eff_nm_at_0.90": tol,
              "tolerance_pessimistic_minus1sem": _interp_cross(xs, lo),
              "tolerance_optimistic_plus1sem": _interp_cross(xs, hi),
              "tolerance_within_matched_decoder_region": tol_matched,
              "matched_region_max_L_eff": W_DEC_MAX * BASE_RISE_NM,
              "theta_required_at_d1.5": (None if tol is None
                                         else theta_for_L_eff(tol, WIN["d"])),
              "caveat": "rows with w_phys > 6 decode at w = 6 against a wider "
                        "signal, so they are a LOWER bound on what a trained "
                        "basecaller could reach; the tolerance is therefore "
                        "conservative, which is the right direction for a "
                        "build spec."}
    record("H3", "Q2", tol, 0.0, detail, rows=rows, no_artefact_check=True,
           sd_pool=float(np.mean([r["sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS),
           note=f"FABRICATION TOLERANCE: accuracy crosses 0.90 at L_eff = "
                f"{tol if tol is None else round(tol, 2)} nm "
                f"(+-1 sem: {_interp_cross(xs, lo)} .. {_interp_cross(xs, hi)}); "
                f"that needs a cone half-angle >= "
                f"{None if tol is None else round(theta_for_L_eff(tol, WIN['d']), 1)} "
                f"deg at d_min = 1.5 nm through 10 nm SiN",
           t_wall=time.time() - t0)
    return detail


def h4():
    t0 = time.time()
    ds = [1.2, 1.5, 2.0, 3.0, 4.0]
    Ls = [0.7, 1.0, 1.4, 1.7, 2.0]
    jobs = []
    for d in ds:
        for L in Ls:
            kw, w_phys, _ = coherent_pore(d, L, 4.0, WIN["boost"])
            for span in (True, False):
                for pid in POOL_IDS:
                    j = dict(tag=f"d{d}|L{L}|{span}|p{pid}",
                             cellkey=(d, L, span), pool=pid, route="none",
                             pore=dict(kw), n_reads=N_SWEEP, seed=SEED,
                             spanning=span,
                             w_phys=w_phys if span else kw["w"])
                    jobs.append(j)
    c = cells(run(jobs, "H4"))
    rows = []
    for d in ds:
        for L in Ls:
            for span in (True, False):
                v = c[(d, L, span)]
                rows.append({"d_nm": d, "L_eff_nm": L, "spanning": span,
                             "w": v["w_phys"], "acc": v["acc"],
                             "sem_pool": v["sem_pool"], "ctrl": v["ctrl"]})
    span_of = {}
    for span in (True, False):
        per_d = []
        for d in ds:
            a = [c[(d, L, span)]["acc"] for L in Ls]
            per_d.append(max(a) - min(a))
        span_of[span] = {"mean_span_across_L": float(np.mean(per_d)),
                         "max_span_across_L": float(np.max(per_d)),
                         "per_diameter": dict(zip(map(str, ds),
                                                  map(float, per_d)))}
    ratio = (span_of[True]["mean_span_across_L"]
             / max(span_of[False]["mean_span_across_L"], 1e-9))
    detail = {"rows": rows, "span_fixed_width": span_of[False],
              "span_spanning": span_of[True], "ratio_spanning_over_fixed":
                  float(ratio),
              "c4b_reported_span": 0.025,
              "prediction_held": bool(ratio >= 2.0),
              "verdict": ("C4b's 'length is close to neutral' WAS an artefact "
                          "of the fixed-width constriction profile"
                          if ratio >= 2.0 else
                          "the fixed-width profile was NOT the cause; C4b's "
                          "conclusion stands on this evidence")}
    record("H4", "Q2", ratio, 2.0, detail, rows=rows, no_artefact_check=True,
           n_pools=len(POOL_IDS),
           note=f"accuracy span across L: fixed-width "
                f"{span_of[False]['mean_span_across_L']:.4f}, spanning "
                f"{span_of[True]['mean_span_across_L']:.4f}, ratio "
                f"{ratio:.2f}x -- {detail['verdict']}",
           t_wall=time.time() - t0)
    return detail


def h5():
    t0 = time.time()
    jobs = []
    for L in L_GRID:
        for b in BOOST_GRID:
            kw, w_phys, _ = coherent_pore(WIN["d"], L, WIN["C"], b)
            for pid in POOL_IDS:
                jobs.append(dict(tag=f"L{L}|b{b}|p{pid}", cellkey=(L, b),
                                 pool=pid, route="none", pore=dict(kw),
                                 w_phys=w_phys, spanning=True,
                                 n_reads=N_GATE, seed=SEED))
    c = cells(run(jobs, "H5"))
    grid = [[c[(L, b)]["acc"] for b in BOOST_GRID] for L in L_GRID]
    rows = [{"L_eff_nm": L, **{f"boost{b}": c[(L, b)]["acc"]
                               for b in BOOST_GRID},
             **{f"sem{b}": c[(L, b)]["sem_pool"] for b in BOOST_GRID}}
            for L in L_GRID]
    # iso-0.90 contour: for each boost, the L_eff at which accuracy crosses
    iso = {}
    for j, b in enumerate(BOOST_GRID):
        iso[b] = _interp_cross(L_GRID, [grid[i][j] for i in range(len(L_GRID))])
    lo_L, hi_L = L_GRID[0], L_GRID[-1]
    lo_b, hi_b = BOOST_GRID[0], BOOST_GRID[-1]
    a = c[(hi_L, hi_b)]["acc"]
    bb = c[(lo_L, hi_b)]["acc"]
    cc = c[(hi_L, lo_b)]["acc"]
    dd = c[(lo_L, lo_b)]["acc"]
    inter = 0.5 * ((a - bb) - (cc - dd))
    main_L = float(np.mean([c[(lo_L, b)]["acc"] - c[(hi_L, b)]["acc"]
                            for b in BOOST_GRID]))
    main_b = float(np.mean([c[(L, hi_b)]["acc"] - c[(L, lo_b)]["acc"]
                            for L in L_GRID]))
    smaller = min(abs(main_L), abs(main_b))
    same = bool(abs(inter) >= 0.5 * smaller)
    detail = {"rows": rows, "grid": grid, "L_levels": L_GRID,
              "boost_levels": BOOST_GRID, "iso_0.90_L_eff_by_boost": iso,
              "main_effect_L": main_L, "main_effect_boost": main_b,
              "interaction": float(inter),
              "interaction_over_smaller_main": float(abs(inter)
                                                     / max(smaller, 1e-9)),
              "rule": "one parameter if |interaction| >= 0.5 x smaller main "
                      "effect",
              "same_underlying_risk": same}
    record("H5", "Q2", float(abs(inter) / max(smaller, 1e-9)), 0.5, detail,
           rows=rows, no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"main effect L_eff {main_L:+.4f}, boost {main_b:+.4f}, "
                f"interaction {inter:+.4f} = "
                f"{abs(inter)/max(smaller,1e-9):.2f}x the smaller main effect "
                f"-> same underlying risk: {same}",
           t_wall=time.time() - t0)
    return detail


def h6():
    t0 = time.time()
    C = WIN["C"]
    rows = []
    for d in (1.2, 1.5, 2.0, 2.5, 3.0):
        for L in (1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0):
            G = conductance_eff(d, L, C)
            rows.append({"d_min_nm": d, "L_eff_nm": L, "G_nS": G * 1e9,
                         "I_open_pA_at_200mV": G * 0.2 * 1e12})
    def G(d, L):
        return conductance_eff(d, L, C)
    g2 = G(1.5, 2.0)
    g6 = G(1.5, 6.0)
    frac = abs(g2 - g6) / g2
    # the degeneracy: what d_min reproduces G(1.5, 2.0) at L_eff = 6?
    from scipy.optimize import brentq                       # noqa: F401
    lo, hi = 0.5, 10.0
    f = lambda dd: G(dd, 6.0) - g2                          # noqa: E731
    d_equiv = None
    if f(lo) * f(hi) < 0:
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if f(lo) * f(mid) <= 0:
                hi = mid
            else:
                lo = mid
        d_equiv = 0.5 * (lo + hi)
    # blockade depth as the second observable: it depends on d only
    blk = lambda dd: float(np.clip(min(1.0, (2.2 / dd) ** 2) * 0.5,  # noqa
                                   0.02, 0.95))
    detail = {"rows": rows, "C_molar": C,
              "G_at_d1.5_L2_nS": g2 * 1e9, "G_at_d1.5_L6_nS": g6 * 1e9,
              "fractional_difference_2nm_vs_6nm": float(frac),
              "required_measurement_precision_pct": float(100 * frac / 3.0),
              "precision_rule": "to separate the two at 3 sigma the "
                                "conductance measurement must be good to a "
                                "third of the fractional difference",
              "degeneracy_d_min_giving_same_G_at_L6": d_equiv,
              "degeneracy_blockade_at_d1.5": blk(1.5),
              "degeneracy_blockade_at_d_equiv": (None if d_equiv is None
                                                 else blk(d_equiv)),
              "degeneracy_broken_by_blockade": bool(
                  d_equiv is not None
                  and abs(blk(1.5) - blk(d_equiv)) > 0.05),
              "verdict": None}
    detail["verdict"] = (
        "open-pore conductance ALONE is degenerate: a wider pore with a longer "
        "constriction has the same G. Adding the blocked-level depth, which "
        "depends on d and not on L_eff, breaks it -- so the bench proxy is the "
        "PAIR (open-pore G, blockade depth), not G alone."
        if d_equiv is not None else
        "no (d, L_eff) pair in range reproduces the same conductance, so G is "
        "not degenerate over this range")
    record("H6", "Q2", float(frac), 0.0, detail, rows=rows,
           no_artefact_check=True,
           note=f"G(2 nm)/G(6 nm) differ by {100*frac:.1f}% at d=1.5 nm, so "
                f"~{100*frac/3:.1f}% conductance precision separates them at "
                f"3 sigma; but d_min = {d_equiv if d_equiv is None else round(d_equiv,2)} "
                f"nm at L_eff = 6 nm gives the SAME G, so G alone is "
                f"degenerate and the blockade depth is needed to break it",
           t_wall=time.time() - t0)
    return detail
