"""Q68 -- THE BENCH PROTOCOL FOR THE PATH-INDEPENDENT RIG.

The front end, the cell, the electrodes, the ADC and the CBD voltage path are
common to every surviving path. They are being built NOW, before the path
decision. This block designs what they measure.

  Q68A  noise PSD versus bias voltage on a CBD-fabricated SiN pore. Fit
        S_I(f) ~ V^n. Bias points, record length, bandwidth, fitting method,
        and the n values that mean multiplicative versus additive.
  Q68B  open-pore conductance as a proxy for effective sensing length. The
        precision required to distinguish 2 nm from 6 nm, and -- the part that
        matters -- whether conductance ALONE can do it at all.
  Q68C  blockade histogram on a known template. Settles the blockade fraction
        against the measured 0.25 and s_b against the solid-state bracket
        [0.0141, 0.0266]. The first direct test of the parameter that killed
        the SiN path.
  Q68D  per measurement: CONFIRMS / FALSIFIES / REOPENS SiN DE NOVO.
  Q68E  rank all three by expected value of information.
  Q68F  what else the rig can measure cheaply that the ledger currently assumes.

WHY THIS BLOCK IS WORTH MORE THAN THE SIMULATIONS AROUND IT. Every parameter
these three measurements settle is currently carried as ASSUMED or as
EXTERNAL-EVIDENCE-RANGE-ONLY, and three of them (s_b, mult_frac, L_eff) are on
Q59A's mismatch list. No amount of compute moves a parameter that has never been
observed; two chips and an afternoon move three of them.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s11.geom11 import conductance_eff
from src.s13.common13 import RAW13, log, prereg, record

SS_BRACKET = (0.0141, 0.0266)      # Q49B, bench-measured solid-state s_b
BLOCKADE_MEASURED = 0.25           # Lee 2014
BLOCKADE_SD = 0.045
D_NOM = 1.5                        # nm, the live-spec constriction
C_NOM = 4.0                        # M KCl
V_NOM = 0.200                      # V


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q68A", ("none", None),
           "NOISE TYPE. `mult_frac = 1.0` is carried as ASSUMED on every row in "
           "this project ('swept; the literature argues for 1.0'). It decides "
           "whether noise scales with the current -- in which case a deeper "
           "blockade buys nothing and a bigger open current buys nothing -- or "
           "is additive, in which case both do. It has never been measured on "
           "this rig.",
           "a full protocol: bias points, record length, bandwidth, the fitting "
           "method, and the mapping from the fitted exponent n in S_I(f) ~ V^n "
           "to multiplicative versus additive. State what EACH outcome changes "
           "in the ledger, not just what the expected one changes.",
           {"protocol": "DESIGNED here",
            "n_to_mult_frac": "DERIVED from the noise model already in the "
                              "tree: Hooge flicker gives S_I = alpha_H I^2 / "
                              "(N_c f), and I is linear in V at fixed "
                              "conductance, so pure multiplicative noise is "
                              "n = 2 and pure additive is n = 0"})
    prereg("Q68B", ("none", None),
           "EFFECTIVE SENSING LENGTH. L_eff is on Q59A's MISMATCH list: the "
           "tree carried 1.36 nm CHOSEN beside Lee's 2.4 nm MEASURED for a "
           "whole session. Open-pore conductance is the cheapest observable "
           "that touches it.",
           "the required conductance precision to distinguish L_eff = 2 nm from "
           "6 nm, with the protocol and pass/fail thresholds. PREDICTION, "
           "stated so it can be wrong: the required PRECISION is easy (a few "
           "percent) and the measurement still does not work, because "
           "conductance depends on d and L jointly and the (d, L) locus at "
           "fixed G is exactly the ambiguity being asked about. The item must "
           "report the degeneracy explicitly and name what breaks it.",
           {"conductance_model": "geom11.conductance_eff -- the same access-"
                                 "plus-channel model the tree already uses",
            "degeneracy": "COMPUTED here, not asserted"})
    prereg("Q68C", ("none", None),
           "s_b AND THE BLOCKADE. s_b is the parameter that killed the SiN path "
           "(Q54C/Q54D) and it has never been measured by this project. The "
           "blocked-level histogram measures both it and the blockade fraction "
           "from the same recording.",
           "the protocol, the number of events required, and the pass/fail "
           "thresholds against the measured blockade 0.25 and the solid-state "
           "bracket [0.0141, 0.0266]. It must state how the k-mer spread is "
           "SEPARATED from the event-to-event noise, because a raw histogram "
           "sd over a mixed-sequence template contains both and quoting it as "
           "s_b would overstate the parameter that the whole project turns on.",
           {"event_count": "DERIVED from the sampling distribution of a "
                           "standard deviation",
            "separation": "DESIGNED -- a homopolymer control run against a "
                          "defined mixed template"})
    prereg("Q68D", ("none", None),
           "For each measurement: the result that CONFIRMS the model, the "
           "result that FALSIFIES it, and the result that would REOPEN SiN de "
           "novo. A protocol without a pre-declared falsifier is a data-"
           "collection exercise.",
           "three explicit numeric bands per measurement, written before any "
           "data exist.",
           {"bands": "PRE-DECLARED here"})
    prereg("Q68E", ("none", None),
           "Rank the three by expected value of information: which single "
           "measurement resolves the most variance in P(useful device)?",
           "an explicit factor model of P(useful device) with every prior "
           "stated and marked, and per measurement the probability-weighted "
           "movement in P it produces. The ranking must be reproducible from "
           "the numbers in the table, not asserted.",
           {"priors": "JUDGED, carried from Q57B's factor decomposition where "
                      "one exists; every value stated so a reader can disagree "
                      "with it and redo the ranking"})
    prereg("Q68F", ("none", None),
           "What else can the rig measure cheaply that the ledger currently "
           "ASSUMES?",
           "a list, each with the parameter it settles, its current mark, the "
           "marginal cost given the three measurements above are being made "
           "anyway, and whether it is a by-product of a recording already "
           "being taken. FREE by-products rank above anything needing a new "
           "setup.",
           {"list": "DERIVED from the ASSUMED marks in the session-13 ledger"})


# ---------------------------------------------------------------------------
def q68a():
    """Measurement 1 -- noise PSD versus bias."""
    t0 = time.time()
    bias_points = [0.0, 25.0, 50.0, 75.0, 100.0, 150.0, 200.0, 300.0]
    protocol = {
        "sample": "a CBD-fabricated SiN pore, wetted, in 4 M KCl, pH 8, "
                  "Ag/AgCl electrodes, after the current has been stable for "
                  "10 minutes (drift is the single largest source of a false "
                  "n).",
        "bias_points_mV": bias_points,
        "polarity": "every point run at BOTH polarities, in the order "
                    "0, +25, -25, +50, -50, ... An electrode or a charging "
                    "artefact is antisymmetric in V; pore noise is symmetric. "
                    "Running one polarity is how a drifting electrode becomes "
                    "a fitted exponent.",
        "record_length_s": 60.0,
        "why_60_s": "the PSD is estimated by Welch with 1 s segments and 50% "
                    "overlap, which gives 119 averages and a relative "
                    "uncertainty of about 1/sqrt(119) = 9% per frequency bin. "
                    "That is enough to fit a slope over a decade of bias but "
                    "not enough to argue about a single bin.",
        "bandwidth": {
            "acquisition_Hz": 16000.0,
            "nyquist_Hz": 8000.0,
            "analysis_band_Hz": [1.0, 5000.0],
            "note": "the BOM card is 16 kHz. That is enough for this "
                    "measurement -- the 1/f term lives below 10 kHz -- and it "
                    "is NOT enough for a translocation trace at any speed "
                    "above ~1000 bases/s. The two requirements are different "
                    "and only this one is met by what is already owned."},
        "fit": {
            "step_1": "Welch PSD per bias point: 1 s Hann segments, 50% "
                      "overlap, no detrending beyond the segment mean.",
            "step_2": "in each PSD fit S_I(f) = A/f^beta + B over "
                      "[1, 5000] Hz by weighted least squares in log-log, "
                      "weights 1/sigma^2 from the Welch averaging. A is the "
                      "1/f amplitude, B the white floor.",
            "step_3": "regress ln A against ln V over the bias points with "
                      "V > 0. The slope is n. Fit the two polarities "
                      "separately and require them to agree within their "
                      "joint uncertainty before quoting either.",
            "step_4": "report B against the amplifier's datasheet floor. B "
                      "must NOT scale with V; if it does, the measurement is "
                      "contaminated and n is meaningless."},
        "n_events_or_records": f"{len(bias_points) * 2} records of 60 s = "
                               f"{len(bias_points) * 2 * 60 / 60:.0f} minutes "
                               f"of acquisition, plus settling time.",
        "cost_usd": 0.0,
        "why_free": "one chip that is being made anyway and an evening.",
    }
    outcomes = [
        {"n_range": "n = 2.0 +- 0.2",
         "means": "PURE MULTIPLICATIVE. The 1/f amplitude scales with I^2, "
                  "which is Hooge flicker on the DC current: "
                  "S_I = alpha_H I^2 / (N_c f).",
         "mult_frac_implied": 1.0,
         "what_it_changes": "nothing -- it CONFIRMS the ledger's ASSUMED value "
                            "and converts it to MEASURED. That is worth having "
                            "and it is the least informative outcome, because "
                            "it is the one the model already assumes.",
         "consequence_for_the_device": "a deeper blockade and a larger open "
                                       "current both buy nothing, because the "
                                       "noise follows the current. Only s_b "
                                       "and the band help. This is why the "
                                       "project's whole accuracy story turns "
                                       "on s_b."},
        {"n_range": "n = 0.0 +- 0.2",
         "means": "PURE ADDITIVE. The 1/f term is in the amplifier, the "
                  "dielectric or the substrate, not in the pore current.",
         "mult_frac_implied": 0.0,
         "what_it_changes": "a great deal. Noise no longer follows the signal, "
                            "so raising the open current raises the SNR "
                            "one-for-one, a deeper blockade helps, a higher "
                            "salt helps, and the amplifier ladder becomes the "
                            "cheapest lever in the project rather than the "
                            "third one. Every accuracy curve in this session "
                            "would need re-measuring at mult_frac = 0.",
         "consequence_for_the_device": "the $2500 front end may become "
                                       "unnecessary and a $0 change (more "
                                       "salt, more bias) may substitute."},
        {"n_range": "0.2 < n < 1.8",
         "means": "MIXED. Fit the mixture directly: A(V) = a_mult V^2 + "
                  "a_add, and report the fitted multiplicative share at the "
                  "operating bias as the measured mult_frac.",
         "mult_frac_implied": "the fitted share, between 0 and 1",
         "what_it_changes": "the sweep over mult_frac that this session already "
                            "ran becomes a point estimate. Q27's OAT and the "
                            "2000-draw hypercube both carry mult_frac as a "
                            "swept axis; measuring it collapses one dimension "
                            "of that hypercube.",
         "consequence_for_the_device": "proportional. The amplifier's value "
                                       "scales with the additive share."},
        {"n_range": "n > 2.2 or n < -0.2",
         "means": "NEITHER. Something is wrong with the measurement, most "
                  "likely electrode polarisation, pore growth under bias, or a "
                  "dielectric charging transient.",
         "mult_frac_implied": None,
         "what_it_changes": "nothing about the model. It says the rig is not "
                            "yet trustworthy, which is itself the most "
                            "valuable thing to learn on day one.",
         "consequence_for_the_device": "stop and fix the rig before any other "
                                       "measurement is believed. In "
                                       "particular, n > 2 with a rising DC "
                                       "current between records is pore "
                                       "growth, and pore growth invalidates "
                                       "Q68B and Q68C taken the same day."},
    ]
    detail = {
        "measurement": "noise PSD versus bias voltage on a CBD-fabricated SiN "
                       "pore",
        "settles": "mult_frac (noise TYPE), currently ASSUMED = 1.0 everywhere "
                   "in the tree; and alpha_H/N_c, currently EXTERNAL EVIDENCE "
                   "(Smeets PNAS 2008, 1.1e-4) never checked on this hardware",
        "protocol": protocol,
        "outcomes": outcomes,
        "the_control_that_makes_it_a_measurement": (
            "the same protocol on a SEALED chip (no pore) at every bias point. "
            "That record is the amplifier plus the cell plus the electrodes "
            "with no pore in the path, so it is the additive floor by "
            "construction. Subtracting it is what turns a PSD into a pore "
            "measurement. Without it, an amplifier whose own 1/f rises with "
            "bias would be reported as a multiplicative pore."),
        "what_this_does_not_settle": (
            "s_b, the blockade, the sensing length, or the translocation "
            "speed. It settles the noise TYPE only, and the noise type is a "
            "multiplier on everything else rather than a term in it."),
        "marks": {"protocol": "DESIGNED", "thresholds": "PRE-DECLARED",
                  "n_to_mult_frac": "DERIVED from the tree's own noise model"},
    }
    detail["reading"] = (
        "M1 noise PSD vs bias: 8 bias points x 2 polarities x 60 s at 16 kHz, "
        "Welch 1 s / 50% overlap, fit S_I = A/f^beta + B per point then ln A "
        "against ln V. n = 2 means MULTIPLICATIVE (mult_frac 1.0, confirms the "
        "ledger); n = 0 means ADDITIVE (mult_frac 0, and every accuracy curve "
        "in the session needs re-measuring, with the amplifier becoming the "
        "cheapest lever); 0.2-1.8 means a mixture and is fitted directly. A "
        "sealed-chip record at every bias is the control that makes it a pore "
        "measurement rather than an amplifier measurement. Cost $0.")
    record("Q68A", "Q68", None, None, detail, rows=outcomes,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _d_matching_G(G_target, L_nm, lo=0.3, hi=20.0):
    """The diameter that reproduces G_target at a given L. Bisection, no scipy."""
    f = lambda d: conductance_eff(d, L_nm, C_NOM) - G_target   # noqa: E731
    a, b = lo, hi
    if f(a) * f(b) > 0:
        return None
    for _ in range(200):
        m = 0.5 * (a + b)
        if f(a) * f(m) <= 0:
            b = m
        else:
            a = m
    return float(0.5 * (a + b))


def q68b():
    """Measurement 2 -- open-pore conductance as a proxy for L_eff."""
    t0 = time.time()
    rows = []
    for L in (1.0, 2.0, 2.4, 4.0, 6.0, 10.0):
        G = conductance_eff(D_NOM, L, C_NOM)
        rows.append({"L_eff_nm": L, "G_nS": G * 1e9,
                     "I_at_200mV_pA": G * V_NOM * 1e12,
                     "w_implied": int(round(L / 0.34))})
    g2 = conductance_eff(D_NOM, 2.0, C_NOM)
    g6 = conductance_eff(D_NOM, 6.0, C_NOM)
    ratio = float(g2 / g6)

    # the degeneracy: the (d, L) locus at FIXED conductance
    locus = []
    for L in (2.0, 2.4, 4.0, 6.0, 10.0):
        d = _d_matching_G(g2, L)
        if d is None:
            continue
        area_blk = float(min(1.0, (1.3 / d) ** 2) * 0.5)
        locus.append({"L_eff_nm": L, "d_nm_giving_the_same_G": d,
                      "area_ratio_blockade_proxy": area_blk,
                      "distinguishable_by_blockade": True})

    # precision arithmetic, if d were known independently
    i_open_pA = g2 * V_NOM * 1e12
    rms_pA = 10.0                       # Lee's quartz-substrate figure
    rel_prec_single_1s = float(rms_pA / i_open_pA)
    detail = {
        "measurement": "open-pore conductance G = I/V at a known bias, on a "
                       "wetted pore in 4 M KCl",
        "settles": "L_eff -- but only JOINTLY with d, which is the whole "
                   "difficulty and is reported below rather than hidden",
        "model": "geom11.conductance_eff: G = sigma / (4 L / (pi d^2) + 1/d), "
                 "the access-plus-channel form already used everywhere in this "
                 "tree",
        "rows": rows,
        "REQUIRED_PRECISION_IF_d_IS_KNOWN": {
            "G_at_L2_nS": g2 * 1e9, "G_at_L6_nS": g6 * 1e9,
            "ratio_G2_over_G6": ratio,
            "separation_pct": float(100.0 * (ratio - 1.0)),
            "precision_needed_for_a_5_sigma_call_pct": float(
                100.0 * (ratio - 1.0) / 10.0),
            "achievable_precision_pct": 100.0 * rel_prec_single_1s,
            "verdict": ("TRIVIALLY ACHIEVABLE. At d = 1.5 nm the two lengths "
                        f"differ by {100 * (ratio - 1):.0f}% in conductance, "
                        f"and a 1 s average at 200 mV with a 10 pA rms front "
                        f"end resolves G to {100 * rel_prec_single_1s:.2f}%. "
                        "The precision is not the problem."),
        },
        "THE_DEGENERACY_THAT_IS_THE_REAL_ANSWER": {
            "locus_at_fixed_G": locus,
            "statement": (
                f"conductance alone CANNOT distinguish 2 nm from 6 nm. A pore "
                f"at (d = 1.5 nm, L = 2 nm) and one at "
                f"(d = {locus[-2]['d_nm_giving_the_same_G']:.2f} nm, L = 6 nm) "
                f"have the SAME conductance to the last digit. Since neither d "
                f"nor L is known after a CBD ramp, a single conductance number "
                f"is one equation in two unknowns and the item that treats it "
                f"as a sensing-length measurement is making the same class of "
                f"error this project has already made twice."),
            "what_breaks_it": [
                {"handle": "the BLOCKADE FRACTION from the same recording",
                 "how": "the blocked-level depth is set by how much of the "
                        "constriction the polymer occupies, i.e. by d, not by "
                        "L. Along the fixed-G locus the area-ratio blockade "
                        "proxy runs from "
                        f"{locus[0]['area_ratio_blockade_proxy']:.3f} at "
                        f"L = 2 nm to "
                        f"{locus[-2]['area_ratio_blockade_proxy']:.3f} at "
                        f"L = 6 nm -- a factor of "
                        f"{locus[0]['area_ratio_blockade_proxy'] / max(locus[-2]['area_ratio_blockade_proxy'], 1e-9):.1f}. "
                        "Conductance plus blockade is two equations in two "
                        "unknowns and it closes.",
                 "cost": "$0 -- it is Q68C, taken from the same trace",
                 "mark": "DERIVED"},
                {"handle": "conductance versus salt concentration",
                 "how": "at low C the pore conductance saturates on surface "
                        "charge rather than bulk conductivity, and the "
                        "saturation level scales with the pore SURFACE, i.e. "
                        "with d L, while the high-C limit scales as above. Two "
                        "regimes, two combinations of d and L.",
                 "cost": "$0 -- a dilution series with salt already bought; "
                         "one evening",
                 "mark": "ASSUMED mechanism, standard in the literature, NOT "
                         "re-read in this run"},
                {"handle": "TEM imaging of the pore",
                 "how": "measures d directly",
                 "cost": "a lab. NOT AVAILABLE.",
                 "mark": "EXTERNAL EVIDENCE that it works; out of scope"},
            ],
        },
        "PASS_FAIL": [
            {"threshold": "G within 10% of the value predicted for the CBD "
                          "target d at L = 2.4 nm (Lee's MEASURED effective "
                          "length for a 5 nm membrane)",
             "verdict": "PASS -- the tree's geometry is right and L_eff 2.4 nm "
                        "is confirmed as the anchor"},
            {"threshold": "G more than 2x the L = 2.4 nm prediction",
             "verdict": "the pore is bigger than intended, or shorter. Re-run "
                        "with the blockade to separate them. A pore much "
                        "bigger than 2 nm reads nothing at single-base "
                        "resolution regardless."},
            {"threshold": "G less than half the prediction, or drifting "
                          "upward between records",
             "verdict": "FAIL -- incomplete wetting (low, stable) or pore "
                        "growth (rising). Both invalidate every other "
                        "measurement taken the same day."},
            {"threshold": "G not linear in V over 25-200 mV",
             "verdict": "FAIL -- rectification means surface charge dominates "
                        "and the ohmic model this whole tree uses does not "
                        "apply at this geometry."},
        ],
        "cost_usd": 0.0,
        "marks": {"conductance_model": "the tree's own (geom11)",
                  "degeneracy": "COMPUTED here",
                  "10_pA_rms": "EXTERNAL EVIDENCE (Lee 2014, quartz substrate)"},
    }
    detail["reading"] = (
        f"M2 open-pore conductance: the required PRECISION is trivial -- "
        f"L = 2 nm and L = 6 nm differ by {100 * (ratio - 1):.0f}% in G "
        f"({g2 * 1e9:.1f} vs {g6 * 1e9:.1f} nS) and a 1 s average at 200 mV "
        f"resolves G to {100 * rel_prec_single_1s:.2f}%. But conductance ALONE "
        f"CANNOT do it: (d 1.5 nm, L 2 nm) and "
        f"(d {locus[-2]['d_nm_giving_the_same_G']:.2f} nm, L 6 nm) have the "
        f"same G exactly. The degeneracy is broken for $0 by the blockade "
        f"fraction from the same trace (Q68C), which depends on d and not on "
        f"L. Pass/fail: G within 10% of the L = 2.4 nm prediction PASSES; "
        f"rising G between records is pore growth and invalidates everything "
        f"measured that day.")
    record("Q68B", "Q68", ratio, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q68c():
    """Measurement 3 -- the blockade histogram on a known template."""
    t0 = time.time()
    lo, hi = SS_BRACKET
    ln_ratio = float(np.log(hi / lo))
    ev = []
    for N in (20, 50, 100, 200, 500, 1000):
        rel = float(1.0 / np.sqrt(2.0 * (N - 1)))
        ev.append({"n_events": N,
                   "relative_sd_of_an_sd_estimate": rel,
                   "sigma_separating_the_bracket_endpoints":
                       float(ln_ratio / rel),
                   "sem_on_the_blockade_mean":
                       float(BLOCKADE_SD / np.sqrt(N)),
                   "sigma_separating_0.25_from_0.50":
                       float(0.25 / (BLOCKADE_SD / np.sqrt(N)))})
    n_needed = next((r["n_events"] for r in ev
                     if r["sigma_separating_the_bracket_endpoints"] >= 5.0),
                    None)
    detail = {
        "measurement": "blocked-level histogram on a KNOWN template through a "
                       "CBD-fabricated SiN pore",
        "settles": ["the blockade fraction dI_B/I_0, against Lee's MEASURED "
                    "0.25 +- 0.045 -- and against the 0.50 and 0.95 "
                    "conventions this tree RETIRED",
                    "s_b, against the bench-measured solid-state bracket "
                    f"[{lo}, {hi}] (Q49B). This is the FIRST DIRECT TEST of "
                    "the parameter that killed the SiN path."],
        "protocol": {
            "templates": [
                {"template": "poly-dA 40-mer (or the longest homopolymer "
                             "obtainable)",
                 "purpose": "the CONTROL. One k-mer, so the spread of its "
                            "blocked levels is the event-to-event term ALONE: "
                            "capture geometry, conformation, drift and "
                            "amplifier noise, with no k-mer contribution.",
                 "why_it_is_first": "without it the mixed-template sd is an "
                                    "upper bound on s_b and quoting it as s_b "
                                    "would overstate the one parameter the "
                                    "whole project turns on -- in the "
                                    "favourable direction."},
                {"template": "a defined mixed 40-mer of known sequence, "
                             "synthesised (a standard oligo order)",
                 "purpose": "the MEASUREMENT. Its blocked-level spread carries "
                            "the k-mer term AND the event-to-event term."},
            ],
            "separation": {
                "form": "s_b^2 = (sd_mixed^2 - sd_homopolymer^2) / "
                        "mean_blocked_level^2",
                "note": "a difference of variances. If sd_mixed is not "
                        "materially above sd_homopolymer the difference is "
                        "consistent with zero and the correct report is an "
                        "UPPER BOUND on s_b, not a value. That outcome is "
                        "explicitly allowed for and is not a failed "
                        "measurement.",
                "mark": "DERIVED, assuming the two terms add in quadrature -- "
                        "which holds if the k-mer identity is independent of "
                        "the capture conformation. Stated because it is the "
                        "assumption the separation rests on."},
            "conditions": "4 M KCl, 200 mV, pH 8, the same pore and the same "
                          "session as Q68A and Q68B, with the open-pore level "
                          "re-measured immediately before and after each "
                          "template so the blockade is referenced to the open "
                          "current IN THE SAME TRACE (this is Lee's own "
                          "observable and Q19 reproduced it that way).",
            "event_selection": "single-file events only: pre-declare the dwell "
                               "and depth acceptance windows from the "
                               "homopolymer run BEFORE looking at the mixed "
                               "run. Selecting events after seeing the mixed "
                               "histogram is how a spread becomes whatever the "
                               "operator needs.",
            "events_needed": ev,
            "n_events_for_a_5_sigma_call_on_the_bracket": n_needed,
            "acquisition": "16 kHz is enough HERE -- the observable is the "
                           "mean blocked level of an event, not a per-base "
                           "level -- and this is the reason this measurement "
                           "is possible on the existing BOM while de-novo "
                           "sequencing is not.",
            "cost_usd": 120.0,
            "cost_note": "two synthesised oligos (~$100) plus salt. The chip "
                         "and the rig are already counted.",
        },
        "PASS_FAIL": {
            "blockade": {
                "confirms": "0.15 <= dI_B/I_0 <= 0.40, i.e. inside Lee's "
                            "measured envelope. The tree's anchor stands.",
                "falsifies": "outside [0.15, 0.40]. Every accuracy number in "
                             "session 13 is anchored at 0.25 and moves.",
                "note": f"with N = 100 events the sem on the mean blockade is "
                        f"{BLOCKADE_SD / np.sqrt(100):.4f}, so 0.25 and 0.50 "
                        f"are separated by "
                        f"{0.25 / (BLOCKADE_SD / np.sqrt(100)):.0f} sigma. "
                        f"This is not a close call at any realistic N."},
            "s_b": {
                "confirms": f"s_b in [{lo}, {hi}]. The solid-state bracket is "
                            f"real and the SiN de-novo kill (Q54C) stands.",
                "falsifies_low": f"s_b < {lo}. Worse than the worst published "
                                 f"endpoint; the kill is stronger, and Path C "
                                 f"loses its coarse rungs too.",
                "REOPENS_SiN_DE_NOVO": (
                    "s_b >= 0.10 on a pore this project fabricated. That is "
                    "3.8x the highest bench-measured solid-state endpoint and "
                    "inside the protein bracket. It would overturn Q54C, "
                    "Q54D, Q49C and the whole solid-state kill in one "
                    "afternoon, and it is the ONLY result on this list that "
                    "can."),
                "the_awkward_middle": f"{hi} < s_b < 0.10 is the outcome with "
                                      f"no pre-declared action, and it is "
                                      f"named here so that it cannot be "
                                      f"resolved after the fact: report it as "
                                      f"an interval, do not re-run the "
                                      f"session, and take the decision on the "
                                      f"lower endpoint.",
            },
        },
        "why_this_is_the_first_direct_test": (
            "s_b has been derived, bracketed, stratified, inverted from a "
            "published SNR and swept over five decades in this project. It has "
            "never been observed. Every one of those operations produced a "
            "number from someone else's measurement of someone else's pore; "
            "this one produces a number from the pore that will be used."),
        "marks": {"event_counts": "DERIVED from the sampling distribution of "
                                  "an sd, rel sd = 1/sqrt(2(N-1))",
                  "blockade_envelope": "MEASURED (Lee 2014)",
                  "bracket": "EXTERNAL EVIDENCE, bench-measured (Q49B)",
                  "oligo_cost": "ASSUMED, order-of-magnitude, NEEDS "
                                "VERIFICATION"},
    }
    detail["reading"] = (
        f"M3 blocked-level histogram: a poly-dA control FIRST (event-to-event "
        f"term alone) then a defined mixed 40-mer, with "
        f"s_b^2 = (sd_mixed^2 - sd_homopolymer^2)/mean^2. "
        f"N = {n_needed} single-file events separates the bracket endpoints "
        f"[{lo}, {hi}] at 5 sigma; N = 100 gives "
        f"{ln_ratio / (1 / np.sqrt(2 * 99)):.1f} sigma and pins the blockade "
        f"to +-{BLOCKADE_SD / np.sqrt(100):.3f}. CONFIRMS at s_b in the "
        f"bracket; REOPENS SiN de novo at s_b >= 0.10, which is the only "
        f"result on the whole bench list that can overturn the kill. $120, "
        f"one afternoon, on hardware already priced.")
    record("Q68C", "Q68", None, None, detail, rows=ev,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q68d():
    """CONFIRMS / FALSIFIES / REOPENS, per measurement."""
    t0 = time.time()
    rows = [
        {"measurement": "M1 -- noise PSD vs bias",
         "CONFIRMS_the_model": "n = 2.0 +- 0.2. mult_frac = 1.0 as assumed "
                               "everywhere in the tree; the noise follows the "
                               "current and only s_b and the band help.",
         "FALSIFIES_the_model": "n = 0.0 +- 0.2, or a white floor B that "
                                "scales with V. Either says the tree's noise "
                                "model is the wrong shape, and every accuracy "
                                "curve in session 13 must be re-measured at "
                                "the fitted mult_frac.",
         "REOPENS_SiN_de_novo": "n near 0 AND the additive floor low enough "
                                "that raising the open current lifts the SNR "
                                "one-for-one. Then salt, bias and blockade "
                                "become live levers that the multiplicative "
                                "model had frozen -- a WEAK reopening, because "
                                "it improves the SNR without improving s_b, "
                                "and Q54D showed depth cannot substitute for "
                                "contrast.",
         "reopening_strength": "WEAK"},
        {"measurement": "M2 -- open-pore conductance",
         "CONFIRMS_the_model": "G within 10% of the prediction at L_eff = "
                               "2.4 nm for the CBD target d, and linear in V "
                               "over 25-200 mV.",
         "FALSIFIES_the_model": "G non-linear in V (surface charge dominates "
                                "and the ohmic model does not apply at this "
                                "geometry), or G drifting upward between "
                                "records (pore growth, which also invalidates "
                                "M1 and M3 taken the same day).",
         "REOPENS_SiN_de_novo": "nothing it can return reopens it. A shorter "
                                "L_eff than assumed raises w-degeneracy "
                                "relief, and Q67B's grid showed a NARROWER "
                                "head is worse, not better, at fixed s_b. This "
                                "measurement can only close doors.",
         "reopening_strength": "NONE"},
        {"measurement": "M3 -- blocked-level histogram",
         "CONFIRMS_the_model": "blockade in [0.15, 0.40] AND s_b in "
                               f"[{SS_BRACKET[0]}, {SS_BRACKET[1]}]. The "
                               "anchor and the bracket both stand and the SiN "
                               "de-novo kill is confirmed by direct "
                               "observation rather than by inheritance.",
         "FALSIFIES_the_model": "blockade outside [0.15, 0.40]. The whole "
                                "session is anchored at 0.25 and every number "
                                "moves with it.",
         "REOPENS_SiN_de_novo": "s_b >= 0.10 on a pore this project made. "
                                "3.8x the highest bench-measured solid-state "
                                "endpoint, inside the protein bracket, and it "
                                "overturns Q49C, Q54C, Q54D and the kill in "
                                "one afternoon. THE ONLY RESULT ON THIS LIST "
                                "THAT CAN.",
         "reopening_strength": "DECISIVE"},
    ]
    detail = {
        "rows": rows,
        "the_asymmetry_worth_noticing": (
            "M2 can only close doors and M1 can only reopen a weak one. M3 is "
            "the only measurement of the three whose favourable outcome "
            "overturns the project's central negative result. That is not a "
            "coincidence: s_b is the axis the kill was computed on, and a "
            "measurement can only reopen a decision on the axis that decided "
            "it."),
        "what_is_NOT_on_this_list_and_should_be": (
            "the DWELL-TIME HISTOGRAM. Q58B ranked it FIRST of five and it is "
            "absent from the three measurements this brief specifies. It is a "
            "FREE by-product of M3's recording -- the same events, a different "
            "column -- and it settles the translocation speed, which spans "
            "five decades of published values and is W2, the wall whose "
            "uncertainty is largest. It is carried into Q68E's ranking and "
            "into Q68F."),
        "marks": {"bands": "PRE-DECLARED, before any data exist"},
    }
    detail["reading"] = (
        "M1 confirms at n = 2 and falsifies at n = 0; its reopening of SiN is "
        "WEAK (more SNR, no more contrast, and Q54D showed depth does not "
        "substitute for contrast). M2 confirms at G within 10% of the L = "
        "2.4 nm prediction and can only CLOSE doors -- a narrower head is "
        "worse at fixed s_b, per Q67B. M3 confirms at blockade in [0.15, 0.40] "
        "and s_b in the bracket, and REOPENS SiN DE NOVO DECISIVELY at "
        "s_b >= 0.10. It is the only one of the three that can. The dwell "
        "histogram, ranked first by Q58B, is absent from the brief's three and "
        "is free from M3's own recording.")
    record("Q68D", "Q68", None, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# The explicit factor model. Every prior is stated so the ranking can be redone
# by anyone who disagrees with one of them.
FACTORS = [
    {"key": "s_b", "p": 0.20,
     "what": "s_b on a pore this project fabricates is high enough for the "
             "device to do a task worth doing at base resolution",
     "prior_mark": "JUDGED. Q49B's bench bracket says no; Q60D's MD inversion "
                   "says yes; the bench bracket is the stronger evidence, so "
                   "the prior is low but not negligible.",
     "settled_by": "M3"},
    {"key": "speed", "p": 0.30,
     "what": "the unbraked transit is slow enough, or brakeable enough, to "
             "give a readable trace on a 16 kHz card",
     "prior_mark": "JUDGED, carried from Q57B's 0.30 on the same factor.",
     "settled_by": "M4 (dwell histogram, free with M3)"},
    {"key": "noise_type", "p": 0.75,
     "what": "the noise model is the right shape, so the accuracy curves mean "
             "what they say",
     "prior_mark": "JUDGED. mult_frac = 1.0 is the literature's position and "
                   "the tree's assumption; the prior is high.",
     "settled_by": "M1"},
    {"key": "geometry", "p": 0.80,
     "what": "the pore geometry is close enough to the modelled one that the "
             "curves apply to the chip in hand",
     "prior_mark": "JUDGED. CBD size control is the project's own enabler and "
                   "Y4 already priced the lottery.",
     "settled_by": "M2"},
    {"key": "fabrication", "p": 0.65,
     "what": "CBD yields a usable pore in a reasonable number of attempts",
     "prior_mark": "JUDGED, carried from Q57B's 0.65.",
     "settled_by": "none of these -- it is settled by trying"},
]


def _p_useful(overrides=None):
    o = overrides or {}
    p = 1.0
    for f in FACTORS:
        p *= float(o.get(f["key"], f["p"]))
    return float(p)


def q68e():
    """EVI ranking."""
    t0 = time.time()
    base = _p_useful()
    rows = []
    for m, key in (("M3 -- blocked-level histogram (s_b + blockade)", "s_b"),
                   ("M4 -- dwell histogram (FREE with M3)", "speed"),
                   ("M1 -- noise PSD vs bias (mult_frac)", "noise_type"),
                   ("M2 -- open-pore conductance (geometry)", "geometry")):
        f = next(x for x in FACTORS if x["key"] == key)
        p = float(f["p"])
        p_if_yes = _p_useful({key: 1.0})
        p_if_no = _p_useful({key: 0.0})
        # expected absolute movement in P(useful) once the factor is resolved
        evi = float(p * abs(p_if_yes - base) + (1 - p) * abs(p_if_no - base))
        # variance in P attributable to this factor, treating it as Bernoulli
        var = float(p * (1 - p) * (p_if_yes - p_if_no) ** 2)
        rows.append({"measurement": m, "factor": key, "prior_p": p,
                     "P_useful_prior": base,
                     "P_useful_if_favourable": p_if_yes,
                     "P_useful_if_unfavourable": p_if_no,
                     "EVI_expected_movement_in_P": evi,
                     "variance_in_P_resolved": var,
                     "cost_usd": {"s_b": 120.0, "speed": 0.0,
                                  "noise_type": 0.0, "geometry": 0.0}[key],
                     "EVI_per_dollar": (evi / 120.0 if key == "s_b"
                                        else float("inf"))})
    rows.sort(key=lambda r: -r["variance_in_P_resolved"])
    for i, r in enumerate(rows, 1):
        r["rank"] = i
    top = rows[0]
    detail = {
        "factor_model": FACTORS,
        "P_useful_device_prior": base,
        "form": "P(useful) = product of the factor probabilities, treated as "
                "independent. Independence is ASSUMED and is the model's main "
                "weakness: s_b and geometry are physically coupled through the "
                "pore diameter. The coupling would RAISE M2's rank slightly "
                "and cannot change the top of the list, because M3's factor "
                "has both the lowest prior and the largest lever.",
        "rows": rows,
        "THE_ANSWER": top["measurement"],
        "why": (
            f"{top['factor']} has the lowest prior ({top['prior_p']:.2f}) of "
            f"any factor a measurement on this list can settle, and the lowest "
            f"prior on a multiplicative factor is where the variance lives: "
            f"resolving it moves P(useful device) from {base:.4f} to "
            f"{top['P_useful_if_favourable']:.4f} or to "
            f"{top['P_useful_if_unfavourable']:.4f}. No other single "
            f"measurement spans that range."),
        "why_every_unfavourable_branch_is_0.000": (
            "the factors are NECESSARY, not contributory: the product form "
            "means any one of them coming back false takes P(useful device) to "
            "zero. That is deliberate and it is what makes the ranking legible "
            "-- with all unfavourable branches equal, the ordering is set "
            "entirely by p(1-p) times the favourable branch, i.e. by which "
            "factor is BOTH most doubtful and most load-bearing. It also means "
            "every one of these measurements can end the project, which is the "
            "correct shape for a project at this stage."),
        "the_ranking_rule": (
            "a measurement ranks by the variance in P(useful device) it "
            "resolves, not by the precision of the parameter it settles. That "
            "is why the conductance measurement -- which is the most precise "
            "of the three by an order of magnitude -- ranks last: it settles a "
            "factor whose prior is already 0.80 and whose unfavourable outcome "
            "the device could survive."),
        "the_free_one": (
            "M4, the dwell histogram, costs $0 and is a different column of "
            "M3's own recording. It ranks second on variance resolved and "
            "FIRST on EVI per dollar, and Q58B independently ranked it first "
            "of five. Anyone taking M3 and not extracting M4 from the same "
            "trace is discarding the second-most-valuable measurement in the "
            "project for nothing."),
        "marks": {"priors": "JUDGED, every value stated; two are carried from "
                            "Q57B's own factor decomposition",
                  "independence": "ASSUMED and named as the model's weakness"},
    }
    detail["reading"] = (
        f"EVI ranking over an explicit factor model (P(useful device) = "
        f"{base:.4f} prior): "
        + "; ".join(f"{r['rank']}. {r['measurement'].split('--')[0].strip()} "
                    f"(var resolved {r['variance_in_P_resolved']:.4f}, "
                    f"P -> {r['P_useful_if_favourable']:.3f} / "
                    f"{r['P_useful_if_unfavourable']:.3f})" for r in rows)
        + f". THE SINGLE MEASUREMENT: {top['measurement']} -- it settles the "
          f"factor with the lowest prior and the largest lever, and it is the "
          f"only one whose favourable outcome reopens SiN de novo. The dwell "
          f"histogram is FREE from the same trace and ranks second.")
    record("Q68E", "Q68", float(top["variance_in_P_resolved"]), None, detail,
           rows=rows, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q68f():
    """What else the rig can measure cheaply that the ledger assumes."""
    t0 = time.time()
    rows = [
        {"measurement": "DWELL-TIME HISTOGRAM of the same events as M3",
         "settles": "translocation speed v_bases -- the W2 wall",
         "current_mark": "EXTERNAL EVIDENCE, RANGE ONLY: 1e4-1e9 bases/s, five "
                         "decades, never measured on this rig (Q59B)",
         "marginal_cost_usd": 0.0,
         "free_byproduct_of": "M3. Same events, different column.",
         "why_it_matters": "Q58B ranked it FIRST of five measurements. A dwell "
                           "histogram at or below 2e3 bases/s makes the whole "
                           "kinetics assumption real; at 1e5 bases/s or faster "
                           "with no accessible brake, no path this project can "
                           "afford produces a readable trace and the correct "
                           "action is to stop.",
         "rank": 1},
        {"measurement": "CAPTURE RATE versus DNA concentration",
         "settles": "events per second per nM -- the term Q41B found binding "
                    "at every concentration tested",
         "current_mark": "ASSUMED, 0.1-10 events/s/nM (two decades)",
         "marginal_cost_usd": 0.0,
         "free_byproduct_of": "M3, from the event timestamps and the known "
                              "concentration",
         "why_it_matters": "it sets the wall-clock time per genome and "
                           "therefore whether coverage -- which Q34D made "
                           "FREE in accuracy terms -- is free in TIME terms "
                           "too. Q41B's 5 kb estimate spans minutes to 2 "
                           "hours on this parameter alone.",
         "rank": 2},
        {"measurement": "PORE STABILITY: open-pore current logged for 6 h "
                        "under continuous bias",
         "settles": "pore growth under bias, which Q64C named as the failure "
                    "mode specific to the 2D route and which nothing in the "
                    "tree has ever bounded for SiN either",
         "current_mark": "ASSUMED stable for SiN; ASSUMED unstable for 2D",
         "marginal_cost_usd": 0.0,
         "free_byproduct_of": "leaving the rig running overnight after M1-M3",
         "why_it_matters": "a drifting pore means a drifting blockade and a "
                           "drifting s_b. It is invisible until the device "
                           "half-works, and it is the cheapest possible thing "
                           "to check: one long recording and a linear fit.",
         "rank": 3},
        {"measurement": "1/f CORNER FREQUENCY at the operating bias",
         "settles": "alpha_H / N_c -- carried as EXTERNAL EVIDENCE from Smeets "
                    "PNAS 2008 (1.1e-4) and never checked on this hardware. "
                    "A7 found the model's 1/f term at the rig configuration is "
                    "10.8 pA against a published sub-10 pA total.",
         "current_mark": "EXTERNAL EVIDENCE, other people's pores",
         "marginal_cost_usd": 0.0,
         "free_byproduct_of": "M1 -- it is the fitted corner in the same PSD",
         "why_it_matters": "Q26/A7 measured an exchange rate of 70.8 between "
                           "pink and white noise. The project has been "
                           "optimising white noise with money while the pink "
                           "term dominates, and the pink term is the one "
                           "quantity here anchored entirely to someone else's "
                           "chip.",
         "rank": 4},
        {"measurement": "CONDUCTANCE versus SALT CONCENTRATION (dilution "
                        "series)",
         "settles": "surface-charge dominance, and jointly with M2 it breaks "
                    "the (d, L) degeneracy without a TEM",
         "current_mark": "ASSUMED ohmic and bulk-dominated at 4 M",
         "marginal_cost_usd": 0.0,
         "free_byproduct_of": "salt already bought; one evening",
         "why_it_matters": "it is the second handle Q68B needs, and if the "
                           "pore turns out to be surface-charge dominated the "
                           "ohmic model used everywhere in this tree does not "
                           "apply at this geometry.",
         "rank": 5},
        {"measurement": "CBD ATTEMPTS TO A USABLE PORE, logged",
         "settles": "the fabrication yield factor, JUDGED at 0.65 in Q57B and "
                    "priced as a lottery in Y4",
         "current_mark": "JUDGED",
         "marginal_cost_usd": 0.0,
         "free_byproduct_of": "making the chips for M1-M3 and writing down how "
                              "many failed",
         "why_it_matters": "it costs nothing but a notebook and it is the only "
                           "factor in the Q68E model that no designed "
                           "measurement settles. It is settled by keeping "
                           "records while doing the work.",
         "rank": 6},
    ]
    detail = {
        "rows": rows,
        "n_free": sum(1 for r in rows if r["marginal_cost_usd"] == 0.0),
        "THE_POINT": (
            "six additional parameters, all currently ASSUMED or "
            "EXTERNAL-EVIDENCE-RANGE-ONLY, and every one of them costs $0 "
            "given that M1-M3 are being taken anyway. Four are different "
            "COLUMNS of recordings already being made. The bench session's "
            "value is dominated by what it writes down, not by what it buys."),
        "the_one_that_should_be_promoted": (
            "the dwell histogram. It is free, it is a by-product of M3, Q58B "
            "ranked it first of five, and it is the only measurement anywhere "
            "on any of these lists that can settle W2 -- the wall with a "
            "five-decade uncertainty and a three-fold tolerance."),
        "what_still_cannot_be_measured_on_this_rig": [
            "a per-base level table. It needs a translocation slow enough to "
            "resolve bases, which is the thing in question.",
            "s_b on a MoS2 pore, without a MoS2 pore -- which needs the "
            "fabrication route Q64B found unvalidated.",
            "anything about the protein path: no bilayer, no motor, no wet "
            "lab.",
        ],
        "marks": {"all_costs": "MARGINAL, given M1-M3 are taken. The chips, "
                               "the rig and the salt are already counted."},
    }
    detail["reading"] = (
        f"{len(rows)} further parameters the rig settles for $0 marginal cost, "
        f"all currently ASSUMED or range-only: the dwell histogram (v_bases, "
        f"five decades, Q58B's #1, free from M3's own events), the capture "
        f"rate (two decades, sets wall-clock per genome), pore stability over "
        f"6 h (pore growth, invisible until the device half-works), the 1/f "
        f"corner (alpha_H/N_c, anchored to someone else's chip, and A7 "
        f"measured a 70.8 pink:white exchange rate), conductance vs salt "
        f"(breaks Q68B's (d,L) degeneracy without a TEM), and the CBD attempt "
        f"count (the one Q68E factor no designed measurement settles). Four "
        f"are different columns of recordings already being taken.")
    record("Q68F", "Q68", float(len(rows)), None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q68A", what="M1: noise PSD vs bias -- protocol, fit, and what "
                             "each n changes",
             fn=q68a, register=register, max_reads=0, est_s=90,
             gates=["Q68A"]),
        dict(id="Q68B", what="M2: open-pore conductance as a proxy for L_eff, "
                             "and the (d,L) degeneracy",
             fn=q68b, register=register, max_reads=0, est_s=90,
             gates=["Q68B"]),
        dict(id="Q68C", what="M3: blockade histogram -- the first direct test "
                             "of s_b",
             fn=q68c, register=register, max_reads=0, est_s=90,
             gates=["Q68C"]),
        dict(id="Q68D", what="per measurement: CONFIRMS / FALSIFIES / REOPENS "
                             "SiN de novo",
             fn=q68d, register=register, max_reads=0, est_s=60,
             gates=["Q68D"]),
        dict(id="Q68E", what="EVI ranking: which single measurement resolves "
                             "the most variance in P(useful device)?",
             fn=q68e, register=register, max_reads=0, est_s=60,
             gates=["Q68E"]),
        dict(id="Q68F", what="what else the rig measures cheaply that the "
                             "ledger assumes",
             fn=q68f, register=register, max_reads=0, est_s=60,
             gates=["Q68F"]),
    ]
