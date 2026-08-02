"""PASS-2 QUEUE, pre-registered.

Written and committed to disk BEFORE pass 2 ran, for the same reason pass 1's
queue was: the driver compares against the stored gate and nothing downstream
can move it.

Why a pass 2 exists: pass 1 drained in 0.53 h of a 7.5 h budget. The remaining
compute is spent on (a) the question pass 1 created -- the whole lock-in result
turned out to be a function of one unmeasured parameter -- (b) the robustness
sweep pass 1's breakthrough protocol did not cover, which is the FRONT END
rather than the channel, (c) tighter error bars, since pass 1's read counts
were silently capped at 24 by the molecule pool, and (d) the two pass-1
negatives, re-run with a wider search but their ORIGINAL gates.

No pass-1 gate is restated more leniently anywhere in this file.
"""
from __future__ import annotations

from src.auto.queue_def import _q


def build_queue2():
    Q = []

    Q.append(_q(
        "P2.1", "P2", "p2_critical_mult", ("none", None),
        "THE BENCH DELIVERABLE. Pass 1 showed the entire AC-front-end result "
        "is a function of one unmeasured number: `mult_frac`, the share of the "
        "pore's 1/f power that is conductance noise rather than additive "
        "current noise. Map accuracy finely over (mult_frac x f_c) and extract "
        "the CRITICAL mult_frac at each corner -- the value above which the "
        "front end stops being worth building. That number is what a bias-"
        "dependence measurement gets compared against.",
        {"n_reads": 96, "f_cs": [1.0e3, 3.0e3, 5.0e3, 10.0e3, 30.0e3],
         "mult_fracs": [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0],
         "margin": 0.05},
        {"mult_frac": "ASSUMED (swept 0-1) -- the whole point of the entry",
         "f_c": "SIMULATED (swept)",
         "accuracy": "SIMULATED end to end, 96 reads per point"},
        "no gate: this is a measurement, not a test"))

    Q.append(_q(
        "P2.2", "P2", "p2_frontend_oat", ("ge", 0.85),
        "FRONT-END ROBUSTNESS -- the sweep pass 1 skipped. The breakthrough "
        "protocol's step 3 swept the CHANNEL at +/-50% and never touched the "
        "front end, where all the new assumptions live: membrane capacitance, "
        "bridge nulling depth, carrier phase jitter, amplifier voltage noise, "
        "input capacitance, series resistance, drive amplitude, TIA range. "
        "GATE: with additive 1/f, the AC advantage must survive every one of "
        "those varied across its plausible decade one at a time -- the WORST "
        "accuracy anywhere in the sweep must still be >= 0.85. A mechanism "
        "that only works at its nominal component values is not a design.",
        {"n_reads": 64, "f_c": 5000.0, "mult_fracs": [0.0, 0.25]},
        {"every LockIn field": "ASSUMED, each swept over ~1 decade",
         "channel": "held at the session-8 spec with f_c = 5 kHz"},
        "metric is the WORST case, deliberately"))

    Q.append(_q(
        "P2.3", "P2", "p2_mc_ac", ("none", None),
        "P(spec works) with the AC front end and mult_frac INSIDE the ledger. "
        "Pass 1's Q3.4 answered 'does the DC spec work' (P(>=0.90) = 0.257). "
        "The question pass 1 created is 'does it work if you BUILD the AC "
        "front end, not knowing mult_frac' -- the decision a builder actually "
        "faces. Reported with the conditional curve P(works | mult_frac) so "
        "the marginal can be recomputed against any prior.",
        {"n_draws": 3000, "n_reads": 8,
         "thresholds": [0.70, 0.80, 0.90, 0.95, 0.966]},
        {"mult_frac prior": "ASSUMED uniform[0,1] -- a statement of ignorance, "
         "and optimistic, since Hooge flicker argues for the high end",
         "all ledger ranges": "ASSUMED, unchanged from Q3.4"},
        "read alongside Q3.4, not instead of it"))

    Q.append(_q(
        "P2.4", "P2", "p2_v_lockin", ("none", None),
        "The v/CV joint optimum re-measured under the AC front end. Q3.2 "
        "settled the session-7-vs-session-8 dispute at v ~ 767 b/s under a DC "
        "bias. Q2.1c found that lock-in restores the value of braking, so the "
        "optimum must move, and the throughput cost of the new optimum is a "
        "number the spec needs.",
        {"n_reads": 48, "f_c": 5000.0, "cvs": [0.5, 0.75, 1.0],
         "mult_fracs": [0.0, 0.5]},
        {"v_bases, dwell_cv": "SIMULATED (swept on a log grid)"},
        ""))

    Q.append(_q(
        "P2.5", "P2", "p2_rereads_deep", ("gt_control", 0.02),
        "Re-reads to N = 50 under each front end. Pass 1 capped at N = 20 "
        "because session 8's B5 found N ~ 20 optimal under a DC bias; if the "
        "AC front end changes the error PROFILE the optimal N moves with it, "
        "so the cap is re-tested rather than inherited. GATE: the best AC arm "
        "must beat the best DC arm by >= 0.02 at matched N.",
        {"n_mol": 16, "f_c": 5000.0, "Ns": [1, 3, 5, 10, 20, 35, 50],
         "mult_fracs": [0.0, 0.25, 0.5]},
        {"N": "SIMULATED (swept)",
         "soft consensus": "MEASURED (session 8 Part B, verbatim)"},
        ""))

    # -- the two pass-1 negatives, wider search, ORIGINAL gates --------------
    Q.append(_q(
        "P2.6", "P2", "q23_barcodes", ("le", 1.0e-3),
        "DC-free line coding, re-run with a much wider block sweep and longer "
        "codes. Pass 1 returned ARTEFACT: the DC-free code was WORSE than the "
        "unconstrained control (4.8% vs 2.8% error), which is a real negative "
        "and is reported as one. This widens the search to check the negative "
        "is not an artefact of a four-point block sweep. GATE UNCHANGED from "
        "pass 1 at < 1e-3.",
        {"f_c": 5000.0, "n_codes": 64, "length": 200, "n_trials": 120,
         "n_workers": 20, "blocks": [2, 3, 5, 8, 12, 20, 40, 80]},
        {"block length": "SIMULATED (swept, 8 values instead of 4)",
         "code length": "raised 120 -> 200 bases",
         "gate": "IDENTICAL to pass 1 -- not loosened after seeing the result"},
        "re-test of a negative, not a second chance at a gate"))

    Q.append(_q(
        "P2.7", "P2", "q24_baseline", ("ge", 0.05),
        "Baseline-tracking decoder, re-run over a much wider grid. Pass 1 "
        "returned ARTEFACT (-0.015, i.e. slightly WORSE than the tuned HMM) "
        "at 9 settings; this tries 36, including finer bins and a wider "
        "baseline span, to check the negative is not a discretisation "
        "artefact. GATE UNCHANGED from pass 1 at +0.05.",
        {"n_reads": 48, "f_cs": [1.0e3, 3.0e3, 5.0e3, 10.0e3],
         "grids": [{"n_bins": 5, "span": 1.0}, {"n_bins": 9, "span": 1.5},
                   {"n_bins": 15, "span": 2.0}, {"n_bins": 21, "span": 3.0},
                   {"n_bins": 31, "span": 4.0}, {"n_bins": 41, "span": 6.0}],
         "drift_scales": [0.25, 0.5, 1.0, 2.0, 4.0, 8.0]},
        {"baseline grid": "SIMULATED, 36 settings instead of 9",
         "gate": "IDENTICAL to pass 1 -- not loosened after seeing the result"},
        "re-test of a negative, not a second chance at a gate"))

    # -- headline numbers re-measured at the corrected read count ------------
    Q.append(_q(
        "P2.8", "P2", "q0_baseline", ("none", None),
        "The f_c ladder re-measured at 96 reads. Pass 1 asked for 32 and the "
        "molecule pool silently supplied 24, so every pass-1 error bar is "
        "wider than its queue entry implies. Nothing was fabricated -- the "
        "rows report the 24 actually used -- but the headline table deserves "
        "the count it was supposed to have.",
        {"n_reads": 96},
        {"same channel as Q0.1": "identical, only the read count changes"},
        "supersedes Q0.1's error bars, not its numbers"))

    Q.append(_q(
        "P2.9", "P2", "q21_sim", ("ge", 0.90),
        "The gate experiment re-measured at 96 reads on the enlarged molecule "
        "pool, with a finer mult_frac grid. GATE UNCHANGED from Q2.1b.",
        {"f_c": 5000.0, "n_reads": 96,
         "f_mods": [20e3, 32e3, 50e3, 80e3, 125e3, 200e3, 320e3, 500e3],
         "mult_fracs": [0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.85, 1.0]},
        {"gate": "IDENTICAL to Q2.1b"},
        "confirmation at 4x the reads"))

    Q.append(_q(
        "P2.10", "P2", "q22_rho", ("ge", 0.85),
        "Differential rejection re-measured at 96 reads with a finer rho grid. "
        "Pass 1 measured 0.805 against a 0.85 gate -- close enough that the "
        "verdict could turn on the error bar. GATE UNCHANGED.",
        {"f_c": 5000.0, "n_reads": 96,
         "rhos": [0.0, 0.5, 0.8, 0.85, 0.9, 0.92, 0.95, 0.97, 0.99]},
        {"gate": "IDENTICAL to Q2.2"},
        "a FAIL by 0.045 deserves a tighter measurement"))

    return Q
