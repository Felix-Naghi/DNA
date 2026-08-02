"""THE PRE-REGISTERED QUEUE.

Every entry carries its GATE, written here before anything runs. The driver
reads the gate from the stored queue entry and compares the returned metric
against it. Nothing downstream can adjust a gate, because nothing downstream
writes one -- `experiments.py` cannot even see this file.

Gate grammar:
    ("ge", x)         metric >= x
    ("le", x)         metric <= x
    ("gt_control", d) metric >= control + d
    ("lt_control", d) metric <= control - d
    ("none", None)    no gate: a measurement, reported but never called a pass

`params_marks` records MEASURED / SIMULATED / ASSUMED for the parameters that
matter to that entry, as required by the integrity block.
"""
from __future__ import annotations

PRIORITY = ["Q0", "Q2", "Q1", "Q3", "Q4"]


def _q(id, block, fn, gate, hypothesis, params=None, marks=None, note=""):
    return {
        "id": id, "block": block, "fn": fn, "gate": list(gate),
        "hypothesis": hypothesis, "params": params or {},
        "params_marks": marks or {}, "note": note, "status": "PENDING",
    }


def build_queue():
    Q = []

    # -- Q0: the map everything else is measured against ---------------------
    Q.append(_q(
        "Q0.1", "Q0", "q0_baseline", ("none", None),
        "Establish best-known accuracy vs f_c for the session-8 spec, so the "
        "breakthrough rule has a measured baseline rather than a remembered one.",
        {"n_reads": 32},
        {"f_c": "SIMULATED (swept)", "spec params": "ASSUMED (session 8 D4)",
         "decoder": "MEASURED (session 8 tuned HMM, verbatim)"},
        "runs first, always"))

    # -- Q2: high-corner tolerance. Highest value, so it runs before Q1. -----
    Q.append(_q(
        "Q2.1a", "Q2", "q21_scan", ("none", None),
        "Analytic ceiling on the lock-in SNR gain over the front-end design "
        "space. Costs no simulation and bounds what Q2.1b can possibly find.",
        {"f_c": 5000.0},
        {"f_mod, c_mem, nulling, mult_frac": "SIMULATED (swept)",
         "TIA e_n, C_in, phase jitter, AM noise": "ASSUMED",
         "membrane RC and feedthrough physics": "MEASURED (circuit identity)"},
        "the mult_frac=1 column is the paired physics control"))

    Q.append(_q(
        "Q2.1b", "Q2", "q21_sim", ("ge", 0.90),
        "AC-BIAS LOCK-IN DETECTION. Driving the pore at a carrier f_mod far "
        "above f_c moves the k-mer signal away from the 1/f noise instead of "
        "trying to filter it, which is the standard answer to D2's finding "
        "that the signal IS the DC level. PREDICTION: effective noise becomes "
        "the white floor at f_mod, so accuracy at f_c = 5 kHz recovers from "
        "0.40 to >= 0.90.",
        {"f_c": 5000.0, "n_reads": 32,
         "f_mods": [20e3, 32e3, 50e3, 80e3, 125e3, 200e3, 320e3, 500e3],
         "mult_fracs": [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]},
        {"f_mod": "SIMULATED (swept)",
         "mult_frac (additive vs conductance 1/f share)": "ASSUMED -- and it "
         "is the parameter the whole answer hinges on, so it is swept 0..1 "
         "rather than fixed",
         "carrier feedthrough, RC roll-off, capacitive amp noise, ADC "
         "dynamic range": "MEASURED (circuit identities) with ASSUMED "
         "component values",
         "accuracy": "SIMULATED end to end through the session-7 channel"},
        "THE GATE EXPERIMENT of the night"))

    Q.append(_q(
        "Q2.1c", "Q2", "q21_brake", ("gt_control", 0.10),
        "Lock-in should RESTORE THE VALUE OF BRAKING. Under 1/f, in-band noise "
        "grows only logarithmically with bandwidth, so slowing the molecule "
        "buys almost nothing -- session 6's central negative. If lock-in "
        "leaves a white floor instead, halving the bandwidth buys sqrt(2) "
        "without limit and braking pays again. Sharper and more falsifiable "
        "than 'accuracy becomes independent of f_c'.",
        {"f_c": 5000.0, "n_reads": 24,
         "v_bases": [10000.0, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0],
         "mult_fracs": [0.0, 0.25, 0.5, 0.8, 1.0]},
        {"v_bases": "SIMULATED (swept)", "throughput cost of braking":
         "MEASURED (bases/s is the definition)"},
        "control is the best DC accuracy over the same v grid"))

    Q.append(_q(
        "Q2.1d", "Q2", "q21_fcdep", ("le", 0.10),
        "Is accuracy under lock-in actually independent of f_c? Metric is the "
        "accuracy SPAN across f_c = 100 Hz .. 30 kHz; flat means small. The "
        "mult_frac=1 arm must stay f_c-DEPENDENT -- if both arms go flat, 1/f "
        "has been deleted from the simulation and this is a bug report, not a "
        "finding.",
        {"n_reads": 24},
        {"f_c": "SIMULATED (swept)"},
        "carries its own bug-signature flag"))

    Q.append(_q(
        "Q2.2", "Q2", "q22_rho", ("ge", 0.85),
        "DIFFERENTIAL / COMMON-MODE REJECTION. 1/f from surface charge, "
        "wetting and electrode drift is a property of the membrane and bath, "
        "not of the individual pore, so it is substantially common-mode. Two "
        "pores or a reference channel on one membrane, subtracted, should "
        "divide the effective corner by 1/(1-rho) at a sqrt(2) cost in white "
        "noise. At rho = 0.9, f_c = 5 kHz should reach >= 0.85.",
        {"f_c": 5000.0, "n_reads": 32,
         "rhos": [0.0, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.98, 0.99]},
        {"rho": "ASSUMED (swept 0..0.99); nobody has measured the common-mode "
         "fraction on a garage pore, and that is the falsification item",
         "sqrt(2) white penalty": "MEASURED (variance identity)",
         "second front end +$150, second pore on one membrane": "ASSUMED cost"},
        "rho=0 arm must LOSE; if it does not, the model is wrong"))

    Q.append(_q(
        "Q2.3", "Q2", "q23_barcodes", ("le", 1.0e-3),
        "DC-FREE LINE CODING. For barcode reading the sequence is a design "
        "variable, so the payload can be placed at frequencies where 1/f is "
        "weak -- the same reason Manchester and 8b/10b exist. GATE: >= 64 "
        "barcodes at < 1e-3 error at f_c = 5 kHz. Metric is the 95% UPPER "
        "bound on the error rate, not the point estimate.",
        # 200 x 20 = 4000 trials per arm: with zero errors that is the minimum
        # evidence whose 95% upper bound actually falls below 1e-3. A smaller
        # run could not clear the gate even in principle.
        {"f_c": 5000.0, "n_codes": 64, "length": 120, "n_trials": 200,
         "n_workers": 20, "blocks": [4, 8, 16, 32]},
        {"block length": "SIMULATED (swept, optimised against the noise PSD)",
         "unconstrained control code": "SIMULATED (paired)",
         "error rate": "MEASURED with a Wilson interval"},
        "control arm is the unconstrained code at the same M and length"))

    Q.append(_q(
        "Q2.4", "Q2", "q24_baseline", ("ge", 0.05),
        "HIGH-PASS-TOLERANT DECODING. D2 showed you cannot FILTER the drift "
        "out, because the signal is the DC level. The untried option is to "
        "INFER it: make the baseline a latent state and maximise over it "
        "jointly with the sequence, so a slow excursion is charged to the "
        "baseline rather than explained as a spurious k-mer transition. GATE: "
        "beats the tuned HMM by >= 0.05 at every f_c >= 1 kHz.",
        {"n_reads": 24, "f_cs": [1.0e3, 3.0e3, 5.0e3, 10.0e3]},
        {"baseline grid (bins, span)": "SIMULATED (swept, to show the answer "
         "is not a discretisation artefact)",
         "random-walk rate": "DERIVED from the channel, not fitted -- a "
         "decoder tuned per operating point would not be a fair comparison"},
        "metric is the WORST f_c at the best single setting, so it cannot "
        "pass by winning at one point and losing elsewhere"))

    Q.append(_q(
        "Q2.5", "Q2", "q25_combo", ("gt_control", 0.10),
        "The combination sweep: lock-in x differential x re-reads at "
        "f_c = 5 kHz. Mechanisms that each buy a little may or may not "
        "compose; B5 showed re-reads are worth more than anything else in the "
        "project, so they are the third axis.",
        {"f_c": 5000.0, "n_mol": 10, "Ns": [1, 3, 5, 10, 20],
         "mult_fracs": [0.0, 0.5, 0.8]},
        {"re-read count N": "SIMULATED (swept)",
         "soft consensus": "MEASURED (session 8 Part B, verbatim)"},
        "control is the same point with neither front end"))

    # -- Q1: A5, price the corner -------------------------------------------
    Q.append(_q(
        "Q1.1", "Q1", "q1_pricing", ("none", None),
        "Enumerate and price the physical routes to a lower corner, extended "
        "with the two front-end routes session 8 could not price, and find "
        "the cheapest subset reaching f_c <= 300 Hz and <= 100 Hz by "
        "exhaustive search.",
        {},
        {"f_c multipliers and dollar figures": "ASSUMED (carried from "
         "session 8 s8_a5.py unchanged)",
         "de-rating exponent GAMMA = 0.5": "ASSUMED and on the falsification "
         "list"},
        "session 8 already actioned A5; this reruns and extends it"))

    Q.append(_q(
        "Q1.4", "Q1", "q1_exchange", ("none", None),
        "The exchange rate: dollars per decade of corner against dollars per "
        "doubling of SNR, on gradients measured tonight rather than session "
        "8's grid. Where does a marginal $100 go?",
        {"n_reads": 24},
        {"accuracy gradients": "MEASURED tonight",
         "$120/decade and $150/doubling": "ASSUMED (session 8 A5d)"},
        ""))

    # -- Q3: harden the spec -------------------------------------------------
    Q.append(_q(
        "Q3.4", "Q3", "q34_mc", ("none", None),
        "P(spec works) as a NUMBER. Sample every ASSUMED parameter from its "
        "plausible range and report the DISTRIBUTION of achieved accuracy, "
        "not a point estimate. Every draw is a real simulate-and-decode; no "
        "surrogate. The single most honest thing computable tonight.",
        {"n_draws": 2000, "n_reads": 8,
         "thresholds": [0.70, 0.80, 0.90, 0.95, 0.966]},
        {"every ledger range": "ASSUMED -- and the ranges ARE the claim, so "
         "they are printed in full in the result",
         "accuracy per draw": "SIMULATED end to end"},
        "read this one first in the morning"))

    Q.append(_q(
        "Q3.1", "Q3", "q31_oat", ("none", None),
        "Full one-at-a-time +/-50% sweep of the spec, ranked by elasticity. "
        "Which parameters is 0.966 most fragile to?",
        {"n_reads": 32},
        {"all spec parameters": "ASSUMED, perturbed +/-50%"},
        ""))

    Q.append(_q(
        "Q3.2", "Q3", "q32_v", ("none", None),
        "Settle the unresolved v ~ 1000 (session 7) vs v ~ 4000 (session 8) "
        "discrepancy on a fine log grid. They were measured at different "
        "dwell CV, so CV is held fixed within each curve and swept between.",
        {"n_reads": 32},
        {"v_bases and dwell_cv": "SIMULATED (swept)"},
        ""))

    Q.append(_q(
        "Q3.3", "Q3", "q33_motion", ("lt_control", -0.0),
        "RO2 on the session-8 channel: is an enzyme ratchet worth more than a "
        "regularised passive brake? The whole no-enzyme claim rests on this. "
        "Gate is written so that PASS means the ratchet does NOT beat the "
        "brake, i.e. the no-enzyme claim survives.",
        {"n_reads": 32},
        {"motion model": "SIMULATED (session 6 motion models, verbatim)",
         "dwell CV": "SIMULATED (swept)"},
        "metric = ratchet accuracy, control = braked accuracy"))

    # -- Q4: opportunistic ---------------------------------------------------
    Q.append(_q(
        "Q4.5", "Q4", "q45_min_bom", ("le", 565.0),
        "Minimum viable BOM: the cheapest configuration reaching 0.90 rather "
        "than 0.966. Control is session 8's $565 all-in.",
        {"n_reads": 24},
        {"per-axis prices": "ASSUMED, consistent with A5"},
        ""))

    Q.append(_q(
        "Q4.1", "Q4", "q41_dwell_info", ("none", None),
        "Dwell time as an independent information channel. The simulator's "
        "dwell is k-mer INDEPENDENT by construction, so this can only bound "
        "what a sequence-dependent dwell would be worth. Logged as a bound "
        "and marked MISSING for the spec, not as a measurement.",
        {},
        {"k-mer-dependent friction": "NOT IN MODEL -- this is why the result "
         "is a bound"},
        "honest non-measurement"))

    Q.append(_q(
        "Q4.3", "Q4", "q43_homopolymer", ("gt_control", 0.05),
        "Homopolymer ceiling under an AC front end. Inside a run the k-mer "
        "does not change, so the only evidence for the run's length is its "
        "DURATION -- which is exactly what baseline wander corrupts. If the "
        "lock-in path helps anywhere, this is where it should show up most.",
        {"n_reads": 24, "f_c": 5000.0, "mult_fracs": [0.0, 0.8],
         "run_lens": [1, 2, 3, 4, 5, 6, 8, 10]},
        {"homopolymer run lengths": "SIMULATED (constructed reads)",
         "control": "the same constructed reads under a DC bias"},
        ""))

    Q.append(_q(
        "Q4.4", "Q4", "q44_prior", ("none", None),
        "Does a sequence prior help now that the operating point has moved "
        "twice since session 6 measured RO3? The prior is estimated from the "
        "same genomes the reads are drawn from, so the answer is an UPPER "
        "bound on its value.",
        {"n_reads": 32, "f_cs": [100.0, 1.0e3, 5.0e3]},
        {"order-3 Markov prior": "MEASURED from the genomes in data/",
         "same-genome estimation": "OPTIMISTIC by construction, stated"},
        ""))

    return Q
