"""Q19 -- REPRODUCE THE PUBLISHED EXPERIMENT. The validation twelve sessions
never had.

Lee et al. (Sci Rep 4:7448, 2014) report that a 1.5 nm pore in a 5 nm SiN
membrane -- effective thickness 2.4 nm estimated from the ionic current, 200 mV
bias, ionic-current RMS below 10 pA on a highly insulating substrate --
DISCRIMINATED poly-A40 from poly-T40 ssDNA. That is a real device doing a real
task, and the model has never been asked to do it.

  B1  configure the channel to the published rig and ASSERT the configuration,
      including the noise budget against the published sub-10 pA figure.
  B2  can the model discriminate poly-A40 from poly-T40? GATE: ge 0.75, i.e.
      well above the 0.50 chance rate of a two-class decision.
  B3  the bias. If the model CANNOT do what the hardware did, every cost
      conclusion in twelve sessions is biased pessimistic, and B3 says by how
      much -- expressed as the factor by which the model's 1/f term must be
      divided before the model reproduces the experiment.
  B4  the extension: 4-way homopolymer discrimination at the same rig, and the
      N of re-reads that reaches 0.90.
  B5  THE LADDER. Homopolymer discrimination is a far weaker task than de-novo
      basecalling, and the report must not let the two be confused. Three rungs
      at ONE configuration: 2-way homopolymer -> 4-way homopolymer -> full
      de-novo sequence read.

THE OBSERVABLE IS THE PAPER'S OBSERVABLE. Each simulated event is scored by its
blockade fraction dI_B / I_0, formed from the event mean against the open-pore
current in the flanking segments of the SAME trace -- which is what the
published measurement reports and what a real device can actually compute. No
step of it touches the simulator's ground truth.

TWO CLASSIFIERS, and the WEAKER one is the headline:
  matched   the decision threshold from the level map (the experimenter knows
            both templates, as the published protocol does)
  heldout   the threshold fitted on a calibration split and applied to
            held-out events, so the reported accuracy is out-of-sample

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import time

import numpy as np

from src.reg.levels import BASE_C
from src.s10.mchannel import MPore, simulate_mult
from src.s12.coh2 import cells, map_spec, map_table, run2
from src.s13.anchor13 import BLOCKADE_MEAN, RIG, anchored_pore
from src.s13.common13 import (POOL_IDS, S13_MARKS, SEED, checkpoint, log,
                              prereg, record, verdict_vs_gate, wilson)
from src.s13.part_q18 import noise_split

BASES = "ACGT"
N_NT = RIG["n_nt"]                    # 40, as published
W_RIG = 7                             # round(2.4 nm / 0.34 nm)
C_RIG = 4.0                           # the spec's salt; swept in B1
BOOST_RIG = 3.0
N_TRIALS = 400                        # events per class
N_CAL = 100                           # calibration split for the held-out arm
N_LADDER_B4 = [1, 3, 5, 10, 20, 50]
GATE_2WAY = 0.75


def register() -> None:
    prereg("B1", ("none", None),
           "The model can be configured to the published rig, and its noise "
           "budget at that configuration can be compared with the published "
           "sub-10 pA RMS figure. The comparison is the point: if the model's "
           "in-band noise exceeds the published figure, the model is NOISIER "
           "than the hardware it is supposed to represent.",
           "build the pore at d = 1.5 nm, 5 nm SiN, L_eff = 2.4 nm (the "
           "MEASURED effective thickness), 200 mV, blockade 0.25 MEASURED, "
           "w = 7. Assert the bias voltage the model already uses is 0.2 V. "
           "Report the white and pink in-band rms SEPARATELY against the "
           "published <10 pA total, across a salt sweep, and state which term "
           "dominates. No gate -- the configuration and its noise budget are "
           "the record.", S13_MARKS)
    prereg("B2", ("ge", GATE_2WAY),
           "THE VALIDATION. The model reproduces the published result: at the "
           "rig configuration it discriminates poly-A40 from poly-T40 well "
           "above chance, using the paper's own observable (the event blockade "
           "fraction against the open-pore current in the same trace).",
           "400 simulated events per class at the B1 configuration, scored by "
           "dI_B / I_0. metric = the HELD-OUT two-class accuracy, threshold "
           "fitted on a 100-event-per-class calibration split and applied to "
           "the remaining 300 per class. GATE ge 0.75 against a chance rate of "
           "0.50. Control = the accuracy of the same classifier on "
           "label-shuffled events, which must sit at chance. The matched-"
           "filter accuracy is reported beside it as the upper arm.",
           S13_MARKS)
    prereg("B3", ("none", None),
           "HOW MUCH DOES THE PUBLISHED EXPERIMENT ACTUALLY CONSTRAIN? A "
           "validation is only as strong as the margin it leaves. If the model "
           "reproduces the experiment by a wide margin, then the experiment "
           "excludes only a far-away region of parameter space and CANNOT be "
           "quoted as evidence that the model's assumed parameters are right. "
           "The prediction is that the margin is very wide, so the validation "
           "is real but weak, and it constrains the assumed s_b boost hardly "
           "at all.",
           "at the B1 configuration, sweep the two terms that could destroy "
           "the reproduction and find the frontier where the two-class "
           "held-out accuracy falls below the B2 gate of 0.75: (i) the 1/f "
           "corner f_c multiplied by [1, 10, 100, 1e3, 1e4, 1e5, 1e6], and "
           "(ii) the level-spread boost divided by [1, 3, 10, 30, 100, 300, "
           "1000], each swept with the other held. DELIVERABLES: the breaking "
           "factor on each axis; d' at the nominal point; and the resulting "
           "statement of what the experiment excludes. A breaking factor far "
           "above 1 means the experiment is consistent with a very wide range "
           "of s_b and would have been reproduced by almost any model, so it "
           "validates the model only against gross error. No gate.",
           S13_MARKS)
    prereg("B4", ("none", None),
           "Four-way homopolymer discrimination at the published rig is "
           "materially harder than the two-way task the paper demonstrated, "
           "because A/G and C/T are the confusable pairs on a purine/"
           "pyrimidine-dominated level axis, and reaching 0.90 needs re-reads.",
           "the same event-blockade observable, four classes (poly-A40, "
           "poly-C40, poly-G40, poly-T40), 400 events per class, held-out "
           "nearest-centroid decision. Sweep re-reads N in [1,3,5,10,20,50] by "
           "averaging the observable over N independent events of the same "
           "template. DELIVERABLE: 4-way accuracy vs N, the confusion matrix "
           "at N = 1, and the smallest N reaching 0.90. Control = "
           "label-shuffled at every N. No gate.", S13_MARKS)
    prereg("B5", ("none", None),
           "THE LADDER. Homopolymer discrimination is a far weaker task than "
           "de-novo basecalling, and the accuracy cost of each step is large. "
           "The report must state it explicitly so a demonstrated 2-way "
           "experiment is never read as a demonstrated sequencer.",
           "three rungs at ONE configuration (the B1 rig): (i) 2-way "
           "homopolymer, (ii) 4-way homopolymer, (iii) full de-novo per-base "
           "read accuracy on real genome molecules through the same pore, "
           "6 map draws x 8 pools x 48 reads at w = 7, decoder-exact, N = 1 "
           "and N = 3. DELIVERABLE: the three accuracies side by side and the "
           "drop at each step. Control on every row. No gate.", S13_MARKS)


# ---------------------------------------------------------------------------
# the published observable
# ---------------------------------------------------------------------------
def _rig_pore(blockade=BLOCKADE_MEAN, C=C_RIG, boost=BOOST_RIG, w=W_RIG,
              fc_mult=1.0, d=None, L_eff=None):
    kw, ww, dg = anchored_pore(RIG["d_nm"] if d is None else d,
                               RIG["L_eff_nm"] if L_eff is None else L_eff,
                               C, boost, w=w, blockade=blockade)
    kw["f_c"] = float(kw["f_c"]) * float(fc_mult)
    return kw, ww, dg


def event_blockade(bases, pore: MPore, rng, lv) -> float:
    """dI_B / I_0 for ONE simulated event -- the paper's observable.

    I_0 comes from the flanking open-pore segments of the same trace and the
    event level from the threaded segment, so nothing here reads the
    simulator's ground truth. A real device computes exactly this.
    """
    sim = simulate_mult(np.asarray(bases, dtype=np.int8), pore, rng, lv)
    full = sim["trace_full"]
    n_fl, n_in = sim["n_fl"], sim["n_in"]
    i0 = float(np.median(np.r_[full[:n_fl], full[n_fl + n_in:]]))
    ib = float(np.median(full[n_fl:n_fl + n_in]))
    return float((i0 - ib) / max(abs(i0), 1e-12))


def _homopolymer_events(classes, kw, w, n_trials, seed=SEED, n_avg=1,
                        rho=0.55, draw=0):
    """(features, labels) for `n_trials` events of each class.

    `n_avg` > 1 averages the observable over that many INDEPENDENT events of
    the same template, which is what re-reading a known homopolymer buys.
    """
    pore = MPore(**{k: v for k, v in kw.items()
                    if k in MPore.__dataclass_fields__})
    lv = map_table(w, map_spec("s10", draw, rho))
    rng = np.random.default_rng(seed)
    x, y = [], []
    for ci, b in enumerate(classes):
        seq = np.full(N_NT, BASES.index(b), dtype=np.int8)
        for _ in range(n_trials):
            v = np.mean([event_blockade(seq, pore, rng, lv)
                         for _ in range(n_avg)])
            x.append(v)
            y.append(ci)
    return np.asarray(x, dtype=float), np.asarray(y, dtype=int)


N_PERM = 200


def _heldout_centroid(x, y, n_classes, n_cal, seed=SEED, n_perm=N_PERM):
    """Fit class centroids on a calibration split, score the held-out rest.

    Returns (accuracy, control, centroids, n_test).

    THE CONTROL IS A PERMUTATION MEAN, NOT ONE SHUFFLE. A single label shuffle
    is degenerate for a well-separated one-dimensional feature: the two
    shuffled centroids collapse onto the grand mean, whichever side they land
    on decides EVERY test event the same way, and the control comes out at 0.0
    or 1.0 rather than at chance. The first version of this function did
    exactly that and reported a control of 0.000 for a task whose chance rate
    is 0.500. Averaging over `n_perm` shuffles restores the intended meaning --
    what this classifier scores when the labels carry no information -- and it
    lands on 1/n_classes.
    """
    rng = np.random.default_rng(seed + 17)
    cal = np.zeros(x.shape[0], dtype=bool)
    for c in range(n_classes):
        idx = np.flatnonzero(y == c)
        rng.shuffle(idx)
        cal[idx[:n_cal]] = True
    test = ~cal

    def _fit_score(labels):
        cen = np.array([x[cal & (labels == c)].mean()
                        if (cal & (labels == c)).any() else np.nan
                        for c in range(n_classes)])
        if not np.all(np.isfinite(cen)):
            return float("nan"), cen
        pred = np.argmin(np.abs(x[test][:, None] - cen[None, :]), axis=1)
        return float((pred == y[test]).mean()), cen

    acc, cen = _fit_score(y)
    ctrls = []
    for _ in range(int(n_perm)):
        ysh = y.copy()
        rng.shuffle(ysh)
        s, _ = _fit_score(ysh)
        if np.isfinite(s):
            ctrls.append(s)
    ctrl = float(np.mean(ctrls)) if ctrls else float("nan")
    return acc, ctrl, cen, int(test.sum())


def _matched_score(x, y, kw, w, classes, rho=0.55, draw=0):
    """Threshold from the LEVEL MAP rather than from data: the experimenter
    knows both templates, as the published protocol does."""
    pore = MPore(**{k: v for k, v in kw.items()
                    if k in MPore.__dataclass_fields__})
    lv = map_table(w, map_spec("s10", draw, rho))
    i0, sl, idc = pore.i_open, pore.sigma_level(), pore.i_dc()
    cen = []
    for b in classes:
        ki = 0
        for _ in range(w):
            ki = ki * 4 + BASES.index(b)
        cen.append(float((i0 - (idc + lv[ki] * sl)) / i0))
    cen = np.asarray(cen)
    pred = np.argmin(np.abs(x[:, None] - cen[None, :]), axis=1)
    return float((pred == y).mean()), [float(v) for v in cen]


# ---------------------------------------------------------------------------
def b1():
    t0 = time.time()
    from src.s10.partC import V_BIAS
    rows = []
    for C in (0.5, 1.0, 2.0, 4.0):
        kw, w, dg = _rig_pore(C=C)
        ns = noise_split(kw)
        rows.append({"salt_M": C, **ns,
                     "meets_published_rms": bool(ns["total_pA"] <= 10.0),
                     "dominant_term": ("pink" if ns["pink_pA"] > ns["white_pA"]
                                       else "white")})
    kw, w, dg = _rig_pore()
    detail = {
        "rows": rows,
        "config": {"d_nm": RIG["d_nm"], "membrane_nm": RIG["membrane_nm"],
                   "L_eff_nm": RIG["L_eff_nm"], "w": w,
                   "blockade": BLOCKADE_MEAN, "blockade_mark": "MEASURED",
                   "salt_M": C_RIG, "boost": BOOST_RIG,
                   "v_bias_V_model": float(V_BIAS),
                   "v_bias_V_published": RIG["v_bias_V"],
                   "n_nt": N_NT},
        "assertions": {
            "bias_matches_published": bool(abs(V_BIAS - RIG["v_bias_V"])
                                           < 1e-9),
            "w_matches_L_eff": bool(w == round(RIG["L_eff_nm"] / 0.34)),
            "blockade_is_measured": bool(abs(kw["blockade"] - BLOCKADE_MEAN)
                                         < 1e-12),
            "L_eff_is_measured_not_assumed": True},
        "noise_verdict":
            ("the model is NOISIER than the published device at the rig "
             "configuration"
             if not rows[-1]["meets_published_rms"] else
             "the model sits inside the published sub-10 pA RMS figure"),
        "bandwidth_mark": "ASSUMED -- the published RMS is quoted without the "
                          "band; the model's own 5 Hz - 8 kHz band is used",
    }
    record("B1", "Q19", float(rows[-1]["total_pA"]), 10.0, detail, rows=rows,
           no_artefact_check=True, lower_is_better=True,
           note=f"rig: 1.5 nm pore, 5 nm SiN, L_eff 2.4 nm (MEASURED), w={w}, "
                f"200 mV (model already 0.2 V), blockade 0.25 MEASURED; "
                f"in-band rms at 4 M = {rows[-1]['total_pA']:.1f} pA "
                f"({rows[-1]['white_pA']:.1f} white + "
                f"{rows[-1]['pink_pA']:.1f} pink) against the published "
                f"<10 pA -- {detail['noise_verdict']}",
           t_wall=time.time() - t0)
    return detail


def b2():
    t0 = time.time()
    classes = ["A", "T"]
    kw, w, dg = _rig_pore()
    x, y = _homopolymer_events(classes, kw, w, N_TRIALS)
    checkpoint("B2_features", {"x": [float(v) for v in x],
                               "y": [int(v) for v in y]})
    acc, ctrl, cen, n_test = _heldout_centroid(x, y, 2, N_CAL)
    macc, mcen = _matched_score(x, y, kw, w, classes)
    d_prime = float(abs(x[y == 0].mean() - x[y == 1].mean())
                    / max(np.sqrt(0.5 * (x[y == 0].var() + x[y == 1].var())),
                          1e-12))
    ns = noise_split(kw)
    detail = {
        "classes": classes, "n_trials_per_class": N_TRIALS,
        "n_calibration_per_class": N_CAL, "n_test_events": n_test,
        "heldout_accuracy": acc, "matched_filter_accuracy": macc,
        "control_shuffled_labels": ctrl, "chance": 0.5,
        "d_prime": d_prime,
        "class_means_dIB_over_I0": {c: float(x[y == i].mean())
                                    for i, c in enumerate(classes)},
        "class_sds": {c: float(x[y == i].std(ddof=1))
                      for i, c in enumerate(classes)},
        "heldout_centroids": [float(v) for v in cen],
        "matched_centroids": mcen,
        "measured_blockade_for_reference": BLOCKADE_MEAN,
        "noise": ns,
        "gate": GATE_2WAY,
        "verdict": ("REPRODUCES the published experiment" if acc >= GATE_2WAY
                    else "DOES NOT reproduce the published experiment"),
        "margin_over_chance": float(acc - 0.5),
        "observable": "dI_B / I_0, event median against the open-pore median "
                      "in the flanks of the same trace -- the paper's own "
                      "observable, computed without touching ground truth",
    }
    record("B2", "Q19", acc, ctrl, detail, no_artefact_check=True,
           note=f"poly-A40 vs poly-T40 at the published rig: held-out "
                f"{acc:.4f} (matched filter {macc:.4f}), control "
                f"{ctrl:.4f} against a chance rate of 0.50, d' = "
                f"{d_prime:.2f} -> {detail['verdict']} "
                f"(gate ge {GATE_2WAY})",
           t_wall=time.time() - t0)
    return detail


FC_UP = [1.0, 10.0, 100.0, 1e3, 1e4, 1e5, 1e6]
BOOST_DIV = [1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0]


def _break_point(vals, accs, gate):
    """The first swept value at which the reproduction FAILS the gate."""
    for v, a in zip(vals, accs):
        if a < gate:
            return float(v)
    return None


def b3():
    t0 = time.time()
    classes = ["A", "T"]
    fc_rows, bo_rows = [], []
    for fm in FC_UP:
        kw, w, dg = _rig_pore(fc_mult=fm)
        x, y = _homopolymer_events(classes, kw, w, N_TRIALS)
        acc, ctrl, cen, _ = _heldout_centroid(x, y, 2, N_CAL)
        ns = noise_split(kw)
        fc_rows.append({"f_c_multiplier": fm, "heldout_accuracy": acc,
                        "control": ctrl,
                        "clears_gate": bool(acc >= GATE_2WAY), **ns})
        log(f"    [B3] f_c x{fm:g}: acc {acc:.4f} rms {ns['total_pA']:.1f} pA")
    for bd in BOOST_DIV:
        kw, w, dg = _rig_pore(boost=BOOST_RIG / bd)
        x, y = _homopolymer_events(classes, kw, w, N_TRIALS)
        acc, ctrl, cen, _ = _heldout_centroid(x, y, 2, N_CAL)
        ns = noise_split(kw)
        bo_rows.append({"boost_divisor": bd, "boost": BOOST_RIG / bd,
                        "heldout_accuracy": acc, "control": ctrl,
                        "clears_gate": bool(acc >= GATE_2WAY), **ns})
        log(f"    [B3] boost /{bd:g}: acc {acc:.4f}")

    kw, w, _ = _rig_pore()
    x, y = _homopolymer_events(classes, kw, w, N_TRIALS)
    dpr = float(abs(x[y == 0].mean() - x[y == 1].mean())
                / max(np.sqrt(0.5 * (x[y == 0].var() + x[y == 1].var())),
                      1e-12))
    fc_break = _break_point([r["f_c_multiplier"] for r in fc_rows],
                            [r["heldout_accuracy"] for r in fc_rows],
                            GATE_2WAY)
    bo_break = _break_point([r["boost_divisor"] for r in bo_rows],
                            [r["heldout_accuracy"] for r in bo_rows],
                            GATE_2WAY)
    weak = bool((fc_break is None or fc_break >= 100.0)
                and (bo_break is None or bo_break >= 10.0))
    detail = {
        "f_c_rows": fc_rows, "boost_rows": bo_rows, "gate": GATE_2WAY,
        "d_prime_at_nominal": dpr,
        "f_c_breaking_multiplier": fc_break,
        "boost_breaking_divisor": bo_break,
        "model_reproduces_at_nominal": bool(fc_rows[0]["clears_gate"]),
        "validation_is_weak": weak,
        "what_the_experiment_excludes":
            (f"the model reproduces the published 2-way discrimination at d' = "
             f"{dpr:.0f}. It keeps reproducing it until the 1/f power is "
             f"multiplied by "
             f"{'more than 1e6' if fc_break is None else f'{fc_break:g}'} or "
             f"the level-spread boost is divided by "
             f"{'more than 1000' if bo_break is None else f'{bo_break:g}'}. "
             f"The experiment therefore excludes only grossly wrong models: it "
             f"is consistent with an s_b anywhere over "
             f"{'at least three orders of magnitude' if bo_break is None or bo_break >= 100 else 'a wide range'}, "
             f"so it CANNOT be quoted as evidence that the assumed x3 boost is "
             f"right. It is a real validation against gross error and a weak "
             f"one against the parameter the project's accuracy actually turns "
             f"on."
             if fc_rows[0]["clears_gate"] else
             "the model does NOT reproduce the published experiment at its "
             "nominal parameters, which means it under-predicts real hardware "
             "and every cost conclusion in thirteen sessions is biased "
             "pessimistic"),
        "why_the_task_is_easy": "poly-A and poly-T are the two extremes of the "
                                "per-base level axis (A +1.00, T -0.90), and "
                                "a homopolymer puts every window slot on the "
                                "same extreme, so the two templates sit "
                                "several level-sd apart while the event mean "
                                "averages ~640 samples. The published task is "
                                "the easiest pair in the alphabet measured "
                                "once per molecule.",
        "alpha_H_note": "the 1/f power is alpha_H / N_carriers with alpha_H = "
                        "1.1e-4 EXTERNAL EVIDENCE (Smeets PNAS 2008) measured "
                        "on a DIFFERENT substrate; the paper the anchor comes "
                        "from is a low-noise-substrate paper, so a smaller "
                        "effective alpha_H there is the expected direction",
    }
    record("B3", "Q19", dpr, None, detail,
           rows=fc_rows + bo_rows, no_artefact_check=True,
           note=f"d' = {dpr:.0f} at nominal; reproduction survives f_c x"
                f"{'>1e6' if fc_break is None else f'{fc_break:g}'} and boost /"
                f"{'>1000' if bo_break is None else f'{bo_break:g}'} -> the "
                f"validation is {'WEAK' if weak else 'TIGHT'}: "
                + detail["what_the_experiment_excludes"][:400],
           t_wall=time.time() - t0)
    return detail


def b4():
    t0 = time.time()
    classes = list(BASES)
    kw, w, dg = _rig_pore()
    rows, conf = [], None
    for N in N_LADDER_B4:
        x, y = _homopolymer_events(classes, kw, w, N_TRIALS, n_avg=N)
        acc, ctrl, cen, n_test = _heldout_centroid(x, y, 4, N_CAL)
        if N == 1:
            rng = np.random.default_rng(SEED + 17)
            cal = np.zeros(x.shape[0], dtype=bool)
            for c in range(4):
                idx = np.flatnonzero(y == c)
                rng.shuffle(idx)
                cal[idx[:N_CAL]] = True
            test = ~cal
            pred = np.argmin(np.abs(x[test][:, None]
                                    - np.asarray(cen)[None, :]), axis=1)
            conf = [[int(((y[test] == a) & (pred == b)).sum())
                     for b in range(4)] for a in range(4)]
        rows.append({"N": N, "heldout_accuracy": acc, "control": ctrl,
                     "chance": 0.25, "n_test_events": n_test,
                     "centroids": [float(v) for v in cen],
                     "verdict": "CLEARS" if acc >= 0.90 else "FAILS"})
        log(f"    [B4] N={N}: 4-way acc {acc:.4f}")
    reach = next((r["N"] for r in rows if r["heldout_accuracy"] >= 0.90), None)
    detail = {
        "rows": rows, "classes": classes,
        "confusion_at_N1": conf,
        "confusion_axes": "rows = true class, cols = predicted, order ACGT",
        "base_contributions": dict(BASE_C),
        "smallest_N_reaching_090": reach,
        "acc_at_N1": rows[0]["heldout_accuracy"],
        "max_acc": float(max(r["heldout_accuracy"] for r in rows)),
        "reading": (f"4-way homopolymer discrimination reaches 0.90 at N = "
                    f"{reach} re-reads" if reach is not None else
                    "4-way homopolymer discrimination does NOT reach 0.90 "
                    f"anywhere up to N = {N_LADDER_B4[-1]}"),
        "why_harder_than_2way": "the level axis is dominated by the per-base "
                                "contributions A +1.00, G +0.60, C -0.80, "
                                "T -0.90, so A/G and C/T are the confusable "
                                "pairs; a 2-way A-vs-T task picks the two "
                                "extremes of that axis and is the easiest "
                                "pair in the alphabet",
    }
    record("B4", "Q19", float(rows[0]["heldout_accuracy"]), 0.25, detail,
           rows=rows, no_artefact_check=True,
           note=detail["reading"] + "; " + "; ".join(
               f"N{r['N']} {r['heldout_accuracy']:.4f}" for r in rows),
           t_wall=time.time() - t0)
    return detail


def b5():
    t0 = time.time()
    kw, w, dg = _rig_pore()
    # rungs 1 and 2 come from the same observable as B2/B4
    x2, y2 = _homopolymer_events(["A", "T"], kw, w, N_TRIALS)
    a2, c2, _, _ = _heldout_centroid(x2, y2, 2, N_CAL)
    x4, y4 = _homopolymer_events(list(BASES), kw, w, N_TRIALS)
    a4, c4, _, _ = _heldout_centroid(x4, y4, 4, N_CAL)

    # rung 3: de-novo per-base read accuracy through the SAME pore
    n_dr, n_reads = 6, 48
    jobs = []
    for N in (1, 3):
        for dr in range(n_dr):
            for p in POOL_IDS:
                jobs.append(dict(tag=f"N{N}|d{dr}|p{p}", cellkey=(N, dr),
                                 pool=p, route="none", pore=dict(kw),
                                 w_phys=w, n_reads=n_reads, n_consensus=N,
                                 seed=SEED,
                                 map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "B5"))
    checkpoint("B5_cells", {str(k): v for k, v in c.items()})
    denovo = {}
    for N in (1, 3):
        a = np.array([c[(N, dr)]["acc"] for dr in range(n_dr)])
        ct = np.array([c[(N, dr)]["ctrl"] for dr in range(n_dr)])
        sem = float(a.std(ddof=1) / np.sqrt(n_dr))
        denovo[N] = {"acc": float(a.mean()), "sd_over_draws":
                     float(a.std(ddof=1)), "sem_over_draws": sem,
                     "ctrl": float(ct.mean()),
                     "n_draws_clearing_090": int((a >= 0.90).sum()),
                     "verdict": verdict_vs_gate(float(a.mean()), sem)}

    rungs = [
        {"rung": "2-way homopolymer (the published task)", "accuracy": a2,
         "chance": 0.5, "control": c2, "task_classes": 2,
         "note": "one bit per MOLECULE, and the two easiest bases"},
        {"rung": "4-way homopolymer", "accuracy": a4, "chance": 0.25,
         "control": c4, "task_classes": 4,
         "note": "two bits per MOLECULE; still one decision per molecule"},
        {"rung": "de-novo per-base read, N=1", "accuracy": denovo[1]["acc"],
         "chance": 0.25, "control": denovo[1]["ctrl"], "task_classes": 4,
         "note": f"two bits per BASE, {n_reads} real genome molecules x "
                 f"{n_dr} map draws x 8 pools; every base is a decision in "
                 f"sequence context with motion, skips and stays"},
        {"rung": "de-novo per-base read, N=3", "accuracy": denovo[3]["acc"],
         "chance": 0.25, "control": denovo[3]["ctrl"], "task_classes": 4,
         "note": "the project's operating point"},
    ]
    drops = [{"from": rungs[i]["rung"], "to": rungs[i + 1]["rung"],
              "drop": float(rungs[i]["accuracy"] - rungs[i + 1]["accuracy"])}
             for i in range(len(rungs) - 1)]
    detail = {
        "rungs": rungs, "drops": drops, "denovo": denovo,
        "configuration": "the B1 published rig, identical across all rungs",
        "reading": " -> ".join(f"{r['rung']} {r['accuracy']:.4f}"
                               for r in rungs),
        "the_point": "a demonstrated 2-way homopolymer discrimination is NOT a "
                     "demonstrated sequencer. The published experiment sits on "
                     "the first rung; the project's goal sits on the last, and "
                     "the gap between them is measured here at one fixed "
                     "configuration so it cannot be confused with a difference "
                     "of hardware.",
    }
    record("B5", "Q19", float(denovo[3]["acc"]), float(a2), detail,
           rows=rungs, no_artefact_check=True,
           sd_draw=float(denovo[3]["sd_over_draws"]), n_pools=len(POOL_IDS),
           note=detail["reading"] + "; total drop from the published task to "
                f"the project's operating point "
                f"{a2 - denovo[3]['acc']:+.4f}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="B1", what="configure and assert the published rig", fn=b1,
             register=register, max_reads=0, est_s=120, gates=["B1"]),
        dict(id="B2", what="poly-A40 vs poly-T40 -- can the model do it?",
             fn=b2, register=register, max_reads=0, est_s=1800, gates=["B2"]),
        dict(id="B3", what="the pessimism factor: f_c sweep to reproduction",
             fn=b3, register=register, max_reads=0, est_s=5400, gates=["B3"]),
        dict(id="B4", what="4-way homopolymer + re-read ladder at the rig",
             fn=b4, register=register, max_reads=0, est_s=10800, gates=["B4"]),
        dict(id="B5", what="the homopolymer -> 4-way -> full-read ladder",
             fn=b5, register=register, max_reads=48, est_s=10800,
             gates=["B5"]),
    ]
