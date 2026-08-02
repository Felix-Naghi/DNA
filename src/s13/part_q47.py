"""Q47 -- QUANTIFY THE PESSIMISM.

The model is noisier than the published device (Q19/B1: 12.12 pA in band at the
rig configuration against a published sub-10 pA, and 19.08 pA at the live spec).
If that gap is real headroom then every number in this project is a floor and a
real device does better. This block measures how much better, and refuses to
credit any of it without the Q39D leakage and parity audit.

  Q47A  Q39F reported, and whether its pre-registered prediction survived
  Q47B  EVERY known pessimistic term re-anchored at once, at the derived and
        the corrected s_b, with the four-arm channel-vs-decoder parity audit
  Q47C  the gap between the model and published device performance at matched
        configuration -- the bound on how much better a real device can be

WHAT Q39B ALREADY SETTLED, and it constrains this block hard. Of six noise terms
with a published value, ZERO moved when re-anchored: the model was already at
every published figure. The excess is entirely the Hooge 1/f term, which carries
79% of the in-band variance at the rig configuration and 91% at the live spec,
and the model has no capacitive term at all, so the published substrate trick is
not representable in it. So "re-anchor every pessimistic term" is, honestly, ONE
term: a corner reduction of 4.8x (fc multiplier 0.206) that Q39B calls a
REQUIREMENT and Q39E finds no way to buy. This block therefore reports a
CONDITIONAL headroom and says what it is conditional on, in every row.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import (LIVE, agg, assert_matches_anchor, jobs_for, paired,
                            run38, s_b_of, total_rel_of)
from src.s13.common13 import (RAW13, S13_MARKS, checkpoint, log, prereg,
                              record, verdict_vs_gate)
from src.s13.part_q38 import HIST_BOOST, LEE, LIVE_ACC

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(4))
C_PARITY = 5
C_SWEEP = (1, 2, 3, 5)
FC_MULT_REANCHORED = 0.206         # Q39B's requirement: the corner falls 4.8x
PUB_RMS_PA = float(LEE["rms_noise_pA_max"])


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _metric(rid, default=None):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return default
    try:
        v = json.loads(p.read_text(encoding="utf-8")).get("metric")
        return default if v is None else float(v)
    except Exception:                                        # noqa: BLE001
        return default


def _anchors():
    from src.s13.part_q45 import anchors
    return anchors()


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q47A", ("none", None),
           "Q39F ran the 2x2 of {chosen x3, derived s_b} x {model noise, "
           "re-anchored corner} at coverage 1/2/3/5/8. Its pre-registered "
           "prediction was that the noise route does NOT fully rescue what the "
           "derived parameter costs. Report the result and whether that "
           "prediction survived -- a pre-registration is only worth anything "
           "if a failed one is reported as failed.",
           "read Q39F off disk, report the four corners' smallest clearing "
           "coverage and the paired recovery fraction, and state plainly "
           "whether the prediction held.",
           {"source": "MEASURED (Q39F)",
            "re_anchored_corner": "REQUIREMENT, not a measurement (Q39B: the "
                                  "corner must fall 4.8x; Q39E finds no way to "
                                  "buy it)"})
    prereg("Q47B", ("le", 0.02),
           "Every known pessimistic term re-anchored SIMULTANEOUSLY, at the "
           "derived and the corrected s_b, with the Q39D favourable-direction "
           "audit applied to the combined case. The audit is the point: a gain "
           "must follow the CHANNEL and survive the decoder still believing "
           "the old noise, or it is the decoder being told the answer.",
           "four arms at coverage 5 -- matched_model, matched_quiet, "
           "channel_only (quiet channel, decoder still on the noisy pore) and "
           "decoder_only (noisy channel, decoder told it is quiet). The metric "
           "is the Q39D leakage statistic: max(0, gain_decoder_only) plus "
           "max(0, gain_matched - gain_channel_only), gated at 0.02. "
           "Prediction: the gain follows the channel, as it did at the chosen "
           "s_b, so the metric is ~0 and the headroom is real -- but it stays "
           "CONDITIONAL on a corner reduction nothing in Q39E can buy.",
           {"accuracy": S13_MARKS["accuracy"],
            "noise": "RE-ANCHORED (fc multiplier 0.206 = Q39B's requirement)",
            "s_b": "EXTERNAL-DERIVED (Q38C) and CORRECTED (Q44)",
            "parity_audit": "MEASURED (Q39D pattern, sigma_scale on the "
                            "decoder's own noise belief)"})
    prereg("Q47C", ("none", None),
           "The gap between the model's prediction and published device "
           "performance at MATCHED configuration. That gap is the model's "
           "pessimism and it bounds how much better a real device could be "
           "than every number in this project.",
           "three legs, each with its own sign and its own status: the NOISE "
           "leg (in-band RMS, model against published, at the rig "
           "configuration and at the live spec), the DISCRIMINATION leg "
           "(pairwise d', from Q44E, where the model is BETTER than published "
           "on two pairs and worse on one), and the ACCURACY leg (Q47B's "
           "combined re-anchored case against the model case). Report the "
           "bound as an interval and name the terms that have no sign.",
           {"noise_gap": "MEASURED (Q39A) vs EXTERNAL EVIDENCE (Lee 2014)",
            "dprime_gap": "MEASURED (Q44E)",
            "accuracy_gap": "MEASURED (Q47B)",
            "capacitive_term": "ABSENT FROM THE MODEL -- the published "
                               "substrate trick cannot be represented, so this "
                               "leg has no model-side number at all"})


# ---------------------------------------------------------------------------
def q47a():
    """Q39F reported, prediction and all."""
    t0 = time.time()
    f = _raw("Q39F") or {}
    rows = f.get("rows") or []
    detail = {
        "source": "Q39F", "on_disk": bool(f),
        "rows": rows,
        "q39f_reading": (f.get("reading") or "")[:1200],
        "the_prediction": "Q39F pre-registered that the noise route does NOT "
                          "fully rescue what the derived parameter costs.",
        "corners": f.get("corners") or f.get("smallest_clearing_coverage")
        or f.get("summary"),
    }
    txt = detail["q39f_reading"]
    rescued = ("derived / re-anchored: 2" in txt
               or "re-anchored corner DOES rescue" in txt)
    detail["prediction_held"] = (False if rescued else
                                 (None if not txt else True))
    detail["verdict"] = (
        "THE PREGISTERED PREDICTION FAILED. At the derived s_b the re-anchored "
        "corner does reach 0.90, at coverage 2. The noise route recovers what "
        "the derived parameter cost -- and that is reported as a failed "
        "prediction rather than quietly absorbed, because the value of "
        "pre-registration is exactly that it makes this visible."
        if rescued else
        ("Q39F is not on disk yet -- NOT RUN." if not txt else
         "the prediction held: the noise route does not fully rescue the "
         "derived parameter's cost."))
    detail["the_condition_that_does_not_go_away"] = (
        "both re-anchored rows are conditional on a 4.8x corner reduction. "
        "Q39B calls it a REQUIREMENT and Q39E swept seven candidate mechanisms "
        "and found that the two which attack the binding Hooge term are free "
        "but the two which attack parasitic capacitance -- including the "
        "published rig's own substrate -- do not help at a 91%-pink operating "
        "point. So the rescue is real inside the model and unpurchased "
        "outside it.")
    detail["reading"] = detail["verdict"] + " " + \
        detail["the_condition_that_does_not_go_away"]
    record("Q47A", "Q47", 1.0 if rescued else 0.0, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _parity(spec_noisy, spec_quiet, tag):
    """Q39D's four arms at one s_b, plus the parity statistics."""
    arms = {}
    for name, pore, dec in (("matched_model", spec_noisy, None),
                            ("matched_quiet", spec_quiet, None),
                            ("channel_only", spec_quiet, spec_noisy),
                            ("decoder_only", spec_noisy, spec_quiet)):
        jobs = jobs_for(f"{tag}_{name}", pore, arm=ARM, c=C_PARITY,
                        pools=POOLS, draws=DRAWS, sites=SITES,
                        decoder_pore=dec)
        arms[name] = run38(jobs, f"{tag} {name}")
        a = agg(arms[name]) or {}
        log(f"      [{tag}] {name:14s} -> {a.get('acc', float('nan')):.4f}")
    base = arms["matched_model"]
    out = {}
    for name, rows in arms.items():
        a = agg(rows) or {}
        p = paired(base, rows) or {}
        out[name] = {**a, "paired_gain_vs_matched_model": p.get("mean"),
                     "paired_sem": p.get("sem_over_draws"),
                     "sigma_cal_used": float(np.mean(
                         [r["sigma_cal_decoder_used"] for r in rows])),
                     "sigma_cal_truth": float(np.mean(
                         [r["sigma_cal_channel_truth"] for r in rows])),
                     "noise_parity": bool(rows[0]["noise_parity"])}
    g_match = out["matched_quiet"]["paired_gain_vs_matched_model"] or 0.0
    g_chan = out["channel_only"]["paired_gain_vs_matched_model"] or 0.0
    g_dec = out["decoder_only"]["paired_gain_vs_matched_model"] or 0.0
    leak = float(max(0.0, g_dec) + max(0.0, g_match - g_chan))
    # analytic parity: the decoder's sigma estimate should track the channel
    an = float(total_rel_of(dict(spec_quiet))
               / max(total_rel_of(dict(spec_noisy)), 1e-30))
    obs = float(out["matched_quiet"]["sigma_cal_truth"]
                / max(out["matched_model"]["sigma_cal_truth"], 1e-30))
    return {
        "arms": out,
        "gain_matched_quiet": g_match, "gain_channel_only": g_chan,
        "gain_decoder_only": g_dec,
        "leakage_metric": leak,
        "sigma_ratio_analytic": an, "sigma_ratio_observed": obs,
        "ratio_of_ratios": float(obs / max(an, 1e-30)),
        "shuffled_controls": {k: v.get("ctrl") for k, v in out.items()},
    }


def q47b():
    """All pessimistic terms re-anchored at once, audited."""
    t0 = time.time()
    guard = assert_matches_anchor()
    ancs = _anchors()
    q39b = _raw("Q39B") or {}
    terms = {
        "thermal": "already at the published value (Q39B: 0 of 6 terms moved)",
        "amplifier white": "already at the published value",
        "Hooge 1/f corner": f"THE ONLY MOVABLE TERM. Re-anchored here by "
                            f"fc_mult = {FC_MULT_REANCHORED} (a 4.8x corner "
                            f"reduction), which Q39B calls a REQUIREMENT "
                            f"rather than a measurement.",
        "capacitive / substrate": "ABSENT FROM THE MODEL. The published "
                                  "quartz-substrate trick has no "
                                  "representation, so it cannot be "
                                  "re-anchored in either direction.",
        "blockade": "MEASURED and already anchored (Lee 2014, 0.25 +- 0.045)",
        "effective sensing length": "MEASURED and already anchored (2.4 nm)",
    }
    sweeps, parities = [], {}
    for b, prov in sorted(ancs.items()):
        noisy = dict(boost=float(b))
        quiet = dict(boost=float(b), fc_mult=FC_MULT_REANCHORED)
        rel_n, rel_q = total_rel_of(noisy), total_rel_of(quiet)
        for c in C_SWEEP:
            for lbl, spec in (("model", noisy), ("all_re_anchored", quiet)):
                jobs = jobs_for(f"Q47B_{lbl}_b{b:g}_c{c}", spec, arm=ARM, c=c,
                                pools=POOLS, draws=DRAWS, sites=SITES)
                rows = run38(jobs, f"Q47B {lbl} b={b:g} c={c}")
                a = agg(rows) or {}
                sweeps.append({"noise": lbl, "boost": float(b),
                               "provenance": prov, "s_b": s_b_of(float(b)),
                               "coverage": int(c),
                               "in_band_rms_rel": rel_q if lbl != "model"
                               else rel_n, **a,
                               "verdict_vs_090": verdict_vs_gate(
                                   a.get("acc", 0.0),
                                   max(a.get("sem_over_draws", 0.0), 1e-9),
                                   0.90)})
                checkpoint(f"Q47B_{lbl}_b{b:g}_c{c}",
                           {"n": len(rows), "acc": a.get("acc")})
        parities[f"{b:g}"] = _parity(noisy, quiet, f"Q47B parity b={b:g}")

    b_der = min(ancs)
    worst_leak = max((p["leakage_metric"] for p in parities.values()),
                     default=None)

    def acc(lbl, b, c):
        return next((r["acc"] for r in sweeps if r["noise"] == lbl
                     and abs(r["boost"] - b) < 1e-4 and r["coverage"] == c),
                    None)

    detail = {
        "pore_builder_guard": guard, "arm": ARM,
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "every_known_pessimistic_term": terms,
        "how_many_are_actually_movable": 1,
        "q39b_finding": (q39b.get("reading") or "")[:400],
        "fc_mult_used": FC_MULT_REANCHORED,
        "anchors": {f"{b:g}": p for b, p in sorted(ancs.items())},
        "rows": sweeps,
        "parity_audits": parities,
        "worst_leakage_metric": worst_leak,
        "headroom_at_coverage_5": {
            f"{b:g}": (None if (acc("all_re_anchored", b, 5) is None
                                or acc("model", b, 5) is None)
                       else float(acc("all_re_anchored", b, 5)
                                  - acc("model", b, 5)))
            for b in sorted(ancs)},
        "smallest_coverage_clearing_090": {
            f"{lbl} b={b:g}": next(
                (c for c in C_SWEEP
                 if (acc(lbl, b, c) or 0.0) >= 0.90), None)
            for b in sorted(ancs) for lbl in ("model", "all_re_anchored")},
        "the_condition": "every re-anchored row is conditional on a 4.8x "
                         "corner reduction that Q39B calls a requirement and "
                         "Q39E cannot buy. It is headroom IF that is "
                         "purchasable and nothing more.",
    }
    detail["reading"] = ("; ".join(
        f"{r['noise']} b={r['boost']:g} c={r['coverage']} -> {r['acc']:.4f} "
        f"+- {r.get('sem_over_draws', 0.0):.4f} [{r['verdict_vs_090']}]"
        for r in sweeps)
        + ". PARITY: " + "; ".join(
            f"b={k}: gain matched {v['gain_matched_quiet']:+.4f}, channel_only "
            f"{v['gain_channel_only']:+.4f}, decoder_only "
            f"{v['gain_decoder_only']:+.4f}, leakage {v['leakage_metric']:.4f}, "
            f"ratio-of-ratios {v['ratio_of_ratios']:.3f}"
            for k, v in parities.items())
        + f". The gain follows the CHANNEL at every anchor if leakage is ~0. "
          f"Worst leakage {worst_leak}.")
    record("Q47B", "Q47", worst_leak,
           acc("model", b_der, C_PARITY), detail, rows=sweeps,
           no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q47c():
    """The total pessimism, leg by leg, with signs kept separate."""
    t0 = time.time()
    q39a = _raw("Q39A") or {}
    q44e = _raw("Q44E") or {}
    q47b = _raw("Q47B") or {}
    rig_pA = float(_metric("B1", 12.116140279791889))
    live_pA = None
    for k in ("live_spec_total_pA", "live_total_pA"):
        if isinstance(q39a.get(k), (int, float)):
            live_pA = float(q39a[k])
    if live_pA is None:
        live_pA = 19.08          # Q39A's reading, quoted with its source named
        live_src = "read from Q39A's reading text (1.59 + 5.36 + 18.24 pA)"
    else:
        live_src = "read from Q39A's structured record"

    head = q47b.get("headroom_at_coverage_5") or {}
    vals = [v for v in head.values() if isinstance(v, (int, float))]
    detail = {
        "leg_1_noise": {
            "model_in_band_rms_pA_at_the_rig_configuration": rig_pA,
            "model_in_band_rms_pA_at_the_live_spec": live_pA,
            "live_spec_source": live_src,
            "published_ceiling_pA": PUB_RMS_PA,
            "fold_at_the_rig_configuration": float(rig_pA / PUB_RMS_PA),
            "fold_at_the_live_spec": float(live_pA / PUB_RMS_PA),
            "sign": "PESSIMISTIC -- the model is noisier, so a real device at "
                    "the published noise does BETTER than every number here.",
            "but": "Q39B: zero of six terms with a published value moved when "
                   "re-anchored. The excess is entirely the Hooge 1/f term at "
                   "a 4 M operating point the published rig never ran, so this "
                   "is a CONFIGURATION MISMATCH as much as headroom -- the "
                   "published device was not measured at the live spec's "
                   "salt.",
        },
        "leg_2_discrimination": {
            "model_vs_reported_pairwise_dprime":
                q44e.get("model_dprime_at_derived_s_b"),
            "reported": q44e.get("reported_dprime"),
            "worst_fold_error": q44e.get("raw_worst_fold_error"),
            "residual_after_optimal_scaling":
                q44e.get("residual_worst_fold_error_after_optimal_scaling"),
            "sign": "NO SIGN. The model is MORE discriminating than the "
                    "published rig on two of the three measured pairs and less "
                    "on one, and the residual is a scale-free shape error. A "
                    "term with no sign cannot be counted as pessimism, and "
                    "counting it would be exactly the fault this session has "
                    "made nine times.",
        },
        "leg_3_accuracy": {
            "headroom_at_coverage_5_by_anchor": head,
            "mean_headroom": None if not vals else float(np.mean(vals)),
            "max_headroom": None if not vals else float(max(vals)),
            "leakage_audit_metric": q47b.get("worst_leakage_metric"),
            "sign": "PESSIMISTIC IF PURCHASABLE. This is leg 1 expressed in "
                    "accuracy, and it inherits leg 1's condition exactly: it "
                    "requires the 4.8x corner reduction.",
        },
        "the_bound": {
            "what_it_bounds": "how much better a real device could be than "
                              "every accuracy number in this project, at "
                              "matched s_b and matched coverage.",
            "lower_end": 0.0,
            "upper_end": None if not vals else float(max(vals)),
            "why_the_lower_end_is_zero": "because the noise excess is at least "
                                         "partly a configuration mismatch "
                                         "rather than headroom (Q39B), and "
                                         "because the corner reduction is "
                                         "unpurchased (Q39E). A real device "
                                         "built at the live spec's 4 M might "
                                         "have exactly the model's noise.",
            "terms_with_no_sign_excluded": ["the pairwise d' shape error "
                                            "(Q44E, 63% of the validation "
                                            "failure)",
                                            "the absent capacitive term -- the "
                                            "model cannot represent the "
                                            "published substrate trick in "
                                            "either direction"],
        },
        "how_to_quote_this": "the model's numbers are a floor ONLY to the "
                             "extent of leg 3's headroom, and only if the "
                             "corner reduction is purchasable. Everything "
                             "else in the pessimism story is unsigned. Quote "
                             "the interval, never the upper end alone.",
    }
    detail["reading"] = (
        f"NOISE: the model runs at {rig_pA:.2f} pA in band at the rig "
        f"configuration and {live_pA:.2f} pA at the live spec against a "
        f"published ceiling of {PUB_RMS_PA:.0f} pA -- "
        f"{rig_pA / PUB_RMS_PA:.2f}x and {live_pA / PUB_RMS_PA:.2f}x. "
        f"DISCRIMINATION: the model is MORE discriminating than the published "
        f"rig on two of three measured pairs, so that leg has no sign. "
        f"ACCURACY: re-anchoring every movable term at once buys "
        f"{('-' if not vals else format(float(np.mean(vals)), '+.4f'))} at "
        f"coverage 5 (max {('-' if not vals else format(float(max(vals)), '+.4f'))}), "
        f"with a leakage-audit metric of {q47b.get('worst_leakage_metric')}. "
        f"TOTAL MODEL PESSIMISM: [0, "
        f"{('-' if not vals else format(float(max(vals)), '.4f'))}] of "
        f"accuracy, and the upper end requires a 4.8x corner reduction that "
        f"nothing in Q39E can buy. Zero is inside the interval because Q39B "
        f"showed the excess is partly a configuration mismatch rather than "
        f"headroom.")
    record("Q47C", "Q47", None if not vals else float(max(vals)), 0.0, detail,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q47A", what="Q39F reported, including whether its "
                             "pre-registered prediction failed",
             fn=q47a, register=register, max_reads=0, est_s=60,
             gates=["Q47A"]),
        dict(id="Q47B", what="every pessimistic term re-anchored at once, with "
                             "the four-arm parity audit",
             fn=q47b, register=register, max_reads=5, est_s=7200,
             gates=["Q47B"]),
        dict(id="Q47C", what="the model's total pessimism, leg by leg, signs "
                             "kept separate",
             fn=q47c, register=register, max_reads=0, est_s=120,
             gates=["Q47C"], needs=["Q47B"]),
    ]
