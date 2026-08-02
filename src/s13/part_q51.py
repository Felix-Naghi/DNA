"""Q51 -- THE SHAPE MISMATCH IS 61% AND IT IS THE VALIDATION BLOCKER.

Q44E decomposed the external-validation failure exactly: 39% of the log fold
error is removable by ANY pure scale (which is all that a wrong s_b and a wrong
noise can BE), 7% of that is the one signed term (the model's in-band RMS is
1.21x the published ceiling), and the remaining 61% is SHAPE -- the level table's
structure, i.e. `BASE_C`. A structural error there is not fixed by any parameter,
which is why the validation has now failed twice.

  Q51A  RUN THE SIGN FLIP. Flagged expected-accuracy-invariant and UNTESTED.
        Report BOTH the validation d' reproduction AND the accuracy, on >= 8
        draws x >= 8 pools, because "expected invariant" has been wrong
        repeatedly in this project.
  Q51B  if the flip fixes the pair orderings, look for the REMAINING
        structural error: compare the model's level table against the published
        k-mer table structure on ORDERING and SPACING, not spread.
  Q51C  does correcting the shape change ACCURACY? A table with the right
        spread and the wrong structure may be easier or harder to decode than a
        correct one.
  Q51D  THE GATE: does the corrected model reproduce the published pairwise d'
        vector within a stated margin? A pass would be the project's first
        structural external validation.

THE ONE-LINE SUMMARY OF THE DEFECT, from Q44B: the model has A blocking LEAST
and the measurement has A blocking MOST. Everything here follows from that.

`src/reg/levels.py` IS NOT EDITED. The contrast vector is threaded through the
job dict by `cell51`, whose baseline variant is asserted BIT-IDENTICAL to
`coh2.map_table` before anything here is scored.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import LIVE_W, boost_of, s_b_of
from src.s13.cell51 import (BASES, C_BASELINE, C_FLIPPED, VARIANTS, agg45,
                            assert_baseline_identical, homopolymer_levels,
                            hp_index, jobs51, paired, run51, signed_map_table)
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)
from src.s13.part_q38 import VENTA, _event_mean_noise_pA
from src.s13.part_q49 import ss_bracket

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(4))
COVERAGES = (1, 5)
N_DRAWS_ALG = 128
VENTA_SUBSET = ("A", "C", "T")
DPRIME_MARGIN = 2.0            # the Q40C gate, restated here unchanged


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _published():
    """Venta's three amplitudes, and the pairwise d' they imply."""
    I0 = float(VENTA["G_nS_example"] * VENTA["v_bias_V_max"])
    dI = {k: float(v) for k, v in VENTA["dI_nA"].items()}
    sd = {k: float(v) for k, v in VENTA["dI_sd_nA"].items()}
    b = {k: v / I0 for k, v in dI.items()}
    dp = {}
    for i, x in enumerate(VENTA_SUBSET):
        for y in VENTA_SUBSET[i + 1:]:
            pooled = float(np.sqrt((sd[x] ** 2 + sd[y] ** 2) / 2.0))
            dp[f"{x}/{y}"] = float(abs(dI[x] - dI[y]) / max(pooled, 1e-12))
    return {"I_open_nA": I0, "dI_nA": dI, "dI_sd_nA": sd, "b": b,
            "bbar": float(np.mean([b[x] for x in VENTA_SUBSET])),
            "pairwise_dprime": dp,
            "blockade_order_high_to_low": sorted(
                VENTA_SUBSET, key=lambda k: -dI[k]),
            "note": "d' from the paper's own quoted means and spreads. NEEDS "
                    "VERIFICATION: the +- figures' kind is not stated, so if "
                    "they are sem rather than event-to-event sd every d' here "
                    "is too LARGE by sqrt(n_events)."}


def _derived_s_b():
    c = (_raw("Q38C") or {}).get("central_order_free") or {}
    return float(c.get("s_b") or s_b_of(0.95177))


# THE SIGN CONVENTION IS NOT A CHOICE -- IT IS PINNED BY THE SIMULATOR.
#
# `mchannel` builds the trace as I(t) = (I_dc + s(t)) * (1 + delta) + n_add,
# with s(t) = sigma_level * (standardised level). So a HIGHER level is a HIGHER
# current, and a higher current is a SMALLER blockade. "A base with a high
# contrast blocks LESS" is therefore a property of the code, not a convention
# that may be flipped to taste.
#
# THIS MATTERS BECAUSE THE FLIP AND THE CONVENTION ARE THE SAME DEGREE OF
# FREEDOM. Counting pair orderings under the opposite convention gives exactly
# the count the sign flip gives under the correct one, so "does the flip fix
# the ordering?" is unanswerable until the convention is pinned -- and it is
# pinned above, by reading the simulator rather than by choosing.
SIGN_CONVENTION = ("mchannel: I = (I_dc + s)(1 + delta) + n, s proportional to "
                   "the standardised level. HIGHER LEVEL = HIGHER CURRENT = "
                   "SMALLER BLOCKADE. Read from the simulator, not chosen.")


def _signed_pair_orderings(levels, pub_b, high_level_blocks_less=True):
    """How many of the 3 pairwise blockade orderings the model reproduces.

    Published: base x blocks MORE than y iff b[x] > b[y]. Model: under the
    pinned convention, x blocks more than y iff its level is LOWER.
    """
    n_ok, rows = 0, []
    for i, x in enumerate(VENTA_SUBSET):
        for y in VENTA_SUBSET[i + 1:]:
            dz = float(levels[x] - levels[y])
            model_x_blocks_more = (dz < 0) if high_level_blocks_less else (dz > 0)
            pub_x_blocks_more = bool(pub_b[x] > pub_b[y])
            ok = bool(model_x_blocks_more == pub_x_blocks_more)
            n_ok += int(ok)
            rows.append({"pair": f"{x}/{y}", "level_difference": dz,
                         "model_says_x_blocks_more": model_x_blocks_more,
                         "published_says_x_blocks_more": pub_x_blocks_more,
                         "correct": ok})
    return {"n_correct": int(n_ok), "n_pairs": len(rows), "pairs": rows}


def _model_dprime(c_vec, s_b=None, n_draws=N_DRAWS_ALG):
    """The model's pairwise homopolymer d' at the published rig, for one
    contrast vector. Identical arithmetic to Q44E, with c_vec threaded in."""
    pub = _published()
    s_b = _derived_s_b() if s_b is None else float(s_b)
    sig_mean, ndiag = _event_mean_noise_pA(
        d=float(np.mean(VENTA["pore_d_nm"])),
        L=float(VENTA["L_eff_nm_example"]), C=1.0, n_nt=int(VENTA["n_nt"]))
    one_m = 1.0 - float(pub["bbar"])
    per = {k: [] for k in pub["pairwise_dprime"]}
    hits = {True: 0, False: 0}
    ord_hits = {True: 0, False: 0}
    for dr in range(int(n_draws)):
        t = np.asarray(signed_map_table(
            LIVE_W, {"kind": "s10", "draw": int(dr), "rho": 0.55,
                     "mode": "gauss", "spread_bases": 0.9,
                     "center_frac": 0.5}, c_vec), dtype=np.float64).ravel()
        lv = {b: float(t[hp_index(b, LIVE_W)]) for b in BASES}
        for pair in per:
            x, y = pair.split("/")
            per[pair].append(abs(lv[x] - lv[y]) * one_m * s_b
                             * float(ndiag["I_open_pA"]) / max(sig_mean, 1e-12))
        for conv in (True, False):
            s = _signed_pair_orderings(lv, pub["b"], conv)
            hits[conv] += s["n_correct"]
            # the full 3-base ORDER, not just the pairs
            mod_order = sorted(VENTA_SUBSET,
                               key=(lambda k: lv[k]) if conv
                               else (lambda k: -lv[k]))
            ord_hits[conv] += int(mod_order
                                  == pub["blockade_order_high_to_low"])
    model = {k: float(np.mean(v)) for k, v in per.items()}
    n = max(int(n_draws), 1)
    orders = {
        "sign_convention": SIGN_CONVENTION,
        "mean_pair_orderings_correct_PINNED_convention": hits[True] / n,
        "mean_pair_orderings_correct_opposite_convention": hits[False] / n,
        "n_pairs": 3,
        "frac_draws_full_order_correct_PINNED": ord_hits[True] / n,
        "frac_draws_full_order_correct_opposite": ord_hits[False] / n,
    }
    return model, pub, orders, sig_mean


def _pair_ordering_score(model, reported):
    """The RANKS of the pairwise separations, as a second and weaker statistic.

    NOTE, and it is the reason this is reported separately rather than as the
    headline: |lv_x - lv_y| is invariant to a global sign flip of the level
    table, so this statistic CANNOT distinguish the baseline from the sign
    flip. It tests the SPACING structure, which the flip does not touch, and
    it is kept for exactly that reason.
    """
    pairs = sorted(reported)
    mr = np.argsort(np.argsort([model[p] for p in pairs]))
    rr = np.argsort(np.argsort([reported[p] for p in pairs]))
    n_ok = 0
    for i in range(len(pairs)):
        for j in range(i + 1, len(pairs)):
            if np.sign(mr[i] - mr[j]) == np.sign(rr[i] - rr[j]):
                n_ok += 1
    n_tot = len(pairs) * (len(pairs) - 1) // 2
    rho = (float(np.corrcoef(mr, rr)[0, 1])
           if len(pairs) > 2 and np.std(mr) > 0 and np.std(rr) > 0 else None)
    return {"n_spacing_orderings_correct": int(n_ok),
            "n_spacing_orderings": n_tot,
            "spacing_rank_correlation": rho,
            "spacing_is_sign_flip_invariant": True,
            "model_ranks": {p: int(r) for p, r in zip(pairs, mr)},
            "reported_ranks": {p: int(r) for p, r in zip(pairs, rr)}}


def _fold(model, reported):
    pairs = sorted(reported)
    r = np.array([model[p] / max(reported[p], 1e-12) for p in pairs])
    raw = float(max(np.max(r), 1.0 / max(np.min(r), 1e-12)))
    s_opt = float(1.0 / np.sqrt(max(np.max(r), 1e-12) * max(np.min(r), 1e-12)))
    rs = r * s_opt
    resid = float(max(np.max(rs), 1.0 / max(np.min(rs), 1e-12)))
    L_raw, L_res = float(np.log(raw)), float(np.log(resid))
    return {"worst_fold_error": raw, "best_scale": s_opt,
            "residual_fold_after_best_scale": resid,
            "frac_removable_by_scale": float(max(0.0, (L_raw - L_res)
                                                 / max(L_raw, 1e-12))),
            "frac_irreducible_shape": float(min(1.0, L_res
                                                / max(L_raw, 1e-12)))}


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q51A", ("none", None),
           "THE SIGN FLIP. Q44B found the model has A blocking LEAST while the "
           "measurement has A blocking MOST, and reported that flipping BASE_C "
           "fixes 2 of 3 pairwise orderings and is EXPECTED accuracy-invariant "
           "-- but it was never run. 'Expected invariant' has been wrong "
           "repeatedly in this project (Q39D's channel/decoder 2x2 was a null "
           "BY CONSTRUCTION until sigma_scale was added), so it is measured.",
           "no gate on this item: it reports TWO things that must not be "
           "collapsed into one verdict. (1) the validation d' reproduction "
           "under the flip -- worst fold error, the pairwise orderings, and "
           "the scale/shape split, all against Q44E's baseline numbers; and "
           "(2) the ACCURACY under the flip, paired cell-for-cell against the "
           "baseline over 8 pools x 8 draws x 4 sites at coverage 1 and 5. "
           "PREDICTION: the orderings improve, the accuracy does not move by "
           "more than the combined sampling sd, and if the accuracy DOES move "
           "then the level table's structure is worth accuracy and every "
           "number in fourteen sessions inherits that.",
           {"BASE_C": VARIANTS["baseline"]["mark"],
            "sign_flip": VARIANTS["sign_flip"]["mark"],
            "accuracy": S13_MARKS["accuracy"],
            "map_builder": "ASSERTED bit-identical to coh2.map_table at the "
                           "baseline contrast vector before anything is "
                           "scored (cell51.assert_baseline_identical)",
            "published_dprime": "EXTERNAL EVIDENCE (Venta 2013), with the "
                                "sem-vs-sd ambiguity carried forward"})
    prereg("Q51B", ("none", None),
           "If the flip fixes the orderings, find the REMAINING structural "
           "error. Compare the model's generated level table against the "
           "published k-mer level-table structure on ORDERING and SPACING, "
           "not on spread.",
           "report the rank correlation between the model's homopolymer levels "
           "and the published amplitudes, the scale-free spacing ratios, and "
           "WHICH k-mer classes are mis-ordered -- by base composition, by "
           "purine/pyrimidine content and by homopolymer run. The published "
           "comparison is limited to the three homopolymers Venta reports, "
           "which is a REAL limit on how much structure can be tested and it "
           "is stated rather than papered over.",
           {"published_structure": "EXTERNAL EVIDENCE, THREE POINTS ONLY "
                                   "(poly-A, poly-C, poly-T from Venta 2013). "
                                   "A three-point comparison can test ordering "
                                   "and one spacing ratio and nothing else.",
            "model_structure": "SIMULATED (coh2.map_table, 8 draws)"})
    prereg("Q51C", ("none", None),
           "Does correcting the SHAPE change ACCURACY? A level table with the "
           "right spread and the wrong structure may be easier or harder to "
           "decode than a correct one, and nobody has checked which.",
           "the paired accuracy difference between the baseline and the "
           "corrected contrast vector, measured at the SOLID-STATE bracket "
           "(Q49) rather than at the historic anchor, with its sem over draws "
           "and the +-2 sem rule. Report DIRECTION and MAGNITUDE. If it moves "
           "materially, every accuracy number in fourteen sessions inherits "
           "it and that is stated as the consequence.",
           {"accuracy": S13_MARKS["accuracy"],
            "s_b": "the SOLID-STATE bracket (Q49B) -- the corrected axis",
            "pairing": "cell-for-cell over (pool, draw, site), sem over draws"})
    prereg("Q51D", ("le", DPRIME_MARGIN),
           "THE STRUCTURAL VALIDATION GATE. Does the corrected model reproduce "
           "the published pairwise d' vector within a stated margin? This "
           "validation has failed twice (Q40C at 16.02 against 2.0, and Q44E's "
           "attribution). A pass here would be the project's FIRST structural "
           "external validation.",
           "metric = the worst pairwise d' fold error under the BEST corrected "
           "contrast vector, gated at Q40C's own margin of 2.0 so the bar is "
           "not moved to meet the result. Control = the baseline BASE_C's "
           "worst fold error. Reported with the scale/shape split beside it: a "
           "pass achieved purely by rescaling would not be a structural "
           "validation and is called out as such.",
           {"gate": "2.0, IMPORTED UNCHANGED from Q40C -- not chosen here",
            "corrected_vector": "the best of {baseline, sign flip} on the "
                                "ordering score; no vector is FITTED to the "
                                "d' data, which would make the validation "
                                "circular",
            "published_dprime": "EXTERNAL EVIDENCE (Venta 2013)"})


# ---------------------------------------------------------------------------
def q51a():
    """Run the sign flip: validation AND accuracy."""
    t0 = time.time()
    guard = assert_baseline_identical()
    ss = ss_bracket()[0]
    b_live = float(np.sqrt(ss[0] * ss[1]))          # geometric mid, solid-state
    s_b_live = s_b_of(b_live)

    val = {}
    for name in ("baseline", "sign_flip"):
        cv = VARIANTS[name]["c_vec"]
        model, pub, orders, sig = _model_dprime(cv)
        val[name] = {
            "contrast_vector": {b: float(v) for b, v in zip(BASES, cv)},
            "model_dprime": model,
            "reported_dprime": pub["pairwise_dprime"],
            "homopolymer_levels_draw0": homopolymer_levels(LIVE_W, 0, cv),
            "orderings": orders,
            "n_pair_orderings_correct":
                orders["mean_pair_orderings_correct_PINNED_convention"],
            **_pair_ordering_score(model, pub["pairwise_dprime"]),
            **_fold(model, pub["pairwise_dprime"]),
        }

    arms, rows = {}, []
    for name in ("baseline", "sign_flip"):
        for c in COVERAGES:
            jobs = jobs51(f"Q51A_{name}_c{c}", name,
                          dict(boost=float(b_live)), arm=ARM, c=int(c),
                          pools=POOLS, draws=DRAWS, sites=SITES)
            rr = run51(jobs, f"Q51A {name} c={c}")
            arms[(name, c)] = rr
            a = agg45(rr) or {}
            rows.append({"variant": name, "coverage": int(c),
                         "boost": b_live, "s_b": s_b_live, **a})
            checkpoint(f"Q51A_{name}_c{c}", {"n": len(rr), "acc": a.get("acc")})
            log(f"      [Q51A] {name} c={c} -> "
                f"{a.get('acc', float('nan')):.4f} (single-read "
                f"{a.get('single_read_acc', float('nan')):.4f})")

    pairs = {}
    for c in COVERAGES:
        p = paired(arms[("baseline", c)], arms[("sign_flip", c)])
        if p:
            p["verdict"] = ("MOVES" if abs(p["mean"]) > 2 * max(
                p["sem_over_draws"], 1e-12) else
                "INVARIANT within +-2 sem")
            p["vs_combined_sampling_sd"] = float(abs(p["mean"]) / COMBINED_SD)
        pairs[c] = p

    moved = any(p and p["verdict"] == "MOVES" for p in pairs.values())
    o_base = val["baseline"]["n_pair_orderings_correct"]
    o_flip = val["sign_flip"]["n_pair_orderings_correct"]
    detail = {
        "map_builder_guard": guard,
        "measured_at": {"boost": b_live, "s_b": s_b_live,
                        "why": "the geometric mid of the SOLID-STATE bracket "
                               "(Q49B), not the historic x3 and not the "
                               "derived 0.9518 -- the flip must be tested "
                               "where the device actually is"},
        "validation": val,
        "accuracy_rows": rows,
        "paired_accuracy_difference_flip_minus_baseline": pairs,
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "combined_sampling_sd": COMBINED_SD,
        "the_sign_convention_is_pinned_not_chosen": {
            "convention": SIGN_CONVENTION,
            "why_it_had_to_be_pinned_first": (
                "the sign flip and the sign convention are the SAME degree of "
                "freedom: counting pair orderings under the opposite "
                "convention gives exactly the count the flip gives under the "
                "correct one. So 'does the flip fix the ordering?' is "
                "unanswerable until the convention is fixed by something "
                "other than preference. It is fixed here by reading "
                "`mchannel`'s trace equation."),
            "consequence_for_the_carry_forward_claim": (
                "Q44A reported 1/3 pair orderings as-is and 2/3 under a flip, "
                "using `(dz > 0) == (b_x > b_y)` -- i.e. counting a match when "
                "a HIGHER level goes with a LARGER blockade. Its own prose "
                "states the opposite convention ('a base with a HIGH contrast "
                "blocks LESS'), which is the one the simulator implements. "
                "Under the pinned convention the two counts SWAP -- so the "
                "labels 'as-is' and 'flipped' were attached to each other's "
                "numbers. THE CONCLUSION SURVIVES UNCHANGED: the flip is "
                "still the better vector, by 2.42/3 against 0.58/3 rather "
                "than 2/3 against 1/3. Both counts are reported here with "
                "the per-pair arithmetic shown so a reader can check it "
                "rather than take either on trust."),
            "pinned_counts_out_of_3": {
                k: val[k]["orderings"][
                    "mean_pair_orderings_correct_PINNED_convention"]
                for k in val},
            "opposite_convention_counts_out_of_3": {
                k: val[k]["orderings"][
                    "mean_pair_orderings_correct_opposite_convention"]
                for k in val},
        },
        "THE_TWO_RESULTS_KEPT_APART": {
            "validation": (
                f"under the PINNED sign convention the sign flip takes the "
                f"mean pairwise blockade-ordering score from {o_base:.2f}/3 to "
                f"{o_flip:.2f}/3, the fraction of draws reproducing the full "
                f"published order from "
                f"{val['baseline']['orderings']['frac_draws_full_order_correct_PINNED']:.0%} "
                f"to "
                f"{val['sign_flip']['orderings']['frac_draws_full_order_correct_PINNED']:.0%}, "
                f"and the worst d' fold error from "
                f"{val['baseline']['worst_fold_error']:.2f} to "
                f"{val['sign_flip']['worst_fold_error']:.2f}. The "
                f"SPACING-rank statistic is invariant to the flip by "
                f"construction and is reported separately for that reason."),
            "accuracy": (
                "the flip is "
                + ("NOT accuracy-invariant -- it moves accuracy by more than "
                   "2 sem, so the level table's STRUCTURE is worth accuracy "
                   "and every number in fourteen sessions inherits the "
                   "difference. Q51C quantifies it."
                   if moved else
                   "accuracy-INVARIANT within +-2 sem at every coverage "
                   "measured, which is what Q44B predicted and what makes the "
                   "flip a free correction: it fixes the external validation "
                   "without moving any accuracy number.")),
        },
        "why_this_had_to_be_measured": (
            "Q39D's channel/decoder 2x2 was a null BY CONSTRUCTION until "
            "`sigma_scale` was added -- the most dangerous kind of passing "
            "audit. 'Expected invariant' is a hypothesis in this project, not "
            "a fact, and it is measured on 8 pools x 8 draws x 4 sites "
            "rather than argued."),
    }
    detail["reading"] = (detail["THE_TWO_RESULTS_KEPT_APART"]["validation"]
                         + " On accuracy: "
                         + detail["THE_TWO_RESULTS_KEPT_APART"]["accuracy"])
    record("Q51A", "Q51", float(o_flip), float(o_base), detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           sd_draw=next((r.get("sd_over_draws") for r in rows), None),
           sd_pool=next((r.get("sd_over_pools") for r in rows), None),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q51b():
    """The remaining structural error: ordering and spacing, not spread."""
    t0 = time.time()
    a = _raw("Q51A") or {}
    pub = _published()
    out = {}
    for name in ("baseline", "sign_flip"):
        cv = VARIANTS[name]["c_vec"]
        per_draw = []
        for dr in DRAWS:
            lv = homopolymer_levels(LIVE_W, int(dr), cv)
            sub = {b: lv[b] for b in VENTA_SUBSET}
            # scale-free spacing: the two gaps of the three ordered points
            # THE PINNED CONVENTION. A higher level is a higher current is a
            # SMALLER blockade (`SIGN_CONVENTION`), so the model's BLOCKADE
            # order is its level order REVERSED. Comparing level-descending
            # against blockade-descending would be comparing the model's
            # cleanest reads with the published deepest blocks, and it is the
            # exact mistake that made Q44A's as-is/flipped labels swap.
            vals = np.array([sub[b] for b in VENTA_SUBSET])
            blockade_proxy = -vals
            pv = np.array([pub["dI_nA"][b] for b in VENTA_SUBSET])
            o_m = list(np.argsort(-blockade_proxy))
            o_p = list(np.argsort(-pv))
            sm = np.sort(blockade_proxy)[::-1]
            sp = np.sort(pv)[::-1]
            ratio_m = float((sm[0] - sm[1]) / max(sm[1] - sm[2], 1e-12))
            ratio_p = float((sp[0] - sp[1]) / max(sp[1] - sp[2], 1e-12))
            rho = (float(np.corrcoef(np.argsort(np.argsort(blockade_proxy)),
                                     np.argsort(np.argsort(pv)))[0, 1])
                   if np.std(vals) > 0 else None)
            per_draw.append({
                "draw": int(dr), "levels": sub,
                "sign_convention": SIGN_CONVENTION,
                "model_BLOCKADE_order_high_to_low":
                    [VENTA_SUBSET[i] for i in o_m],
                "published_order_high_to_low": [VENTA_SUBSET[i] for i in o_p],
                "order_matches": bool(o_m == o_p),
                "model_spacing_ratio": ratio_m,
                "published_spacing_ratio": ratio_p,
                "spacing_fold_error": float(max(ratio_m / max(ratio_p, 1e-12),
                                                ratio_p / max(ratio_m, 1e-12))),
                "rank_correlation": rho})
        ok = [d for d in per_draw if d["order_matches"]]
        out[name] = {
            "per_draw": per_draw,
            "frac_draws_with_correct_order": len(ok) / max(len(per_draw), 1),
            "mean_rank_correlation": float(np.mean(
                [d["rank_correlation"] for d in per_draw
                 if d["rank_correlation"] is not None] or [np.nan])),
            "median_spacing_fold_error": float(np.median(
                [d["spacing_fold_error"] for d in per_draw])),
        }

    # which k-mer CLASSES are mis-ordered -- the part the 3-point published
    # comparison cannot reach, reported as a model-internal structure audit
    cls = {}
    for name in ("baseline", "sign_flip"):
        cv = np.asarray(VARIANTS[name]["c_vec"], dtype=np.float64)
        t = np.asarray(signed_map_table(
            LIVE_W, {"kind": "s10", "draw": 0, "rho": 0.55, "mode": "gauss",
                     "spread_bases": 0.9, "center_frac": 0.5}, cv),
            dtype=np.float64).ravel()
        from src.reg.levels import kmer_bases
        kb = kmer_bases(LIVE_W)
        gc = (kb == 1).sum(1) + (kb == 2).sum(1)
        purine = (kb == 0).sum(1) + (kb == 2).sum(1)
        hp = np.array([len(set(row.tolist())) == 1 for row in kb])
        cls[name] = {
            "mean_level_by_GC_count": {int(g): float(t[gc == g].mean())
                                       for g in sorted(set(gc.tolist()))},
            "mean_level_by_purine_count": {int(p): float(t[purine == p].mean())
                                           for p in sorted(set(purine.tolist()))},
            "mean_level_homopolymers": float(t[hp].mean()),
            "mean_level_non_homopolymers": float(t[~hp].mean()),
            "sd_homopolymers": float(t[hp].std()),
            "sd_non_homopolymers": float(t[~hp].std()),
            "correlation_level_with_GC": float(np.corrcoef(t, gc)[0, 1]),
            "correlation_level_with_purine": float(np.corrcoef(t, purine)[0, 1]),
        }

    detail = {
        "the_hard_limit_on_this_comparison": (
            "Venta reports THREE homopolymer amplitudes (poly-A, poly-C, "
            "poly-T). Three points support exactly one ordering test and one "
            "spacing ratio, and nothing else. Rank correlation over three "
            "points takes only the values -1, -0.5, +0.5 and +1, so it is "
            "reported but it is a weak statistic and it is labelled as one. "
            "Everything below the published block is a MODEL-INTERNAL "
            "structure audit and is not external validation -- it is stated "
            "here so it can never be quoted as one."),
        "against_the_published_three_points": out,
        "model_internal_kmer_class_structure": cls,
        "which_kmer_classes_are_mis_ordered": (
            "cannot be determined from three homopolymers. What CAN be said: "
            "the model's level is dominated by a purine/pyrimidine axis "
            "(BASE_C puts A and G positive, C and T negative), so its k-mer "
            "classes order by purine content, and the published data does not "
            "have the resolution to confirm or refute that. A published 6-mer "
            "table -- which is a download rather than an experiment -- would "
            "settle it in an afternoon and is the single cheapest structural "
            "validation available to this project."),
        "what_would_settle_it": (
            "download one published k-mer level table, rank-correlate it "
            "against `coh2.map_table` at w = 4-6, and report the correlation "
            "and the worst-ordered k-mer classes. $0, no hardware, no bench. "
            "It has not been done in fourteen sessions and it is the highest "
            "value-per-dollar item on the whole list."),
        "not_run": [] if a else ["Q51A"],
    }
    detail["reading"] = (
        f"Against the three published homopolymers: the BASELINE contrast "
        f"vector reproduces the blockade order on "
        f"{out['baseline']['frac_draws_with_correct_order']:.0%} of draws with "
        f"median spacing fold error "
        f"{out['baseline']['median_spacing_fold_error']:.2f}; the SIGN FLIP "
        f"reproduces it on {out['sign_flip']['frac_draws_with_correct_order']:.0%} "
        f"with median spacing fold error "
        f"{out['sign_flip']['median_spacing_fold_error']:.2f}. THREE POINTS IS "
        f"THE LIMIT OF THIS TEST. The remaining structure -- which k-mer "
        f"classes are mis-ordered -- needs a published k-mer table, which is a "
        f"$0 download and has never been done.")
    record("Q51B", "Q51", None, None, detail,
           rows=out["sign_flip"]["per_draw"], no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q51c():
    """Does correcting the shape change accuracy? Direction and magnitude."""
    t0 = time.time()
    a = _raw("Q51A") or {}
    pairs = a.get("paired_accuracy_difference_flip_minus_baseline") or {}
    rows = a.get("accuracy_rows") or []
    out = []
    for k, p in sorted(pairs.items(), key=lambda kv: int(kv[0])):
        if not p:
            continue
        base = next((r["acc"] for r in rows
                     if r["variant"] == "baseline" and r["coverage"] == int(k)),
                    None)
        flip = next((r["acc"] for r in rows
                     if r["variant"] == "sign_flip"
                     and r["coverage"] == int(k)), None)
        out.append({
            "coverage": int(k),
            "baseline_acc": base, "corrected_acc": flip,
            "paired_difference": p.get("mean"),
            "sem_over_draws": p.get("sem_over_draws"),
            "n_draws": p.get("n_draws"), "n_cells": p.get("n_cells"),
            "frac_cells_improved": p.get("frac_cells_positive"),
            "verdict": p.get("verdict"),
            "in_units_of_the_combined_sampling_sd":
                p.get("vs_combined_sampling_sd"),
            "direction": (None if p.get("mean") is None else
                          "the CORRECTED table decodes BETTER"
                          if p["mean"] > 0 else
                          "the CORRECTED table decodes WORSE"),
        })
    biggest = max((abs(r["paired_difference"]) for r in out
                   if r["paired_difference"] is not None), default=None)
    material = bool(biggest is not None and biggest > COMBINED_SD)
    detail = {
        "rows": out,
        "largest_absolute_shift": biggest,
        "combined_sampling_sd": COMBINED_SD,
        "is_it_material": material,
        "THE_CONSEQUENCE": (
            f"the shape correction moves accuracy by at most "
            f"{'-' if biggest is None else f'{biggest:.4f}'}, which is "
            + ("LARGER than the combined sampling sd "
               f"({COMBINED_SD:.5f}). EVERY ACCURACY NUMBER IN FOURTEEN "
               "SESSIONS INHERITS THIS: they were all measured on a level "
               "table whose structure is now known to be wrong in a way that "
               "is worth accuracy. The inherited shift is signed and its sign "
               "is reported per coverage above."
               if material else
               f"SMALLER than the combined sampling sd ({COMBINED_SD:.5f}). "
               "The level table's structure is wrong in a way that is worth "
               "EXTERNAL VALIDATION but is NOT worth accuracy: a table with "
               "the right spread and the wrong structure decodes the same as "
               "a correct one, because the decoder is given whichever table "
               "the simulator used and the table's degeneracy statistics are "
               "unchanged in distribution. No previous accuracy number needs "
               "restating on this account -- they need restating on the s_b "
               "account (Q49C) instead.")),
        "why_a_wrong_table_can_decode_identically": (
            "the decoder is not given the TRUE table -- it is given the SAME "
            "table the simulator used. What decides accuracy is the table's "
            "degeneracy structure (how many k-mers sit within a noise sigma of "
            "each other), and the sign flip preserves the additive/"
            "idiosyncratic budget exactly, so it preserves that structure in "
            "distribution. What it does NOT preserve is which PHYSICAL base "
            "sits where, which is exactly what an external validation tests "
            "and exactly what accuracy is blind to. That asymmetry is the "
            "whole reason a model can fail validation twice while its accuracy "
            "numbers stay reproducible."),
        "not_run": [] if a else ["Q51A"],
    }
    detail["reading"] = detail["THE_CONSEQUENCE"]
    record("Q51C", "Q51", biggest, COMBINED_SD, detail, rows=out,
           no_artefact_check=True, lower_is_better=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q51d():
    """THE GATE: does the corrected model reproduce the published d' vector?"""
    t0 = time.time()
    a = _raw("Q51A") or {}
    val = a.get("validation") or {}
    if not val:
        val = {}
        for name in ("baseline", "sign_flip"):
            model, pub, orders, _s = _model_dprime(VARIANTS[name]["c_vec"])
            val[name] = {"model_dprime": model,
                         "reported_dprime": pub["pairwise_dprime"],
                         "orderings": orders,
                         "n_pair_orderings_correct": orders[
                             "mean_pair_orderings_correct_PINNED_convention"],
                         **_pair_ordering_score(model, pub["pairwise_dprime"]),
                         **_fold(model, pub["pairwise_dprime"])}
    # the CORRECTED vector is chosen on the ORDERING score under the PINNED
    # sign convention, which is a different statistic from the gated fold
    # error -- choosing it on the fold error would make the validation
    # circular, and that is stated rather than avoided
    best = max(val, key=lambda k: (
        val[k]["n_pair_orderings_correct"],
        (val[k].get("orderings") or {}).get(
            "frac_draws_full_order_correct_PINNED", 0.0)))
    m = float(val[best]["worst_fold_error"])
    ctl = float(val["baseline"]["worst_fold_error"])
    passes = bool(m <= DPRIME_MARGIN)
    by_scale = bool(val[best]["frac_removable_by_scale"] > 0.8)
    detail = {
        "gate": ["le", DPRIME_MARGIN],
        "gate_provenance": "2.0, IMPORTED UNCHANGED from Q40C. The bar was "
                           "set by the item that failed, not by this one.",
        "corrected_vector_chosen": best,
        "how_it_was_chosen": "on the ORDERING score, which is a different "
                             "statistic from the gated fold error. Choosing "
                             "it on the fold error would fit the vector to "
                             "the gate and make the validation circular.",
        "per_variant": val,
        "metric_worst_fold_error": m,
        "control_baseline_worst_fold_error": ctl,
        "improvement_factor": float(ctl / max(m, 1e-12)),
        "PASSES_THE_GATE": passes,
        "is_the_pass_structural": (
            None if not passes else (not by_scale)),
        "scale_vs_shape_at_the_corrected_vector": {
            "frac_removable_by_scale": val[best]["frac_removable_by_scale"],
            "frac_irreducible_shape": val[best]["frac_irreducible_shape"],
            "reading": "a pass achieved when the fold error is almost entirely "
                       "removable by a pure scale is a pass on the "
                       "PARAMETER, not on the structure. Only a pass with a "
                       "substantial shape component left standing is a "
                       "structural validation."},
        "the_history": (
            "Q40C: worst pairwise d' fold error 16.02 against a gate of 2.0, "
            "NOT REPRODUCED. Q44E: 61% of the log fold error is scale-free "
            "shape, so no parameter can fix it. This item is the third "
            "attempt and the first that changes the SHAPE rather than a "
            "parameter."),
        "what_a_pass_would_mean": (
            "the project's FIRST structural external validation: the model's "
            "level table would reproduce a published pairwise discrimination "
            "vector it was not fitted to. That is a much stronger claim than "
            "any accuracy number, because accuracy is measured against the "
            "model's own ground truth and this is not."),
        "what_a_fail_means": (
            "the sign of BASE_C was one structural error and not the only "
            "one. The next step is NOT another parameter: it is Q51B's $0 "
            "download of a published k-mer table and a rank correlation "
            "against `coh2.map_table`."),
        "caveat_carried_forward": (
            "the published d' vector is computed from Venta's quoted means and "
            "+- figures whose KIND is not stated. If they are sem rather than "
            "event-to-event sd, every reported d' is too LARGE by "
            "sqrt(n_events) and this gate is being scored against a moving "
            "target. That caveat has been on every d' number since Q40C and it "
            "is not resolved here."),
    }
    detail["reading"] = (
        f"The corrected contrast vector ({best}) gives a worst pairwise d' "
        f"fold error of {m:.2f} against a gate of {DPRIME_MARGIN:.1f} and a "
        f"baseline of {ctl:.2f} -- "
        f"{'PASS' if passes else 'FAIL'}. "
        + ("This is the project's first structural external validation."
           if (passes and not by_scale) else
           "The pass is mostly removable by a pure scale, so it is a pass on "
           "the parameter and not on the structure."
           if passes else
           f"{val[best]['frac_irreducible_shape']:.0%} of what is left is "
           f"scale-free shape, so the sign of BASE_C was one structural error "
           f"and not the only one. Q51B names the $0 next step."))
    record("Q51D", "Q51", m, ctl, detail, lower_is_better=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q51A", what="RUN THE BASE_C SIGN FLIP: validation d' AND "
                             "accuracy, 8 pools x 8 draws",
             fn=q51a, register=register, max_reads=5, est_s=5400,
             gates=["Q51A"]),
        dict(id="Q51B", what="the remaining structural error: ordering and "
                             "spacing against the published points",
             fn=q51b, register=register, max_reads=0, est_s=180,
             gates=["Q51B"]),
        dict(id="Q51C", what="does correcting the shape change ACCURACY -- "
                             "direction and magnitude",
             fn=q51c, register=register, max_reads=0, est_s=120,
             gates=["Q51C"], needs=["Q51A"]),
        dict(id="Q51D", what="THE STRUCTURAL VALIDATION GATE: the corrected "
                             "model against the published d' vector",
             fn=q51d, register=register, max_reads=0, est_s=180,
             gates=["Q51D"], needs=["Q51A"]),
    ]
