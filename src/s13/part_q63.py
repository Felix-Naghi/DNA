"""Q63 -- VALIDATE AGAINST FENG ET AL.

The project's external validations have failed twice. This is a harder and a
better target: an EXPERIMENTAL result, in the material this brief proposes, from
a rig with no enzyme in it.

  Q63A  configure the model to Feng's reported rig: single-layer MoS2, an
        ionic-liquid viscosity gradient, their reported translocation regime,
        FREE single nucleotides.
  Q63B  GATE: four separable current levels at their reported conditions.
  Q63C  the sensitivity range -- how far can s_b, w_eff and the noise move
        before the target stops reproducing? A validation that passes under any
        parameter value constrains nothing, and B3 already showed one that
        survived a boost of /300.
  Q63D  THE GAP THAT MATTERS. Feng detected FREE NUCLEOTIDES in transient
        residence. Quantify what changes for a THREADED POLYMER: continuous
        occupancy, neighbour effects even at a 1-base head, and no discrete
        residence events. State the accuracy cost of that transition
        explicitly. This is the difference between their result and this
        project's goal and it must not be glossed.

THE CAVEAT, CARRIED ON EVERY ROW: Feng et al. detected nucleotides
STATISTICALLY -- single free nucleotides in transient residence -- NOT de-novo
sequencing of a threaded polymer. Nothing in this item may be cited as evidence
of sequencing. What a PASS here establishes is that four-base ionic
discrimination is achievable in a 2D solid-state pore, which is a real but much
weaker claim, and Q63D is the price of the difference.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell60 import (FENG, IONIC_LIQUIDS, L_from_w, TWO_D, agg45,
                            assert_two_d_matches_anchor, class_pore_kw60,
                            jobs60, level_stats, run60, screen, snr_to_s_b,
                            viscosity_brake, workers_for_w)
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, SEED, checkpoint,
                              log, prereg, record, verdict_vs_gate)

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(2))
COVERAGES = (1, 20)

# Feng's rig, as this model can express it. Every field marked.
FENG_RIG = {
    "membrane": "single-layer MoS2",
    "membrane_nm": TWO_D["membrane_nm"],
    "w_eff": 1,
    "analyte": "FREE single nucleotides (not a threaded polymer)",
    "brake": "room-temperature-ionic-liquid viscosity gradient",
    "v_bases_range": (float(FENG["translocation_nt_per_ms"][0] * 1e3),
                      float(FENG["translocation_nt_per_ms"][1] * 1e3)),
    "detection": "STATISTICAL identification of all four nucleotides from "
                 "current signatures during transient residence",
    "mark": FENG["mark"],
}

# how many samples a single transient residence event contributes. ASSUMED and
# swept: this is the quantity that converts an instantaneous noise density into
# the per-EVENT noise their statistics actually see, and it is the single
# largest unstated number in the comparison.
EVENT_SAMPLES = (1, 4, 16, 64, 256)
N_MC_EVENTS = 200000
DMIN_SEPARABLE = 2.0

# how much of the molecule's path is in the viscous phase. 0.0 is a purely
# aqueous cell with no brake at all; 1.0 is the neat ionic liquid, which brakes
# hardest and costs the most signal. A GRADIENT is somewhere between, and the
# whole point of sweeping it is that this project cannot know where Feng's cell
# sat -- so a conclusion drawn at one value only would be an artefact of that
# choice. ASSUMED, SWEPT.
VISC_FRACTIONS = (0.0, 0.10, 0.25, 0.50, 1.00)


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _feng_spec(s_b=None, w=1, i_white_amp=None, v_bases=None,
               fraction_viscous=1.0):
    """The Feng configuration as a pore spec."""
    liq = IONIC_LIQUIDS["candidates"][0]           # the low-viscosity RTIL
    vb = viscosity_brake(liq["viscosity_cP"], liq["conductivity_mS_cm"],
                         fraction_viscous)
    spec = dict(pore_class="two_d", w=int(w), L_eff_nm=L_from_w(int(w)),
                i_open_scale=float(vb["i_open_scale"]))
    if s_b is not None:
        spec["s_b"] = float(s_b)
    if i_white_amp is not None:
        spec["i_white_amp"] = float(i_white_amp)
    if v_bases is not None:
        spec["override"] = dict(v_bases=float(v_bases))
    return spec, vb


def four_level_separability(s_b: float, w: int = 1, n_samples: int = 16,
                            i_white_amp: float = None, v_bases: float = None,
                            draw: int = 0, fraction_viscous: float = 1.0
                            ) -> dict:
    """Are the four single-nucleotide levels separable, and by how much?

    The level table at w = 1 has exactly four entries, standardised to unit
    spread, so `sigma_level * lv` is the four current levels in pA. A transient
    residence event contributes `n_samples` samples, so the per-EVENT noise is
    the in-band rms divided by sqrt(n_samples). Separability is then a property
    of the four means and that per-event noise, and the four-way classification
    accuracy is a Monte-Carlo over the same numbers.
    """
    from src.s12.coh2 import map_spec, map_table
    spec, vb = _feng_spec(s_b=s_b, w=w, i_white_amp=i_white_amp,
                          v_bases=v_bases,
                          fraction_viscous=float(fraction_viscous))
    sc = screen(spec)
    if sc.get("band_inverted"):
        return {"s_b": float(s_b), "w_eff": int(w),
                "n_event_samples": int(n_samples),
                "fraction_in_viscous_phase": float(fraction_viscous),
                "n_separable_levels": 0, "four_separable": False,
                "four_way_accuracy": None, "shuffled_control": None,
                "min_gap_in_sigma": None,
                "band_inverted": True,
                "why_unreadable": sc.get("why_unreadable"),
                "i_open_scale": float(vb["i_open_scale"]),
                "slowdown": float(vb["slowdown_factor"]),
                "v_bases": float(sc["v_bases"]),
                "criterion": "not evaluated: the acquisition cannot represent "
                             "the trace at this speed"}
    lv = map_table(1, dict(map_spec("s10", int(draw), 0.55)))
    sigma_level = float(sc["sigma_level_pA"])
    mu = lv * sigma_level                                   # pA
    sigma_ev = float(sc["total_rel"]) * sigma_level / np.sqrt(max(n_samples, 1))
    order = np.sort(mu)
    gaps = np.diff(order)
    n_sep = int(1 + np.sum(gaps >= DMIN_SEPARABLE * sigma_ev))
    # Monte-Carlo 4-way classification of single events, and its control
    rng = np.random.default_rng(SEED + 7717 * int(w) + int(draw))
    true = rng.integers(0, 4, N_MC_EVENTS)
    obs = mu[true] + rng.normal(0.0, sigma_ev, N_MC_EVENTS)
    pred = np.argmin(np.abs(obs[:, None] - mu[None, :]), axis=1)
    acc = float(np.mean(pred == true))
    sh = true.copy()
    rng.shuffle(sh)
    ctrl = float(np.mean(pred == sh))
    return {"s_b": float(s_b), "w_eff": int(w), "n_event_samples": int(n_samples),
            "fraction_in_viscous_phase": float(fraction_viscous),
            "band_inverted": False,
            "sigma_level_pA": sigma_level,
            "sigma_per_event_pA": sigma_ev,
            "level_means_pA": [float(x) for x in mu],
            "sorted_gaps_pA": [float(x) for x in gaps],
            "gaps_in_sigma": [float(g / max(sigma_ev, 1e-12)) for g in gaps],
            "min_gap_in_sigma": float(gaps.min() / max(sigma_ev, 1e-12)),
            "n_separable_levels": n_sep,
            "four_separable": bool(n_sep >= 4),
            "four_way_accuracy": acc, "shuffled_control": ctrl,
            "i_open_scale": float(vb["i_open_scale"]),
            "slowdown": float(vb["slowdown_factor"]),
            "total_rel": float(sc["total_rel"]),
            "i_dc_pA": float(sc["i_dc_pA"]),
            "v_bases": float(sc["v_bases"]),
            "criterion": f"two levels are separable when their gap is at least "
                         f"{DMIN_SEPARABLE} per-event sigma. Four separable "
                         f"levels means all three consecutive gaps clear it."}


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q63A", ("none", None),
           "Configure the model to Feng's reported rig -- single-layer MoS2, an "
           "ionic-liquid viscosity gradient, their reported translocation "
           "regime, free single nucleotides -- and report the configuration "
           "with every field's provenance before anything is scored against it.",
           "one block with the membrane, the reading head implied by its "
           "thickness, the electrolyte and its conductivity penalty, the "
           "translocation speed range, the resulting samples per residence "
           "event, the noise budget, and the s_b used with its source. No gate: "
           "this item states what is being validated against what.",
           {"rig": FENG["mark"],
            "translocation": FENG["translocation_note"],
            "brake": IONIC_LIQUIDS["mark"],
            "s_b": "the 2D bracket (Q60D) -- SIMULATED-SOURCE, NEEDS "
                   "VERIFICATION. Feng's paper is EXPERIMENTAL but this "
                   "project has no s_b FROM it, which is the honest position: "
                   "the validation target is the four-level separability, not "
                   "the parameter.",
            "event_samples": "ASSUMED and SWEPT (1-256). The largest unstated "
                             "number in the comparison: it converts a noise "
                             "DENSITY into the per-event noise their statistics "
                             "see."})
    prereg("Q63B", ("ge", 4.0),
           "Does the model reproduce four-way nucleotide discrimination at "
           "Feng's reported conditions? GATE: FOUR SEPARABLE CURRENT LEVELS.",
           "at the Q63A configuration, compute the four single-nucleotide level "
           "means from the model's own w = 1 level table, the per-event noise "
           "from the model's own noise budget divided by sqrt(samples per "
           "event), and count how many of the four levels are separable at a "
           "2-sigma gap criterion. The metric is the NUMBER OF SEPARABLE "
           "LEVELS and the gate is 4. A Monte-Carlo four-way classification "
           "accuracy and its shuffled control are reported beside it so that a "
           "bare count cannot hide a marginal separation. The gate is "
           "registered before the computation runs and is not moved.",
           {"level_table": "the model's OWN w = 1 table, standardised as every "
                           "other item's is",
            "noise": "the model's OWN in-band noise budget at the 2D "
                     "configuration",
            "event_samples": "ASSUMED, SWEPT -- the gate is reported at every "
                             "value so a pass that needs 256 samples per event "
                             "is visible as such",
            "accuracy": "MONTE-CARLO over the four level means, with a "
                        "shuffled-label control"})
    prereg("Q63C", ("none", None),
           "The sensitivity range: how far can s_b, w_eff and the noise move "
           "before the target stops reproducing? A validation that passes under "
           "any parameter value constrains nothing -- B3 survived a boost of "
           "/300 and was therefore worthless as evidence.",
           "sweep s_b over three decades, w_eff over 1-7 and the front-end "
           "noise over 0.02-1.0 pA/rtHz, and report the region in which four "
           "levels remain separable. Report the WIDTH of that region explicitly "
           "and state whether the validation constrains anything: if it passes "
           "over the whole swept range the correct conclusion is that the test "
           "is vacuous, and that conclusion is to be recorded rather than "
           "avoided.",
           {"sweep": "three axes, each spanning the full plausible range",
            "verdict": "the WIDTH is the finding, not the pass"})
    prereg("Q63D", ("none", None),
           "THE GAP THAT MATTERS. Feng detected FREE NUCLEOTIDES in transient "
           "residence. Quantify what changes for a THREADED POLYMER: continuous "
           "occupancy, neighbour effects even at a 1-base head, and no discrete "
           "residence events. State the accuracy cost explicitly.",
           "three measured components at the same 2D configuration. (i) "
           "EVENT AVERAGING: the four-way accuracy of a free nucleotide with "
           "N samples averaged, against the per-base accuracy of a threaded "
           "polymer at the same speed, where no per-event baseline exists. "
           "(ii) NEIGHBOURS: a threaded polymer puts bases on both sides of the "
           "constriction even when the head is nominally one base, so the same "
           "s_b is run through a 3-base channel with the model's own peaked "
           "profile and the difference is the neighbour cost. (iii) OCCUPANCY: "
           "the de-novo consensus accuracy of the threaded case at coverage 1 "
           "and 20, which is the project's actual goal, against the free-"
           "nucleotide four-way number. Report the total accuracy cost of the "
           "transition as a single signed number with its components. "
           "PREDICTION: the transition costs more than the four-level "
           "separability is worth, i.e. a configuration that passes Q63B fails "
           "the threaded task -- which is exactly why Feng's result may not be "
           "cited as evidence of sequencing.",
           {"free_nucleotide": "MONTE-CARLO over the four level means, the same "
                               "computation Q63B gates on",
            "threaded": S13_MARKS["accuracy"],
            "neighbours": "MEASURED by running the SAME s_b through a 3-base "
                          "channel with the model's own constriction profile",
            "skips": "NOT MODELLED. The motion models in this tree advance "
                     "exactly one base per step, and a real transit at Feng's "
                     "speeds skips constantly. Every number here is therefore "
                     "an UPPER BOUND on the threaded case and the gap is a "
                     "LOWER BOUND."})


# ---------------------------------------------------------------------------
def q63a():
    """The rig, stated before anything is scored against it."""
    t0 = time.time()
    guard = assert_two_d_matches_anchor()
    from src.s13.part_q60 import two_d_points
    pts, src = two_d_points()
    s_b = float(pts[len(pts) // 2])
    rows = []
    for v in FENG_RIG["v_bases_range"]:
        for frac in (0.5, 1.0):
            spec, vb = _feng_spec(s_b=s_b, w=1, v_bases=float(v),
                                  fraction_viscous=frac)
            sc = screen(spec)
            rows.append({
                "v_bases_unbraked": float(v),
                "fraction_in_viscous_phase": frac,
                "slowdown": vb["slowdown_factor"],
                "i_open_scale": vb["i_open_scale"],
                "v_bases_after_the_brake":
                    float(v) / max(vb["slowdown_factor"], 1e-12),
                "samples_per_base_at_16kHz": sc["samples_per_base"],
                "i_dc_pA": sc["i_dc_pA"],
                "sigma_level_pA": sc["sigma_level_pA"],
                "noise_to_level": sc["total_rel"],
                "snr_model": sc["snr_model"]})
    detail = {
        "pore_builder_guard": guard,
        "FENG_RIG": FENG_RIG,
        "external_evidence": FENG,
        "s_b_used": s_b, "s_b_points": pts, "s_b_source": src,
        "s_b_mark": "SIMULATED-SOURCE (Q60D MoS2 SNR inversion), NEEDS "
                    "VERIFICATION",
        "electrolyte": IONIC_LIQUIDS["candidates"][0],
        "rows": rows,
        "event_samples_sweep": list(EVENT_SAMPLES),
        "THE_ACQUISITION_PROBLEM": (
            "at Feng's reported 3e6-5e7 bases/s a 16 kHz acquisition gives "
            "3e-4 to 5e-3 samples per base -- i.e. the BOM rig would not see "
            "individual bases at all. Their measurement is of FREE nucleotides "
            "whose residence in the pore is a discrete event much longer than "
            "one base's transit, which is why it works and why it is not "
            "sequencing. The samples-per-EVENT sweep (1-256) is the honest "
            "parameterisation of that difference, and it is ASSUMED."),
        "what_is_being_validated": (
            "FOUR-LEVEL SEPARABILITY of single nucleotides in a 2D pore. NOT "
            "sequencing, NOT de-novo accuracy, NOT a threaded polymer. Q63D "
            "prices the distance to the thing this project actually wants."),
        "why_this_target_is_harder_than_the_previous_two": (
            "the previous external validations were against numbers this "
            "project could reach by choosing a parameter. This one is a "
            "structural claim -- four distinguishable levels -- in a material "
            "the model has never simulated, at a speed three decades outside "
            "the range the model was tuned in. It can fail in ways a scalar "
            "comparison cannot."),
    }
    detail["reading"] = (
        f"Feng rig configured: single-layer MoS2 ({TWO_D['membrane_nm']} nm, "
        f"1-base head), EMIM-BF4 gradient, translocation "
        f"{FENG_RIG['v_bases_range'][0]:.0e}-{FENG_RIG['v_bases_range'][1]:.0e} "
        f"bases/s unbraked, s_b {s_b:.4f} ({src}). At 16 kHz that is "
        f"{rows[0]['samples_per_base_at_16kHz']:.1e} samples per base -- the "
        f"validation target is four-level SEPARABILITY of free nucleotides in "
        f"transient residence, not sequencing.")
    record("Q63A", "Q63", s_b, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q63b():
    """Four separable levels at Feng's conditions?"""
    t0 = time.time()
    a = _raw("Q63A") or {}
    s_b = float(a.get("s_b_used") or 0.05)
    rows = []
    for n in EVENT_SAMPLES:
        for frac in VISC_FRACTIONS:
            for draw in range(4):
                r = four_level_separability(s_b, w=1, n_samples=int(n),
                                            draw=draw, fraction_viscous=frac)
                r["map_draw"] = int(draw)
                rows.append(r)

    def _cell(rs):
        ok = [r for r in rs if r.get("four_way_accuracy") is not None]
        return {
            "n_separable_levels_mean": float(np.mean(
                [r["n_separable_levels"] for r in rs])),
            "n_separable_levels_min": int(min(r["n_separable_levels"]
                                              for r in rs)),
            "four_separable_in_all_draws": bool(
                all(r["four_separable"] for r in rs)),
            "four_way_accuracy": (None if not ok else
                                  float(np.mean([r["four_way_accuracy"]
                                                 for r in ok]))),
            "shuffled_control": (None if not ok else
                                 float(np.mean([r["shuffled_control"]
                                                for r in ok]))),
            "min_gap_in_sigma": (None if not ok else
                                 float(np.mean([r["min_gap_in_sigma"]
                                                for r in ok])))}

    by_n = {}
    for n in EVENT_SAMPLES:
        rs = [r for r in rows if r["n_event_samples"] == n]
        by_n[int(n)] = _cell(rs)
    by_frac = {}
    for frac in VISC_FRACTIONS:
        rs = [r for r in rows
              if abs(r["fraction_in_viscous_phase"] - frac) < 1e-9]
        by_frac[f"{frac:.2f}"] = _cell(rs)
    first = next((n for n in EVENT_SAMPLES
                  if by_n[int(n)]["four_separable_in_all_draws"]), None)
    metric = max(r["n_separable_levels"] for r in rows)
    best = max(rows, key=lambda r: (r["n_separable_levels"],
                                    r.get("four_way_accuracy") or 0.0))
    detail = {
        "s_b_used": s_b, "s_b_mark": a.get("s_b_mark"),
        "criterion": f"a gap of at least {DMIN_SEPARABLE} per-event sigma",
        "rows": rows, "by_event_samples": by_n,
        "by_viscous_fraction": by_frac,
        "viscous_fractions_swept": list(VISC_FRACTIONS),
        "best_point": {k: best.get(k) for k in
                       ("n_event_samples", "fraction_in_viscous_phase",
                        "map_draw", "n_separable_levels", "min_gap_in_sigma",
                        "four_way_accuracy", "shuffled_control",
                        "i_open_scale", "slowdown")},
        "why_the_viscous_fraction_is_swept": (
            "the brake and the signal cost are the SAME parameter. At fraction "
            "1.0 the cell is neat ionic liquid: the strongest brake and a "
            "current 25-250x smaller, which destroys the separability this "
            "item is testing for. At fraction 0.0 there is no brake at all. "
            "Feng's cell is somewhere between and this project does not know "
            "where, so a verdict computed at one fraction would be an artefact "
            "of that choice rather than a result."),
        "fewest_event_samples_that_separate_all_four": first,
        "GATE": {"metric": "the largest number of separable levels reached "
                           "anywhere in the ASSUMED event-samples x "
                           "viscous-fraction sweep, over four map draws",
                 "value": metric, "gate": 4.0,
                 "passes": bool(metric >= 4.0)},
        "the_caveat": FENG["THE_CAVEAT_CARRIED_EVERYWHERE"],
        "what_a_PASS_would_mean": (
            "that four-base ionic discrimination in a 2D pore is consistent "
            "with this model's noise budget and level table -- i.e. that the "
            "model does not CONTRADICT an experimental result it was never "
            "fitted to. That is worth having and it is much less than "
            "sequencing."),
        "what_a_FAIL_would_mean": (
            "that the model's 2D noise budget is too pessimistic to reproduce a "
            "published experimental result, which would invalidate every 2D "
            "number in this session in the OPTIMISTIC direction -- the useful "
            "direction for a fail to point in."),
        "why_the_event_samples_sweep_is_on_the_row": (
            "a pass that needs 256 samples per residence event is a different "
            "claim from one that holds at 4. The number is ASSUMED, so the "
            "sweep is reported in full and the gate reads the best point of it "
            "with the map-draw spread beside it."),
    }

    def _fmt(c, key, nd=3):
        v = c.get(key)
        return "-" if v is None else format(v, f".{nd}f")

    detail["reading"] = "; ".join(
        f"n={n}: {by_n[int(n)]['n_separable_levels_min']}-"
        f"{by_n[int(n)]['n_separable_levels_mean']:.1f} separable "
        f"(min gap {_fmt(by_n[int(n)], 'min_gap_in_sigma', 2)} sigma), 4-way "
        f"{_fmt(by_n[int(n)], 'four_way_accuracy')} vs ctrl "
        f"{_fmt(by_n[int(n)], 'shuffled_control')}" for n in EVENT_SAMPLES) + \
        "; best point: " + json.dumps(detail["best_point"], default=str)[:200]
    record("Q63B", "Q63", float(metric), 1.0, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q63c():
    """How wide is the region in which the validation passes?"""
    t0 = time.time()
    a = _raw("Q63A") or {}
    s_b0 = float(a.get("s_b_used") or 0.05)
    s_b_axis = [s_b0 * f for f in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0)]
    w_axis = (1, 2, 3, 5, 7)
    amp_axis = (0.020, 0.060, 0.300, 1.000)
    n_ref = 16
    rows = []
    for s_b in s_b_axis:
        for w in w_axis:
            for amp in amp_axis:
                for frac in (0.0, 0.25, 1.0):
                    try:
                        r = four_level_separability(
                            float(s_b), w=int(w), n_samples=n_ref,
                            i_white_amp=float(amp), fraction_viscous=frac)
                    except Exception as e:                   # noqa: BLE001
                        log(f"      [Q63C] failed at s_b={s_b:g} w={w} "
                            f"amp={amp} f={frac}: {type(e).__name__}: {e}")
                        continue
                    r.update(i_white_amp=float(amp),
                             s_b_factor=float(s_b / max(s_b0, 1e-12)))
                    rows.append(r)
    passes = [r for r in rows if r["four_separable"]]
    frac = float(len(passes) / max(len(rows), 1))
    spans = {}
    for key in ("s_b", "w_eff", "i_white_amp", "fraction_in_viscous_phase"):
        vals = sorted({r[key] for r in passes})
        allv = sorted({r[key] for r in rows})
        spans[key] = {"passing_values": vals, "swept_values": allv,
                      "passes_everywhere": bool(len(vals) == len(allv))}
    vacuous = all(v["passes_everywhere"] for v in spans.values())
    detail = {
        "reference_s_b": s_b0, "n_event_samples_held_at": n_ref,
        "axes": {"s_b_factors": [0.01, 0.03, 0.1, 0.3, 1.0, 3.0],
                 "w_eff": list(w_axis),
                 "i_white_amp": list(amp_axis),
                 "fraction_in_viscous_phase": [0.0, 0.25, 1.0]},
        "rows": rows,
        "n_points": len(rows), "n_passing": len(passes),
        "fraction_of_the_swept_region_that_passes": frac,
        "spans": spans,
        "IS_THE_VALIDATION_VACUOUS": {
            "answer": bool(vacuous),
            "criterion": "if four levels remain separable across the ENTIRE "
                         "swept range of every axis, the test cannot "
                         "discriminate any parameter value from any other and "
                         "it constrains nothing. B3 passed with the level "
                         "spread divided by 300 and was worthless for exactly "
                         "this reason.",
            "what_it_constrains_if_not_vacuous": (
                "the s_b and noise combinations at which the model can "
                "reproduce the published four-level result -- which is a lower "
                "bound on s_b for a 2D pore that is INDEPENDENT of the "
                "SIMULATED-SOURCE MD inversion Q60D used, and is therefore the "
                "most valuable thing this block can produce."),
        },
        "the_independent_lower_bound_on_2D_s_b": (
            None if not passes else
            {"min_s_b_that_still_separates_four_levels":
                float(min(r["s_b"] for r in passes if r["w_eff"] == 1)),
             "at_w_eff": 1, "at_n_event_samples": n_ref,
             "mark": "DERIVED from an EXPERIMENTAL result through this model's "
                     "noise budget. Weaker than a measurement of s_b and "
                     "stronger than the MD inversion, because the observation "
                     "it rests on is experimental.",
             "caveat": "it depends on the ASSUMED samples-per-event and on the "
                       "2-sigma separability criterion, both of which are on "
                       "the row."}),
    }
    detail["reading"] = (
        f"{len(passes)} of {len(rows)} swept points reproduce four separable "
        f"levels ({frac:.0%}). Vacuous: {vacuous}. "
        f"{'' if not passes else f'''Lowest s_b that still separates four levels at a 1-base head: {min(r['s_b'] for r in passes if r['w_eff'] == 1):.5f}.'''} "
        f"A validation that passed everywhere would constrain nothing, which is "
        f"the failure mode B3 already demonstrated.")
    record("Q63C", "Q63", frac, 1.0, detail, rows=rows[:80],
           no_artefact_check=True, note=detail["reading"],
           lower_is_better=True, t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q63d():
    """The free-nucleotide to threaded-polymer gap."""
    t0 = time.time()
    guard = assert_two_d_matches_anchor()
    a = _raw("Q63A") or {}
    s_b = float(a.get("s_b_used") or 0.05)
    b = _raw("Q63B") or {}
    by_n = (b.get("by_event_samples") or {})
    free16 = (by_n.get("16") or by_n.get(16) or {})
    free_acc = free16.get("four_way_accuracy")

    arms = (
        ("threaded_w1", dict(pore_class="two_d", s_b=s_b, w=1,
                             L_eff_nm=L_from_w(1)),
         "a THREADED polymer through the same 1-base head. Continuous "
         "occupancy: there is no baseline between bases to re-reference "
         "against, and the level sequence is decoded rather than classified."),
        ("threaded_w3_neighbours", dict(pore_class="two_d", s_b=s_b, w=3,
                                        L_eff_nm=L_from_w(3)),
         "the same s_b through a 3-base channel with the model's own "
         "constriction profile. A threaded polymer puts bases on BOTH sides of "
         "the constriction even when the head is nominally one base; this is "
         "the neighbour cost, isolated."),
    )
    table = []
    for name, spec, why in arms:
        for c in COVERAGES:
            try:
                jobs = jobs60(f"Q63D_{name}_c{c}", spec, arm=ARM, c=int(c),
                              pools=POOLS, draws=DRAWS, sites=SITES,
                              n_draws_total=len(DRAWS))
                rows = run60(jobs, f"Q63D {name} c={c}",
                             n_workers=workers_for_w(int(spec["w"])))
                ag = agg45(rows) or {}
                failed = None
            except Exception as e:                           # noqa: BLE001
                ag, failed = {}, f"{type(e).__name__}: {e}"
                log(f"      [Q63D] {name} c={c} FAILED: {failed}")
            table.append({"arm_name": name, "why": why, "coverage": int(c),
                          "decode_failed": failed, **ag,
                          "verdict_vs_090": (None if not ag else
                                             verdict_vs_gate(
                                                 ag.get("acc", 0.0),
                                                 max(ag.get("sem_over_draws",
                                                            0.0), 1e-9),
                                                 0.90))})
            checkpoint(f"Q63D_{name}_c{c}", {"acc": ag.get("acc")})
            if ag:
                log(f"      [Q63D] {name} c={c} -> {ag.get('acc', 0.0):.4f} "
                    f"(single {ag.get('single_read_acc', 0.0):.4f})")

    def at(name, c, key="acc"):
        return next((r.get(key) for r in table
                     if r["arm_name"] == name and r["coverage"] == c), None)

    thr_single = at("threaded_w1", 1, "single_read_acc")
    thr_c1 = at("threaded_w1", 1)
    thr_c20 = at("threaded_w1", max(COVERAGES))
    nb_single = at("threaded_w3_neighbours", 1, "single_read_acc")
    comp_event = (None if None in (free_acc, thr_single)
                  else float(free_acc - thr_single))
    comp_nb = (None if None in (thr_single, nb_single)
               else float(thr_single - nb_single))
    total = (None if None in (free_acc, nb_single)
             else float(free_acc - nb_single))
    detail = {
        "pore_builder_guard": guard,
        "s_b_used": s_b, "s_b_mark": a.get("s_b_mark"),
        "free_nucleotide_four_way_accuracy_at_16_samples": free_acc,
        "free_nucleotide_control": free16.get("shuffled_control"),
        "rows": table,
        "THE_COMPONENTS_OF_THE_GAP": {
            "(i) event averaging and discrete residence": {
                "free_nucleotide_four_way": free_acc,
                "threaded_single_read_same_head": thr_single,
                "cost": comp_event,
                "why": "a free nucleotide sits in the pore as a DISCRETE "
                       "EVENT, and its level is estimated by averaging every "
                       "sample of that residence against a clean open-pore "
                       "baseline on either side. A threaded polymer has "
                       "CONTINUOUS OCCUPANCY: there is no open-pore baseline "
                       "between bases, the level must be segmented out of a "
                       "continuous trace, and the estimate for each base uses "
                       "only the samples of its own dwell -- which at these "
                       "speeds is a fraction of one sample."},
            "(ii) neighbours at a nominally 1-base head": {
                "threaded_1_base_channel": thr_single,
                "threaded_3_base_channel": nb_single,
                "cost": comp_nb,
                "why": "the membrane is one base thick; the MOLECULE is not. "
                       "A threaded polymer has bases immediately above and "
                       "below the constriction and they modulate the field and "
                       "the ion flux whatever the membrane thickness is. The "
                       "3-base arm at the SAME s_b is the model's own estimate "
                       "of that, and it is a LOWER bound because the profile "
                       "used is the peaked one, not a flat three-base average."},
            "(iii) the goal itself": {
                "threaded_de_novo_consensus_c1": thr_c1,
                "threaded_de_novo_consensus_c20": thr_c20,
                "why": "Feng's result is a CLASSIFICATION of independent "
                       "events. This project's goal is de-novo consensus of an "
                       "ordered polymer, which additionally requires the "
                       "segmentation, the ordering and the indel handling that "
                       "the classification never had to do."},
        },
        "TOTAL_ACCURACY_COST_OF_THE_TRANSITION": {
            "value": total,
            "in_combined_sd": (None if total is None
                               else float(total / COMBINED_SD)),
            "from": "free-nucleotide four-way classification",
            "to": "threaded single-read base accuracy with neighbours",
            "and_then_to_the_goal": thr_c20,
        },
        "WHAT_IS_NOT_IN_THIS_NUMBER_AND_MAKES_IT_A_LOWER_BOUND": (
            "SKIPS. Every motion model in this tree advances exactly one base "
            "per step. At Feng's reported 3e6-5e7 bases/s a real transit skips "
            "constantly, and a 1-base reading head has NO neighbour context "
            "from which to recover a skipped base -- the very property that "
            "makes the head sharp makes it unable to interpolate. The model "
            "cannot represent this at all, so the true gap is larger than the "
            "number above and this item's conclusion is conservative in the "
            "direction that matters."),
        "THE_SENTENCE_THIS_ITEM_EXISTS_TO_EARN": (
            "Feng et al. is evidence that four-base ionic discrimination is "
            "achievable in a 2D solid-state pore. It is NOT evidence that a "
            "threaded polymer can be sequenced in one, and the measured cost of "
            "the transition -- reported above with its components -- is the "
            "reason. Any future session that cites Feng as a sequencing result "
            "is contradicting a measurement this project made."),
    }
    detail["reading"] = (
        f"Free-nucleotide four-way classification at 16 samples/event: "
        f"{'-' if free_acc is None else format(free_acc, '.4f')}. Threaded "
        f"single-read through the same 1-base head: "
        f"{'-' if thr_single is None else format(thr_single, '.4f')} "
        f"(cost {'-' if comp_event is None else format(comp_event, '+.4f')}). "
        f"With neighbours (3-base channel, same s_b): "
        f"{'-' if nb_single is None else format(nb_single, '.4f')} "
        f"(cost {'-' if comp_nb is None else format(comp_nb, '+.4f')}). "
        f"De-novo consensus at coverage {max(COVERAGES)}: "
        f"{'-' if thr_c20 is None else format(thr_c20, '.4f')}. Total "
        f"transition cost {'-' if total is None else format(total, '+.4f')}, "
        f"and it is a LOWER bound because skips are not modelled.")
    record("Q63D", "Q63", thr_c20, free_acc, detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q63A", what="configure the model to Feng's reported MoS2 / "
                             "ionic-liquid rig",
             fn=q63a, register=register, max_reads=0, est_s=180,
             gates=["Q63A"], needs=["Q60D"]),
        dict(id="Q63B", what="GATE: four separable nucleotide levels at Feng's "
                             "conditions",
             fn=q63b, register=register, max_reads=0, est_s=600,
             gates=["Q63B"], needs=["Q63A"]),
        dict(id="Q63C", what="the sensitivity range: does the validation "
                             "constrain anything?",
             fn=q63c, register=register, max_reads=0, est_s=900,
             gates=["Q63C"], needs=["Q63A"]),
        dict(id="Q63D", what="THE GAP: free nucleotides to a threaded polymer, "
                             "priced in accuracy",
             fn=q63d, register=register, max_reads=20, est_s=9000,
             gates=["Q63D"], needs=["Q63B"]),
    ]
