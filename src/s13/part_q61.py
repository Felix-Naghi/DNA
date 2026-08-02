"""Q61 -- IONIC-LIQUID VISCOSITY BRAKING IS THE MOTOR REPLACEMENT (attacks W2).

Q59B exposed that every number this project has produced rides on an unbought
brake: `v_bases = 1000 b/s`, `motion = "braked"`, `dwell_cv = 0.75` are the
kinetics of a MOTOR, and the BOM contains no enzyme. Feng et al. bought the
brake with CHEMISTRY instead -- a room-temperature-ionic-liquid viscosity
gradient -- and that is the one route in this project's history that attacks W2
without buying an enzyme.

  Q61A  the model: viscosity ratio across the membrane, the resulting
        translocation slowdown, the dwell-CV consequence, the achievable
        slowdown swept. Every viscosity ASSUMED and marked.
  Q61B  sessions 7-8 put the braking optimum near 1000 b/s with accuracy falling
        off beyond it -- but that was under 1/f-DOMINATED SiN noise. Re-derive
        the optimum for a 2D membrane, whose noise budget differs.
  Q61C  does the gradient deliver enough slowdown to reach that optimum from
        the unbraked regime? The gap in orders of magnitude, combined with every
        passive route already priced.
  Q61D  dwell CV under viscosity braking against an enzyme ratchet. RO2 found
        the enzyme's whole value is dwell REGULARITY. A viscosity gradient
        slows; whether it regularises is a separate question and it is measured
        here rather than assumed.
  Q61E  cost, garage feasibility, and compatibility with the electrodes, the
        membrane and the electronics.

THE TRADE THAT RUNS THROUGH ALL FIVE, and no item may quote one half of it
without the other: an ionic liquid is viscous BECAUSE its ions are large and
slow, and the same property makes it a poor conductor. 4 M KCl is ~350 mS/cm;
the RTILs that brake hardest are 1-4 mS/cm. The open-pore current scales with
the conductivity of the medium in the pore and the amplifier's white floor does
not fall with it. A brake bought this way is paid for in SNR, and
`cell60.viscosity_brake` returns the slowdown and the signal cost in one object
so that they cannot be separated by accident.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import s_b_of
from src.s13.cell59 import UNBRAKED_MARK, UNBRAKED_V_BASES
from src.s13.cell60 import (FENG, IONIC_LIQUIDS, L_from_w, agg45,
                            assert_two_d_matches_anchor, jobs60, run60, screen,
                            viscosity_brake, workers_for_w)
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)
from src.s13.part_q49 import ss_bracket

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(2))
COVERAGES = (1, 20)
F_SAMPLE_BOM = 16000.0

# the speed axis, spanning the assumed brake and the unbraked regime
V_SWEEP = (1.0e2, 3.0e2, 1.0e3, 3.0e3, 1.0e4, 3.0e4, 1.0e5)

# the passive routes already priced elsewhere in this project, gathered so Q61C
# can add them up instead of re-deriving them
PASSIVE_ROUTES = [
    {"route": "LiCl instead of KCl", "slowdown": 10.0,
     "signal_cost": 0.52,
     "mark": "EXTERNAL EVIDENCE, UNVERIFIED (session-12/13 `partC.v_bases`)",
     "note": "x10 speed reduction, x0.52 conductivity. The only "
             "class-consistent brake already in the tree."},
    {"route": "glycerol / sucrose in the buffer", "slowdown": 5.0,
     "signal_cost": 0.6,
     "mark": "ASSUMED, order-of-magnitude",
     "note": "50% glycerol is ~6x the viscosity of water and cuts the "
             "conductivity by roughly half. Cheap, garage-available, and far "
             "short of what is needed on its own."},
    {"route": "lower bias voltage", "slowdown": 4.0, "signal_cost": 0.25,
     "mark": "MODELLED (the driving force is linear in bias)",
     "note": "200 mV -> 50 mV is 4x slower AND 4x less signal, so it moves "
             "the SNR the wrong way at exactly the rate it buys time. This is "
             "the route the project has silently relied on least and it is the "
             "worst of the four."},
    {"route": "lower temperature", "slowdown": 2.0, "signal_cost": 0.7,
     "mark": "ASSUMED (water viscosity roughly doubles from 25 C to 5 C)",
     "note": "needs a cold box; the electronics drift and the membrane "
             "survives it. Small."},
]


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _two_d_s_b():
    """The 2D s_b to run the kinetics sweep at, with its provenance."""
    from src.s13.part_q60 import two_d_points
    pts, src = two_d_points()
    return float(pts[len(pts) // 2]), pts, src


def _run(tag, spec, coverages, label, override=None, n_workers_w=1):
    out = []
    for c in coverages:
        s = dict(spec)
        if override:
            s["override"] = dict(override)
        jobs = jobs60(f"{tag}_c{c}", s, arm=ARM, c=int(c), pools=POOLS,
                      draws=DRAWS, sites=SITES, n_draws_total=len(DRAWS))
        rows = run60(jobs, f"{label} c={c}",
                     n_workers=workers_for_w(n_workers_w))
        a = agg45(rows) or {}
        if not a:
            continue
        r0 = rows[0]
        out.append({"coverage": int(c), **a,
                    "v_bases": r0["v_bases"], "motion": r0["motion"],
                    "dwell_cv": r0["dwell_cv"],
                    "samples_per_base": r0["samples_per_base"],
                    "readable_in_principle": bool(r0["samples_per_base"] >= 2),
                    "s_b": r0["s_b_channel"], "w_eff": r0["w_channel"],
                    "i_open_pA": r0["i_open_pA"],
                    "level_headroom": r0["level_headroom"],
                    "verdict_vs_090": verdict_vs_gate(
                        a.get("acc", 0.0),
                        max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
        checkpoint(f"{tag}_c{c}", {"n": len(rows), "acc": a.get("acc")})
        log(f"      [{label}] c={c} -> {a.get('acc', float('nan')):.4f} "
            f"(ctrl {a.get('ctrl', float('nan')):.4f}, "
            f"{r0['samples_per_base']:.2f} samples/base)")
    return out


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q61A", ("none", None),
           "MODEL THE BRAKE THE BOM CAN ACTUALLY BUY. A room-temperature "
           "ionic-liquid viscosity gradient across the membrane, its "
           "translocation slowdown, and its dwell-CV consequence -- with the "
           "signal cost of the same liquids on the same row, because an RTIL is "
           "viscous for the same reason it is a poor conductor.",
           "one row per candidate liquid and per gradient fraction with the "
           "viscosity ratio, the slowdown, the conductivity ratio, the "
           "resulting open-pore current scale and the net effect on the "
           "noise-to-level ratio, computed analytically from the same pore "
           "builder every other item uses. Sweep the achievable slowdown over "
           "10x-1000x. Every viscosity and conductivity marked ASSUMED. No "
           "gate: this item produces a parameterisation.",
           {"viscosity": IONIC_LIQUIDS["mark"],
            "slowdown": IONIC_LIQUIDS["slowdown_mark"],
            "signal_cost": "MODELLED -- the open-pore current scales with the "
                           "conductivity of the medium in the pore while the "
                           "amplifier's white floor does not move",
            "dwell_cv": "NOT DELIVERED BY VISCOSITY BY ASSUMPTION. Q61D "
                        "measures it; this item states the hypothesis only."})
    prereg("Q61B", ("none", None),
           "Sessions 7-8 established a braking optimum near 1000 bases/s with "
           "accuracy falling off beyond it -- under 1/f-DOMINATED SiN noise "
           "with a 4-base head. Re-derive the optimum for a 2D membrane, where "
           "the noise budget and the reading head both differ.",
           "sweep the translocation speed over 1e2-1e5 bases/s at the 2D "
           "configuration (w_eff = 1, s_b from Q60D) in two arms: the BOM "
           "acquisition held at 16 kHz, and a matched-band arm where the sample "
           "rate scales with the speed so that samples-per-base is constant. "
           "The two separate 'the trace is too fast to sample' from 'the noise "
           "band is too wide'. Coverage 1 and 20, shuffled-label control on "
           "every row, samples-per-base on every row. PREDICTION: the optimum "
           "moves to a HIGHER speed than 1000 b/s on a 2D membrane, because a "
           "1-base head needs fewer samples per base to resolve a level and the "
           "1/f corner at a monolayer's higher conductance sits higher, so the "
           "band that is quiet is wider.",
           {"accuracy": S13_MARKS["accuracy"],
            "kinetics": UNBRAKED_MARK,
            "s_b": "the 2D bracket (Q60D) -- SIMULATED-SOURCE, NEEDS "
                   "VERIFICATION",
            "acquisition": "the BOM's 16 kHz in one arm; SWEPT in the other, "
                           "and a sample rate above the BOM's is a HARDWARE "
                           "REQUIREMENT and is named as one"})
    prereg("Q61C", ("none", None),
           "Does the viscosity gradient deliver enough slowdown to reach the "
           "Q61B optimum from the unbraked regime? Report the gap in ORDERS OF "
           "MAGNITUDE and combine it with every passive route already priced.",
           "start from the unbraked speed range -- 1e4-1e6 b/s from Q59B, and "
           "Feng's own reported 3e6-5e7 b/s for atomically thin membranes, "
           "which is WORSE -- apply the Q61A slowdown sweep and every passive "
           "route (LiCl, glycerol, voltage, temperature) as a product, and "
           "report the residual gap to the Q61B optimum in decades. Report the "
           "combined SIGNAL cost of the same product on the same row. No gate: "
           "the gap is the finding.",
           {"unbraked_speed": UNBRAKED_MARK,
            "feng_speed": FENG["mark"],
            "passive_routes": "each carries its own mark on its own row; two "
                              "of the four are ASSUMED order-of-magnitude",
            "combination": "MODELLED as a product of independent slowdowns, "
                           "which is OPTIMISTIC -- viscosity and salt both act "
                           "through the same drag term and will not multiply "
                           "cleanly"})
    prereg("Q61D", ("none", None),
           "RO2 found the enzyme's whole value is DWELL REGULARITY, not speed. "
           "Test whether a viscosity gradient regularises the dwell or merely "
           "slows it. If it only slows, report the residual CV and what it "
           "costs.",
           "at the Q61B optimum speed, measure de-novo accuracy under three "
           "dwell processes at otherwise identical conditions: the enzyme's "
           "regularised gamma dwell (motion braked, cv 0.75), a memoryless "
           "exponential dwell (motion free, cv 1.0) which is what viscosity "
           "alone gives, and an intermediate cv. The difference between the "
           "first and the second IS the part of the enzyme's value that "
           "viscosity does not buy, and it is reported in accuracy and in "
           "combined sampling sd. PREDICTION: viscosity slows without "
           "regularising, so the free-dwell arm loses accuracy against the "
           "braked one at the same speed, and that loss is the residual cost of "
           "not having a motor.",
           {"motion": "MODELLED. 'free' is exponential dwells -- the memoryless "
                      "transit a viscous drag gives. It still cannot SKIP a "
                      "base, and a real unbraked transit can, so every number "
                      "here is an UPPER BOUND on what viscosity braking "
                      "achieves.",
            "dwell_cv": "SWEPT",
            "accuracy": S13_MARKS["accuracy"]})
    prereg("Q61E", ("none", None),
           "Cost and garage feasibility of the ionic liquids, and compatibility "
           "with the electrodes, the membrane and the electronics.",
           "one row per liquid with price per usable volume, purity "
           "requirement, water uptake, electrochemical window against Ag/AgCl, "
           "compatibility with a 2D membrane and with the front end, and a "
           "GARAGE / WET LAB / NOT FEASIBLE verdict per row plus one overall. "
           "Everything ASSUMED unless marked otherwise; no vendor was queried "
           "during this run and that is stated rather than implied.",
           {"prices": "ASSUMED, order-of-magnitude, NEEDS VERIFICATION",
            "electrochemistry": "ASSUMED -- an Ag/AgCl electrode needs chloride "
                                "to work, and most RTILs have none, which is a "
                                "REAL blocking issue and is named as one",
            "compatibility": "ASSUMED"})


# ---------------------------------------------------------------------------
def q61a():
    """The viscosity-gradient model, with the signal cost attached."""
    t0 = time.time()
    guard = assert_two_d_matches_anchor()
    s_b, pts, src = _two_d_s_b()
    rows = []
    for liq in IONIC_LIQUIDS["candidates"]:
        for frac in (0.25, 0.50, 1.00):
            vb = viscosity_brake(liq["viscosity_cP"],
                                 liq["conductivity_mS_cm"], frac)
            spec = dict(pore_class="two_d", s_b=float(s_b), w=1,
                        L_eff_nm=L_from_w(1),
                        i_open_scale=float(vb["i_open_scale"]))
            sc = screen(spec)
            base = screen(dict(pore_class="two_d", s_b=float(s_b), w=1,
                               L_eff_nm=L_from_w(1)))
            rows.append({
                "liquid": liq["name"], "note": liq["note"],
                "fraction_in_viscous_phase": frac, **vb,
                "noise_to_level_with_the_liquid": sc["total_rel"],
                "noise_to_level_in_4M_KCl": base["total_rel"],
                "noise_to_level_penalty":
                    float(sc["total_rel"] / max(base["total_rel"], 1e-12)),
                "snr_with_the_liquid": sc["snr_model"],
                "snr_in_4M_KCl": base["snr_model"],
                "i_dc_pA_with_the_liquid": sc["i_dc_pA"],
            })
    sweep = []
    for slow in IONIC_LIQUIDS["slowdown_sweep"]:
        # the conductivity a liquid with this slowdown plausibly has, by
        # interpolating the candidate list on log-log -- ASSUMED and stated
        vs = np.array([c["viscosity_cP"] / IONIC_LIQUIDS["water_cP"]
                       for c in IONIC_LIQUIDS["candidates"]])
        cs = np.array([c["conductivity_mS_cm"]
                       for c in IONIC_LIQUIDS["candidates"]])
        k = float(np.exp(np.interp(np.log(max(slow, 1.0001)), np.log(vs),
                                   np.log(cs))))
        cond_ratio = k / IONIC_LIQUIDS["reference_electrolyte_mS_cm"]
        sweep.append({
            "slowdown_factor": float(slow),
            "implied_conductivity_mS_cm": k,
            "implied_i_open_scale": float(cond_ratio),
            "mark": "ASSUMED -- log-log interpolation over three named liquids, "
                    "extrapolated at the ends. NEEDS VERIFICATION.",
            "resulting_v_bases_from_1e5": float(1.0e5 / slow),
            "resulting_v_bases_from_1e6": float(1.0e6 / slow),
            "resulting_v_bases_from_Feng_5e7": float(5.0e7 / slow)})
    best = max(rows, key=lambda r: r["slowdown_factor"])
    detail = {
        "pore_builder_guard": guard,
        "s_b_used": s_b, "s_b_points": pts, "s_b_source": src,
        "liquids": IONIC_LIQUIDS["candidates"],
        "reference_electrolyte_mS_cm":
            IONIC_LIQUIDS["reference_electrolyte_mS_cm"],
        "marks": {"viscosity": IONIC_LIQUIDS["mark"],
                  "slowdown": IONIC_LIQUIDS["slowdown_mark"]},
        "rows": rows,
        "slowdown_sweep": sweep,
        "THE_GRADIENT_ARITHMETIC": (
            "a gradient is not a neat liquid. The transit time is the sum of "
            "the time spent in each phase, so a molecule with a fraction f of "
            "its path in a liquid R times more viscous is slowed by "
            "1 / ((1-f) + f/R) -- which SATURATES at 1/(1-f). A molecule half "
            "in water is at most 2x slowed however viscous the other half is. "
            "That is why the fraction column exists and why the neat-liquid "
            "ratio is never quoted on its own: the gradient's whole advantage "
            "(the aqueous side keeps the conductance up) is also its whole "
            "limitation."),
        "the_dwell_cv_hypothesis": (
            "viscosity multiplies the drag coefficient. In the overdamped "
            "regime that scales the MEAN transit time and leaves the process "
            "memoryless, so the coefficient of variation of the dwell is "
            "unchanged -- a slower exponential is still an exponential. A "
            "motor's ratchet is a different process, not a slower one. This is "
            "a HYPOTHESIS here and is MEASURED in Q61D; nothing in this item "
            "assumes it."),
        "best_slowdown_in_the_candidate_set": best["slowdown_factor"],
        "signal_cost_at_that_slowdown": best["i_open_scale"],
    }
    detail["reading"] = "; ".join(
        f"{r['liquid']} f={r['fraction_in_viscous_phase']:.2f}: slowdown "
        f"{r['slowdown_factor']:.1f}x, i_open x{r['i_open_scale']:.4f}, "
        f"noise/level x{r['noise_to_level_penalty']:.2f}" for r in rows)
    record("Q61A", "Q61", best["slowdown_factor"], 1.0, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q61b():
    """The braking optimum, re-derived on a 2D membrane."""
    t0 = time.time()
    guard = assert_two_d_matches_anchor()
    s_b, pts, src = _two_d_s_b()
    spec = dict(pore_class="two_d", s_b=float(s_b), w=1, L_eff_nm=L_from_w(1))
    table = []
    arms = (("bom_16kHz",
             "the BOM acquisition held at 16 kHz. samples-per-base falls as "
             "the speed rises, so this arm contains BOTH the band effect and "
             "the sampling effect."),
            ("matched_band",
             "the sample rate scales with the speed to hold 16 samples per "
             "base. Isolates the NOISE BAND from the sampling limit -- and a "
             "sample rate above 16 kHz is a HARDWARE REQUIREMENT, priced in "
             "Q62B rather than assumed free."))
    for arm_name, _why in arms:
        for v in V_SWEEP:
            fs = (F_SAMPLE_BOM if arm_name == "bom_16kHz"
                  else float(16.0 * v))
            ov = dict(v_bases=float(v), f_sample=fs)
            try:
                rows_c = _run(f"Q61B_{arm_name}_v{v:.0e}", spec, COVERAGES,
                              f"Q61B {arm_name} v={v:.0e}", override=ov,
                              n_workers_w=1)
                failed = None
            except Exception as e:                           # noqa: BLE001
                rows_c, failed = [], f"{type(e).__name__}: {e}"
                log(f"      [Q61B] {arm_name} v={v:.0e} FAILED: {failed}")
            for r in rows_c:
                table.append({"arm_name": arm_name, "f_sample": fs,
                              "decode_failed": failed, **r})
    def curve(arm, c):
        return sorted([r for r in table if r["arm_name"] == arm
                       and r.get("coverage") == c and r.get("acc") is not None],
                      key=lambda r: r["v_bases"])

    opt = {}
    for arm_name, _ in arms:
        for c in COVERAGES:
            cv = curve(arm_name, c)
            if not cv:
                continue
            b = max(cv, key=lambda r: r["acc"])
            # the fastest speed still above the control by 4 combined sd
            usable = [r for r in cv
                      if r["acc"] - r["ctrl"] > 4 * COMBINED_SD]
            opt[f"{arm_name} | c={c}"] = {
                "optimum_v_bases": b["v_bases"], "acc_at_optimum": b["acc"],
                "ctrl_at_optimum": b["ctrl"],
                "sem_at_optimum": b.get("sem_over_draws"),
                "samples_per_base_at_optimum": b["samples_per_base"],
                "fastest_speed_still_above_control":
                    (max(r["v_bases"] for r in usable) if usable else None),
                "verdict_at_optimum": b.get("verdict_vs_090")}
    ref = opt.get(f"bom_16kHz | c={max(COVERAGES)}", {})
    detail = {
        "pore_builder_guard": guard,
        "s_b_used": s_b, "s_b_points": pts, "s_b_source": src,
        "w_eff": 1, "membrane": "single-layer MoS2 (2D)",
        "v_sweep": list(V_SWEEP), "coverages": list(COVERAGES),
        "arms": [{"name": n, "why": w} for n, w in arms],
        "rows": table,
        "optima": opt,
        "sessions_7_8_optimum_b_per_s": 1000.0,
        "sessions_7_8_context": (
            "measured on SiN with a 4-base head under 1/f-dominated noise "
            "(f_c ~20 kHz at the live spec). Both the noise budget and the "
            "head differ here, so the number is not assumed to transfer -- "
            "which is the whole reason this item exists."),
        "THE_2D_OPTIMUM": ref,
        "does_the_optimum_move": (
            None if not ref.get("optimum_v_bases") else
            {"2D_optimum_b_per_s": ref["optimum_v_bases"],
             "ratio_to_the_SiN_optimum": float(ref["optimum_v_bases"] / 1000.0),
             "faster": bool(ref["optimum_v_bases"] > 1000.0)}),
        "what_the_matched_band_arm_costs": (
            "holding 16 samples per base at 1e5 bases/s needs a 1.6 MHz "
            "acquisition. That is not the BOM's 16 kHz card and it is not free: "
            "a wider band also admits more white noise, which is why the "
            "matched-band arm does not simply win. It is carried so the "
            "sampling limit and the band effect are not confounded, and any "
            "configuration that relies on it must buy the hardware."),
        "the_kinetics_still_assumed_here": (
            "the motion model in this item is the live spec's, so this sweep "
            "measures the SPEED axis alone. The dwell-regularity axis is Q61D "
            "and it is the half of the enzyme's value that speed does not "
            "capture."),
    }
    detail["reading"] = "; ".join(
        f"{r['arm_name']} v={r['v_bases']:.0e} c={r['coverage']}: "
        f"{r['acc']:.4f} (ctrl {r['ctrl']:.4f}, {r['samples_per_base']:.2f} "
        f"samples/base)" for r in table if r.get("acc") is not None)
    best = max((r for r in table if r.get("acc") is not None),
               key=lambda r: r["acc"], default={})
    record("Q61B", "Q61", best.get("acc"), best.get("ctrl"), detail,
           rows=table, no_artefact_check=True, note=detail["reading"],
           sd_draw=best.get("sd_over_draws"), n_pools=len(POOLS),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q61c():
    """Is the gradient enough, and what do all the passive routes add up to?"""
    t0 = time.time()
    a = _raw("Q61A") or {}
    b = _raw("Q61B") or {}
    target = ((b.get("THE_2D_OPTIMUM") or {}).get("optimum_v_bases")
              or 1000.0)
    target_src = ("Q61B" if (b.get("THE_2D_OPTIMUM") or {}).get("optimum_v_bases")
                  else "FALLBACK: sessions 7-8's 1000 b/s, because Q61B had not "
                       "run. The 2D optimum is NOT assumed equal to it.")
    starts = [
        {"name": "Q59B unbraked, slow end", "v_bases": min(UNBRAKED_V_BASES),
         "mark": UNBRAKED_MARK},
        {"name": "Q59B unbraked, fast end", "v_bases": max(UNBRAKED_V_BASES),
         "mark": UNBRAKED_MARK},
        {"name": "Feng et al. reported, slow end",
         "v_bases": float(FENG["translocation_nt_per_ms"][0] * 1e3),
         "mark": FENG["mark"] + " -- " + FENG["translocation_note"]},
        {"name": "Feng et al. reported, fast end",
         "v_bases": float(FENG["translocation_nt_per_ms"][1] * 1e3),
         "mark": FENG["mark"]},
    ]
    sweep = a.get("slowdown_sweep") or []
    rows = []
    for st in starts:
        for s in (sweep or [{"slowdown_factor": x, "implied_i_open_scale": None}
                            for x in IONIC_LIQUIDS["slowdown_sweep"]]):
            v_after = float(st["v_bases"]) / float(s["slowdown_factor"])
            rows.append({
                "start": st["name"], "v_start": float(st["v_bases"]),
                "slowdown": float(s["slowdown_factor"]),
                "v_after_the_gradient": v_after,
                "i_open_scale": s.get("implied_i_open_scale"),
                "decades_remaining_to_the_optimum":
                    float(np.log10(max(v_after, 1e-12) / max(target, 1e-12))),
                "reaches_the_optimum": bool(v_after <= target * 1.5)})
    passive_product = float(np.prod([p["slowdown"] for p in PASSIVE_ROUTES]))
    passive_signal = float(np.prod([p["signal_cost"] for p in PASSIVE_ROUTES]))
    best_gradient = max([float(s["slowdown_factor"]) for s in
                         (sweep or [{"slowdown_factor": x} for x in
                                    IONIC_LIQUIDS["slowdown_sweep"]])])
    combined = passive_product * best_gradient
    worst_start = max(st["v_bases"] for st in starts)
    best_start = min(st["v_bases"] for st in starts)
    detail = {
        "target_v_bases": target, "target_source": target_src,
        "starting_points": starts,
        "gradient_sweep": sweep,
        "rows": rows,
        "passive_routes": PASSIVE_ROUTES,
        "passive_product_slowdown": passive_product,
        "passive_product_signal_cost": passive_signal,
        "best_gradient_slowdown": best_gradient,
        "combined_slowdown_everything": combined,
        "combined_signal_cost": (
            None if not sweep else
            float(passive_signal * min(s["implied_i_open_scale"] for s in sweep
                                       if s.get("implied_i_open_scale")))),
        "THE_GAP": {
            "decades_from_the_slow_unbraked_start":
                float(np.log10(best_start / max(target, 1e-12))),
            "decades_from_Fengs_fast_end":
                float(np.log10(worst_start / max(target, 1e-12))),
            "decades_the_best_gradient_buys": float(np.log10(best_gradient)),
            "decades_everything_together_buys": float(np.log10(combined)),
            "residual_decades_worst_case":
                float(np.log10(worst_start / max(target, 1e-12))
                      - np.log10(combined)),
            "residual_decades_best_case":
                float(np.log10(best_start / max(target, 1e-12))
                      - np.log10(combined)),
            "closes_in_the_best_case": bool(
                np.log10(best_start / max(target, 1e-12))
                <= np.log10(combined)),
            "closes_in_the_worst_case": bool(
                np.log10(worst_start / max(target, 1e-12))
                <= np.log10(combined)),
        },
        "why_the_product_is_OPTIMISTIC": (
            "viscosity, salt choice and temperature all act through the SAME "
            "drag term, and bias acts on the driving force. Multiplying them as "
            "independent factors is the most favourable possible accounting and "
            "it is used here deliberately: if even the optimistic product does "
            "not close the gap, the pessimistic one certainly does not."),
        "the_signal_side": (
            "every slowdown on this list is paid for in current. The combined "
            "signal cost column is the product of the same routes' conductivity "
            "and bias penalties, and it is the reason Q62 sweeps the front-end "
            "noise jointly with the brake rather than after it: a brake that "
            "costs 100x of signal needs an amplifier that the BOM does not "
            "contain."),
    }
    g = detail["THE_GAP"]
    detail["reading"] = (
        f"Target {target:.0f} b/s ({target_src.split(':')[0]}). Unbraked starts "
        f"span {best_start:.0e}-{worst_start:.0e} b/s, i.e. "
        f"{g['decades_from_the_slow_unbraked_start']:.1f}-"
        f"{g['decades_from_Fengs_fast_end']:.1f} decades above it. The best "
        f"ionic-liquid gradient buys {g['decades_the_best_gradient_buys']:.1f} "
        f"decades; every passive route on top brings the optimistic total to "
        f"{g['decades_everything_together_buys']:.1f}. Residual gap: "
        f"{g['residual_decades_best_case']:.1f} decades best case, "
        f"{g['residual_decades_worst_case']:.1f} worst case. Closes best case: "
        f"{g['closes_in_the_best_case']}; worst case: "
        f"{g['closes_in_the_worst_case']}.")
    record("Q61C", "Q61", g["residual_decades_worst_case"], 0.0, detail,
           rows=rows[:80], no_artefact_check=True, note=detail["reading"],
           lower_is_better=True, t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q61d():
    """Does viscosity regularise the dwell, or only slow it?"""
    t0 = time.time()
    guard = assert_two_d_matches_anchor()
    s_b, pts, src = _two_d_s_b()
    b = _raw("Q61B") or {}
    v_opt = float((b.get("THE_2D_OPTIMUM") or {}).get("optimum_v_bases")
                  or 1000.0)
    spec = dict(pore_class="two_d", s_b=float(s_b), w=1, L_eff_nm=L_from_w(1))
    arms = (
        ("enzyme_ratchet", dict(v_bases=v_opt, motion="braked", dwell_cv=0.75),
         "the motor's kinetics: a regularised gamma dwell. This is what every "
         "number in this project has silently assumed and what the BOM does "
         "not buy."),
        ("viscosity_only", dict(v_bases=v_opt, motion="free", dwell_cv=1.0),
         "a memoryless exponential dwell at the SAME mean speed. This is what "
         "a viscosity gradient delivers if it slows without regularising."),
        ("partial_regularisation", dict(v_bases=v_opt, motion="braked",
                                        dwell_cv=0.90),
         "an intermediate: some regularisation from wall interaction in a "
         "confined 2D pore. ASSUMED, and swept only to show the shape between "
         "the two endpoints."),
    )
    table = []
    for name, ov, why in arms:
        try:
            rows_c = _run(f"Q61D_{name}", spec, COVERAGES, f"Q61D {name}",
                          override=ov, n_workers_w=1)
            failed = None
        except Exception as e:                               # noqa: BLE001
            rows_c, failed = [], f"{type(e).__name__}: {e}"
            log(f"      [Q61D] {name} FAILED: {failed}")
        for r in rows_c:
            table.append({"arm_name": name, "why": why,
                          "decode_failed": failed, **r})

    def at(name, c, key="acc"):
        return next((r.get(key) for r in table
                     if r["arm_name"] == name and r.get("coverage") == c), None)

    c = max(COVERAGES)
    enz, vis = at("enzyme_ratchet", c), at("viscosity_only", c)
    cost = None if None in (enz, vis) else float(enz - vis)
    detail = {
        "pore_builder_guard": guard,
        "s_b_used": s_b, "s_b_points": pts, "s_b_source": src,
        "speed_held_at": v_opt,
        "speed_source": ("Q61B's measured 2D optimum" if
                         (b.get("THE_2D_OPTIMUM") or {}).get("optimum_v_bases")
                         else "FALLBACK 1000 b/s -- Q61B had not run"),
        "arms": [{"name": n, "override": o, "why": w} for n, o, w in arms],
        "rows": table,
        "THE_RESIDUAL_COST_OF_NOT_HAVING_A_MOTOR": {
            "acc_with_the_enzyme_dwell": enz,
            "acc_with_the_viscosity_dwell": vis,
            "accuracy_cost": cost,
            "cost_in_combined_sd": (None if cost is None
                                    else float(cost / COMBINED_SD)),
            "is_it_inside_the_sampling_noise": (
                None if cost is None else bool(abs(cost) < 2 * COMBINED_SD)),
            "what_it_means": (
                "the speed is IDENTICAL across these arms. The only difference "
                "is the regularity of the dwell. Whatever accuracy separates "
                "them is the part of an enzyme's value that a viscosity "
                "gradient does not buy at any viscosity -- because viscosity "
                "scales the mean of an overdamped, memoryless process and does "
                "not change its coefficient of variation."),
        },
        "residual_cv": 1.0,
        "why_this_is_still_an_UPPER_BOUND": (
            "the 'free' motion model advances exactly one base per step and "
            "never skips or backsteps. A real viscosity-braked transit does "
            "both, and a 1-base reading head has NO neighbour context to "
            "recover a skipped base from -- which is a cost this model cannot "
            "represent at all. Named here because Q63D needs it."),
        "what_would_buy_regularity_without_an_enzyme": (
            "nothing on this project's list. The candidates in the literature "
            "are all ratchets of some kind: an enzyme, a DNA-origami stopper, a "
            "dielectrophoretic trap, or a feedback-controlled voltage that "
            "steps the molecule. Every one of them is a motor by another name "
            "and none is in the BOM. If Q61D's cost is small the point is moot; "
            "if it is large, the 2D path needs one of them and Q65 must say so."),
    }
    detail["reading"] = "; ".join(
        f"{r['arm_name']} c={r['coverage']}: {r['acc']:.4f} (ctrl "
        f"{r['ctrl']:.4f}, cv {r['dwell_cv']:.2f}, {r['motion']})"
        for r in table if r.get("acc") is not None)
    record("Q61D", "Q61", vis, enz, detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q61e():
    """Cost, garage feasibility, and what the liquids are compatible with."""
    t0 = time.time()
    rows = []
    for liq in IONIC_LIQUIDS["candidates"]:
        rows.append({
            "liquid": liq["name"],
            "viscosity_cP": liq["viscosity_cP"],
            "conductivity_mS_cm": liq["conductivity_mS_cm"],
            "price_usd_per_25g": {"EMIM-BF4": 60.0, "BMIM-BF4": 70.0,
                                  "BMIM-PF6": 90.0}.get(liq["name"], 80.0),
            "price_mark": "ASSUMED, order-of-magnitude from general laboratory "
                          "chemical pricing. NO VENDOR WAS QUERIED IN THIS RUN.",
            "usable_volume": "a nanopore cell holds well under 1 mL, so 25 g is "
                             "many experiments' worth. Cost is NOT the "
                             "constraint here.",
            "purity_requirement": "electrochemical grade, <100 ppm water and "
                                  "low halide. Water uptake is the practical "
                                  "problem: imidazolium tetrafluoroborates are "
                                  "hygroscopic and absorbed water changes both "
                                  "the viscosity and the conductivity, i.e. it "
                                  "changes the brake itself. ASSUMED.",
            "electrode_compatibility": (
                "THE BLOCKING ISSUE. An Ag/AgCl electrode is reversible only in "
                "a chloride-containing electrolyte. BF4- and PF6- liquids have "
                "no chloride, so an Ag/AgCl pair in neat RTIL polarises and the "
                "baseline drifts. A GRADIENT cell can keep the aqueous KCl "
                "side on the electrodes and confine the RTIL to the trans "
                "chamber near the pore, which is presumably why the published "
                "approach is a GRADIENT rather than a bath -- but that is an "
                "inference, not something read from the source, and it is "
                "marked ASSUMED."),
            "membrane_compatibility": (
                "MoS2 is chemically stable in imidazolium liquids as far as "
                "this run knows, which is not far. PF6- liquids hydrolyse in "
                "the presence of water to HF, which attacks SiO2 supports and "
                "is a genuine safety issue in a garage. ASSUMED, NEEDS "
                "VERIFICATION."),
            "electronics_compatibility": (
                "the current falls by the conductivity ratio, so the TIA is "
                "further from saturation and closer to its noise floor. That is "
                "the trade Q62 prices; nothing about an RTIL harms the "
                "electronics directly."),
            "verdict": ("WET LAB" if liq["name"] == "BMIM-PF6" else "GARAGE"),
            "why": ("PF6- + water -> HF is not a garage chemistry."
                    if liq["name"] == "BMIM-PF6" else
                    "a hygroscopic but otherwise benign liquid handled in small "
                    "volumes; the real difficulty is keeping water out, not "
                    "safety."),
        })
    detail = {
        "rows": rows,
        "total_chemical_cost_usd": float(sum(r["price_usd_per_25g"]
                                             for r in rows)),
        "cost_is_not_the_constraint": (
            "all three liquids together are under $250 and one of them is "
            "enough. The constraints are WATER UPTAKE (which changes the brake "
            "you bought), ELECTRODE CHEMISTRY (Ag/AgCl needs chloride) and, for "
            "the PF6- liquid, HF generation. None of those is priced in "
            "dollars."),
        "THE_BLOCKING_ITEM": (
            "the reference electrode. Every other line on this list is a "
            "nuisance; a polarising electrode is a drifting baseline, and a "
            "drifting baseline is exactly the failure mode a 1-base reading "
            "head cannot tolerate, because it has no k-mer context to "
            "re-reference against. The gradient geometry is the presumed answer "
            "and it is ASSUMED, not verified."),
        "verdict": ("GARAGE for the low-viscosity BF4- liquids, WET LAB for "
                    "the PF6- one, with the reference-electrode question open "
                    "in all three cases."),
        "marks": {"prices": "ASSUMED, NEEDS VERIFICATION -- no vendor queried",
                  "chemistry": "ASSUMED, from general knowledge of "
                               "imidazolium ionic liquids, NOT re-read from a "
                               "primary source in this run"},
    }
    detail["reading"] = (
        f"Three candidate ionic liquids, ${detail['total_chemical_cost_usd']:.0f} "
        f"for all three at 25 g each, which is many experiments' worth -- cost "
        f"is not the constraint. {detail['verdict']} The blocking item is the "
        f"reference electrode: Ag/AgCl needs chloride and the BF4-/PF6- liquids "
        f"have none, so the gradient geometry is doing double duty as the "
        f"brake and as the thing that keeps the electrodes in an aqueous "
        f"chloride phase. ASSUMED.")
    record("Q61E", "Q61", float(detail["total_chemical_cost_usd"]), None,
           detail, rows=rows, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q61A", what="the ionic-liquid viscosity-gradient model, with "
                             "the conductivity cost attached to every row",
             fn=q61a, register=register, max_reads=0, est_s=300,
             gates=["Q61A"], needs=["Q60D"]),
        dict(id="Q61B", what="the braking optimum re-derived for a 2D "
                             "membrane, band and sampling separated",
             fn=q61b, register=register, max_reads=20, est_s=12000,
             gates=["Q61B"], needs=["Q60D"]),
        dict(id="Q61C", what="does the gradient reach the optimum? the gap in "
                             "decades, with every passive route added",
             fn=q61c, register=register, max_reads=0, est_s=300,
             gates=["Q61C"], needs=["Q61A"]),
        dict(id="Q61D", what="dwell CV under viscosity braking against an "
                             "enzyme ratchet: what regularity costs",
             fn=q61d, register=register, max_reads=20, est_s=7200,
             gates=["Q61D"], needs=["Q61B"]),
        dict(id="Q61E", what="cost, garage feasibility and compatibility of "
                             "the ionic liquids",
             fn=q61e, register=register, max_reads=0, est_s=180,
             gates=["Q61E"]),
    ]
