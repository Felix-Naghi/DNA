"""Q50 -- RECONSIDER THE PORE TYPE, NOW THAT s_b IS THE BINDING PARAMETER.

Session 8's D4 chose solid-state over protein on LEVEL SPREAD IN pA -- 45 pA
against 10 pA. That comparison was made before the additive/multiplicative noise
split existed (session 10), before the blockade was anchored to a measurement
(session 13 A1), and before s_b was ever externally anchored (Q38/Q44/Q49). If
s_b is 3-10x higher for protein pores, D4 compared the two classes while holding
constant the one parameter that separates them, and it was decided on the wrong
axis.

  Q50A  the comparison re-run with s_b STRATIFIED per class, the noise TYPE
        modelled per class, and the blockade per class
  Q50B  the garage route, priced honestly, including the enzyme question
  Q50C  the decision table
  Q50D  if protein wins on accuracy and fails on feasibility, say what
        specifically blocks it -- the fork the project has never examined

WHAT IS HELD FIXED, and it matters. Both arms use the SAME molecule pools, the
SAME level-map draws, the SAME decoder, the SAME kinetics and the SAME event
seeds. `mchannel`'s calibration holds the OPEN-PORE noise POWER identical across
`mult_frac`, so the noise-type difference is a difference of TYPE and not of
AMOUNT. The acquisition band is the one thing that genuinely differs between the
classes in practice, and it is carried as an explicit VARIANT rather than folded
into the baseline, so it can never be confounded with the pore.

EVERY PROTEIN NUMBER IS ASSUMED OR EXTERNAL-EVIDENCE-RANGE and none was re-read
from a primary source in this run. They are swept, and the answer is an interval.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import s_b_of
from src.s13.cell50 import (MCHANNEL_SB, PROTEIN, SOLID_STATE, agg45,
                            assert_solid_state_matches_anchor, class_noise,
                            jobs50, run50)
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)
from src.s13.part_q49 import ss_bracket

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(4))
COVERAGES = (1, 5, 20)
C_VARIANT = 5
HEADROOM_MIN = 3.0

# fallbacks used only when Q49B is not on disk, so this item can never be
# deleted by an upstream failure -- it degrades to the Q44D brackets instead
SS_FALLBACK = (0.296151179168909, 0.5597910632161168)
PROTEIN_SB_FALLBACK = (0.08333333333333333, 0.15)


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _bracket(cls):
    """(s_b_lo, s_b_hi, source) for one pore class."""
    b = _raw("Q49B") or {}
    for r in (b.get("brackets") or []):
        if r.get("pore_class") == cls and r.get("bracket_s_b"):
            lo, hi = r["bracket_s_b"]
            return float(lo), float(hi), "Q49B"
    if cls == "solid_state":
        return s_b_of(SS_FALLBACK[0]), s_b_of(SS_FALLBACK[1]), "Q44D fallback"
    return PROTEIN_SB_FALLBACK[0], PROTEIN_SB_FALLBACK[1], "Q44D fallback"


def _points(lo, hi, n_mid=1):
    pts = [round(float(lo), 5), round(float(hi), 5)]
    if n_mid:
        pts.append(round(float(np.sqrt(lo * hi)), 5))
    return sorted(set(pts))


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q50A", ("none", None),
           "SESSION 8's D4 DECIDED THE PORE CLASS ON THE WRONG AXIS. It "
           "compared solid-state against protein on level spread in pA at a "
           "COMMON s_b, before the additive/multiplicative split and before "
           "s_b was externally anchored. Re-run the comparison with s_b "
           "stratified per class (Q49B), the noise TYPE modelled per class "
           "(protein: dielectric-loss-dominated ADDITIVE with a low corner; "
           "solid-state: Hooge MULTIPLICATIVE), and the blockade per class "
           "(0.25 MEASURED vs 0.55-0.75 ASSUMED).",
           "no gate. This item exists to REPLACE a decision, and a decision "
           "scored against a threshold chosen by the same brief is not a "
           "decision. Report de-novo consensus accuracy per class at "
           "coverages 1, 5 and 20 across each class's own s_b bracket, with a "
           "shuffled-label control on every row, all four variance components, "
           "and the level headroom so an unphysical point can never be quoted. "
           "The acquisition band and the amplifier are carried as VARIANTS, "
           "never folded into the baseline. PREDICTION, stated so it can be "
           "wrong: protein wins on s_b by 3-10x but loses badly on absolute "
           "current -- its blocked current is ~80 pA against the live spec's "
           "~2870 pA -- so the additive amplifier floor eats the advantage and "
           "the classes may come out much closer than the s_b ratio suggests.",
           {"accuracy": S13_MARKS["accuracy"], "decoder": S13_MARKS["decoder"],
            "molecule_pool": S13_MARKS["molecule_pool"],
            "s_b_per_class": "EXTERNAL EVIDENCE, stratified (Q49B). The "
                             "protein side is RANGE ONLY and NEEDS "
                             "VERIFICATION.",
            "noise_type": "MODELLED per class; mchannel's calibration holds "
                          "the open-pore noise POWER fixed across mult_frac, "
                          "so this is a difference of type and not of amount",
            "blockade": "MEASURED for solid-state (Lee 2014); ASSUMED for "
                        "protein",
            "protein_I_open": PROTEIN["I_open_mark"],
            "protein_f_c": PROTEIN["f_c_mark"],
            "acquisition": PROTEIN["acq_mark"]})
    prereg("Q50B", ("none", None),
           "If protein wins, price the garage route honestly: pore "
           "availability, bilayer formation, stability and lifetime, "
           "temperature control, and whether any of it is possible without a "
           "wet lab. Include the ENZYME question -- session 8's RO2 found the "
           "motor is a brake plus a dwell regulariser, and Q34D has since made "
           "coverage free, so state whether a motor is still needed at all.",
           "a row per requirement with a cost, a garage-feasible flag and the "
           "specific blocking step. The enzyme gets its own analysis against "
           "RO2 and Q34D rather than being assumed necessary.",
           {"costs": "ASSUMED (order-of-magnitude)",
            "feasibility": "JUDGED, with the blocking step named per row",
            "enzyme_role": "MEASURED in session 8 (RO2: brake + dwell "
                           "regulariser); coverage substitution MEASURED in "
                           "Q34D at -0.0017 +- 0.0018"})
    prereg("Q50C", ("none", None),
           "The decision as a single table: pore class x (s_b, noise type, "
           "blockade, cost, garage-feasibility, achieved consensus accuracy at "
           "realistic depth).",
           "one row per class, every cell traceable to an item on disk, and "
           "NOT RUN wherever an input is missing rather than a blank.",
           {"table": "assembled from Q49B, Q50A and Q50B"})
    prereg("Q50D", ("none", None),
           "If protein wins on accuracy but fails on feasibility, say so and "
           "state what specifically blocks it. That is the fork the project "
           "has never examined.",
           "the verdict is derived from Q50A and Q50B rather than asserted, "
           "and the item states explicitly which of the four possible corners "
           "(protein wins/loses x feasible/not) the evidence actually lands "
           "in, plus what the project should do in that corner.",
           {"verdict": "DERIVED from Q50A and Q50B"})


# ---------------------------------------------------------------------------
def _run_arm(tag, spec, coverages, label):
    out = []
    for c in coverages:
        jobs = jobs50(f"{tag}_c{c}", spec, arm=ARM, c=int(c), pools=POOLS,
                      draws=DRAWS, sites=SITES)
        rows = run50(jobs, f"{label} c={c}")
        a = agg45(rows) or {}
        nz = class_noise(spec)
        out.append({"coverage": int(c), **a,
                    "pore_class": spec.get("pore_class"),
                    "s_b": float(spec.get("s_b")),
                    "level_headroom": nz.get("level_headroom"),
                    "physical": nz.get("physical"),
                    "i_dc_pA": nz.get("i_dc_pA"),
                    "sigma_level_pA": nz.get("sigma_level_pA"),
                    "noise_total_pA": nz.get("total_pA"),
                    "noise_to_level": nz.get("total_rel"),
                    "pink_frac_of_variance": nz.get("pink_frac_of_variance"),
                    "snr_model": nz.get("snr_model"),
                    "verdict_vs_090": verdict_vs_gate(
                        a.get("acc", 0.0),
                        max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
        checkpoint(f"{tag}_c{c}", {"n": len(rows), "acc": a.get("acc")})
        log(f"      [{label}] c={c} -> {a.get('acc', float('nan')):.4f} "
            f"(single-read {a.get('single_read_acc', float('nan')):.4f}, "
            f"noise/level {nz.get('total_rel', float('nan')):.3f})")
    return out


def q50a():
    """The pore-class comparison, re-run on the right axis."""
    t0 = time.time()
    guard = assert_solid_state_matches_anchor()
    ss_lo, ss_hi, ss_src = _bracket("solid_state")
    pr_lo, pr_hi, pr_src = _bracket("protein")
    table = []

    for cls, (lo, hi), src in (("solid_state", (ss_lo, ss_hi), ss_src),
                               ("protein", (pr_lo, pr_hi), pr_src)):
        for s_b in _points(lo, hi):
            if 1.0 / max(s_b, 1e-12) < HEADROOM_MIN:
                table.append({"pore_class": cls, "s_b": s_b,
                              "coverage": None,
                              "skipped": f"level headroom "
                                         f"{1.0 / s_b:.2f} < {HEADROOM_MIN} -- "
                                         f"the k-mer levels reach zero current "
                                         f"and the parameterisation has left "
                                         f"physics. Named, not clipped."})
                continue
            spec = dict(pore_class=cls, s_b=float(s_b))
            rows = _run_arm(f"Q50A_{cls}_{s_b:g}", spec, COVERAGES,
                            f"Q50A {cls} s_b={s_b:g}")
            for r in rows:
                r["bracket_source"] = src
                r["variant"] = "baseline (shared electronics and band)"
            table += rows

    # the variants: only for the protein class, only at C_VARIANT, because the
    # solid-state arm's band and amplifier are the session's measured live spec
    variants = []
    v_specs = [
        ("protein acquisition (400 b/s into 4 kHz)",
         dict(v_bases=PROTEIN["v_bases"], f_sample=PROTEIN["f_sample"])),
        ("quiet front end (0.020 pA/rtHz)",
         dict(i_white_amp=PROTEIN["i_white_amp_pA_rtHz"][0])),
        ("both",
         dict(v_bases=PROTEIN["v_bases"], f_sample=PROTEIN["f_sample"],
              i_white_amp=PROTEIN["i_white_amp_pA_rtHz"][0])),
        ("f_c at the noisy end (1000 Hz)", dict(f_c_Hz=1000.0)),
        ("f_c at the quiet end (100 Hz)", dict(f_c_Hz=100.0)),
    ]
    for vi, (name, over) in enumerate(v_specs):
        for s_b in (pr_lo, pr_hi):
            if 1.0 / max(s_b, 1e-12) < HEADROOM_MIN:
                continue
            spec = dict(pore_class="protein", s_b=float(s_b), **over)
            rows = _run_arm(f"Q50A_v{vi}_{s_b:g}", spec,
                            (C_VARIANT,), f"Q50A protein {name} s_b={s_b:g}")
            for r in rows:
                r["variant"] = name
                r["bracket_source"] = pr_src
            variants += rows

    def best(cls, c, rows=None):
        v = [r["acc"] for r in (rows if rows is not None else table)
             if r.get("pore_class") == cls and r.get("coverage") == c
             and r.get("acc") is not None]
        return None if not v else [float(min(v)), float(max(v))]

    ss20, pr20 = best("solid_state", 20), best("protein", 20)
    ss1, pr1 = best("solid_state", 1), best("protein", 1)
    v5 = [r["acc"] for r in variants if r.get("acc") is not None]
    pr_var = None if not v5 else [float(min(v5)), float(max(v5))]
    winner = None
    if ss20 and pr20:
        winner = ("protein" if pr20[0] > ss20[1] else
                  "solid_state" if ss20[0] > pr20[1] else
                  "OVERLAPPING -- the brackets cross and no class wins "
                  "outright at coverage 20")

    detail = {
        "pore_builder_guard": guard, "arm": ARM,
        "what_D4_got_wrong": (
            "session 8's D4 compared level spread in pA at a COMMON s_b. At a "
            "common s_b the solid-state pore wins trivially because its "
            "blocked current is ~2870 pA against a protein pore's ~80 pA, so "
            "the same fractional spread is 36x more pA. The question is what "
            "happens when each class carries ITS OWN s_b, and that is what is "
            "measured here."),
        "brackets": {
            "solid_state": {"s_b": [ss_lo, ss_hi], "source": ss_src,
                            "points": _points(ss_lo, ss_hi)},
            "protein": {"s_b": [pr_lo, pr_hi], "source": pr_src,
                        "points": _points(pr_lo, pr_hi),
                        "mark": "RANGE ONLY, NEEDS VERIFICATION -- both "
                                "protein endpoints are unverified and they "
                                "share a denominator (Q49A's honest caveat)"}},
        "class_definitions": {
            "solid_state": {k: v for k, v in SOLID_STATE.items()},
            "protein": {k: v for k, v in PROTEIN.items()
                        if not isinstance(v, tuple) or len(v) == 2}},
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "coverages": list(COVERAGES),
        "rows": table,
        "variant_rows": variants,
        "THE_COMPARISON": {
            "solid_state_consensus_at_c1": ss1,
            "protein_consensus_at_c1": pr1,
            "solid_state_consensus_at_c20": ss20,
            "protein_consensus_at_c20": pr20,
            "protein_variants_at_c5_span": pr_var,
            "winner_at_c20": winner,
        },
        "the_four_variance_components": {
            "sd_pool": "measured per row", "sd_draw": "measured per row",
            "sd_seed": "session value (S1)", "sd_corpus": "session value (S1)",
            "combined_sd": COMBINED_SD},
        "coverage_is_free": (
            "Q34D measured coverage substituting for per-molecule re-reads at "
            "-0.0017 +- 0.0018, so the coverage-20 row is the decision row and "
            "the coverage-1 row is diagnostic only."),
        "the_third_opinion": MCHANNEL_SB,
    }
    detail["reading"] = (
        f"With s_b stratified per class, de-novo consensus at coverage 20 "
        f"spans {'-' if not ss20 else f'[{ss20[0]:.4f}, {ss20[1]:.4f}]'} for "
        f"SOLID-STATE (s_b [{ss_lo:.4f}, {ss_hi:.4f}], multiplicative Hooge "
        f"noise, blockade 0.25 MEASURED) and "
        f"{'-' if not pr20 else f'[{pr20[0]:.4f}, {pr20[1]:.4f}]'} for PROTEIN "
        f"(s_b [{pr_lo:.4f}, {pr_hi:.4f}], additive dielectric noise, blockade "
        f"0.55-0.75 ASSUMED). Winner: {winner}. Protein variants -- its own "
        f"400 b/s band, a quieter front end, and the two ends of its 1/f "
        f"corner -- span "
        f"{'-' if not pr_var else f'[{pr_var[0]:.4f}, {pr_var[1]:.4f}]'} at "
        f"coverage 5. THE PROTEIN SIDE RESTS ENTIRELY ON RANGE-ONLY, "
        f"NEEDS-VERIFICATION EVIDENCE and is an interval, never a point.")
    m = [r for r in table if r.get("pore_class") == "protein"
         and r.get("coverage") == 20]
    ctl = [r for r in table if r.get("pore_class") == "solid_state"
           and r.get("coverage") == 20]
    record("Q50A", "Q50",
           None if not m else float(np.mean([r["acc"] for r in m])),
           None if not ctl else float(np.mean([r["acc"] for r in ctl])),
           detail, rows=table + variants, no_artefact_check=True,
           note=detail["reading"],
           sd_pool=next((r.get("sd_over_pools") for r in table
                         if r.get("sd_over_pools") is not None), None),
           sd_draw=next((r.get("sd_over_draws") for r in table
                         if r.get("sd_over_draws") is not None), None),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
GARAGE = [
    {"requirement": "the pore itself (alpha-hemolysin or MspA)",
     "cost_usd": 400,
     "detail": "aHL is sold as a lyophilised protein by general reagent "
               "suppliers at hobby-accessible prices; MspA is not -- it is a "
               "research construct, typically obtained by collaboration or "
               "expressed in-house. So the accessible protein pore is aHL, "
               "which has a LONGER reading head than MspA (a beta-barrel "
               "rather than a single constriction) and is therefore the WORSE "
               "of the two on exactly the axis Q49D says matters.",
     "garage_feasible": "YES for aHL, NO for MspA",
     "blocking_step": "MspA availability; aHL is purchasable",
     "mark": "ASSUMED (availability and price not verified in this run)"},
    {"requirement": "a lipid or triblock-copolymer bilayer",
     "cost_usd": 300,
     "detail": "a free-standing bilayer across a 20-100 um aperture, formed by "
               "painting or Montal-Mueller folding. Triblock copolymer "
               "membranes are far more robust than lipid and are what makes "
               "commercial devices survive shipping. Forming one is a "
               "technique, not a purchase: the yield on a first attempt is "
               "low and the failure mode (a leaky or absent membrane) is "
               "diagnosable only electrically.",
     "garage_feasible": "MARGINAL -- possible on a bench, unreliable without "
                        "practice",
     "blocking_step": "bilayer formation yield and the skill to diagnose a "
                      "bad one",
     "mark": "JUDGED"},
    {"requirement": "single-pore insertion and control",
     "cost_usd": 0,
     "detail": "pores insert stochastically from solution. Getting exactly ONE "
               "in the membrane means watching the conductance step and then "
               "stopping the process -- perfusion or a rapid dilution. A "
               "second insertion mid-run corrupts the read and is not always "
               "obvious in the trace.",
     "garage_feasible": "MARGINAL",
     "blocking_step": "no way to remove a second pore once it inserts; the "
                      "membrane must be re-formed",
     "mark": "JUDGED"},
    {"requirement": "stability and lifetime",
     "cost_usd": 0,
     "detail": "a lipid bilayer lives minutes to hours and is destroyed by "
               "vibration, bubbles, and voltage transients. A solid-state pore "
               "in SiN is effectively permanent and survives being dried and "
               "re-wetted. For an unattended overnight run -- which is what "
               "free coverage actually requires -- this difference is decisive.",
     "garage_feasible": "NO for unattended multi-hour runs",
     "blocking_step": "membrane lifetime against the run length free coverage "
                      "needs",
     "mark": "JUDGED"},
    {"requirement": "temperature control",
     "cost_usd": 200,
     "detail": "protein pore conductance and enzyme rate are both strongly "
               "temperature-dependent, so the level table drifts with ambient "
               "temperature. A Peltier stage with +-0.5 C is the usual answer. "
               "A solid-state pore's conductance also drifts but the level "
               "table is geometric rather than conformational, so the "
               "requirement is looser.",
     "garage_feasible": "YES -- a Peltier and a controller are cheap",
     "blocking_step": "none",
     "mark": "ASSUMED"},
    {"requirement": "the motor enzyme",
     "cost_usd": 800,
     "detail": "SEE THE ENZYME ANALYSIS BELOW -- this is the row that has "
               "changed since session 8.",
     "garage_feasible": "NO -- a processive motor enzyme coupled to a pore is "
                        "the single hardest component to obtain and to "
                        "characterise outside a funded lab",
     "blocking_step": "enzyme sourcing, loading chemistry, and knowing whether "
                      "it worked",
     "mark": "ASSUMED"},
]


def q50b():
    """The garage route, and the enzyme question re-opened."""
    t0 = time.time()
    a = _raw("Q50A") or {}
    d34 = _raw("Q34D") or {}
    total = sum(r["cost_usd"] for r in GARAGE)
    n_blocking = sum(1 for r in GARAGE
                     if str(r["garage_feasible"]).startswith("NO"))
    enzyme = {
        "what_session_8_found": "RO2: the motor enzyme is a BRAKE (it slows "
                                "translocation from ~1e6 to ~1e2-1e3 bases/s, "
                                "putting each base inside the acquisition "
                                "band) plus a DWELL REGULARISER (it makes the "
                                "per-base dwell far less variable, which the "
                                "HMM's transition model depends on).",
        "what_changed_since": "Q34D measured coverage substituting for "
                              "per-molecule re-reads at "
                              f"{d34.get('paired_gain') if d34 else '-0.0017'} "
                              "-- i.e. FREE. That removes one argument for the "
                              "motor (you no longer need to re-read a single "
                              "molecule) but it does NOT remove the other two.",
        "is_a_motor_still_needed": (
            "YES, and this is the honest answer rather than the convenient "
            "one. Free coverage buys independent MOLECULES; it does not slow "
            "any of them down. Without a brake, an unbraked translocation puts "
            "each base's dwell far above the sampling rate and there is no "
            "signal to average at any coverage. The live spec's 1000 bases/s "
            "IS a braked number and has been since session 8 -- it is an "
            "unbought assumption in BOTH classes, not a protein-specific "
            "cost."),
        "the_asymmetry_that_matters": (
            "a protein pore's brake is an ENZYME -- sourced, loaded and "
            "characterised. A solid-state pore's brake is whatever slows the "
            "strand: salt gradient, viscosity, surface interaction, or "
            "voltage. Neither is bought here. But the solid-state options are "
            "physical knobs on a bench, and the enzyme is a reagent with a "
            "supply chain. That is the real difference between the two rows, "
            "and session 8 priced it as if both were free."),
        "what_it_costs_to_settle": "measure the translocation velocity of one "
                                   "strand through one fabricated pore at "
                                   "several salt concentrations. If nothing "
                                   "gets below ~1e4 bases/s the solid-state "
                                   "route needs an enzyme too, and the classes "
                                   "converge on cost.",
        "mark": "MEASURED in session 8 (RO2) + MEASURED in Q34D; the "
                "conclusion here is DERIVED from both",
    }
    win = ((a.get("THE_COMPARISON") or {}).get("winner_at_c20"))
    detail = {
        "requirements": GARAGE,
        "total_incremental_cost_usd": total,
        "n_requirements_that_block": n_blocking,
        "the_enzyme_question": enzyme,
        "what_the_solid_state_route_does_not_need": [
            "a membrane that has to be formed by hand and lives for minutes",
            "a stochastic single-pore insertion that cannot be undone",
            "a protein with a supply chain and a cold chain",
            "an enzyme, IF a physical brake can be found -- which is itself "
            "unbought",
        ],
        "the_honest_summary": (
            f"the incremental hardware cost of the protein route is about "
            f"${total}, which the project can afford. It is NOT the cost that "
            f"blocks it: {n_blocking} of {len(GARAGE)} requirements are marked "
            f"NOT garage-feasible, and the binding ones are bilayer LIFETIME "
            f"against the run length that free coverage needs, and the motor "
            f"enzyme. Both are technique and supply-chain problems, not budget "
            f"problems, and neither is fixed by spending more."),
        "accuracy_context": f"Q50A's winner at coverage 20: {win}",
    }
    detail["reading"] = detail["the_honest_summary"]
    record("Q50B", "Q50", float(total), None, detail, rows=GARAGE,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q50c():
    """The decision table."""
    t0 = time.time()
    a = _raw("Q50A") or {}
    b = _raw("Q50B") or {}
    cmp_ = a.get("THE_COMPARISON") or {}
    br = a.get("brackets") or {}
    rows = []
    for cls, noise, blk, cost, feas in (
            ("solid_state", "Hooge MULTIPLICATIVE (mult_frac 1.0), corner "
                            "~20.5 kHz at the live spec",
             "0.25 MEASURED (Lee 2014)", 335,
             "YES -- the session's entire BOM is built for it"),
            ("protein", "dielectric-loss ADDITIVE (mult_frac 0.0), corner "
                        "100-1000 Hz ASSUMED",
             "0.55-0.75 ASSUMED", 335 + int(b.get(
                 "total_incremental_cost_usd") or 0),
             "NO -- bilayer lifetime and the motor enzyme (Q50B)")):
        bb = (br.get(cls) or {})
        acc20 = cmp_.get(f"{cls}_consensus_at_c20")
        acc1 = cmp_.get(f"{cls}_consensus_at_c1")
        rows.append({
            "pore_class": cls,
            "s_b_bracket": bb.get("s_b"),
            "s_b_source": bb.get("source"),
            "noise_type": noise,
            "blockade": blk,
            "cost_usd": cost,
            "garage_feasible": feas,
            "consensus_at_c1": acc1,
            "consensus_at_c20_REALISTIC_DEPTH": acc20,
            "evidence_quality": ("both endpoints primary-source-derived"
                                 if cls == "solid_state" else
                                 "BOTH endpoints RANGE ONLY, NEEDS "
                                 "VERIFICATION, and they share a denominator"),
        })
    detail = {
        "table": rows,
        "winner_on_accuracy": cmp_.get("winner_at_c20"),
        "winner_on_feasibility": "solid_state, by "
                                 f"{b.get('n_requirements_that_block')} "
                                 "blocking requirements to 0",
        "how_to_read_it": (
            "the accuracy columns are intervals over each class's own s_b "
            "bracket and the two brackets are NOT of equal evidential quality: "
            "the solid-state one comes from two primary sources and the "
            "protein one from two range-only recollections that share a "
            "denominator. A protein win of less than the width of its own "
            "bracket is not a win."),
        "not_run": [k for k, v in (("Q50A", a), ("Q50B", b)) if not v],
    }
    detail["reading"] = (
        "; ".join(f"{r['pore_class']}: s_b {r['s_b_bracket']}, {r['noise_type'][:38]}, "
                  f"blockade {r['blockade'][:22]}, ${r['cost_usd']}, "
                  f"garage {str(r['garage_feasible'])[:3]}, consensus@20 "
                  f"{r['consensus_at_c20_REALISTIC_DEPTH']}" for r in rows)
        or "Q50A/Q50B have not run")
    record("Q50C", "Q50", None, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q50d():
    """The fork: which corner does the evidence land in?"""
    t0 = time.time()
    a = _raw("Q50A") or {}
    b = _raw("Q50B") or {}
    cmp_ = a.get("THE_COMPARISON") or {}
    win = cmp_.get("winner_at_c20")
    n_block = int(b.get("n_requirements_that_block") or 0)
    protein_wins = (win == "protein")
    feasible = (n_block == 0)
    corner = ("protein wins and is feasible" if (protein_wins and feasible) else
              "PROTEIN WINS ON ACCURACY AND FAILS ON FEASIBILITY"
              if protein_wins else
              "solid-state wins outright" if win == "solid_state" else
              "NEITHER CLASS WINS OUTRIGHT -- the accuracy brackets overlap")
    what_to_do = {
        "protein wins and is feasible":
            "switch classes. Nothing in the project survives that unchanged.",
        "PROTEIN WINS ON ACCURACY AND FAILS ON FEASIBILITY":
            "this is the fork the project has never examined, and the honest "
            "reading is that the DEVICE and the SCIENCE part company here: the "
            "better instrument is not the one this project can build. The "
            "correct response is NOT to re-argue the accuracy -- it is to "
            "state the ceiling of the buildable class plainly (Q49C, Q52) and "
            "to sell the device at the task rung that ceiling clears, while "
            "recording that a protein pore would clear more. Anyone with a wet "
            "lab should read Q50A and build the other one.",
        "solid-state wins outright":
            "session 8's D4 reached the right answer for the wrong reason. "
            "Keep the class, and record that the reason is NOT the one D4 "
            "gave: it is that the solid-state pore's blocked current is ~36x "
            "larger, so the additive amplifier floor is a much smaller "
            "fraction of its level spread -- which more than compensates for "
            "its far worse s_b.",
        "NEITHER CLASS WINS OUTRIGHT -- the accuracy brackets overlap":
            "the class decision is NOT DECIDABLE on the current evidence, and "
            "the reason is the protein bracket's quality rather than the "
            "measurement. Keep solid-state on feasibility alone -- which is a "
            "legitimate tie-break -- and record that the accuracy argument was "
            "never available.",
    }
    detail = {
        "winner_on_accuracy_at_c20": win,
        "accuracy_intervals": {
            "solid_state": cmp_.get("solid_state_consensus_at_c20"),
            "protein": cmp_.get("protein_consensus_at_c20")},
        "n_blocking_feasibility_requirements": n_block,
        "blocking_requirements": [r["requirement"] for r in GARAGE
                                  if str(r["garage_feasible"]).startswith("NO")],
        "THE_CORNER": corner,
        "what_the_project_should_do": what_to_do.get(corner, "-"),
        "what_specifically_blocks_protein": [
            {"requirement": r["requirement"],
             "blocking_step": r["blocking_step"],
             "cost_usd": r["cost_usd"]}
            for r in GARAGE if str(r["garage_feasible"]).startswith("NO")],
        "why_this_fork_was_never_examined": (
            "because D4 closed it in session 8 on a level-spread comparison at "
            "a common s_b, and no later session re-opened a decision that had "
            "already been made. Five sessions of work then ran downstream of "
            "it. The lesson is the same one Q44F taught about parameter "
            "transfer: a decision inherits the axis it was made on, and when "
            "the axis changes the decision has to be re-made rather than "
            "re-cited."),
        "not_run": [k for k, v in (("Q50A", a), ("Q50B", b)) if not v],
    }
    detail["reading"] = (
        f"{corner}. {detail['what_the_project_should_do']}")
    record("Q50D", "Q50", None, None, detail,
           rows=detail["what_specifically_blocks_protein"],
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q50A", what="the pore-class comparison re-run with s_b "
                             "stratified and the noise type per class",
             fn=q50a, register=register, max_reads=20, est_s=10800,
             gates=["Q50A"], needs=["Q49B"]),
        dict(id="Q50B", what="the garage route for a protein pore, priced "
                             "honestly, and the enzyme question",
             fn=q50b, register=register, max_reads=0, est_s=120,
             gates=["Q50B"]),
        dict(id="Q50C", what="the pore-class decision table",
             fn=q50c, register=register, max_reads=0, est_s=120,
             gates=["Q50C"], needs=["Q50A", "Q50B"]),
        dict(id="Q50D", what="the fork: protein wins on accuracy and fails on "
                             "feasibility?",
             fn=q50d, register=register, max_reads=0, est_s=120,
             gates=["Q50D"], needs=["Q50A", "Q50B"]),
    ]
