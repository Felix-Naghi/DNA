"""Q55 -- THE PROTEIN PORE: THE ONLY LIVE PATH TO BASE RESOLUTION.

Q49A stratified s_b by pore class and found the two classes disjoint: solid
state [0.0141, 0.0266], protein [0.0833, 0.1500], a factor of 5.78 apart. Q49D
found geometry buys 1.29-4.07x of that and the residual needs a chemical
interaction the model does not carry. Q49E found no cheap solid-state route to
it. Q54 confirmed the solid-state kill at the measured sensing length.

So the protein pore is the only live path to de-novo base resolution, and this
item completes Q50 by answering the question the project has never examined:
WHAT DOES IT ACTUALLY TAKE TO BUILD ONE HERE.

  Q55A  the live spec re-run at the PROTEIN bracket, with protein-class noise
        (additive dielectric-loss, low corner) and protein-class blockade.
        Single-read and consensus to depth 50, draw- and pool-averaged, with
        the ASSUMED protein parameters SWEPT so the answer is an interval.
  Q55B  does it clear 0.90, and at what coverage. Interval, not a point.
  Q55C  garage feasibility, in detail, per requirement:
        ACHIEVABLE / HARD / BLOCKING.
  Q55D  the MOTOR question, measured rather than argued. Session 8's RO2 found
        the enzyme is a brake plus a dwell regulariser; Q34D made coverage
        free. Does free coverage plus passive braking substitute for a motor?
  Q55E  total BOM, total difficulty, and the single blocking item.

EVERY PROTEIN PARAMETER IN THIS ITEM IS ASSUMED OR EXTERNAL-EVIDENCE-RANGE
(cell50.PROTEIN). None was re-read from a primary source during this run. They
are swept for exactly that reason and the output is an interval.

ONE DEVICE-CLASS NOTE, from Q59A's standing check. The protein arm inherits the
live spec's KINETICS and ACQUISITION fields but NOT its salt: 4 M KCl is a
solid-state-only operating point (a lipid bilayer and any enzyme fail there),
and the protein arm's currents come from the PROTEIN block rather than from the
4 M conductance. That is stated here rather than assumed, because assuming it
silently is the exact fault this session is trying not to repeat.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell50 import (PROTEIN, agg45, assert_solid_state_matches_anchor,
                            class_noise, jobs50, run50)
from src.s13.cell59 import agg45 as _agg59  # noqa: F401  (same aggregator)
from src.s13.cell59 import jobs59, run59
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)
from src.s13.part_q50 import PROTEIN_SB_FALLBACK, _bracket, _points

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(4))
SITES_DEEP = tuple(range(2))
COVERAGES = (1, 2, 3, 5, 10, 20)
COVERAGES_DEEP = (50,)
C_VARIANT = 20
HEADROOM_MIN = 3.0

# The ASSUMED protein parameters, swept as VARIANTS at the bracket mid so the
# headline interval covers parameter uncertainty and not just s_b.
VARIANTS = (
    ("baseline", {}, "f_c at the mid of [100, 1000] Hz, the SAME amplifier as "
                     "the solid-state spec (0.060 pA/rtHz), blockade at the "
                     "mid of [0.55, 0.75], I_open at the mid of [180, 260] pA, "
                     "and the solid-state acquisition band"),
    ("fc_low", dict(f_c_Hz=PROTEIN["f_c_Hz"][0]), "the quiet end of the "
     "ASSUMED 1/f corner range"),
    ("fc_high", dict(f_c_Hz=PROTEIN["f_c_Hz"][1]), "the noisy end"),
    ("amp_quiet", dict(i_white_amp=PROTEIN["i_white_amp_pA_rtHz"][0]),
     "a quieter front end. Reported separately, never merged into the "
     "baseline, because it is a DIFFERENT amplifier and therefore a different "
     "BOM line."),
    ("blockade_low", dict(blockade=PROTEIN["blockade"][0]),
     "the shallow end of the ASSUMED blockade range: a larger residual "
     "current, so a larger absolute level spread but a larger noise too"),
    ("blockade_high", dict(blockade=PROTEIN["blockade"][1]),
     "the deep end"),
    ("i_open_low", dict(i_open_pA=PROTEIN["I_open_pA"][0]),
     "the low end of the ASSUMED open-pore current"),
    ("ont_acquisition", dict(v_bases=PROTEIN["v_bases"],
                             f_sample=PROTEIN["f_sample"]),
     "motor-controlled 400 bases/s into a 4 kHz band -- the ONT-class "
     "acquisition, carried as a VARIANT so the band change is not confounded "
     "with the pore class"),
)

# The motor question, as four measurable kinetics settings.
MOTOR_ARMS = (
    ("motor_ont", dict(v_bases=400.0, f_sample=4000.0, motion="braked",
                       dwell_cv=0.5),
     "an ONT-class enzyme motor: 400 bases/s, tightly regularised dwells. "
     "This is the thing the molecular-biology programme would buy."),
    ("motor_live_spec", dict(v_bases=1000.0, f_sample=16000.0,
                             motion="braked", dwell_cv=0.75),
     "the live spec's own kinetics -- which Q59A shows are ALREADY a motor's, "
     "in both pore classes."),
    ("no_motor_1e4", dict(v_bases=1.0e4, f_sample=16000.0, motion="free",
                          dwell_cv=1.0),
     "no enzyme: exponential dwells at 1e4 bases/s, the SLOW end of unretarded "
     "ssDNA transit and therefore the most favourable no-motor case"),
    ("no_motor_1e5", dict(v_bases=1.0e5, f_sample=16000.0, motion="free",
                          dwell_cv=1.0),
     "no enzyme at 1e5 bases/s, the middle of the reported range"),
)
MOTOR_COVERAGES = (1, 20, 50)


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _protein_bracket():
    lo, hi, src = _bracket("protein")
    if not (lo and hi):
        lo, hi, src = (*PROTEIN_SB_FALLBACK, "hard fallback")
    return float(lo), float(hi), src


def _run(tag, spec, coverages, label, sites_by_cov=None):
    out = []
    for c in coverages:
        sites = (sites_by_cov or {}).get(int(c), SITES)
        jobs = jobs50(f"{tag}_c{c}", spec, arm=ARM, c=int(c), pools=POOLS,
                      draws=DRAWS, sites=sites)
        rows = run50(jobs, f"{label} c={c}")
        a = agg45(rows) or {}
        nz = class_noise(spec)
        out.append({"coverage": int(c), "n_sites": len(sites), **a,
                    "pore_class": spec.get("pore_class"),
                    "s_b": float(spec.get("s_b")),
                    "level_headroom": nz.get("level_headroom"),
                    "physical": nz.get("physical"),
                    "i_dc_pA": nz.get("i_dc_pA"),
                    "sigma_level_pA": nz.get("sigma_level_pA"),
                    "noise_to_level": nz.get("total_rel"),
                    "pink_frac_of_variance": nz.get("pink_frac_of_variance"),
                    "verdict_vs_090": verdict_vs_gate(
                        a.get("acc", 0.0),
                        max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
        checkpoint(f"{tag}_c{c}", {"n": len(rows), "acc": a.get("acc")})
        log(f"      [{label}] c={c} -> {a.get('acc', float('nan')):.4f} "
            f"(single-read {a.get('single_read_acc', float('nan')):.4f}, "
            f"ctrl {a.get('ctrl', float('nan')):.4f})")
    return out


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q55A", ("none", None),
           "THE ONLY LIVE PATH TO BASE RESOLUTION. Q49-Q54 killed the "
           "solid-state de-novo case inside the bracket the published "
           "solid-state evidence supports. Q50A measured the protein class at "
           "coverages 1, 5 and 20 only. Re-run the live spec at the PROTEIN "
           "bracket [0.0833, 0.1500] with protein-class noise (additive "
           "dielectric-loss, low corner) and protein-class blockade, to depth "
           "50, with every ASSUMED protein parameter swept.",
           "no gate on the run itself -- Q55B applies the 0.90 gate to the "
           "curve. Report single-read and de-novo consensus accuracy at "
           "coverages 1 to 50 across the protein s_b bracket, plus seven "
           "parameter variants at the bracket mid, each with a shuffled-label "
           "control, the four variance components, the level headroom and the "
           "noise-to-level ratio. The output is an INTERVAL over the bracket "
           "and the variants, never a point. PREDICTION: the protein arm "
           "clears 0.90 at modest depth over most of its bracket, and the "
           "binding uncertainty is the ASSUMED 1/f corner rather than s_b.",
           {"accuracy": S13_MARKS["accuracy"], "decoder": S13_MARKS["decoder"],
            "molecule_pool": S13_MARKS["molecule_pool"],
            "s_b_protein": "EXTERNAL EVIDENCE, RANGE ONLY, NEEDS VERIFICATION "
                           "(Q49B protein bracket)",
            "protein_I_open": PROTEIN["I_open_mark"],
            "protein_blockade": PROTEIN["blockade_mark"],
            "protein_f_c": PROTEIN["f_c_mark"],
            "protein_amplifier": PROTEIN["i_white_mark"],
            "acquisition": PROTEIN["acq_mark"],
            "salt": "the protein arm does NOT inherit the 4 M KCl operating "
                    "point -- a bilayer and an enzyme do not survive it. "
                    "Stated per Q59A's standing check rather than assumed."})
    prereg("Q55B", ("ge", 0.90),
           "Does the protein path clear 0.90 de-novo base accuracy, and at "
           "what coverage? This is the question the whole project has been "
           "asking, asked for the first time at a pore class whose published "
           "s_b supports it.",
           "the gate is the project's own 0.90, applied on the standing +-2 "
           "sem rule to the WORST bracket endpoint at each coverage, with the "
           "shallowest clearing coverage reported per endpoint and per "
           "variant. The headline is an INTERVAL over the bracket and the "
           "variants. A point estimate would hide exactly the uncertainty "
           "this item exists to expose.",
           {"gate": "0.90 de-novo base accuracy, the project's own",
            "rule": "+-2 sem = UNRESOLVED",
            "interval": "over the s_b bracket AND the ASSUMED-parameter "
                        "variants"})
    prereg("Q55C", ("none", None),
           "GARAGE FEASIBILITY, honestly and in detail: pore sourcing and "
           "cost, membrane formation without a wet lab, membrane lifetime and "
           "stability at room temperature, temperature control, reagent cold "
           "chain, and shelf life.",
           "one row per requirement, each marked ACHIEVABLE / HARD / BLOCKING "
           "with the specific step that makes it so, a cost, and what would "
           "have to change to move it up a grade. Q50B priced the hardware at "
           "$1700 and marked 2 of 6 requirements; this item does the "
           "requirement-level detail the brief asks for and states which of "
           "its rows are JUDGED rather than measured -- all of them are.",
           {"costs": "ASSUMED (order-of-magnitude, 2026 catalogue prices)",
            "feasibility": "JUDGED per row, with the blocking step named",
            "provenance": "no row here is a measurement. This is an "
                          "engineering judgement and is marked as one."})
    prereg("Q55D", ("none", None),
           "THE MOTOR QUESTION, measured rather than argued. Session 8's RO2 "
           "found the enzyme is a brake plus a dwell regulariser. Coverage is "
           "now free (Q34D). Is a motor still required, or does free coverage "
           "plus passive braking suffice? This is the difference between a "
           "chemistry order and a molecular-biology programme.",
           "measure de-novo accuracy at the protein bracket under four "
           "kinetics settings -- an ONT-class motor (400 b/s, dwell_cv 0.5), "
           "the live spec's own kinetics (1000 b/s, dwell_cv 0.75, which "
           "Q59A shows is ALREADY a motor), and no motor at 1e4 and 1e5 "
           "bases/s with exponential dwells -- at coverages 1, 20 and 50. The "
           "test the brief actually asks is whether DEPTH under no-motor "
           "kinetics reaches the motor arm's SINGLE-READ accuracy. "
           "PREDICTION: it does not, because coverage averages independent "
           "reads and cannot recover a base that was never sampled.",
           {"kinetics": "MODELLED; the no-motor speeds are EXTERNAL EVIDENCE, "
                        "RANGE ONLY, NEEDS VERIFICATION",
            "motion": "'free' is exponential dwells and still cannot skip a "
                      "base, so the no-motor arms are an UPPER BOUND",
            "coverage_is_free": "MEASURED (Q34D, -0.0017 +- 0.0018)",
            "enzyme_role": "MEASURED in session 8 (RO2: brake + dwell "
                           "regulariser)"})
    prereg("Q55E", ("none", None),
           "Total BOM and total difficulty for the protein path, with a "
           "verdict: BUILDABLE IN A GARAGE / BUILDABLE WITH A WET LAB / NOT "
           "BUILDABLE, and the single blocking item named.",
           "assemble the BOM from Q50B and Q55C, add the motor line only if "
           "Q55D says it is required, and derive the verdict from the row "
           "grades rather than asserting it: any BLOCKING row that a garage "
           "cannot clear forces at most BUILDABLE WITH A WET LAB, and a row "
           "nothing can clear forces NOT BUILDABLE. Name ONE blocking item.",
           {"bom": "assembled from Q50B (hardware) and Q55C (consumables and "
                   "biology)",
            "verdict": "DERIVED from the row grades, not asserted"})


# ---------------------------------------------------------------------------
def q55a():
    """The protein bracket, to depth 50, with the assumed parameters swept."""
    t0 = time.time()
    guard = assert_solid_state_matches_anchor()
    lo, hi, src = _protein_bracket()
    pts = _points(lo, hi)
    mid = pts[len(pts) // 2]
    sites_by_cov = {c: SITES_DEEP for c in COVERAGES_DEEP}
    table = []
    for s_b in pts:
        if 1.0 / max(s_b, 1e-12) < HEADROOM_MIN:
            table.append({"s_b": s_b, "variant": "baseline", "coverage": None,
                          "skipped": "level headroom below 3 -- unphysical"})
            continue
        spec = dict(pore_class="protein", s_b=float(s_b))
        rows = _run(f"Q55A_sb{s_b:g}", spec,
                    COVERAGES + COVERAGES_DEEP,
                    f"Q55A protein s_b={s_b:g}", sites_by_cov)
        for r in rows:
            r.update(variant="baseline", variant_why=VARIANTS[0][2],
                     endpoint=("LOW (worst)" if s_b == min(pts) else
                               "HIGH (best)" if s_b == max(pts) else "MID"))
        table += rows

    variant_rows = []
    for name, kwargs, why in VARIANTS[1:]:
        spec = dict(pore_class="protein", s_b=float(mid), **kwargs)
        rows = _run(f"Q55A_{name}", spec, (1, C_VARIANT),
                    f"Q55A variant {name}")
        for r in rows:
            r.update(variant=name, variant_why=why, endpoint="MID",
                     variant_kwargs={k: float(v) for k, v in kwargs.items()})
        variant_rows += rows
    table += variant_rows

    def at(s_b, c, variant="baseline", key="acc"):
        return next((r.get(key) for r in table
                     if r.get("variant") == variant
                     and r.get("coverage") == c
                     and abs(float(r.get("s_b", -1)) - s_b) < 1e-6), None)

    base = [r for r in table if r.get("variant") == "baseline"
            and r.get("acc") is not None]
    deep = [r for r in base if r["coverage"] == max(COVERAGES_DEEP)]
    single = [r for r in base if r["coverage"] == 1]
    q50a = _raw("Q50A") or {}
    detail = {
        "pore_builder_guard": guard, "arm": ARM,
        "protein_bracket_s_b": [lo, hi], "bracket_source": src,
        "points": pts, "mid": mid,
        "protein_parameter_block": {k: v for k, v in PROTEIN.items()},
        "coverages": list(COVERAGES + COVERAGES_DEEP),
        "n_pools": len(POOLS), "n_draws": len(DRAWS),
        "deep_coverage_sites": len(SITES_DEEP),
        "rows": table,
        "single_read_interval": ([min(r["single_read_acc"] for r in single),
                                  max(r["single_read_acc"] for r in single)]
                                 if single else None),
        "consensus_50_interval": ([min(r["acc"] for r in deep),
                                   max(r["acc"] for r in deep)]
                                  if deep else None),
        "variant_spread_at_c20": {
            r["variant"]: r["acc"] for r in table
            if r.get("coverage") == C_VARIANT and r.get("acc") is not None},
        "widest_uncertainty_source": (
            "compare the spread of `consensus_50_interval` (which is s_b) "
            "against the spread of `variant_spread_at_c20` (which is the "
            "ASSUMED protein parameters). The larger one is what a bench "
            "measurement should attack first, and Q58 ranks it."),
        "how_this_extends_Q50A": {
            "Q50A_coverages": [1, 5, 20],
            "Q50A_protein_rows": [r for r in (q50a.get("rows") or [])
                                  if r.get("pore_class") == "protein"][:12],
            "what_is_new": "depth 50, seven parameter variants, and the "
                           "interval rather than the point."},
        "salt_note": ("the protein arm does not inherit the 4 M KCl operating "
                      "point. Its currents come from the PROTEIN block "
                      "(I_open 180-260 pA), not from the 4 M conductance."),
    }
    detail["reading"] = "; ".join(
        f"{r.get('variant')} s_b {r.get('s_b'):.4f} c={r.get('coverage')} -> "
        f"{r['acc']:.4f} +- {r.get('sem_over_draws', 0.0):.4f} "
        f"[{r.get('verdict_vs_090')}]"
        for r in table if r.get("acc") is not None)
    worst_deep = min(deep, key=lambda r: r["acc"], default={})
    record("Q55A", "Q55", worst_deep.get("acc"), worst_deep.get("ctrl"),
           detail, rows=table, no_artefact_check=True,
           note=detail["reading"], sd_pool=worst_deep.get("sd_over_pools"),
           sd_draw=worst_deep.get("sd_over_draws"), n_pools=len(POOLS),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q55b():
    """Does the protein path clear 0.90, and at what coverage."""
    t0 = time.time()
    d = _raw("Q55A") or {}
    rows = [r for r in (d.get("rows") or []) if r.get("acc") is not None]
    if not rows:
        detail = {"status": "NOT RUN -- Q55A produced no rows",
                  "reading": "NOT RUN: Q55A has no rows on disk."}
        record("Q55B", "Q55", None, None, detail, no_artefact_check=True,
               note=detail["reading"], t_wall=time.time() - t0)
        return detail

    per = {}
    for r in rows:
        key = (r.get("variant"), round(float(r["s_b"]), 5))
        per.setdefault(key, []).append(r)
    summary = []
    for (variant, s_b), rs in sorted(per.items(), key=lambda kv: str(kv[0])):
        rs = sorted(rs, key=lambda r: r["coverage"])
        first = next((r for r in rs
                      if verdict_vs_gate(r["acc"],
                                         max(r.get("sem_over_draws", 0.0),
                                             1e-9), 0.90) == "CLEARS"), None)
        marg = next((r for r in rs
                     if verdict_vs_gate(r["acc"],
                                        max(r.get("sem_over_draws", 0.0),
                                            1e-9), 0.90) == "UNRESOLVED"),
                    None)
        best = max(rs, key=lambda r: r["acc"])
        summary.append({
            "variant": variant, "s_b": s_b,
            "endpoint": rs[0].get("endpoint"),
            "coverages_measured": [r["coverage"] for r in rs],
            "shallowest_clearing_coverage": (None if first is None
                                             else first["coverage"]),
            "accuracy_there": (None if first is None else first["acc"]),
            "sem_there": (None if first is None
                          else first.get("sem_over_draws")),
            "first_unresolved_coverage": (None if marg is None
                                          else marg["coverage"]),
            "best_accuracy_measured": best["acc"],
            "best_coverage": best["coverage"],
            "verdict": ("CLEARS" if first is not None else
                        "UNRESOLVED" if marg is not None else "FAILS")})

    base = [s for s in summary if s["variant"] == "baseline"]
    clears = [s for s in summary if s["verdict"] == "CLEARS"]
    depths = [s["shallowest_clearing_coverage"] for s in clears
              if s["shallowest_clearing_coverage"] is not None]
    accs = [s["best_accuracy_measured"] for s in summary]
    base_accs = [s["best_accuracy_measured"] for s in base]
    worst_base = min(base, key=lambda s: s["best_accuracy_measured"],
                     default={})
    verdict = ("CLEARS ACROSS THE BRACKET"
               if base and all(s["verdict"] == "CLEARS" for s in base) else
               "CLEARS AT PART OF THE BRACKET" if clears else
               "DOES NOT CLEAR ANYWHERE")
    detail = {
        "rows": summary,
        "protein_bracket_s_b": d.get("protein_bracket_s_b"),
        "n_configurations": len(summary),
        "n_clearing": len(clears),
        "coverage_interval_to_clear": ([min(depths), max(depths)]
                                       if depths else None),
        "accuracy_interval_over_everything": ([min(accs), max(accs)]
                                              if accs else None),
        "accuracy_interval_over_the_BRACKET_only": ([min(base_accs),
                                                     max(base_accs)]
                                                    if base_accs else None),
        "worst_bracket_endpoint": worst_base,
        "VERDICT": verdict,
        "the_interval_not_the_point": (
            "the headline is the interval over the s_b bracket AND the "
            "ASSUMED-parameter variants. Every protein parameter in it is "
            "ASSUMED or EXTERNAL-EVIDENCE-RANGE and none was re-read from a "
            "primary source in this run, so a point estimate would be a "
            "statement the evidence cannot support."),
        "what_this_does_not_settle": (
            "clearing 0.90 in simulation at a protein-class s_b says the "
            "CHANNEL supports base resolution. It says nothing about whether "
            "this project can build the channel, which is Q55C/Q55D/Q55E and "
            "is where the protein path is actually decided."),
    }
    lo_hi = detail["accuracy_interval_over_the_BRACKET_only"]
    detail["reading"] = (
        f"PROTEIN PATH: {verdict}. Over the bracket the best measured de-novo "
        f"consensus accuracy spans "
        f"{'-' if not lo_hi else f'[{lo_hi[0]:.4f}, {lo_hi[1]:.4f}]'}"
        f"; {len(clears)} of {len(summary)} configurations clear 0.90 on the "
        f"+-2 sem rule, at coverages "
        f"{'-' if not depths else f'{min(depths)} to {max(depths)}'}.")
    record("Q55B", "Q55",
           (worst_base.get("best_accuracy_measured") if worst_base else None),
           0.90, detail, rows=summary, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
GARAGE = [
    dict(requirement="alpha-hemolysin or MspA protein",
         detail="alpha-HL is sold as a lyophilised powder by several "
                "catalogue suppliers (it is a standard toxin reagent, "
                "~$200-500 for 0.5-1 mg, which is millions of pores). MspA "
                "is NOT a catalogue item in its sequencing form: the useful "
                "variant is a mutant (M2-NNN and relatives) that must be "
                "expressed and purified, or obtained under an agreement. "
                "alpha-HL is the garage-accessible pore and it is the one "
                "with the worse reading head -- a ~5 nm beta-barrel that "
                "reads over more bases than MspA's single 0.6 nm "
                "constriction.",
         grade="ACHIEVABLE", cost_usd=400.0,
         blocking_step="none for alpha-HL. For MspA: protein expression, "
                       "which needs a wet lab.",
         to_improve="an MspA mutant would raise the level contrast; it is a "
                    "wet-lab or a collaboration, not a purchase.",
         mark="ASSUMED (catalogue prices, not re-checked in this run)"),
    dict(requirement="membrane: lipid bilayer vs triblock copolymer",
         detail="a painted or folded DPhPC lipid bilayer over a 20-100 um "
                "aperture is a classic bench technique that needs no clean "
                "room -- but it needs practice, and its yield in untrained "
                "hands is low. Triblock copolymer membranes (PMOXA-PDMS-"
                "PMOXA and relatives) are far more robust mechanically and "
                "chemically and are what makes a portable device possible; "
                "they are also a specialist purchase and the polymer is the "
                "part of the ONT stack that is genuinely proprietary.",
         grade="HARD", cost_usd=300.0,
         blocking_step="reproducible membrane formation. Not one bilayer -- "
                       "a bilayer you can make again tomorrow.",
         to_improve="buy a commercial bilayer chip/cartridge with the "
                    "aperture and the fluidics already made; this converts a "
                    "skill into a purchase and is the single highest-value "
                    "$ in the protein BOM.",
         mark="JUDGED"),
    dict(requirement="pore insertion into the membrane",
         detail="add pore protein to the cis chamber and wait for a "
                "single-channel insertion step in the current trace. This is "
                "a stochastic process: too much protein gives multiple "
                "insertions and the trace is unusable; too little gives "
                "none. Getting exactly one is a titration, and the "
                "electronics must be good enough to SEE the insertion step "
                "(~20-100 pA) in real time.",
         grade="ACHIEVABLE", cost_usd=0.0,
         blocking_step="none, given a stable membrane and a working "
                       "amplifier. It is fiddly rather than blocked.",
         to_improve="automated insertion detection with a voltage-reversal "
                    "reject; ~a day of software.",
         mark="JUDGED"),
    dict(requirement="membrane lifetime and stability at room temperature",
         detail="a lipid bilayer on an open aperture typically survives "
                "minutes to hours and is destroyed by mechanical shock, "
                "bubbles and voltage transients. A triblock membrane "
                "survives far longer. Either way the device is not "
                "'set up once': it is set up per run.",
         grade="HARD", cost_usd=0.0,
         blocking_step="a bilayer that dies mid-run costs the run. At free "
                       "coverage the runs are long, which makes lifetime a "
                       "FIRST-ORDER requirement rather than a convenience.",
         to_improve="triblock membranes, mechanical isolation, and a "
                    "re-form-and-resume protocol in software.",
         mark="JUDGED"),
    dict(requirement="temperature control",
         detail="pore conductance and enzyme rate are both strongly "
                "temperature-dependent (~2%/K for conductance; far more for "
                "an enzyme). Without a motor, temperature control is a "
                "CALIBRATION problem: the level table drifts with "
                "temperature, and this model's per-read gain/offset "
                "calibration absorbs some of that. With a motor it is a "
                "control problem, because the ratchet rate sets the read "
                "speed.",
         grade="ACHIEVABLE", cost_usd=80.0,
         blocking_step="none: a Peltier stage plus a thermistor loop is a "
                       "$80 build and holds +-0.1 K.",
         to_improve="nothing needed. This is the easiest row on the list and "
                    "is included because the brief asks whether it is "
                    "needed: it is, and it is cheap.",
         mark="JUDGED"),
    dict(requirement="reagent cold chain",
         detail="lyophilised alpha-HL ships and stores at 4 C and is stable "
                "for months to years; reconstituted protein wants -20 C or "
                "-80 C in aliquots. Lipids in chloroform want -20 C and an "
                "inert atmosphere. An enzyme motor, if bought, wants -20 C "
                "and does not tolerate freeze-thaw cycles.",
         grade="ACHIEVABLE", cost_usd=150.0,
         blocking_step="none for the pore and the lipids: a domestic freezer "
                       "at -20 C covers everything except long-term enzyme "
                       "storage.",
         to_improve="aliquot on arrival; a $150 lab freezer thermometer and "
                    "alarm removes the single largest way to lose the "
                    "reagents silently.",
         mark="JUDGED"),
    dict(requirement="shelf life of the assembled device",
         detail="there is no assembled device to store. The membrane is made "
                "per run and the pore inserted per run. What has a shelf "
                "life is the reagent set (months) and the chip/aperture "
                "(indefinite if clean).",
         grade="ACHIEVABLE", cost_usd=0.0,
         blocking_step="none, but it means the device cannot be 'built once "
                       "and used later'. Every session begins with the "
                       "hardest step.",
         to_improve="commercial cartridges move this from per-run to "
                    "per-cartridge.",
         mark="JUDGED"),
    dict(requirement="a wet lab, in the strict sense",
         detail="what actually needs one: expressing MspA, purifying any "
                "protein, and anything involving live organisms. What does "
                "NOT: buying lyophilised alpha-HL, painting a bilayer, "
                "inserting a pore, running buffer. The protein path as "
                "specified here -- catalogue alpha-HL, bought membranes, no "
                "expression -- is a chemistry order and a bench, not a wet "
                "lab.",
         grade="ACHIEVABLE", cost_usd=0.0,
         blocking_step="none, IF the pore is bought rather than made and the "
                       "motor question comes out 'no motor'. If a motor is "
                       "required, see Q55D -- that is where the wet lab "
                       "enters.",
         to_improve="n/a",
         mark="JUDGED"),
]


def q55c():
    """Garage feasibility, per requirement."""
    t0 = time.time()
    q50b = _raw("Q50B") or {}
    grades = {}
    for r in GARAGE:
        grades[r["grade"]] = grades.get(r["grade"], 0) + 1
    blocking = [r for r in GARAGE if r["grade"] == "BLOCKING"]
    hard = [r for r in GARAGE if r["grade"] == "HARD"]
    detail = {
        "rows": GARAGE,
        "n_requirements": len(GARAGE),
        "grade_counts": grades,
        "consumables_cost_usd": float(sum(r["cost_usd"] for r in GARAGE)),
        "hardware_cost_usd_from_Q50B": q50b.get("incremental_cost_usd",
                                                q50b.get("total_usd")),
        "blocking_rows": [r["requirement"] for r in blocking],
        "hard_rows": [r["requirement"] for r in hard],
        "THE_HARD_PART": (
            "reproducible membrane formation and membrane LIFETIME. Neither "
            "is blocked in principle and both are skills rather than "
            "purchases -- which is precisely why they are the risk: a skill "
            "cannot be bought with the project's remaining budget and cannot "
            "be scheduled."),
        "what_is_NOT_hard": (
            "the pore itself. Lyophilised alpha-hemolysin is a catalogue "
            "reagent. The project has spent fourteen sessions treating the "
            "protein route as exotic; the pore is the cheapest line in it."),
        "every_row_is_JUDGED": (
            "not one row here is a measurement. These are engineering "
            "judgements about a domain this project has not touched, and they "
            "are the least reliable content in this session's report. They are "
            "included because a decision needs them and marked so they cannot "
            "be mistaken for the simulated numbers."),
        "comparison_with_Q50B": {
            "Q50B_rows": (q50b.get("rows") or [])[:10],
            "note": "Q50B priced the HARDWARE delta at ~$1700 and marked 2 of "
                    "6 requirements. This item is the requirement-level "
                    "detail, and it does not contradict it."},
    }
    detail["reading"] = "; ".join(
        f"{r['requirement']}: {r['grade']} (${r['cost_usd']:.0f}) -- "
        f"{r['blocking_step'][:80]}" for r in GARAGE)
    record("Q55C", "Q55", float(len(blocking)), float(len(GARAGE)), detail,
           rows=GARAGE, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q55d():
    """The motor question, measured."""
    t0 = time.time()
    lo, hi, src = _protein_bracket()
    s_b = float(np.sqrt(lo * hi))          # the bracket mid
    table = []
    for name, ov, why in MOTOR_ARMS:
        for c in MOTOR_COVERAGES:
            try:
                jobs = jobs59(f"Q55D_{name}_c{c}",
                              dict(pore_class="protein", s_b=s_b,
                                   override=dict(ov)),
                              arm=ARM, c=int(c), pools=POOLS, draws=DRAWS,
                              sites=(SITES_DEEP if c == max(MOTOR_COVERAGES)
                                     else SITES))
                rows = run59(jobs, f"Q55D {name} c={c}")
                a = agg45(rows) or {}
                failed = None
            except Exception as e:                           # noqa: BLE001
                a, failed = {}, f"{type(e).__name__}: {e}"
                log(f"      [Q55D] {name} c={c} FAILED: {failed}")
            spb = float(ov["f_sample"]) / float(ov["v_bases"])
            table.append({"arm_name": name, "why": why, "s_b": s_b,
                          "coverage": int(c), "v_bases": float(ov["v_bases"]),
                          "motion": ov["motion"],
                          "dwell_cv": float(ov["dwell_cv"]),
                          "f_sample": float(ov["f_sample"]),
                          "samples_per_base": spb,
                          "has_motor": bool(ov["motion"] == "braked"),
                          "decode_failed": failed, **a,
                          "verdict_vs_090": (None if not a else
                                             verdict_vs_gate(
                                                 a.get("acc", 0.0),
                                                 max(a.get("sem_over_draws",
                                                           0.0), 1e-9),
                                                 0.90))})
            checkpoint(f"Q55D_{name}_c{c}", {"acc": a.get("acc"),
                                             "failed": failed})
            if a:
                log(f"      [Q55D] {name} c={c} -> {a.get('acc', 0.0):.4f} "
                    f"(ctrl {a.get('ctrl', 0.0):.4f}, {spb:.2f} samp/base)")

    def at(name, c, key="acc"):
        return next((r.get(key) for r in table
                     if r["arm_name"] == name and r["coverage"] == c), None)

    motor_single = at("motor_ont", 1, "single_read_acc")
    motor_deep = at("motor_ont", max(MOTOR_COVERAGES))
    subs = []
    for name, ov, _why in MOTOR_ARMS:
        if ov["motion"] == "braked":
            continue
        deep = at(name, max(MOTOR_COVERAGES))
        subs.append({
            "arm_name": name, "v_bases": float(ov["v_bases"]),
            "accuracy_at_max_depth": deep,
            "motor_single_read": motor_single,
            "depth_recovers_motor_single_read": (
                None if None in (deep, motor_single)
                else bool(deep >= motor_single - 2 * COMBINED_SD)),
            "gap_to_motor_single_read": (None if None in (deep, motor_single)
                                         else float(deep - motor_single)),
            "gap_to_motor_at_depth": (None if None in (deep, motor_deep)
                                      else float(deep - motor_deep))})
    substitutes = (None if not subs else
                   any(s["depth_recovers_motor_single_read"] for s in subs))
    detail = {
        "protein_bracket_s_b": [lo, hi], "bracket_source": src,
        "measured_at_s_b": s_b,
        "arms": [{"name": n, "override": o, "why": w} for n, o, w in MOTOR_ARMS],
        "coverages": list(MOTOR_COVERAGES),
        "rows": table,
        "substitution_test": subs,
        "DOES_FREE_COVERAGE_SUBSTITUTE_FOR_A_MOTOR": substitutes,
        "the_question_as_posed": (
            "session 8's RO2 found the enzyme is a brake plus a dwell "
            "regulariser, and Q34D made coverage free. The brief asks whether "
            "free coverage plus passive braking suffices. The test is whether "
            "the no-motor arm AT DEPTH reaches the motor arm's SINGLE-READ "
            "accuracy -- if it does, the motor buys nothing that depth cannot; "
            "if it does not, the motor is a requirement and the project is a "
            "molecular-biology programme."),
        "why_depth_cannot_substitute_if_it_does_not": (
            "coverage averages INDEPENDENT reads of the same sequence. It "
            "cannot recover information that was never sampled: at 1e4 "
            "bases/s into a 16 kHz band there are 1.6 samples per base, and at "
            "1e5 there are 0.16 -- most bases produce no sample at all. No "
            "number of reads recovers a base that no read observed. That is an "
            "information argument, not a tuning one."),
        "what_passive_braking_can_actually_buy": (
            "LiCl (x10, EXTERNAL EVIDENCE UNVERIFIED), higher viscosity "
            "(glycerol, up to ~x10), lower bias voltage (x2-5 at the cost of "
            "signal), and salt-gradient or surface-charge trapping. Stacked "
            "optimistically that is x100-x500 -- which reaches 1e3 b/s from "
            "1e5 but not from 1e6, and every one of those terms costs signal "
            "or stability. NONE of them is measured in this project and the "
            "stack is ASSUMED here."),
        "the_consequence_for_the_BOM": (
            "if a motor is required, the protein path needs an enzyme "
            "(phi29 DNAP or a helicase), a tethering chemistry, and a loading "
            "protocol -- i.e. a molecular-biology programme rather than a "
            "chemistry order. Q55E carries that line only if this item says "
            "it is required."),
    }
    detail["reading"] = "; ".join(
        f"{r['arm_name']} c={r['coverage']}: "
        f"{'DECODE FAILED' if r.get('decode_failed') else format(r.get('acc', float('nan')), '.4f')} "
        f"({r['samples_per_base']:.2f} samples/base)" for r in table)
    record("Q55D", "Q55",
           (subs[0]["accuracy_at_max_depth"] if subs else None),
           motor_single, detail, rows=table, no_artefact_check=True,
           note=detail["reading"], n_pools=len(POOLS),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q55e():
    """The protein BOM, the difficulty, and the verdict."""
    t0 = time.time()
    q50b = _raw("Q50B") or {}
    q55c_d = _raw("Q55C") or {}
    q55d_d = _raw("Q55D") or {}
    q55b_d = _raw("Q55B") or {}
    motor_needed = q55d_d.get("DOES_FREE_COVERAGE_SUBSTITUTE_FOR_A_MOTOR")
    motor_needed = (None if motor_needed is None else (not motor_needed))

    bom = [
        dict(line="bench rig already owned/priced (amplifier, headstage, "
                  "faraday cage, chambers)", cost_usd=335.0,
             source="Q53D / session-9 BOM", mark="ASSUMED"),
        dict(line="protein-pore incremental hardware (bilayer chamber, "
                  "low-noise front end upgrade, fluidics)",
             cost_usd=float(q50b.get("incremental_cost_usd") or 1700.0),
             source="Q50B", mark="ASSUMED"),
        dict(line="alpha-hemolysin, lyophilised (catalogue)", cost_usd=400.0,
             source="Q55C", mark="ASSUMED"),
        dict(line="membranes: lipids + commercial bilayer chips/cartridges",
             cost_usd=300.0, source="Q55C", mark="ASSUMED"),
        dict(line="temperature control (Peltier + thermistor loop)",
             cost_usd=80.0, source="Q55C", mark="ASSUMED"),
        dict(line="cold chain (freezer thermometer/alarm; freezer assumed "
                  "owned)", cost_usd=150.0, source="Q55C", mark="ASSUMED"),
        dict(line="buffers, salts, consumables, first year",
             cost_usd=200.0, source="Q55C", mark="ASSUMED"),
    ]
    if motor_needed:
        bom.append(dict(
            line="ENZYME MOTOR programme: phi29 DNAP or helicase, tethering "
                 "chemistry, loading protocol, and the wet-lab access to use "
                 "them",
            cost_usd=2000.0, source="Q55D (motor REQUIRED)",
            mark="ASSUMED, and the least reliable number in this table -- the "
                 "cost is not the barrier, the wet lab and the protocol "
                 "development are"))
    total = float(sum(r["cost_usd"] for r in bom))

    rows = q55c_d.get("rows") or GARAGE
    blocking = [r for r in rows if r.get("grade") == "BLOCKING"]
    hard = [r for r in rows if r.get("grade") == "HARD"]
    if motor_needed:
        verdict = "BUILDABLE WITH A WET LAB"
        blocker = ("the ENZYME MOTOR. Q55D measured that free coverage does "
                   "not substitute for it: depth cannot recover bases that "
                   "were never sampled, and without a motor an unretarded "
                   "transit samples almost none of them. An enzyme means "
                   "expression or purchase plus a tethering and loading "
                   "protocol, which is a molecular-biology programme.")
    elif blocking:
        verdict = "NOT BUILDABLE"
        blocker = blocking[0]["requirement"]
    elif hard:
        verdict = "BUILDABLE IN A GARAGE"
        blocker = (f"{hard[0]['requirement']} -- HARD but not blocking. "
                   f"{hard[0]['blocking_step']}")
    else:
        verdict = "BUILDABLE IN A GARAGE"
        blocker = "none identified"

    detail = {
        "bom": bom, "total_usd": total,
        "motor_required": motor_needed,
        "motor_evidence": q55d_d.get("substitution_test"),
        "accuracy_interval": q55b_d.get(
            "accuracy_interval_over_the_BRACKET_only"),
        "accuracy_verdict": q55b_d.get("VERDICT"),
        "coverage_to_clear": q55b_d.get("coverage_interval_to_clear"),
        "difficulty": {
            "n_ACHIEVABLE": sum(1 for r in rows if r.get("grade")
                                == "ACHIEVABLE"),
            "n_HARD": len(hard), "n_BLOCKING": len(blocking),
            "the_two_hard_rows": [r["requirement"] for r in hard],
        },
        "VERDICT": verdict,
        "THE_SINGLE_BLOCKING_ITEM": blocker,
        "what_would_change_the_verdict": (
            "if Q55D had found that depth substitutes for the motor, the "
            "protein path would be a chemistry order: catalogue alpha-HL, "
            "bought bilayer cartridges, a Peltier stage, and no biology. The "
            "motor is the entire difference between the two verdicts, which "
            "is why it was measured rather than assumed."),
        "honesty_note": (
            "every cost here is ASSUMED and every feasibility grade is JUDGED. "
            "The accuracy interval is SIMULATED at a bracket whose protein "
            "endpoint is EXTERNAL EVIDENCE, RANGE ONLY, NEEDS VERIFICATION. "
            "This table is a decision aid, not a quotation."),
    }
    iv = detail["accuracy_interval"]
    iv_s = "-" if not iv else f"[{iv[0]:.4f}, {iv[1]:.4f}]"
    detail["reading"] = (
        f"PROTEIN PATH: {verdict}. Total BOM ${total:.0f} over "
        f"{len(bom)} lines. Motor required: {motor_needed}. Accuracy {iv_s} "
        f"({detail.get('accuracy_verdict')}). Single blocking item: "
        f"{blocker[:120]}")
    record("Q55E", "Q55", total,
           float(q50b.get("incremental_cost_usd") or 1700.0), detail,
           rows=bom, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# Q55F/Q55G -- appended after Q55A returned, because Q55A found something the
# brief did not anticipate and neither did this module.
#
# WHAT Q55A FOUND. Across the whole protein bracket, at every coverage, the
# de-novo accuracy sits ON its own shuffled-label control: 0.4082 against 0.4075
# at s_b 0.0833, 0.4729 against 0.4410 at s_b 0.1500. The protein pore's much
# larger RELATIVE level spread buys nothing, because its ABSOLUTE current is
# ~15x smaller than the solid-state spec's (I_dc ~77 pA against ~2870 pA) and
# the amplifier's white floor does not scale down with it. Q50A predicted
# exactly this and the prediction is confirmed.
#
# AND ONE VARIANT BREAKS THE PATTERN. `amp_quiet` -- the SAME pore with a
# 0.020 pA/rtHz front end instead of 0.060 -- gives 0.6929 at coverage 1 and
# 0.7982 at coverage 20 against a control of 0.466, and it is the ONLY
# configuration anywhere in this session where DEPTH HELPS by more than the
# combined sampling sd (+0.105). That is not a small variant effect; it says
# the binding constraint on the protein path is the AMPLIFIER, not s_b.
#
# Q55B was scored before that was visible and is SUPERSEDED by Q55G rather than
# edited, per the standing supersede rule.
QUIET_AMPS = (0.010, 0.020, 0.030, 0.045, 0.060)
COVERAGES_F = (1, 5, 20)
COVERAGES_F_DEEP = (50, 100)


def q55f():
    """The protein path at a QUIET front end, to depth 100."""
    t0 = time.time()
    lo, hi, src = _protein_bracket()
    pts = _points(lo, hi)
    mid = pts[len(pts) // 2]
    quiet = 0.020
    sites_by_cov = {c: SITES_DEEP for c in COVERAGES_F_DEEP}
    table = []
    for s_b in pts:
        spec = dict(pore_class="protein", s_b=float(s_b), i_white_amp=quiet)
        rows = _run(f"Q55F_sb{s_b:g}", spec,
                    COVERAGES_F + COVERAGES_F_DEEP,
                    f"Q55F quiet-amp protein s_b={s_b:g}", sites_by_cov)
        for r in rows:
            r.update(arm_name="quiet_amp", i_white_amp=quiet,
                     endpoint=("LOW (worst)" if s_b == min(pts) else
                               "HIGH (best)" if s_b == max(pts) else "MID"))
        table += rows
    # where the amplifier threshold actually is, at the bracket mid
    for amp in QUIET_AMPS:
        spec = dict(pore_class="protein", s_b=float(mid), i_white_amp=amp)
        rows = _run(f"Q55F_amp{amp:g}", spec, (20,),
                    f"Q55F amp sweep {amp:g}")
        for r in rows:
            r.update(arm_name=f"amp_{amp:g}", i_white_amp=float(amp),
                     endpoint="MID")
        table += rows

    curve = [r for r in table if r.get("arm_name") == "quiet_amp"]
    deep = [r for r in curve if r["coverage"] == max(COVERAGES_F_DEEP)]
    first_clear = {}
    for s_b in pts:
        rs = sorted([r for r in curve if abs(r["s_b"] - s_b) < 1e-9],
                    key=lambda r: r["coverage"])
        fc = next((r for r in rs
                   if verdict_vs_gate(r["acc"],
                                      max(r.get("sem_over_draws", 0.0), 1e-9),
                                      0.90) == "CLEARS"), None)
        first_clear[f"{s_b:.4f}"] = (None if fc is None else
                                     {"coverage": fc["coverage"],
                                      "acc": fc["acc"],
                                      "sem": fc.get("sem_over_draws")})
    sweep = sorted([r for r in table if str(r.get("arm_name", "")).
                    startswith("amp_")], key=lambda r: r["i_white_amp"])
    thresh = None
    for r in sweep:
        if r["acc"] - r["ctrl"] > 4 * COMBINED_SD:
            thresh = r["i_white_amp"]
    detail = {
        "protein_bracket_s_b": [lo, hi], "bracket_source": src,
        "quiet_amplifier_pA_rtHz": quiet,
        "amplifier_mark": PROTEIN["i_white_mark"],
        "coverages": list(COVERAGES_F + COVERAGES_F_DEEP),
        "rows": table,
        "consensus_100_interval": ([min(r["acc"] for r in deep),
                                    max(r["acc"] for r in deep)]
                                   if deep else None),
        "first_clearing_coverage_per_endpoint": first_clear,
        "amplifier_sweep_at_c20": [
            {"i_white_amp": r["i_white_amp"], "acc": r["acc"],
             "ctrl": r["ctrl"], "single_read": r.get("single_read_acc"),
             "noise_to_level": r.get("noise_to_level"),
             "above_control_by": float(r["acc"] - r["ctrl"])} for r in sweep],
        "noisiest_amplifier_still_above_control": thresh,
        "WHY_THIS_ITEM_EXISTS": (
            "Q55A measured the protein bracket with the SAME 0.060 pA/rtHz "
            "front end as the solid-state spec, which is the correct "
            "like-for-like comparison of PORES. It also makes the protein "
            "pore's small current fight a floor that was sized for a current "
            "15x larger, and every row landed on its own control. The one "
            "variant that changed the front end was the only configuration in "
            "this session where depth helped. This item measures that "
            "properly."),
        "the_reframe": (
            "for the SOLID-STATE pore the binding constraint is s_b (Q49-Q54). "
            "For the PROTEIN pore it is the AMPLIFIER: at I_dc ~77 pA a "
            "0.060 pA/rtHz floor over an 8 kHz band is ~5.4 pA against an "
            "11.6 pA level spread, and the k-mer levels are not separable. The "
            "two classes fail for DIFFERENT reasons, and only one of those "
            "reasons is something $ can fix."),
        "what_a_quiet_front_end_costs": (
            "0.020 pA/rtHz is a patch-clamp-class front end. Commercially that "
            "is a $2000-8000 instrument (Axopatch-class) or a home-built "
            "low-noise JFET/CMOS TIA with a small feedback capacitance and a "
            "narrow band -- the narrow band is compatible with the protein "
            "path precisely because a motor runs it slowly. ASSUMED, "
            "order-of-magnitude, and Q55G carries it as a BOM line."),
    }
    detail["reading"] = "; ".join(
        f"{r.get('arm_name')} s_b {r['s_b']:.4f} c={r['coverage']} -> "
        f"{r['acc']:.4f} (ctrl {r['ctrl']:.4f}, single "
        f"{r.get('single_read_acc', 0.0):.4f})" for r in table)
    worst = min(deep, key=lambda r: r["acc"], default={})
    record("Q55F", "Q55", worst.get("acc"), worst.get("ctrl"), detail,
           rows=table, no_artefact_check=True, note=detail["reading"],
           sd_pool=worst.get("sd_over_pools"),
           sd_draw=worst.get("sd_over_draws"), n_pools=len(POOLS),
           t_wall=time.time() - t0)
    return detail


def q55g():
    """The protein verdict, superseding Q55B, with the amplifier line."""
    t0 = time.time()
    f = _raw("Q55F") or {}
    b = _raw("Q55B") or {}
    e = _raw("Q55E") or {}
    rows = [r for r in (f.get("rows") or [])
            if r.get("arm_name") == "quiet_amp" and r.get("acc") is not None]
    per = {}
    for r in rows:
        per.setdefault(round(float(r["s_b"]), 5), []).append(r)
    summary = []
    for s_b, rs in sorted(per.items()):
        rs = sorted(rs, key=lambda r: r["coverage"])
        first = next((r for r in rs
                      if verdict_vs_gate(r["acc"],
                                         max(r.get("sem_over_draws", 0.0),
                                             1e-9), 0.90) == "CLEARS"), None)
        unres = next((r for r in rs
                      if verdict_vs_gate(r["acc"],
                                         max(r.get("sem_over_draws", 0.0),
                                             1e-9), 0.90) == "UNRESOLVED"),
                     None)
        best = max(rs, key=lambda r: r["acc"])
        summary.append({
            "s_b": s_b, "endpoint": rs[0].get("endpoint"),
            "shallowest_clearing_coverage": (None if first is None
                                             else first["coverage"]),
            "first_unresolved_coverage": (None if unres is None
                                          else unres["coverage"]),
            "best_accuracy": best["acc"], "best_coverage": best["coverage"],
            "control_at_best": best["ctrl"],
            "still_climbing_at_the_deepest_point": bool(
                len(rs) > 1 and rs[-1]["acc"] - rs[-2]["acc"] > COMBINED_SD),
            "verdict": ("CLEARS" if first is not None else
                        "UNRESOLVED" if unres is not None else "FAILS")})
    clears = [s for s in summary if s["verdict"] == "CLEARS"]
    accs = [s["best_accuracy"] for s in summary]
    depths = [s["shallowest_clearing_coverage"] for s in clears
              if s["shallowest_clearing_coverage"] is not None]
    verdict = ("CLEARS ACROSS THE BRACKET"
               if summary and all(s["verdict"] == "CLEARS" for s in summary)
               else "CLEARS AT PART OF THE BRACKET" if clears
               else "DOES NOT CLEAR ANYWHERE")
    bom_extra = 4000.0 if clears else 0.0
    detail = {
        "supersedes": "Q55B",
        "why_it_supersedes": (
            "Q55B applied the 0.90 gate to Q55A, which measured the protein "
            "bracket at the solid-state front end. That is the right "
            "comparison of PORES and the wrong description of the protein "
            "DEVICE: at 77 pA of blocked current the 0.060 pA/rtHz floor is "
            "the binding constraint, and every Q55A row sat on its own "
            "control. Q55F re-measures with the front end the protein path "
            "would actually be built with. Q55B is not edited and its number "
            "stands as what it measured."),
        "Q55B_number": b.get("accuracy_interval_over_the_BRACKET_only"),
        "Q55B_verdict": b.get("VERDICT"),
        "rows": summary,
        "accuracy_interval_at_the_quiet_front_end": ([min(accs), max(accs)]
                                                     if accs else None),
        "coverage_interval_to_clear": ([min(depths), max(depths)]
                                       if depths else None),
        "amplifier_threshold":
            f.get("noisiest_amplifier_still_above_control"),
        "amplifier_sweep": f.get("amplifier_sweep_at_c20"),
        "VERDICT": verdict,
        "revised_BOM_delta_usd": bom_extra,
        "revised_total_usd": (None if e.get("total_usd") is None
                              else float(e["total_usd"] + bom_extra)),
        "revised_blocking_item": (
            "the ENZYME MOTOR remains the blocking item (Q55D), and the "
            "LOW-NOISE FRONT END is now a second hard requirement rather than "
            "an optional upgrade. Neither is impossible; together they are a "
            "molecular-biology programme plus a patch-clamp-class instrument, "
            "which is a different project from the one this BOM describes."
            if clears else
            "the protein path does not reach the gate even at a quiet front "
            "end, so the blocking item is no longer a purchase: it is the "
            "channel itself."),
        "what_would_still_have_to_be_true": [
            "the protein s_b bracket [0.0833, 0.1500] is EXTERNAL EVIDENCE, "
            "RANGE ONLY, NEEDS VERIFICATION -- it was never re-read from a "
            "primary source in this run.",
            "the 0.020 pA/rtHz front end is ASSUMED at that noise density in "
            "the band the protein path uses. It is a specification, not a "
            "measurement of an instrument this project owns.",
            "the blockade range 0.55-0.75 is ASSUMED and is consistent with "
            "the protein s_b endpoint BY CONSTRUCTION, so it is not "
            "independent evidence for it.",
        ],
    }
    iv = detail["accuracy_interval_at_the_quiet_front_end"]
    detail["reading"] = (
        f"PROTEIN PATH AT A QUIET FRONT END (0.020 pA/rtHz): {verdict}. "
        f"Accuracy over the bracket "
        f"{'-' if not iv else f'[{iv[0]:.4f}, {iv[1]:.4f}]'}, clearing at "
        f"coverage {'-' if not depths else f'{min(depths)}-{max(depths)}'}. "
        f"This SUPERSEDES Q55B, which measured the same pores behind the "
        f"solid-state front end and found every row on its own control.")
    record("Q55G", "Q55",
           (min(accs) if accs else None), 0.90, detail, rows=summary,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def register_f() -> None:
    prereg("Q55F", ("none", None),
           "Q55A found every protein row sitting ON its own shuffled-label "
           "control, and one variant -- a 0.020 pA/rtHz front end instead of "
           "0.060 -- breaking that pattern with 0.6929 at coverage 1 and "
           "0.7982 at coverage 20, the only configuration in this session "
           "where depth helps by more than the combined sd. The binding "
           "constraint on the protein path is the AMPLIFIER, not s_b, because "
           "the protein pore's blocked current is ~15x smaller than the "
           "solid-state spec's while the front-end floor is the same.",
           "no gate on the run; Q55G applies the 0.90 gate. Measure the "
           "protein bracket at a 0.020 pA/rtHz front end at coverages 1 to "
           "100, and separately sweep the front-end noise density over "
           "[0.010, 0.060] at coverage 20 to find where the pore stops being "
           "readable. Control on every row. PREDICTION: accuracy clears 0.90 "
           "somewhere between coverage 20 and 100 over most of the bracket, "
           "and the amplifier threshold is between 0.030 and 0.045 pA/rtHz.",
           {"accuracy": S13_MARKS["accuracy"], "decoder": S13_MARKS["decoder"],
            "molecule_pool": S13_MARKS["molecule_pool"],
            "amplifier": PROTEIN["i_white_mark"],
            "s_b_protein": "EXTERNAL EVIDENCE, RANGE ONLY, NEEDS VERIFICATION",
            "front_end_cost": "ASSUMED (patch-clamp-class instrument or a "
                              "narrow-band low-noise TIA build)"})
    prereg("Q55G", ("none", None),
           "The protein verdict, SUPERSEDING Q55B, with the front end priced "
           "as a BOM line rather than treated as a variant.",
           "the 0.90 gate on the standing +-2 sem rule applied to Q55F's "
           "curve, per bracket endpoint, with the shallowest clearing "
           "coverage, the amplifier threshold, the revised BOM and the "
           "revised blocking item. Q55B is superseded and NOT edited; its "
           "number stands as what it measured.",
           {"supersede": "by new id, per the standing rule",
            "gate": "0.90 de-novo base accuracy",
            "bom": "ASSUMED, order-of-magnitude"})


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q55A", what="the live spec at the PROTEIN bracket to depth "
                             "50, with the assumed parameters swept",
             fn=q55a, register=register, max_reads=50, est_s=18000,
             gates=["Q55A"], needs=["Q49B"]),
        dict(id="Q55B", what="does the protein path clear 0.90, and at what "
                             "coverage",
             fn=q55b, register=register, max_reads=0, est_s=120,
             gates=["Q55B"], needs=["Q55A"]),
        dict(id="Q55C", what="garage feasibility per requirement: ACHIEVABLE "
                             "/ HARD / BLOCKING",
             fn=q55c, register=register, max_reads=0, est_s=120,
             gates=["Q55C"]),
        dict(id="Q55D", what="THE MOTOR QUESTION, measured: does free "
                             "coverage substitute for the enzyme?",
             fn=q55d, register=register, max_reads=50, est_s=10800,
             gates=["Q55D"], needs=["Q49B"]),
        dict(id="Q55E", what="the protein BOM, the difficulty and the verdict",
             fn=q55e, register=register, max_reads=0, est_s=120,
             gates=["Q55E"], needs=["Q55C", "Q55D"]),
        dict(id="Q55F", what="the protein path at a QUIET front end, to depth "
                             "100 -- the amplifier is the binding constraint",
             fn=q55f, register=register_f, max_reads=100, est_s=10800,
             gates=["Q55F"], needs=["Q55A"]),
        dict(id="Q55G", what="the protein verdict at the quiet front end, "
                             "SUPERSEDING Q55B",
             fn=q55g, register=register_f, max_reads=0, est_s=120,
             gates=["Q55G"], needs=["Q55F"]),
    ]
