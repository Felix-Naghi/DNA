"""Q59 -- THE PARAMETER-TO-DEVICE-CLASS AUDIT (the eighth brief's standing check).

The largest single fault of this project was structural, not numerical: the x3
s_b boost implied a PROTEIN pore while the BOM specified a SOLID-STATE one, and
it survived fourteen sessions because every internal consistency check it
passed was a check between numbers rather than between a number and a device.

The standing check the brief adds: FOR EVERY KEY PARAMETER, STATE WHICH PHYSICAL
DEVICE CLASS ITS VALUE IMPLIES, AND CONFIRM THAT CLASS MATCHES THE BOM.

  Q59A  run it across the whole parameter set and report every mismatch.
  Q59B  MEASURE the consequence of the largest NEW mismatch. An audit that
        reports a mismatch without pricing it is a list, and this project has
        enough lists.

WHAT Q59A FINDS, stated here so the code below can be read as a check on it
rather than as its source: the kinetics block. `v_bases = 1000 bases/s`,
`motion = "braked"` and `dwell_cv = 0.75` are the kinetics of a MOTOR-CONTROLLED
pore. The BOM contains no enzyme, no motor and no brake. Unbraked
electrophoretic ssDNA transit through a sub-2 nm solid-state pore is orders of
magnitude faster and its dwell process is exponential rather than regularised.
The report has known since session 8 that "1000 bases/s is an assumed braked
number"; what it has never done is state which DEVICE that value implies, or
measure what the device in the BOM actually does. Both are here.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s10.partC import ALPHA_H, I_MAX_TIA_PA
from src.s13.anchor13 import BLOCKADE_MEAN, RIG
from src.s13.cell38 import C_STAR, S0_BASE, pore_kw, s_b_of
from src.s13.cell59 import (LIVE_KINETICS, UNBRAKED_MARK, UNBRAKED_V_BASES,
                            agg45, jobs59, run59)
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)
from src.s13.part_q24 import WIN, W_WIN
from src.s13.part_q49 import ss_bracket

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(2))
COVERAGES = (1, 20)

BOM_CLASS = ("SOLID-STATE SiN nanopore, CBD-drilled at ~1.5 nm in a 5-10 nm "
             "membrane, driven electrophoretically, with NO enzyme, NO motor "
             "and NO brake, read on a $335 bench rig with a 1 uA-range "
             "transimpedance front end. This is the device Q53D prices and "
             "Q57 decides about.")


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _row(name, value, mark, implied, matches, why, consequence,
         where="", fixed_by=None):
    return {"parameter": name, "value": value, "mark": mark,
            "implied_device_class": implied, "matches_bom": matches,
            "why_that_class": why, "consequence": consequence,
            "where": where, "already_fixed_by": fixed_by}


def parameter_device_table():
    """Every key parameter, with the device class its VALUE implies."""
    live_kw, w_phys, live_dg = pore_kw()
    rows = [
        # ---- the ones that MATCH, stated so the audit is not a list of only
        # its own findings
        _row("blockade fraction", BLOCKADE_MEAN, "MEASURED (Lee 2014)",
             "solid_state", True,
             "0.25 for 40 nt ssDNA through a ~2.5 nm SiN pore. A protein pore "
             "at the same bias blocks 55-75%, so this value could not have "
             "come from one.",
             "none -- the parameter and the BOM agree",
             "anchor13.BLOCKADE_MEAN"),
        _row("mult_frac (noise TYPE)", live_kw["mult_frac"],
             "MODELLED (Hooge / surface-charge flicker)", "solid_state", True,
             "multiplicative 1/f scaling with the current is the SiN "
             "surface-charge mechanism. A protein pore in a bilayer has no SiN "
             "surface; its flicker is additive dielectric loss (mult_frac 0).",
             "none", "cell38.pore_kw / partC.build_point"),
        _row("alpha_H (Hooge parameter)", ALPHA_H,
             "EXTERNAL EVIDENCE (Smeets PNAS 2008)", "solid_state", True,
             "measured on solid-state pores; it is the coefficient of the "
             "surface-charge flicker term that only a solid-state pore has.",
             "none", "s10.partA.ALPHA_H"),
        _row("pore diameter d", WIN["d"], "CHOSEN within the CBD range",
             "solid_state", True,
             "1.5 nm is a CBD-drilled SiN aperture. A protein pore's "
             "constriction is fixed by the protein (MspA ~1.2 nm, alpha-HL "
             "~1.4 nm) and is not a free parameter at all.",
             "none for the class; the FABRICATION LOTTERY (1.3 +- 0.6 nm) is "
             "priced separately in Y4", "part_q24.WIN"),
        _row("f_sample", live_kw["f_sample"], "ASSUMED (instrument setting)",
             "instrument (class-neutral)", True,
             "16 kHz is a property of the acquisition, not of the pore. It "
             "matches the BOM front end.",
             "none", "partC.build_point"),
        _row("i_white (front-end noise density)", live_kw["i_white"],
             "ASSUMED (session-9 BOM amplifier)",
             "instrument (class-neutral)", True,
             "an amplifier property. The same front end reads either pore "
             "class, which is why Q50 holds it fixed across the comparison.",
             "none", "partC.build_point"),
        _row("TIA linear range", I_MAX_TIA_PA,
             "ASSUMED (session-9 BOM)", "instrument (class-neutral)", True,
             f"1 uA against a live-spec open-pore current of "
             f"{live_dg['I_open_pA']:.0f} pA: the front end is not saturated "
             f"and the margin is {I_MAX_TIA_PA / live_dg['I_open_pA']:.0f}x.",
             "none -- checked here rather than assumed", "partC.I_MAX_TIA_PA"),
        _row("salt concentration C", WIN["C"], "CHOSEN (swept)",
             "solid_state (a protein pore's bilayer and enzyme do not "
             "tolerate 4 M KCl)", True,
             "4 M KCl is near the saturation limit (~4.6 M at 25 C) and is a "
             "solid-state-only operating point: it is one of the reasons the "
             "two classes are not interchangeable in this model.",
             "none for the solid-state BOM. It DOES mean the protein arm "
             "(Q55) cannot inherit this operating point, which Q55 must state "
             "rather than assume.", "part_q24.WIN"),
        _row("C* (blockade/enhancement crossover)", C_STAR, "ASSUMED",
             "class-neutral (model internal)", True,
             "a property of the level-spread parameterisation, not of a pore.",
             "none", "cell38.C_STAR"),
        _row("rho (level-map idiosyncratic fraction)", 0.55, "ASSUMED",
             "class-neutral (model internal)", True,
             "how non-additive the k-mer level table is. Both classes have a "
             "level table; nothing in 0.55 implies which.",
             "none for the class. It is still the map-draw lottery and is "
             "priced in Q52C/Q54B.", "coh2.map_spec"),
        _row("per-base level contributions A/C/G/T", "A +1.0 G +0.6 C -0.8 "
             "T -0.9", "CHOSEN", "class-neutral (model internal)", True,
             "a chosen contrast vector. Q51 measured it against three "
             "published homopolymer currents and it FAILED structurally, "
             "which is a model-error finding rather than a device-class one.",
             "none for the class; Q51D's failure stands separately",
             "coh2 / BASE_C"),
        _row("nc_block_exp", live_kw["nc_block_exp"], "ASSUMED (held at 0)",
             "class-neutral", True,
             "how the fractional noise changes when the pore is blocked; a "
             "modelling choice available to either class.",
             "none", "partC.build_point"),

        # ---- the MISMATCHES
        _row("effective sensing length L_eff", WIN["L"],
             "CHOSEN (the MEASURED value is 2.4 nm, RIG['L_eff_nm'])",
             "a solid-state pore THINNER than any published SiN measurement "
             "in this tree -- effectively a 4-base reading head", False,
             f"1.36 nm implies w = {int(round(WIN['L'] / 0.34))} bases in the "
             f"constriction. Lee's MEASURED effective length for the pore this "
             f"project cites for its blockade is {RIG['L_eff_nm']} nm, i.e. "
             f"{int(round(RIG['L_eff_nm'] / 0.34))} bases. The model has been "
             f"reading with a head 43% shorter than the only measurement "
             f"available, and a shorter head raises the per-k-mer contrast as "
             f"1/sqrt(w).",
             "MEASURED in Q54A: correcting it is the last optimism in the "
             "solid-state case.", "part_q24.WIN['L']", "Q54A"),
        _row("s_b boost (x3 small-pore enhancement)", 3.0,
             "ASSUMED (retired as a headline by Q49)",
             "PROTEIN pore", False,
             f"x3 gives s_b = {s_b_of(3.0):.4f}, which sits inside the "
             f"PROTEIN bracket [0.0833, 0.1500] and far above the SOLID-STATE "
             f"bracket [0.0141, 0.0266]. The value implies an ONT-class "
             f"protein pore while the BOM specifies SiN.",
             "this is THE structural fault. Fourteen sessions of accuracy "
             "numbers were protein-pore numbers quoted for a solid-state BOM.",
             "68 code sites (session-12 Q12a)", "Q49A/Q49B"),
        _row("translocation speed v_bases", LIVE_KINETICS["v_bases"],
             "ASSUMED", "MOTOR-CONTROLLED pore (protein/ONT class)", False,
             "1000 bases/s is the speed an enzyme motor ratchets DNA at. "
             "Unbraked electrophoretic ssDNA transit through a sub-2 nm "
             "solid-state pore is 1e4-1e9 bases/s -- at least 10x and "
             "plausibly 1e6x faster. The BOM contains no enzyme. "
             + UNBRAKED_MARK,
             "MEASURED in Q59B. At 16 kHz sampling, 1000 b/s gives 16 samples "
             "per base; 1e5 b/s gives 0.16, i.e. most bases are never sampled "
             "at all and no decoder can recover them.",
             "partC.v_bases", None),
        _row("motion model", LIVE_KINETICS["motion"], "ASSUMED",
             "MOTOR-CONTROLLED or strongly wall-interacting pore", False,
             "'braked' means gamma-distributed dwells with a CONTROLLED "
             "coefficient of variation and strictly monotone one-base steps: "
             "no stays, no skips, no backsteps. That is what a motor "
             "delivers. A free pore's dwells are exponential (cv = 1, the "
             "'free' model) and the molecule can and does move by more than "
             "one base between samples.",
             "MEASURED in Q59B as a separate arm from the speed, so the two "
             "are not confounded.", "mchannel.MPore.motion", None),
        _row("dwell_cv", LIVE_KINETICS["dwell_cv"], "ASSUMED",
             "MOTOR-CONTROLLED pore", False,
             "0.75 is a REGULARISED dwell distribution -- tighter than the "
             "exponential (cv = 1) that a memoryless unbraked transit gives. "
             "Session 8's RO2 found the enzyme's value is exactly this: a "
             "brake plus a dwell regulariser. Assuming 0.75 without an enzyme "
             "is assuming the enzyme's benefit without its cost.",
             "MEASURED in Q59B.", "mchannel.MPore.dwell_cv", None),
        _row("p_stay / p_skip / p_back", "0.10 / 0.03 / 0.01", "ASSUMED",
             "ENZYME RATCHET", "LATENT",
             "these parameterise the 'ratchet' motion model, which is an "
             "enzyme. They are INACTIVE at the live spec (motion = 'braked'), "
             "so they are not a live mismatch -- but they are the only place "
             "in the tree where a skip or a backstep exists, and a free "
             "solid-state transit has BOTH.",
             "the live spec's motion model cannot skip a base. A real "
             "unbraked transit skips constantly. That is a MISSING error mode, "
             "not a mis-set parameter, and it makes the live spec optimistic "
             "in a direction no sweep in this project has ever explored.",
             "mchannel.MPore.p_stay/p_skip/p_back", None),
        _row("LiCl brake x10", "x10 speed, x0.52 conductivity",
             "EXTERNAL EVIDENCE (UNVERIFIED)",
             "solid_state (this is the class-CONSISTENT brake)", True,
             "a salt effect, available to a solid-state pore with no enzyme. "
             "It is the only braking mechanism in the tree that does not imply "
             "a motor -- and x10 does not close a 100-1000x gap.",
             "it is the cheapest partial answer to the v_bases mismatch and it "
             "is not enough on its own. Q59B reports where a x10 brake lands.",
             "partC.v_bases(salt='LiCl')", None),
    ]
    for r in rows:
        r["value"] = (r["value"] if isinstance(r["value"], (str, bool))
                      else (None if r["value"] is None else float(r["value"])
                            if isinstance(r["value"], (int, float))
                            else str(r["value"])))
    return rows, {"w_phys": int(w_phys), "w_decoder": int(live_kw["w"]),
                  "W_WIN": int(W_WIN), "s0_base": S0_BASE,
                  "I_open_pA": float(live_dg["I_open_pA"]),
                  "samples_per_base": float(live_kw["f_sample"]
                                            / live_kw["v_bases"])}


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q59A", ("none", None),
           "THE STANDING CHECK. The largest single fault of this project was "
           "structural: a parameter whose VALUE implied a different device "
           "class from the one being costed, undetected for fourteen sessions "
           "because every check it passed compared numbers with numbers. For "
           "every key parameter, state which physical device class its value "
           "implies and confirm that class matches the BOM.",
           "one row per parameter with its value, its mark, the device class "
           "its value implies, whether that class matches the BOM, and the "
           "consequence if it does not. The rows that MATCH are reported too, "
           "so the audit is not just a list of its own findings. No gate: the "
           "inventory is the finding. PREDICTION, stated so it can be wrong: "
           "at least one further mismatch exists, because the kinetics block "
           "has never been examined on this axis.",
           {"audit": "over the parameter set of part_audit.CHOSEN plus the "
                     "kinetics and acquisition blocks",
            "device_class": "JUDGED per row, with the physical reason stated "
                            "on the row so a reader can disagree with it",
            "bom": BOM_CLASS})
    prereg("Q59B", ("none", None),
           "MEASURE the consequence of the largest NEW mismatch. The live "
           "spec's kinetics -- 1000 bases/s, braked motion, dwell_cv 0.75 -- "
           "are a motor's. The BOM has no motor. Measure de-novo accuracy at "
           "the solid-state bracket under UNBRAKED kinetics.",
           "sweep the motion model ('braked' -> 'free', dwell_cv 0.75 -> 1.0) "
           "and the translocation speed over 1e3 (the assumed brake), 1e4, 1e5 "
           "and 1e6 bases/s at the BEST solid-state bracket endpoint, at "
           "coverage 1 and 20, with a shuffled-label control on every row and "
           "the samples-per-base on every row so an unreadable point is "
           "visible as such. The LiCl x10 brake is reported as its own row "
           "because it is the only class-consistent brake in the tree. "
           "PREDICTION: accuracy collapses to the control somewhere between "
           "1e4 and 1e5 bases/s, i.e. the assumed brake is not a small "
           "optimism but the difference between a readable and an unreadable "
           "device.",
           {"kinetics": UNBRAKED_MARK,
            "motion": "MODELLED: 'free' is exponential dwells, which is the "
                      "memoryless unbraked transit. It still cannot skip a "
                      "base -- the model has no unbraked skip mode -- so this "
                      "measurement is an UPPER BOUND on unbraked performance.",
            "endpoint": "the BEST solid-state bracket endpoint, the choice "
                        "most favourable to the device",
            "accuracy": S13_MARKS["accuracy"]})


# ---------------------------------------------------------------------------
def q59a():
    """The parameter-to-device-class table."""
    t0 = time.time()
    rows, extra = parameter_device_table()
    mism = [r for r in rows if r["matches_bom"] is False]
    latent = [r for r in rows if r["matches_bom"] == "LATENT"]
    new = [r for r in mism if not r["already_fixed_by"]]
    detail = {
        "BOM_device_class": BOM_CLASS,
        "live_spec": extra,
        "rows": rows,
        "n_parameters_audited": len(rows),
        "n_matching": sum(1 for r in rows if r["matches_bom"] is True),
        "n_mismatched": len(mism),
        "n_latent": len(latent),
        "mismatches": [r["parameter"] for r in mism],
        "mismatches_already_fixed_this_session":
            [f"{r['parameter']} (by {r['already_fixed_by']})"
             for r in mism if r["already_fixed_by"]],
        "NEW_mismatches": [r["parameter"] for r in new],
        "THE_NEW_FINDING": (
            "the KINETICS BLOCK. v_bases = 1000 bases/s, motion = 'braked' and "
            "dwell_cv = 0.75 are three parameters describing one thing: a "
            "MOTOR. The BOM has no motor. The report has known since session 8 "
            "that the brake is 'assumed and unbought'; what no item before "
            "this one did is state which DEVICE that value implies. An "
            "unbought assumption is a cost risk. A parameter that implies a "
            "different device class is a validity failure, and it is priced "
            "in Q59B rather than listed."),
        "why_this_check_catches_what_the_others_missed": (
            "part_audit's Z1 asks whether a parameter is CHOSEN or MEASURED, "
            "and Z2 asks how much accuracy moves when it is perturbed +-50%. "
            "The x3 boost passed both: it was correctly marked ASSUMED, and "
            "its influence was correctly ranked high. Neither question can "
            "detect that its VALUE describes a different object. Only the "
            "comparison against the BOM can, and this is the first item in "
            "fourteen sessions to make it."),
        "the_standing_rule_going_forward": (
            "no parameter enters the live spec without a stated device class, "
            "and no headline is quoted until every parameter in its chain has "
            "the SAME device class as the BOM. Q55 states this explicitly for "
            "the protein arm, where the 4 M KCl operating point does NOT "
            "transfer."),
    }
    detail["reading"] = (
        f"{len(rows)} parameters audited against the BOM device class. "
        f"{detail['n_matching']} match, {len(mism)} MISMATCH, {len(latent)} "
        f"latent. Mismatches: {', '.join(r['parameter'] for r in mism)}. Of "
        f"those, {len(new)} are NEW this session: "
        f"{', '.join(r['parameter'] for r in new) or 'none'} -- the kinetics "
        f"block, which describes a motor the BOM does not contain.")
    record("Q59A", "Q59", float(len(mism)), float(len(rows)), detail,
           rows=rows, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q59b():
    """What the BOM's own kinetics actually deliver."""
    t0 = time.time()
    (lo, hi), src = ss_bracket()
    b = round(float(hi), 4)          # the BEST endpoint: most favourable
    arms = [
        ("braked_1e3_ASSUMED", dict(v_bases=1.0e3, motion="braked",
                                    dwell_cv=0.75),
         "the live spec. Implies a motor the BOM does not contain."),
        ("licl_brake_1e2", dict(v_bases=1.0e2, motion="braked",
                                dwell_cv=0.75),
         "the LiCl x10 brake applied to the ASSUMED 1e3 -- the only "
         "class-consistent brake in the tree, shown for reference."),
        ("free_1e3", dict(v_bases=1.0e3, motion="free", dwell_cv=1.0),
         "the motion model corrected but the speed left at the assumed "
         "value: isolates the dwell-regularisation half of the mismatch."),
    ] + [(f"free_{v:.0e}", dict(v_bases=float(v), motion="free",
                                dwell_cv=1.0),
          f"unbraked transit at {v:.0e} bases/s")
         for v in UNBRAKED_V_BASES]

    table = []
    for name, ov, why in arms:
        for c in COVERAGES:
            try:
                jobs = jobs59(f"Q59B_{name}_c{c}",
                              dict(boost=b, override=dict(ov)),
                              arm=ARM, c=int(c), pools=POOLS, draws=DRAWS,
                              sites=SITES)
                rows = run59(jobs, f"Q59B {name} c={c}")
                a = agg45(rows) or {}
                failed = None
            except Exception as e:                           # noqa: BLE001
                a, failed = {}, f"{type(e).__name__}: {e}"
                log(f"      [Q59B] {name} c={c} FAILED: {failed}")
            spb = float(LIVE_KINETICS["f_sample"]) / float(ov["v_bases"])
            table.append({
                "arm_name": name, "why": why, "boost": b, "s_b": s_b_of(b),
                "coverage": int(c), "v_bases": float(ov["v_bases"]),
                "motion": ov["motion"], "dwell_cv": float(ov["dwell_cv"]),
                "samples_per_base": spb,
                "readable_in_principle": bool(spb >= 2.0),
                "decode_failed": failed, **a,
                "verdict_vs_090": (None if not a else verdict_vs_gate(
                    a.get("acc", 0.0),
                    max(a.get("sem_over_draws", 0.0), 1e-9), 0.90))})
            checkpoint(f"Q59B_{name}_c{c}", {"acc": a.get("acc"),
                                             "failed": failed})
            if a:
                log(f"      [Q59B] {name} c={c} -> {a.get('acc', 0.0):.4f} "
                    f"(ctrl {a.get('ctrl', 0.0):.4f}, {spb:.2f} samples/base)")

    def at(name, c, key="acc"):
        return next((r.get(key) for r in table
                     if r["arm_name"] == name and r["coverage"] == c), None)

    base = at("braked_1e3_ASSUMED", max(COVERAGES))
    ctrl = at("braked_1e3_ASSUMED", max(COVERAGES), "ctrl")
    collapse = None
    for name, ov, _why in arms:
        a = at(name, max(COVERAGES))
        cc = at(name, max(COVERAGES), "ctrl")
        if a is not None and cc is not None and a <= cc + 2 * COMBINED_SD:
            if ov["motion"] == "free":
                collapse = float(ov["v_bases"])
                break
    detail = {
        "bracket_boost": [lo, hi], "bracket_source": src,
        "measured_at_the_BEST_endpoint": b, "s_b": s_b_of(b),
        "arms": [{"name": n, "override": o, "why": w} for n, o, w in arms],
        "kinetics_mark": UNBRAKED_MARK,
        "rows": table,
        "assumed_brake_accuracy_c20": base,
        "control_c20": ctrl,
        "speed_at_which_accuracy_reaches_the_control": collapse,
        "the_measured_consequence": (
            f"the assumed motor-controlled kinetics give "
            f"{'-' if base is None else format(base, '.4f')} at coverage "
            f"{max(COVERAGES)}. Removing the dwell regularisation alone "
            f"(free_1e3) gives "
            f"{'-' if at('free_1e3', max(COVERAGES)) is None else format(at('free_1e3', max(COVERAGES)), '.4f')}. "
            f"At unbraked speeds the trace stops resolving bases entirely: "
            f"accuracy reaches the shuffled control at "
            f"{'no swept speed' if collapse is None else format(collapse, '.0e')} "
            f"bases/s."),
        "why_this_is_an_UPPER_BOUND_on_unbraked_performance": (
            "the 'free' motion model still advances exactly one base per step "
            "and never skips or backsteps. A real unbraked transit does both. "
            "The model has no unbraked skip mode, so every number in this "
            "table is BETTER than an unbraked device would achieve."),
        "what_it_does_NOT_say": (
            "it does not say the solid-state device cannot be built -- it says "
            "the accuracy numbers this project has produced all assume a "
            "brake that the BOM does not buy. Q56's coarse tasks inherit the "
            "same assumption and Q56's verdicts must be read with it. The "
            "cheapest partial answers are LiCl (x10, EXTERNAL EVIDENCE "
            "UNVERIFIED), higher viscosity, lower bias and salt-gradient "
            "trapping; none of them is a motor and none was ever priced."),
    }
    detail["reading"] = "; ".join(
        f"{r['arm_name']} c={r['coverage']}: "
        f"{'DECODE FAILED' if r.get('decode_failed') else format(r.get('acc', float('nan')), '.4f')}"
        f" (ctrl {'-' if r.get('ctrl') is None else format(r['ctrl'], '.4f')}, "
        f"{r['samples_per_base']:.2f} samples/base)" for r in table)
    worst = next((r for r in table if r["arm_name"] == f"free_{min(UNBRAKED_V_BASES):.0e}"
                  and r["coverage"] == max(COVERAGES)), {})
    record("Q59B", "Q59", worst.get("acc"), base, detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q59A", what="the parameter-to-device-class audit across the "
                             "whole parameter set",
             fn=q59a, register=register, max_reads=0, est_s=120,
             gates=["Q59A"]),
        dict(id="Q59B", what="MEASURE the kinetics mismatch: unbraked "
                             "translocation at the solid-state bracket",
             fn=q59b, register=register, max_reads=20, est_s=9000,
             gates=["Q59B"], needs=["Q59A"]),
    ]
