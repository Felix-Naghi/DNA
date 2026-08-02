"""Q60 -- THE READING HEAD IS THE WHOLE OF W1.

The model has never simulated a membrane thinner than SiN. Single-layer MoS2 is
~0.65 nm, about ONE base, against the 7-base head at the 2.4 nm effective
sensing length Lee MEASURED for a 5 nm SiN membrane -- the head Q54A corrected
the live spec to.

  Q60F  THE AUDIT, AND IT RUNS FIRST. The brief's standing anti-self-deception
        rule says the 2D route is the first hopeful direction in six sessions
        and is therefore the highest risk for motivated reasoning. So the
        device-class audit, the channel-vs-decoder parity check and the
        oracle-calibration leakage probe run BEFORE any 2D accuracy number is
        produced, not after it looks good.
  Q60A  sweep the effective sensing length from 2.4 nm (w_eff 7) down to
        0.68 nm (w_eff 1) at the SOLID-STATE s_b bracket [0.0141, 0.0266].
        DELIVERABLE: does w_eff -> 1 close the 5.78x gap on its own?
  Q60B  does the 1/sqrt(w_eff) x area-ratio scaling Q49D used hold down to
        w_eff = 1, or does the contrast rise faster once there is no k-mer
        smear left?
  Q60C  at w_eff = 1 the level table has FOUR entries, not 4^7. What that does
        to k-mer degeneracy and to the SYSTEMATIC error fraction -- Q49C/Q54B
        found consensus@20 BELOW consensus@1, which is total systematic
        dominance. If a 1-base head collapses the degeneracy, depth starts
        working again, and that is a larger win than the contrast gain.
  Q60D  re-anchor s_b for a 2D membrane. The solid-state bracket came from SiN
        measurements read through THICK heads; a 1-base head may not belong to
        it at all. The MoS2 SNR figures are used as an independent endpoint,
        marked SIMULATED-SOURCE and flagged NEEDS VERIFICATION, and the 2D
        bracket is reported SEPARATELY from the SiN one.
  Q60E  THE GATE: does any (w_eff, s_b) point in the 2D-plausible region clear
        0.90 de novo at free coverage?

THE ONE FACT THAT SHAPES EVERY ITEM HERE, stated up front so no row can be
read as claiming more than it does: `coh2.map_table` standardises the k-mer
level table to UNIT SPREAD at every w. The simulator therefore carries NO
1/sqrt(w) contrast term -- s_b is an input, not a consequence of the window. So
the w sweep is run in TWO arms:

    fixed_s_b        w varies, s_b held. Measures the k-mer DEGENERACY term
                     alone (fewer states, no smear, a different decoder problem).
    contrast_scaled  w varies and s_b is multiplied by sqrt(7/w), which is
                     Q49D's geometric term applied explicitly. MODELLED.

They are reported separately and never silently added.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import s_b_of
from src.s13.cell60 import (FARIMANI, FENG, SIN_W_EFF, TWO_D, L_from_w, agg45,
                            assert_two_d_matches_anchor, contrast_multiplier,
                            jobs60, level_stats, paired, run60, s_b_at_w,
                            screen, snr_to_s_b, workers_for_w)
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)
from src.s13.part_q49 import ss_bracket

ARM = "cross_span_denovo"
POOLS = tuple(range(8))
DRAWS = tuple(range(8))
# 2 sites rather than 4: this block runs a 6-point w sweep in two arms at three
# coverages, which is 36 configurations against Q54A's 9. Halving the sites is a
# STATED cost reduction; pools and draws stay at the full 8x8 so the variance
# components are unchanged.
SITES = tuple(range(2))
COVERAGES = (1, 5, 20)
COVERAGES_FREE = (1, 5, 20, 50)
C_AUDIT = 5

# the sweep: 7 bases (Lee's MEASURED SiN head) down to 1 (a monolayer)
W_SWEEP = (7, 5, 4, 3, 2, 1)

# W1, restated from the brief so the arithmetic below can be checked against it
SS_S_B = (0.0141, 0.0266)
PROTEIN_S_B = (0.0833, 0.1500)
W1_GAP = float(np.sqrt(PROTEIN_S_B[0] * PROTEIN_S_B[1])
               / np.sqrt(SS_S_B[0] * SS_S_B[1]))          # 5.78x


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _rows_of(rid):
    return [r for r in ((_raw(rid) or {}).get("rows") or [])
            if r.get("acc") is not None]


def _run(tag, spec, coverages, label, decoder_w=None, sigma_scale=None,
         n_pores=1, sites=None, pools=None, draws=None):
    """One configuration across a coverage ladder. Returns aggregated rows."""
    out = []
    for c in coverages:
        jobs = jobs60(f"{tag}_c{c}", spec, arm=ARM, c=int(c),
                      pools=(POOLS if pools is None else pools),
                      draws=(DRAWS if draws is None else draws),
                      sites=(SITES if sites is None else sites),
                      n_pores=int(n_pores), n_draws_total=len(DRAWS),
                      decoder_w=decoder_w, sigma_scale=sigma_scale)
        w_eff = max(int(spec.get("w", 4)), int(decoder_w or 1))
        rows = run60(jobs, f"{label} c={c}", n_workers=workers_for_w(w_eff))
        a = agg45(rows) or {}
        if not a:
            continue
        r0 = rows[0]
        out.append({
            "coverage": int(c), **a,
            "w_channel": r0["w_channel"], "w_decoder": r0["w_decoder"],
            "window_parity": r0["window_parity"],
            "s_b": r0["s_b_channel"], "L_eff_nm": r0["L_eff_nm"],
            "pore_class": r0["pore_class"],
            "i_open_pA": r0["i_open_pA"], "f_c_Hz": r0["f_c_Hz"],
            "level_headroom": r0["level_headroom"],
            "physical": r0["physical"],
            "samples_per_base": r0["samples_per_base"],
            "v_bases": r0["v_bases"], "motion": r0["motion"],
            "sigma_scale_applied": r0["sigma_scale_applied"],
            "n_pores": r0["n_pores"],
            "verdict_vs_090": verdict_vs_gate(
                a.get("acc", 0.0),
                max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
        checkpoint(f"{tag}_c{c}", {"n": len(rows), "acc": a.get("acc")})
        log(f"      [{label}] c={c} -> {a.get('acc', float('nan')):.4f} "
            f"(single {a.get('single_read_acc', float('nan')):.4f}, ctrl "
            f"{a.get('ctrl', float('nan')):.4f})")
    return out, (rows if coverages else [])


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q60F", ("none", None),
           "THE 2D ROUTE IS THE FIRST HOPEFUL DIRECTION IN SIX SESSIONS, WHICH "
           "MAKES IT THE HIGHEST RISK FOR MOTIVATED REASONING. Before any 2D "
           "accuracy number exists, run three checks: (i) the Q59A "
           "parameter-to-device-class audit against the 2D configuration, "
           "(ii) a CHANNEL-vs-DECODER window parity check, and (iii) the "
           "oracle-calibration leakage probe.",
           "(i) one row per parameter of the 2D spec with the device class its "
           "value implies and whether that class matches a single-layer-MoS2 "
           "BOM. (ii) run the same cell with the decoder's window DIFFERENT "
           "from the channel's in both directions -- a 1-base channel decoded "
           "with a 4-mer model, and a 7-base channel decoded with a 1-mer "
           "model -- so that a gain from a shorter head can be attributed to "
           "the CHANNEL rather than to the decoder's smaller state space. Q54A "
           "could not make this distinction: setting `w` there moved both at "
           "once. (iii) perturb the decoder's noise belief by x0.7 and x1.4 "
           "and report how much accuracy moves; a result that survives only at "
           "sigma_scale = 1 is an oracle-calibration artefact. PREDICTION, "
           "stated so it can be wrong: the parity check will show that a large "
           "part of any w -> 1 gain is decoder state-space and not channel "
           "sharpness, because the simulator's level table is standardised at "
           "every w and therefore carries no contrast term.",
           {"audit": "the Q59A method applied to the 2D configuration",
            "parity": "MEASURED, both directions",
            "leakage": "MEASURED via cell38's sigma_scale handle, the only "
                       "manipulation known to move the decoder's belief while "
                       "leaving the trace untouched (Q39D)",
            "membrane": TWO_D["membrane_mark"]})
    prereg("Q60A", ("none", None),
           "THE READING HEAD IS THE WHOLE OF W1. Sweep the effective sensing "
           "length from 2.4 nm (a 7-base head, Lee's MEASURED value for 5 nm "
           "SiN) down to 0.68 nm (a 1-base head, single-layer MoS2) at the "
           "SOLID-STATE s_b bracket, and report whether w_eff -> 1 closes the "
           "5.78x s_b gap on its own.",
           "single-read and de-novo consensus accuracy at coverages 1, 5 and 20 "
           "at w_eff = 7, 5, 4, 3, 2, 1, at both endpoints of the solid-state "
           "bracket, in TWO arms: fixed_s_b (w varies, s_b held -- the k-mer "
           "degeneracy term alone) and contrast_scaled (s_b multiplied by "
           "sqrt(7/w), Q49D's geometric term applied explicitly, because the "
           "simulator's level table is unit-standardised at every w and carries "
           "no contrast term of its own). Shuffled-label control on every row. "
           "No gate: the item reports an interval and a yes/no on the gap, and "
           "a gate chosen by the same brief would decide it in advance. "
           "PREDICTION: the contrast term alone buys sqrt(7) = 2.65x against a "
           "5.78x gap, so w_eff -> 1 does NOT close it on its own; the "
           "interesting quantity is whether the degeneracy collapse adds enough "
           "accuracy that the remaining s_b gap stops binding.",
           {"accuracy": S13_MARKS["accuracy"], "decoder": S13_MARKS["decoder"],
            "molecule_pool": S13_MARKS["molecule_pool"],
            "s_b": "the SOLID-STATE bracket (Q49B) -- EXTERNAL EVIDENCE",
            "w_eff": "SWEPT. w = round(L_eff / 0.34), the relation "
                     "`cell38.pore_kw` already uses, with the lower clip "
                     "removed so a monolayer can be one base",
            "contrast_term": "MODELLED (Q49D's 1/sqrt(w)); NOT present in the "
                             "simulator, applied explicitly, reported as its "
                             "own arm"})
    prereg("Q60B", ("none", None),
           "Q49D modelled the geometric term as 1/sqrt(w_eff) x area ratio and "
           "got 1.29-4.07x. Does that scaling hold down to w_eff = 1? At a "
           "one-base head there is no k-mer smear at all, so the contrast may "
           "rise faster than 1/sqrt(w) predicts.",
           "fit the MEASURED accuracy-versus-w relation from Q60A in both arms, "
           "report the empirical exponent against the -0.5 the extrapolation "
           "assumes, and state whether the measured scaling EXCEEDS the "
           "extrapolation. Report the level-table geometry (number of k-mers, "
           "nearest-neighbour gap, separable fraction) at each w, because that "
           "is where any excess would come from. THE HONEST ANSWER MAY BE THAT "
           "THE QUESTION IS PARTLY UNANSWERABLE IN THIS MODEL: the simulator's "
           "level table is unit-standardised at every w, so the contrast term "
           "is imposed rather than emergent, and only the DEGENERACY half of "
           "the scaling is measured. That limitation is reported as the "
           "headline of this item rather than as a footnote.",
           {"fit": "log-log least squares on MEASURED Q60A points, residual "
                   "reported",
            "extrapolation": "Q49D's 1/sqrt(w_eff) x area ratio, MODELLED",
            "level_geometry": "computed from the model's OWN level table"})
    prereg("Q60C", ("none", None),
           "At w_eff = 1 the level table has FOUR entries, not 4^7. Report what "
           "that does to k-mer degeneracy and to the SYSTEMATIC error fraction. "
           "Q49C/Q54B found consensus@20 BELOW consensus@1 at the low endpoint, "
           "which is total systematic dominance. If a 1-base head collapses the "
           "degeneracy, depth starts working again -- and that is a LARGER win "
           "than the contrast gain.",
           "at w_eff = 1 and w_eff = 7, at both bracket endpoints, measure "
           "(i) the per-read error, (ii) the one-pore consensus error at depth "
           "20, (iii) the eight-pore consensus error at the same total depth. "
           "The systematic fraction is (ii)/(i); at or above 1 the ceiling sits "
           "at or below the single-read accuracy and no depth helps. Report the "
           "level-table degeneracy (k-mer count, nearest-neighbour gap in units "
           "of the noise) beside it so the mechanism is visible. PREDICTION: "
           "the systematic fraction FALLS at w = 1, because a 4-entry table "
           "cannot have the near-degenerate k-mer pairs that a 16384-entry "
           "table in the same standardised span must have.",
           {"systematic_split": "MEASURED at each (w, endpoint)",
            "map_draw": "SIMULATED (one level-map draw = one pore's table); "
                        "systematic WITHIN a pore, averaged only by reading "
                        "through several",
            "degeneracy": "computed from the model's OWN level table"})
    prereg("Q60D", ("none", None),
           "RE-ANCHOR s_b FOR A 2D MEMBRANE. The solid-state bracket was "
           "derived from SiN measurements made with thick reading heads; a "
           "1-base head may not belong to that bracket at all. Use the MoS2 SNR "
           "figures as an INDEPENDENT endpoint and report the 2D bracket "
           "SEPARATELY from the SiN one.",
           "invert the reported MoS2 SNR into this project's s_b through "
           "s_b = snr * sigma_noise_in_band / I_dc, using the same pore builder "
           "and the same noise model every other item uses, over the plausible "
           "2D geometry (membrane 0.65 nm, w_eff 1-3, d 1.4-2.5 nm, blockade "
           "0.25-0.50, 1/f corner x1-x3). Report the resulting bracket with its "
           "provenance, mark it SIMULATED-SOURCE and NEEDS VERIFICATION, keep "
           "it in a separate field from the SiN bracket, and state explicitly "
           "the definitional ambiguity in 'SNR' that is the largest weakness of "
           "the inversion. No gate: this item produces a parameter, and gating "
           "a parameter on the answer one wants is the fault this session "
           "exists to avoid.",
           {"snr_endpoint": FARIMANI["mark"],
            "snr_value": FARIMANI["snr_mos2"],
            "inversion": "EXACT in one step -- sigma_noise does not depend on "
                         "s_b -- but only as good as the SNR DEFINITION, which "
                         "is stated on the row",
            "geometry": TWO_D["L_eff_mark"],
            "blockade": TWO_D["blockade_mark"],
            "noise": TWO_D["fc_mark"]})
    prereg("Q60E", ("ge", 0.90),
           "THE GATE. Does any (w_eff, s_b) point in the 2D-plausible region "
           "clear 0.90 de-novo base accuracy at free coverage?",
           "run the 2D bracket from Q60D at w_eff = 1, 2 and 3 over a coverage "
           "ladder to 50, with a shuffled-label control on every row, and "
           "report the region that clears 0.90 on the standing +-2 sem rule as "
           "an INTERVAL WITH PROVENANCE -- which s_b, which w, which coverage, "
           "and whether the s_b came from the SIMULATED-SOURCE MoS2 endpoint or "
           "from the SiN bracket. The metric scored against the gate is the "
           "BEST 2D point measured; an empty region is reported as empty. This "
           "gate is registered BEFORE the sweep runs and is not moved.",
           {"accuracy": S13_MARKS["accuracy"],
            "s_b": "the 2D bracket from Q60D -- SIMULATED-SOURCE, NEEDS "
                   "VERIFICATION. Every number downstream inherits that mark.",
            "coverage": "FREE (Q34D): coverage is not a cost constraint, so the "
                        "ladder runs to 50",
            "kinetics": "the live spec's braked 1000 b/s, WHICH THE 2D BOM "
                        "DOES NOT BUY. Q61 replaces it with an ionic-liquid "
                        "brake and Q62 runs the joint requirement. Every number "
                        "in THIS item therefore still rides on the unbought "
                        "brake and says so on every row."})


# ---------------------------------------------------------------------------
# Q60F -- the audit, first
# ---------------------------------------------------------------------------
TWO_D_BOM = ("SINGLE-LAYER MoS2 membrane (~0.65 nm) on a supported aperture, "
             "pore formed in it by some process Q64 must name, driven "
             "electrophoretically, with NO enzyme, NO motor and NO brake other "
             "than whatever chemistry Q61 buys, read on a bench rig whose "
             "front end Q62 specifies. This is the device Q64 prices and Q65 "
             "decides about.")


def _dc_row(name, value, mark, implied, matches, why, consequence):
    return {"parameter": name, "value": value, "mark": mark,
            "implied_device_class": implied, "matches_bom": matches,
            "why_that_class": why, "consequence": consequence}


def q60f():
    """The device-class audit, the parity check and the leakage probe."""
    t0 = time.time()
    guard = assert_two_d_matches_anchor()
    (lo, hi), src = ss_bracket()
    s_b_hi = s_b_of(hi)

    rows = [
        _dc_row("membrane thickness", TWO_D["membrane_nm"],
                TWO_D["membrane_mark"], "2D (single-layer MoS2)", True,
                "0.65 nm is a monolayer. No SiN process reaches it and no "
                "protein pore has a 'membrane thickness' in this sense.",
                "none -- this is the parameter that DEFINES the class"),
        _dc_row("w_eff (bases in the reading head)", 1,
                "DERIVED from the thickness by w = round(L/0.34), with the "
                "lower clip of `cell38.pore_kw` removed",
                "2D", True,
                "one base at a 0.34 nm rise. The clip at 2 in the SiN builder "
                "would have silently deleted this configuration, which is why "
                "`cell60.w_from_L` exists.",
                "none, but see the parity check below: a 1-base head is also a "
                "1-mer DECODER, and the two effects must be separated"),
        _dc_row("blockade fraction", list(TWO_D["blockade"]),
                TWO_D["blockade_mark"], "2D, by transfer from SiN", "LATENT",
                "the 0.25 endpoint is Lee's SiN measurement carried over "
                "unchanged. That transfer is ASSUMED and it is the single "
                "least-defended number in the 2D block.",
                "swept. If the real MoS2 blockade is BELOW 0.25 the signal "
                "falls and every 2D number here is optimistic."),
        _dc_row("mult_frac (noise TYPE)", TWO_D["mult_frac"],
                TWO_D["mult_frac_mark"], "solid-state (2D included)", True,
                "MoS2 is a solid-state surface with surface-charge flicker, so "
                "the noise stays multiplicative. A protein pore's is additive.",
                "none"),
        _dc_row("1/f corner multiplier", list(TWO_D["fc_mult"]),
                TWO_D["fc_mark"], "2D", True,
                "2D membranes are reported NOISIER at low frequency than SiN, "
                "not quieter. The sweep runs x1 to x3, i.e. only in the "
                "unfavourable direction.",
                "none -- and a sweep that allowed the corner to FALL would be "
                "the motivated-reasoning failure this item exists to catch"),
        _dc_row("s_b", "from Q60D", FARIMANI["mark"],
                "2D, from an MD simulation", "LATENT",
                "the MoS2 SNR endpoint is a MOLECULAR-DYNAMICS result, not a "
                "bench measurement. It is a SIMULATED-SOURCE endpoint being "
                "used to anchor a simulation, which is weaker evidence than "
                "the SiN bracket it is being compared with.",
                "every accuracy number downstream of Q60D inherits "
                "SIMULATED-SOURCE / NEEDS VERIFICATION and must carry it"),
        _dc_row("translocation speed v_bases", 1000.0, "ASSUMED",
                "MOTOR-CONTROLLED pore", False,
                "the same mismatch Q59A found on the SiN path, and it is WORSE "
                "here: Feng et al. report 3e3-5e4 nt/ms through atomically thin "
                "membranes, i.e. 3e6-5e7 bases/s, one to three decades faster "
                "than the 1e4-1e6 b/s Q59B swept. A 2D membrane is THINNER and "
                "therefore has LESS wall interaction to slow the molecule.",
                "Q60A/Q60E still run at the assumed brake, so every number in "
                "this block is an UPPER BOUND that Q61 and Q62 must pay for. "
                "Stated on every row rather than in a footnote."),
        _dc_row("motion model / dwell_cv", "braked / 0.75", "ASSUMED",
                "MOTOR-CONTROLLED pore", False,
                "Q59A's finding, unchanged by the membrane. A viscosity "
                "gradient slows a molecule; whether it REGULARISES the dwell is "
                "a separate question and is Q61D.",
                "Q61D measures it. Until then the dwell regularity in this "
                "block is unbought."),
        _dc_row("electrolyte", "4 M KCl", "CHOSEN (swept)",
                "solid-state", "LATENT",
                "4 M KCl is the SiN operating point. The ionic-liquid brake "
                "Q61 prices REPLACES it, and an RTIL's conductivity is 25-250x "
                "lower, so the two cannot both be assumed.",
                "Q61 and Q62 carry the conductivity cost explicitly through "
                "`i_open_scale`. Any 2D number quoted at 4 M KCl AND at an "
                "ionic-liquid brake would be double-counting."),
        _dc_row("front-end noise", "0.060 pA/rtHz (BOM)", "ASSUMED",
                "instrument (class-neutral)", True,
                "an amplifier property. Q55 found it BINDING on the protein "
                "path; Q62 sweeps it here.",
                "none for the class"),
    ]
    mism = [r for r in rows if r["matches_bom"] is False]
    latent = [r for r in rows if r["matches_bom"] == "LATENT"]

    # ---- (ii) the channel/decoder window parity check ---------------------
    parity_arms = [
        ("parity_w1", dict(pore_class="two_d", s_b=s_b_hi, w=1,
                           L_eff_nm=L_from_w(1)), None, None,
         "1-base channel, 1-mer decoder. The honest 2D configuration."),
        ("parity_w7", dict(pore_class="two_d", s_b=s_b_hi, w=7,
                           L_eff_nm=L_from_w(7)), None, None,
         "7-base channel, 7-mer decoder. The SiN-thickness reference."),
        ("chan1_dec4", dict(pore_class="two_d", s_b=s_b_hi, w=1,
                            L_eff_nm=L_from_w(1)), 4, None,
         "1-base CHANNEL decoded with a 4-mer model. If the w -> 1 gain is "
         "channel sharpness this keeps most of it; if it is decoder state "
         "space this loses it."),
        ("chan7_dec1", dict(pore_class="two_d", s_b=s_b_hi, w=7,
                            L_eff_nm=L_from_w(7)), 1, None,
         "7-base CHANNEL decoded with a 1-mer model. The converse: a small "
         "state space against a smeared trace."),
        ("leak_sigma0.7", dict(pore_class="two_d", s_b=s_b_hi, w=1,
                               L_eff_nm=L_from_w(1)), None, 0.7,
         "the decoder told the noise is 30% lower than it is."),
        ("leak_sigma1.4", dict(pore_class="two_d", s_b=s_b_hi, w=1,
                               L_eff_nm=L_from_w(1)), None, 1.4,
         "the decoder told the noise is 40% higher than it is."),
    ]
    table = []
    for name, spec, dec_w, sig, why in parity_arms:
        try:
            rows_c, _ = _run(f"Q60F_{name}", spec, (C_AUDIT,),
                             f"Q60F {name}", decoder_w=dec_w, sigma_scale=sig)
            r = rows_c[0] if rows_c else {}
            failed = None
        except Exception as e:                               # noqa: BLE001
            r, failed = {}, f"{type(e).__name__}: {e}"
            log(f"      [Q60F] {name} FAILED: {failed}")
        table.append({"arm_name": name, "why": why, "decoder_w": dec_w,
                      "sigma_scale": sig, "decode_failed": failed, **r})

    def acc(name):
        return next((r.get("acc") for r in table if r["arm_name"] == name),
                    None)

    p1, p7 = acc("parity_w1"), acc("parity_w7")
    c1d4, c7d1 = acc("chan1_dec4"), acc("chan7_dec1")
    l07, l14 = acc("leak_sigma0.7"), acc("leak_sigma1.4")
    gain = None if None in (p1, p7) else float(p1 - p7)
    kept = (None if None in (c1d4, p7, p1) or abs(gain or 0.0) < 1e-12
            else float((c1d4 - p7) / gain))
    leak_span = (None if None in (l07, l14, p1) else
                 float(max(abs(l07 - p1), abs(l14 - p1))))
    detail = {
        "pore_builder_guard": guard,
        "BOM_device_class": TWO_D_BOM,
        "rows": rows,
        "n_parameters_audited": len(rows),
        "n_matching": sum(1 for r in rows if r["matches_bom"] is True),
        "n_mismatched": len(mism), "n_latent": len(latent),
        "mismatches": [r["parameter"] for r in mism],
        "latent": [r["parameter"] for r in latent],
        "THE_2D_DEVICE_CLASS_FINDING": (
            "the 2D configuration inherits BOTH of the session's structural "
            "faults and adds nothing that fixes them by itself. The kinetics "
            "block still describes a motor the BOM does not contain, and it is "
            "WORSE on a 2D membrane than on SiN because an atomically thin pore "
            "has less wall interaction: Feng's own reported regime is 3e6-5e7 "
            "bases/s. The s_b that makes the 2D case hopeful is a "
            "SIMULATED-SOURCE MD number, which is weaker evidence than the "
            "bench-measured SiN bracket it would replace. Neither is a reason "
            "to stop; both are reasons that no number in this block may be "
            "quoted without its mark."),
        "parity_rows": table,
        "parity": {
            "acc_w1_parity": p1, "acc_w7_parity": p7,
            "gain_from_w1": gain,
            "acc_channel1_decoder4": c1d4,
            "acc_channel7_decoder1": c7d1,
            "fraction_of_the_gain_that_survives_a_4mer_decoder": kept,
            "reading": (
                "if the w -> 1 gain were CHANNEL sharpness, decoding a 1-base "
                "channel with a 4-mer model would keep most of it (the trace is "
                "the same, the decoder is merely over-parameterised). If it is "
                "DECODER STATE SPACE, the gain collapses. The fraction above is "
                "the answer, and it is the number Q60A's arms must be read "
                "against."),
        },
        "leakage": {
            "acc_at_sigma_scale_0.7": l07, "acc_at_sigma_scale_1.0": p1,
            "acc_at_sigma_scale_1.4": l14,
            "largest_move": leak_span,
            "combined_sampling_sd": COMBINED_SD,
            "moves_more_than_2_sd": (None if leak_span is None else
                                     bool(leak_span > 2 * COMBINED_SD)),
            "what_it_means": (
                "the decoder's noise estimate comes from ORACLE CALIBRATION "
                "against the simulator's own clean level sequence. That is a "
                "real information channel from the truth into the decoder. If "
                "accuracy collapses when the estimate is perturbed by +-30-40%, "
                "the result depends on knowing the answer; if it barely moves, "
                "the oracle is not carrying the result. Reported for the "
                "FAVOURABLE 2D configuration, per the standing rule."),
        },
        "solid_state_bracket_used_for_the_audit": {
            "boost": [lo, hi], "s_b": [s_b_of(lo), s_b_hi], "source": src},
    }
    detail["reading"] = (
        f"{len(rows)} parameters of the 2D configuration audited against a "
        f"single-layer-MoS2 BOM: {detail['n_matching']} match, {len(mism)} "
        f"MISMATCH ({', '.join(r['parameter'] for r in mism) or 'none'}), "
        f"{len(latent)} latent. Parity: w=1 gives "
        f"{'-' if p1 is None else format(p1, '.4f')} against "
        f"{'-' if p7 is None else format(p7, '.4f')} at w=7; a 1-base channel "
        f"decoded with a 4-mer model gives "
        f"{'-' if c1d4 is None else format(c1d4, '.4f')}, i.e. "
        f"{'-' if kept is None else format(kept, '.2f')} of the gain survives "
        f"the decoder change. Leakage: perturbing the decoder's noise belief by "
        f"x0.7/x1.4 moves accuracy by at most "
        f"{'-' if leak_span is None else format(leak_span, '.4f')} against a "
        f"combined sampling sd of {COMBINED_SD:.5f}.")
    record("Q60F", "Q60", float(len(mism)), float(len(rows)), detail,
           rows=rows, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# Q60A -- the sweep
# ---------------------------------------------------------------------------
def q60a():
    """w_eff from 7 down to 1, at the solid-state bracket, in two arms."""
    t0 = time.time()
    guard = assert_two_d_matches_anchor()
    (lo, hi), src = ss_bracket()
    endpoints = [("LOW (worst)", s_b_of(lo)), ("HIGH (best)", s_b_of(hi))]
    arms = (("fixed_s_b",
             "w varies, s_b HELD. Isolates the k-mer degeneracy term; the "
             "contrast term is held at 1 because the simulator's level table is "
             "unit-standardised at every w."),
            ("contrast_scaled",
             "w varies and s_b is multiplied by sqrt(7/w) -- Q49D's geometric "
             "term applied EXPLICITLY, because the simulator does not carry "
             "it. MODELLED."))
    table = []
    for arm_name, _why in arms:
        for ep_name, s_b_ref in endpoints:
            for w in W_SWEEP:
                s_b = (float(s_b_ref) if arm_name == "fixed_s_b"
                       else s_b_at_w(s_b_ref, w, SIN_W_EFF))
                spec = dict(pore_class="solid_state_sweep", s_b=float(s_b),
                            w=int(w), L_eff_nm=L_from_w(w))
                try:
                    rows_c, _ = _run(f"Q60A_{arm_name}_{ep_name[:3]}_w{w}",
                                     spec, COVERAGES,
                                     f"Q60A {arm_name} {ep_name} w={w}")
                    failed = None
                except Exception as e:                       # noqa: BLE001
                    rows_c, failed = [], f"{type(e).__name__}: {e}"
                    log(f"      [Q60A] {arm_name} {ep_name} w={w} FAILED: "
                        f"{failed}")
                for r in rows_c:
                    table.append({
                        "arm_name": arm_name, "endpoint": ep_name,
                        "s_b_reference": float(s_b_ref),
                        "s_b_applied": float(s_b),
                        "contrast_multiplier": contrast_multiplier(w,
                                                                   SIN_W_EFF),
                        "w_eff": int(w), "L_eff_nm": L_from_w(w),
                        "decode_failed": failed, **r})
                if failed:
                    table.append({"arm_name": arm_name, "endpoint": ep_name,
                                  "w_eff": int(w), "s_b_applied": float(s_b),
                                  "decode_failed": failed})

    def at(arm, ep, w, c, key="acc"):
        return next((r.get(key) for r in table
                     if r.get("arm_name") == arm and r.get("endpoint") == ep
                     and r.get("w_eff") == w and r.get("coverage") == c), None)

    # the deliverable: does w_eff -> 1 close the 5.78x gap on its own?
    per_arm = {}
    for arm_name, _ in arms:
        rows7 = {ep: at(arm_name, ep, 7, max(COVERAGES)) for ep, _ in endpoints}
        rows1 = {ep: at(arm_name, ep, 1, max(COVERAGES)) for ep, _ in endpoints}
        best1 = max([v for v in rows1.values() if v is not None], default=None)
        best7 = max([v for v in rows7.values() if v is not None], default=None)
        sem1 = max([at(arm_name, ep, 1, max(COVERAGES), "sem_over_draws") or 0.0
                    for ep, _ in endpoints], default=0.0)
        per_arm[arm_name] = {
            "acc_w7_c20_by_endpoint": rows7,
            "acc_w1_c20_by_endpoint": rows1,
            "best_at_w1": best1, "best_at_w7": best7,
            "delta_w1_minus_w7": (None if None in (best1, best7)
                                  else float(best1 - best7)),
            "delta_in_combined_sd": (None if None in (best1, best7) else
                                     float((best1 - best7) / COMBINED_SD)),
            "verdict_at_w1_vs_090": (None if best1 is None else
                                     verdict_vs_gate(best1, max(sem1, 1e-9),
                                                     0.90)),
        }
    clears = [r for r in table if r.get("verdict_vs_090") == "CLEARS"]
    unres = [r for r in table if r.get("verdict_vs_090") == "UNRESOLVED"]
    best = max((r for r in table if r.get("acc") is not None),
               key=lambda r: r["acc"], default=None)

    detail = {
        "pore_builder_guard": guard, "arm": ARM,
        "bracket_boost": [lo, hi], "bracket_source": src,
        "bracket_s_b": [s_b_of(lo), s_b_of(hi)],
        "w_sweep": list(W_SWEEP),
        "L_eff_sweep_nm": [L_from_w(w) for w in W_SWEEP],
        "arms": [{"name": n, "why": w} for n, w in arms],
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "coverages": list(COVERAGES),
        "rows": table,
        "per_arm": per_arm,
        "THE_GAP": {
            "solid_state_s_b_bracket": list(SS_S_B),
            "protein_s_b_bracket": list(PROTEIN_S_B),
            "ratio_on_geometric_means": W1_GAP,
            "contrast_multiplier_at_w1": contrast_multiplier(1, SIN_W_EFF),
            "fraction_of_the_gap_the_head_can_buy":
                float(contrast_multiplier(1, SIN_W_EFF) / W1_GAP),
            "does_the_head_close_the_gap_on_its_own": bool(
                contrast_multiplier(1, SIN_W_EFF) >= W1_GAP),
            "arithmetic": (
                f"a 7-base head to a 1-base head is a contrast multiplier of "
                f"sqrt(7/1) = {contrast_multiplier(1, SIN_W_EFF):.2f}x. The "
                f"measured s_b gap between the solid-state and protein brackets "
                f"is {W1_GAP:.2f}x. The head buys "
                f"{contrast_multiplier(1, SIN_W_EFF) / W1_GAP:.0%} of it, so "
                f"NO -- w_eff -> 1 does not close W1 on its own. What it may do "
                f"is make the REMAINING gap stop binding, by collapsing the "
                f"k-mer degeneracy that Q54B found dominates the error; that is "
                f"Q60C and it is a different and larger claim."),
        },
        "n_rows_clearing_090": len(clears),
        "n_rows_unresolved": len(unres),
        "best_row": (None if best is None else
                     {k: best.get(k) for k in
                      ("arm_name", "endpoint", "w_eff", "s_b_applied",
                       "coverage", "acc", "ctrl", "sem_over_draws",
                       "single_read_acc", "verdict_vs_090")}),
        "the_unbought_brake": (
            "every row here runs at the live spec's braked 1000 bases/s, which "
            "Q59A found describes a motor the BOM does not contain and which "
            "Q60F found is WORSE on a 2D membrane than on SiN. These numbers "
            "are upper bounds. Q61 prices the chemistry that would buy the "
            "brake and Q62 runs the joint requirement."),
        "what_this_does_NOT_say": (
            "it does not say a 2D membrane has the solid-state s_b used here. "
            "Q60D re-anchors s_b for a 2D membrane separately, and Q60E is the "
            "gate at that bracket. THIS item deliberately holds s_b at the "
            "SiN-measured bracket so that the w axis is measured on its own, "
            "against a parameter with bench provenance rather than an MD one."),
    }
    detail["reading"] = "; ".join(
        f"{r.get('arm_name')} {r.get('endpoint')} w={r.get('w_eff')} "
        f"c={r.get('coverage')} -> "
        f"{'FAILED' if r.get('decode_failed') else format(r.get('acc', float('nan')), '.4f')}"
        f" (ctrl {'-' if r.get('ctrl') is None else format(r['ctrl'], '.4f')})"
        for r in table if r.get("coverage") == max(COVERAGES))
    record("Q60A", "Q60",
           (None if best is None else best["acc"]),
           (None if best is None else best.get("ctrl")), detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           sd_pool=(None if best is None else best.get("sd_over_pools")),
           sd_draw=(None if best is None else best.get("sd_over_draws")),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# Q60B -- does 1/sqrt(w) hold to w = 1?
# ---------------------------------------------------------------------------
def q60b():
    """The measured w-scaling against Q49D's extrapolation."""
    t0 = time.time()
    rows = _rows_of("Q60A")
    geom = [level_stats(w) for w in W_SWEEP]
    fits = {}
    for arm_name in ("fixed_s_b", "contrast_scaled"):
        for ep in ("LOW (worst)", "HIGH (best)"):
            pts = [(r["w_eff"], r["acc"]) for r in rows
                   if r.get("arm_name") == arm_name and r.get("endpoint") == ep
                   and r.get("coverage") == max(COVERAGES)
                   and r.get("acc") is not None]
            key = f"{arm_name} | {ep}"
            if len({p[0] for p in pts}) < 3:
                fits[key] = {"n_points": len(pts),
                             "note": "fewer than three distinct w values on "
                                     "disk -- Q60A did not complete this arm"}
                continue
            x = np.log(np.array([p[0] for p in pts], dtype=float))
            # the ERROR is the quantity with a power law in it, not the accuracy
            y = np.log(np.clip(1.0 - np.array([p[1] for p in pts],
                                              dtype=float), 1e-6, None))
            A = np.column_stack([np.ones_like(x), x])
            coef, *_ = np.linalg.lstsq(A, y, rcond=None)
            res = float(np.sqrt(np.mean((A @ coef - y) ** 2)))
            fits[key] = {"form": "ln(error) = a + b * ln(w_eff)",
                         "a": float(coef[0]), "b": float(coef[1]),
                         "rms_residual": res, "n_points": len(pts),
                         "w_span": [float(np.exp(x.min())),
                                    float(np.exp(x.max()))],
                         "points": [{"w_eff": int(p[0]), "acc": float(p[1])}
                                    for p in sorted(pts)]}
    # the level-table geometry, which is where any EXCESS would come from
    nn = {int(g["w"]): g["mean_nn_over_sigma"] for g in geom}
    nk = {int(g["w"]): int(g["n_kmers"]) for g in geom}
    nn_ratio = (None if 1 not in nn or SIN_W_EFF not in nn
                else float(nn[1] / max(nn[SIN_W_EFF], 1e-12)))
    q49d = _raw("Q49D") or {}
    q49d_geo = ((q49d.get("geometric_candidates_combined") or {})
                .get("product_of_(i)_and_(ii)"))
    detail = {
        "extrapolation_being_tested": {
            "form": "s_b multiplier = 1/sqrt(w_eff) x area ratio",
            "Q49D_range": q49d_geo,
            "value_at_w1_vs_w7": contrast_multiplier(1, SIN_W_EFF),
            "mark": "MODELLED (Q49D)"},
        "THE_LIMITATION_THAT_IS_THE_HEADLINE": (
            "THE CONTRAST HALF OF THIS SCALING CANNOT BE MEASURED IN THIS "
            "MODEL. `coh2.map_table` standardises the k-mer level table to unit "
            "spread at EVERY w, so the simulator's level contrast is set by "
            "s_b and is independent of the window. The 1/sqrt(w) term is "
            "therefore IMPOSED (Q60A's contrast_scaled arm) rather than "
            "emergent, and no simulation in this tree can confirm or refute it. "
            "What IS measured here is the DEGENERACY half: how accuracy moves "
            "with w at fixed contrast. Reporting the fitted exponent as if it "
            "tested the whole scaling would be exactly the kind of favourable "
            "2D result the brief warns about, so it is not reported that way."),
        "measured_fits": fits,
        "level_table_geometry": geom,
        "n_kmers_by_w": nk,
        "mean_nearest_neighbour_gap_over_sigma_by_w": nn,
        "nn_gap_ratio_w1_over_w7": nn_ratio,
        "where_an_EXCESS_would_come_from": (
            f"at w = 1 the table has {nk.get(1, 4)} entries and at w = 7 it has "
            f"{nk.get(7, 4 ** 7)}, in the SAME standardised span. The mean "
            f"nearest-neighbour gap in units of the level spread is therefore "
            f"{'-' if nn_ratio is None else format(nn_ratio, '.0f')}x larger at "
            f"w = 1. That is a DEGENERACY effect, not a contrast effect, and it "
            f"is measurable -- it is what Q60A's fixed_s_b arm and Q60C "
            f"measure. If the total w-scaling exceeds 1/sqrt(w), this is where "
            f"the excess is, and it is additional to the contrast term rather "
            f"than a correction to it."),
        "does_the_measured_scaling_exceed_the_extrapolation": (
            "answered per arm in `measured_fits`: the fixed_s_b arm's exponent "
            "is the degeneracy scaling with the contrast term held at 1, so any "
            "|b| > 0 there is scaling the 1/sqrt(w) extrapolation does NOT "
            "account for. The contrast_scaled arm's exponent contains both and "
            "is not separable from the imposed term."),
    }
    ex = fits.get("fixed_s_b | HIGH (best)", {}).get("b")
    detail["reading"] = (
        f"The 1/sqrt(w) contrast term cannot be tested in this model -- the "
        f"level table is unit-standardised at every w -- so only the DEGENERACY "
        f"half is measured. Fitted ln(error) ~ b ln(w_eff) at the high endpoint, "
        f"fixed s_b: b = {'-' if ex is None else format(ex, '+.3f')} "
        f"(residual {format(fits.get('fixed_s_b | HIGH (best)', {}).get('rms_residual', float('nan')), '.3f')}). "
        f"The k-mer count falls from {nk.get(7, 16384)} at w = 7 to "
        f"{nk.get(1, 4)} at w = 1 and the mean nearest-neighbour gap rises by "
        f"{'-' if nn_ratio is None else format(nn_ratio, '.0f')}x, which is "
        f"where any excess over the extrapolation lives.")
    record("Q60B", "Q60", ex, -0.5, detail, rows=geom,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# Q60C -- degeneracy and the systematic fraction
# ---------------------------------------------------------------------------
def q60c():
    """Does a 1-base head make depth work again?"""
    t0 = time.time()
    guard = assert_two_d_matches_anchor()
    (lo, hi), src = ss_bracket()
    out = []
    for ep_name, s_b in (("LOW (worst)", s_b_of(lo)),
                         ("HIGH (best)", s_b_of(hi))):
        for w in (1, SIN_W_EFF):
            spec = dict(pore_class="solid_state_sweep", s_b=float(s_b),
                        w=int(w), L_eff_nm=L_from_w(w))
            arms = {}
            for n_p in (1, len(DRAWS)):
                try:
                    jobs = jobs60(f"Q60C_{ep_name[:3]}_w{w}_np{n_p}", spec,
                                  arm=ARM, c=max(COVERAGES), pools=POOLS,
                                  draws=DRAWS, sites=SITES, n_pores=n_p,
                                  n_draws_total=len(DRAWS))
                    arms[n_p] = run60(jobs,
                                      f"Q60C {ep_name} w={w} n_pores={n_p}",
                                      n_workers=workers_for_w(w))
                except Exception as e:                       # noqa: BLE001
                    arms[n_p] = []
                    log(f"      [Q60C] {ep_name} w={w} np={n_p} FAILED: "
                        f"{type(e).__name__}: {e}")
                checkpoint(f"Q60C_{ep_name[:3]}_w{w}_np{n_p}",
                           {"n": len(arms[n_p]),
                            "acc": (agg45(arms[n_p]) or {}).get("acc")})
            a1 = agg45(arms.get(1) or []) or {}
            am = agg45(arms.get(len(DRAWS)) or []) or {}
            e_read = 1.0 - float(a1.get("single_read_acc") or np.nan)
            e_one = 1.0 - float(a1.get("acc") or np.nan)
            e_many = 1.0 - float(am.get("acc") or np.nan)
            syst = float(e_one / max(e_read, 1e-12))
            g = level_stats(w)
            p = paired(arms.get(1) or [], arms.get(len(DRAWS)) or [])
            out.append({
                "endpoint": ep_name, "s_b": float(s_b), "w_eff": int(w),
                "L_eff_nm": L_from_w(w),
                "n_kmers": int(g["n_kmers"]),
                "mean_nn_gap_over_level_sd": float(g["mean_nn_over_sigma"]),
                "min_gap": float(g["min_gap"]),
                "isolated_frac_halfsigma": float(g["isolated_frac_halfsigma"]),
                "per_read_error": e_read,
                "consensus_error_one_pore": e_one,
                "consensus_error_eight_pores": e_many,
                "map_draw_component": float(e_one - e_many),
                "systematic_fraction": syst,
                "systematic_fraction_excluding_the_map":
                    float(e_many / max(e_read, 1e-12)),
                "systematic_at_or_above_ONE": bool(syst >= 1.0),
                "ceiling_is_at_or_below_single_read": bool(syst >= 1.0),
                "single_read_acc": a1.get("single_read_acc"),
                "consensus_c20_one_pore": a1.get("acc"),
                "consensus_c20_eight_pores": am.get("acc"),
                "ctrl": a1.get("ctrl"),
                "multi_pore_gain": (None if p is None else p["mean"]),
                "multi_pore_sem": (None if p is None else p["sem_over_draws"]),
            })
    def get(ep, w, key):
        return next((r[key] for r in out
                     if r["endpoint"] == ep and r["w_eff"] == w), None)

    drop = {}
    for ep in ("LOW (worst)", "HIGH (best)"):
        s7, s1 = get(ep, SIN_W_EFF, "systematic_fraction"), \
            get(ep, 1, "systematic_fraction")
        drop[ep] = {"systematic_fraction_w7": s7,
                    "systematic_fraction_w1": s1,
                    "fell": (None if None in (s1, s7) else bool(s1 < s7)),
                    "ratio": (None if None in (s1, s7) or not s7
                              else float(s1 / s7))}
    q54b = _raw("Q54B") or {}
    detail = {
        "pore_builder_guard": guard,
        "bracket_boost": [lo, hi], "bracket_source": src,
        "coverage": max(COVERAGES), "n_pores_compared": [1, len(DRAWS)],
        "rows": out,
        "systematic_fraction_w1_vs_w7": drop,
        "DOES_DEPTH_START_WORKING_AGAIN": {
            "criterion": "the systematic fraction is the one-pore consensus "
                         "error at depth divided by the per-read error. At or "
                         "above 1, averaging removes none of the error and no "
                         "coverage helps -- a PHYSICAL CEILING. Below it, depth "
                         "buys something.",
            "answer_per_endpoint": {
                ep: (None if drop[ep]["systematic_fraction_w1"] is None
                     else bool(drop[ep]["systematic_fraction_w1"] < 1.0))
                for ep in drop},
            "why_a_4_ENTRY_TABLE_SHOULD_HELP": (
                "at w = 7 the level table holds 16384 k-mers inside a "
                "standardised unit span, so near-degenerate pairs are "
                "unavoidable and the SAME pairs are confused on every read "
                "through the same pore -- error that a vote entrenches rather "
                "than cancels. At w = 1 there are FOUR levels in the same span. "
                "The nearest-neighbour gap on each row shows the size of the "
                "effect; the systematic fraction shows whether it converts into "
                "depth working again."),
        },
        "comparison_at_the_SiN_head_Q54B": {
            "rows": (q54b.get("rows") or []),
            "note": "Q54B measured the same split at w = 7, L_eff 2.4 nm, on "
                    "the SiN path. The w = 7 rows here should reproduce it "
                    "within the sampling sd; a material disagreement is a "
                    "discrepancy and not a result."},
        "the_unbought_brake": "as Q60A: every row runs at the assumed braked "
                              "1000 bases/s.",
    }
    detail["reading"] = "; ".join(
        f"{r['endpoint']} w={r['w_eff']} ({r['n_kmers']} k-mers, nn gap "
        f"{r['mean_nn_gap_over_level_sd']:.3f}): per-read error "
        f"{r['per_read_error']:.4f}, one-pore consensus error "
        f"{r['consensus_error_one_pore']:.4f}, systematic fraction "
        f"{r['systematic_fraction']:.1%}" for r in out)
    lo_row = next((r for r in out if r["w_eff"] == 1), {})
    hi_row = next((r for r in out if r["w_eff"] == SIN_W_EFF), {})
    record("Q60C", "Q60", lo_row.get("systematic_fraction"),
           hi_row.get("systematic_fraction"), detail, rows=out,
           no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# Q60D -- the 2D s_b bracket
# ---------------------------------------------------------------------------
def q60d():
    """Re-anchor s_b for a 2D membrane, separately from the SiN bracket."""
    t0 = time.time()
    guard = assert_two_d_matches_anchor()
    grid = []
    for snr in FARIMANI["snr_sweep"]:
        for w in (1, 2, 3):
            for d in TWO_D["d_nm"]:
                for blk in TWO_D["blockade"]:
                    for fcm in TWO_D["fc_mult"]:
                        spec = dict(pore_class="two_d", w=int(w),
                                    L_eff_nm=L_from_w(w), d=float(d),
                                    blockade=float(blk), fc_mult=float(fcm))
                        try:
                            inv = snr_to_s_b(float(snr), spec)
                        except Exception as e:               # noqa: BLE001
                            log(f"      [Q60D] inversion FAILED at snr={snr} "
                                f"w={w} d={d}: {type(e).__name__}: {e}")
                            continue
                        grid.append({"snr_target": float(snr), "w_eff": int(w),
                                     "d_nm": float(d), "blockade": float(blk),
                                     "fc_mult": float(fcm), **inv})
    s_bs = [r["s_b"] for r in grid if r.get("s_b") is not None]
    phys = [r for r in grid if r.get("physical")]
    at15 = [r["s_b"] for r in grid
            if abs(r["snr_target"] - FARIMANI["snr_mos2"]) < 1e-9]
    (lo, hi), src = ss_bracket()
    ss_iv = [s_b_of(lo), s_b_of(hi)]
    two_d_iv = ([float(min(s_bs)), float(max(s_bs))] if s_bs else None)
    at15_iv = ([float(min(at15)), float(max(at15))] if at15 else None)
    ratio = (None if not two_d_iv else
             [float(two_d_iv[0] / ss_iv[1]), float(two_d_iv[1] / ss_iv[0])])
    detail = {
        "pore_builder_guard": guard,
        "THE_2D_BRACKET": {
            "s_b_interval_over_the_whole_grid": two_d_iv,
            "s_b_interval_at_the_quoted_SNR_15": at15_iv,
            "mark": "SIMULATED-SOURCE (molecular dynamics), NEEDS VERIFICATION",
            "source": FARIMANI["citation"],
            "n_grid_points": len(grid),
            "n_physical": len(phys),
        },
        "THE_SiN_BRACKET_KEPT_SEPARATE": {
            "s_b_interval": ss_iv, "boost": [lo, hi], "source": src,
            "mark": "EXTERNAL EVIDENCE, bench-measured, stratified by pore "
                    "class (Q49B)",
            "why_separate": "the SiN bracket was derived from measurements made "
                            "through THICK reading heads on a chemically "
                            "different membrane. Merging the two would create "
                            "one bracket with two provenances and no way to "
                            "tell which endpoint carries which. They are never "
                            "merged in this project."},
        "ratio_2D_over_SiN": ratio,
        "protein_bracket_for_reference": list(PROTEIN_S_B),
        "does_the_2D_bracket_reach_the_protein_bracket": (
            None if not two_d_iv else
            bool(two_d_iv[1] >= PROTEIN_S_B[0])),
        "inversion_grid": grid,
        "inversion": {
            "form": "s_b = snr * sigma_noise_in_band / I_dc",
            "why_exact": "sigma_noise does not depend on s_b, so no iteration "
                         "is needed",
            "noise_model": "the same `part_q18.noise_split` every other item "
                           "uses, evaluated on the 2D pore",
        },
        "THE_LARGEST_WEAKNESS": (
            "the word SNR. This inversion reads it as sigma_level divided by "
            "the in-band rms noise, which is `MPore.snr`'s definition and the "
            "one the rest of this project uses. A source that means a "
            "peak-to-peak level separation over a peak-to-peak noise, or an "
            "MD-computed current difference over a thermal fluctuation with no "
            "1/f term and no amplifier at all, inverts to a materially "
            "different s_b. The MD source almost certainly has NO amplifier and "
            "NO flicker noise in it, which makes its SNR an upper bound and "
            "therefore makes this bracket OPTIMISTIC. That direction is stated "
            "here rather than discovered later."),
        "the_second_weakness": (
            "an MD SNR is a SIMULATED-SOURCE endpoint being used to anchor a "
            "simulation. The SiN bracket it is being compared against is "
            "bench-measured. These are not the same grade of evidence and the "
            "report must never present them in one column without their marks."),
        "external_evidence": {"farimani": FARIMANI, "feng": FENG},
        "qualitative_support_not_used_numerically":
            FARIMANI["amino_acid_note"],
    }
    detail["reading"] = (
        f"Inverting the reported MoS2 SNR ({FARIMANI['snr_sweep']}, quoted "
        f"value {FARIMANI['snr_mos2']}) through s_b = snr * sigma_noise / I_dc "
        f"over the plausible 2D geometry gives a 2D s_b bracket of "
        f"{'-' if two_d_iv is None else f'[{two_d_iv[0]:.4f}, {two_d_iv[1]:.4f}]'} "
        f"(at SNR 15 alone: "
        f"{'-' if at15_iv is None else f'[{at15_iv[0]:.4f}, {at15_iv[1]:.4f}]'}), "
        f"against the bench-measured SiN bracket [{ss_iv[0]:.4f}, "
        f"{ss_iv[1]:.4f}] and the protein bracket [{PROTEIN_S_B[0]:.4f}, "
        f"{PROTEIN_S_B[1]:.4f}]. SIMULATED-SOURCE, NEEDS VERIFICATION, and "
        f"reported in its own field -- it is NOT merged with the SiN bracket.")
    record("Q60D", "Q60",
           (None if at15_iv is None else at15_iv[1]),
           ss_iv[1], detail, rows=grid[:60], no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# Q60E -- the gate
# ---------------------------------------------------------------------------
def two_d_points():
    """The s_b points Q60E and Q62 measure, from Q60D if it ran."""
    d = _raw("Q60D") or {}
    iv = ((d.get("THE_2D_BRACKET") or {}).get("s_b_interval_at_the_quoted_SNR_15")
          or (d.get("THE_2D_BRACKET") or {}).get("s_b_interval_over_the_whole_grid"))
    if not iv:
        # Q60D has not run: fall back to the SiN bracket scaled by the head
        # contrast term, and SAY SO on the row rather than inventing a bracket.
        (lo, hi), src = ss_bracket()
        return ([s_b_at_w(s_b_of(lo), 1), s_b_at_w(s_b_of(hi), 1)],
                f"FALLBACK: the SiN bracket ({src}) scaled by the 1-base "
                f"contrast term. Q60D had not run.")
    lo, hi = float(iv[0]), float(iv[1])
    mid = float(np.sqrt(max(lo, 1e-9) * max(hi, 1e-9)))
    return sorted({round(lo, 4), round(mid, 4), round(hi, 4)}), \
        "Q60D (SIMULATED-SOURCE MoS2 SNR inversion, NEEDS VERIFICATION)"


def q60e():
    """Does any 2D-plausible (w_eff, s_b) clear 0.90 de novo at free coverage?"""
    t0 = time.time()
    guard = assert_two_d_matches_anchor()
    pts, src = two_d_points()
    table = []
    for s_b in pts:
        for w in (1, 2, 3):
            spec = dict(pore_class="two_d", s_b=float(s_b), w=int(w),
                        L_eff_nm=L_from_w(w))
            sc = screen(spec)
            if not sc["physical"]:
                table.append({"s_b": float(s_b), "w_eff": int(w),
                              "skipped": "UNPHYSICAL: level headroom "
                                         f"{sc['level_headroom']:.2f} < 3, so "
                                         f"the k-mer levels reach zero current "
                                         f"and the parameterisation has left "
                                         f"physics. Not simulated.",
                              **sc})
                continue
            try:
                rows_c, _ = _run(f"Q60E_sb{s_b:g}_w{w}", spec, COVERAGES_FREE,
                                 f"Q60E s_b={s_b:g} w={w}")
                failed = None
            except Exception as e:                           # noqa: BLE001
                rows_c, failed = [], f"{type(e).__name__}: {e}"
                log(f"      [Q60E] s_b={s_b:g} w={w} FAILED: {failed}")
            for r in rows_c:
                table.append({"s_b": float(s_b), "w_eff": int(w),
                              "screen_total_rel": sc["total_rel"],
                              "screen_snr": sc["snr_model"],
                              "decode_failed": failed, **r})
    live = [r for r in table if r.get("acc") is not None]
    clears = [r for r in live if r.get("verdict_vs_090") == "CLEARS"]
    unres = [r for r in live if r.get("verdict_vs_090") == "UNRESOLVED"]
    best = max(live, key=lambda r: r["acc"], default=None)
    region = sorted({(r["w_eff"], round(r["s_b"], 4)) for r in clears})
    detail = {
        "pore_builder_guard": guard,
        "s_b_points": pts, "s_b_source": src,
        "s_b_mark": "SIMULATED-SOURCE (MoS2 SNR inversion), NEEDS VERIFICATION",
        "w_eff_points": [1, 2, 3], "coverages": list(COVERAGES_FREE),
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "rows": table,
        "n_clearing_090": len(clears), "n_unresolved": len(unres),
        "THE_REGION": {
            "clearing_points_w_eff_s_b": [list(x) for x in region],
            "is_empty": bool(not region),
            "shallowest_clearing_coverage": (
                min((r["coverage"] for r in clears), default=None)),
            "best_point": (None if best is None else
                           {k: best.get(k) for k in
                            ("w_eff", "s_b", "coverage", "acc", "ctrl",
                             "sem_over_draws", "single_read_acc",
                             "verdict_vs_090")}),
            "provenance": (
                "the s_b axis is the Q60D MoS2 inversion, which is "
                "SIMULATED-SOURCE and NEEDS VERIFICATION; the w axis is derived "
                "from the monolayer thickness; the accuracy is SIMULATED "
                "end-to-end with a shuffled-label control on every row. The "
                "kinetics are the live spec's ASSUMED brake, which the 2D BOM "
                "does not buy -- so this region is an UPPER BOUND and Q62 is "
                "the version of it that pays for the brake."),
        },
        "what_would_delete_this_region": (
            "any one of: the MoS2 SNR meaning something other than "
            "sigma_level/sigma_noise (Q60D's stated weakness); the 2D blockade "
            "being below the 0.25 transferred from SiN; the 1/f corner being "
            "worse than x3; or the brake not being bought, which is Q61. The "
            "tolerance stack is Q62D."),
    }
    detail["reading"] = (
        f"2D region at s_b {pts} ({src}), w_eff 1-3, coverage to "
        f"{max(COVERAGES_FREE)}: {len(clears)} row(s) CLEAR 0.90, "
        f"{len(unres)} UNRESOLVED. Best measured point: "
        f"{'none' if best is None else f'''acc {best['acc']:.4f} +- {best.get('sem_over_draws', 0.0):.4f} at w_eff {best['w_eff']}, s_b {best['s_b']:.4f}, coverage {best['coverage']} (ctrl {best.get('ctrl', 0.0):.4f})'''}. "
        f"Every number rides on the ASSUMED brake and on a SIMULATED-SOURCE "
        f"s_b.")
    record("Q60E", "Q60", (None if best is None else best["acc"]),
           (None if best is None else best.get("ctrl")), detail, rows=table,
           note=detail["reading"],
           sd_pool=(None if best is None else best.get("sd_over_pools")),
           sd_draw=(None if best is None else best.get("sd_over_draws")),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q60F", what="THE AUDIT FIRST: 2D device-class, channel-vs-"
                             "decoder window parity, oracle-leakage probe",
             fn=q60f, register=register, max_reads=5, est_s=3600,
             gates=["Q60F"]),
        dict(id="Q60A", what="the reading-head sweep: w_eff 7 -> 1 at the "
                             "solid-state s_b bracket, two arms",
             fn=q60a, register=register, max_reads=20, est_s=18000,
             gates=["Q60A"], needs=["Q60F"]),
        dict(id="Q60D", what="re-anchor s_b for a 2D membrane from the MoS2 "
                             "SNR endpoint, reported separately from SiN",
             fn=q60d, register=register, max_reads=0, est_s=300,
             gates=["Q60D"], needs=["Q60F"]),
        dict(id="Q60C", what="k-mer degeneracy and the systematic fraction at "
                             "w_eff = 1 against w_eff = 7",
             fn=q60c, register=register, max_reads=20, est_s=9000,
             gates=["Q60C"], needs=["Q60A"]),
        dict(id="Q60B", what="does the 1/sqrt(w_eff) scaling hold down to a "
                             "one-base head?",
             fn=q60b, register=register, max_reads=0, est_s=300,
             gates=["Q60B"], needs=["Q60A"]),
        dict(id="Q60E", what="THE GATE: does any 2D-plausible (w_eff, s_b) "
                             "clear 0.90 de novo at free coverage?",
             fn=q60e, register=register, max_reads=50, est_s=16000,
             gates=["Q60E"], needs=["Q60D"]),
    ]
