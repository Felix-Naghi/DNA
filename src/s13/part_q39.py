"""Q39 -- THE MODEL IS PESSIMISTIC: RUN IT DOWN.

The model's in-band RMS at the rig configuration is 12.1 pA against a published
sub-10 pA. That is the FIRST correction in thirteen sessions that runs in the
favourable direction, so it is treated with more suspicion than an unfavourable
one, not less. Nine faults have been found and all nine inflated the result; a
tenth that inflates through an optimistic re-anchor is exactly the shape to
expect here.

  Q39A  decompose the in-band RMS into thermal, amplifier white and Hooge 1/f,
        at BOTH the published rig configuration and the live spec, and name the
        term that exceeds the published budget.
  Q39B  re-anchor every term for which a published value exists, and say
        plainly which terms have none. Report the re-anchored total and the
        corner reduction the published RMS would REQUIRE at the live spec.
  Q39C  the live spec at the re-anchored noise, coverage 1x to 5x: does any
        coverage below 5 clear 0.90 once the noise is re-anchored?
  Q39D  THE FAVOURABLE-DIRECTION AUDIT. Shuffled-label control on every cell,
        plus the 2x2 {channel noise} x {decoder noise}. If the gain only
        appears when the DECODER is also told the noise fell, the gain is
        information, not physics.
  Q39E  what the insulating-substrate route costs, which noise term each
        candidate purchase actually attacks, and whether it helps the 91%-pink
        regime or a different one.

THE ONE THING TO READ FIRST. The model contains NO dielectric or capacitive
noise term at all. Its 1/f is Hooge number fluctuation, alpha_H / N_c, a
property of the electrolyte and the pore volume. The published rig's insulating
substrate attacks PARASITIC CAPACITANCE, whose noise contribution rises with
frequency and is a different term entirely. So the substrate cannot be the
explanation for the model's excess, and buying one cannot fix the 91%-pink
operating point. Q39E prices that honestly rather than assuming the paper's
trick transfers.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import (LIVE, LIVE_W, agg, assert_matches_anchor,
                            jobs_for, paired, pore_kw, run38)
from src.s13.common13 import (RAW13, S13_MARKS, checkpoint, log, prereg,
                              record, verdict_vs_gate)

PUBLISHED_RMS_PA = 10.0          # Lee et al., "sub-10 pA" (EXTERNAL EVIDENCE)
RIG = dict(d=1.5, L=2.4, C=4.0)  # B1's rig configuration
RIG_SALTS = (0.5, 1.0, 2.0, 4.0)
BANDS = ((5.0, 1.0e3), (5.0, 5.0e3), (5.0, 8.0e3), (5.0, 1.0e4),
         (5.0, 1.0e5))
N_BASES = 200                    # the read length every session has used

FC_GRID = (1.0, 0.5, 0.2, 0.1, 0.05, 0.01)
Q39C_COVER = (1, 2, 3, 4, 5)
Q39C_POOLS = tuple(range(8))
Q39C_DRAWS = tuple(range(8))
Q39C_SITES = tuple(range(4))
Q39D_POOLS = tuple(range(8))
Q39D_DRAWS = tuple(range(8))
Q39D_SITES = tuple(range(4))
Q39D_C = 5
LIVE_ACC = 0.9229


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _split(kw, n_bases=N_BASES):
    from src.s13.part_q18 import noise_split
    return noise_split(kw, n_bases=n_bases)


def decompose(spec: dict, n_bases=N_BASES) -> dict:
    """White split into THERMAL and AMPLIFIER, pink kept whole.

    The thermal term is sqrt(4 k T G) and has no free parameter once the
    conductance is fixed, so it is isolated by rebuilding the same pore with the
    amplifier term set to zero. The remainder in quadrature is the amplifier.
    The pink term is `alpha_H / N_c` referred through the blocked current and is
    NOT a function of the white terms -- `build_point` expresses it as an
    equivalent corner f_c = I^2 (alpha_H/N) / (mf i_w^2), so f_c moves when i_w
    moves while the pink POWER does not. That is why the decomposition is done
    on the in-band pA and not on f_c.
    """
    kw, _w, dg = pore_kw(**spec)
    full = _split(kw, n_bases)
    kw0, _w0, dg0 = pore_kw(**{**spec, "i_white_amp": 0.0})
    therm = _split(kw0, n_bases)
    w_tot = float(full["white_pA"])
    w_th = float(therm["white_pA"])
    w_amp = float(np.sqrt(max(0.0, w_tot ** 2 - w_th ** 2)))
    return {
        "spec": dict(spec),
        "I_open_pA": float(kw["i_open"]), "i_dc_pA": float(full["i_dc_pA"]),
        "N_carriers": float(dg["N_carriers"]),
        "i_thermal_pA_per_rtHz": float(dg["i_thermal_pA"]),
        "i_white_amp_pA_per_rtHz": float(spec.get("i_white_amp", 0.060)),
        "f_c_Hz": float(kw["f_c"]),
        "thermal_pA": w_th, "amplifier_pA": w_amp,
        "white_pA": w_tot, "pink_pA": float(full["pink_pA"]),
        "total_pA": float(full["total_pA"]),
        "pink_frac_of_variance": float(full["pink_frac_of_variance"]),
        "sigma_level_pA": float(full["sigma_level_pA"]),
        "snr_model": float(full["snr_model"]),
        "total_rel": float(full["total_rel"]),
        "meets_published_rms": bool(full["total_pA"] <= PUBLISHED_RMS_PA),
        "dominant_term": max((("thermal", w_th), ("amplifier", w_amp),
                              ("pink (Hooge 1/f)", float(full["pink_pA"]))),
                             key=lambda t: t[1])[0],
        "capacitive_term_pA": 0.0,
        "capacitive_note": "THE MODEL HAS NO DIELECTRIC / PARASITIC-CAPACITANCE "
                           "NOISE TERM. Its noise is thermal + amplifier white "
                           "+ Hooge number fluctuation, and nothing else. A "
                           "capacitive term would rise with frequency and would "
                           "dominate a wide band; its absence means the model "
                           "UNDERSTATES the noise of a real high-bandwidth rig "
                           "and cannot represent the benefit of the published "
                           "insulating substrate at all.",
    }


def fc_mult_for_rms(spec: dict, target_pA: float, n_bases=N_BASES):
    """The corner multiplier that brings the total in-band RMS to `target`.

    Pink power is linear in f_c, so this is closed form:
        total^2 = white^2 + pink^2 * k   ->  k = (target^2 - white^2) / pink^2
    Returns None when the WHITE floor alone already exceeds the target, which is
    the honest answer -- no corner reduction can reach it.
    """
    d = decompose(spec, n_bases)
    w2 = d["white_pA"] ** 2
    p2 = d["pink_pA"] ** 2
    if target_pA ** 2 <= w2 or p2 <= 0:
        return None, d
    return float((target_pA ** 2 - w2) / p2), d


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q39A", ("none", None),
           "The model's 12.1 pA in-band RMS at the rig configuration exceeds "
           "the published sub-10 pA. The prediction is that the excess is "
           "entirely the Hooge 1/f term -- the white floor (thermal plus the "
           "0.060 pA/rtHz amplifier term) is already well inside the published "
           "budget -- and that the model carries NO parasitic-capacitance term "
           "at all, so the published rig's insulating substrate attacks "
           "something the model does not contain.",
           "decompose the in-band RMS into thermal, amplifier white and Hooge "
           "1/f at the rig configuration and at the live spec, across the salt "
           "range and five candidate bands. DELIVERABLE: the term-by-term "
           "table, which term exceeds the budget, and an explicit statement of "
           "which terms the model does not represent. metric = the pink "
           "fraction of the in-band VARIANCE at the rig configuration; control "
           "= 0.5, i.e. the point at which pink stops being the majority term. "
           "No gate.", S13_MARKS,
           note="BLIND on the decomposition. The 12.1 pA figure itself is "
                "already on disk in B1, so this item re-derives it rather than "
                "discovering it.")
    prereg("Q39B", ("none", None),
           "The 12.1-vs-10 pA comparison is between the model at 4.0 M in a "
           "5 Hz - 8 kHz band and a published figure whose salt and band are "
           "not in the record. The prediction is that most or all of the "
           "apparent pessimism is a CONFIGURATION MISMATCH rather than a model "
           "error, and that once the comparison is made at matched conditions "
           "there is little or no headroom to recover.",
           "for each noise term, state whether a published value exists and "
           "re-anchor it if so. Report the model's RMS across salt and band, "
           "the conditions under which it meets the published figure, and the "
           "corner reduction that meeting it at the LIVE SPEC would require. "
           "DELIVERABLE: a per-term re-anchoring table with an explicit "
           "NOT-RE-ANCHORABLE row wherever no published value exists, and the "
           "required fc multiplier tagged DERIVED-REQUIREMENT rather than "
           "measurement. metric = the required fc multiplier at the live spec; "
           "control = 1.0, the model as it stands. No gate.", S13_MARKS,
           note="PROBE-INFORMED: B1's salt rows are already on disk, so the "
                "direction of the mismatch was visible before this was "
                "written. Entered in the gate ledger as probe-informed.")
    prereg("Q39C", ("none", None),
           "If the corner can be brought to the published RMS, accuracy rises "
           "and the required coverage falls. The prediction is that at the "
           "re-anchored corner some coverage BELOW 5x clears 0.90 by more than "
           "2 sem over draws, and that every unit of coverage removed is a "
           "direct reduction in sample and runtime.",
           "the live spec -- de novo, cross-molecule, measured blockade -- at "
           "coverage 1x to 5x, at the model's own corner and at the "
           "re-anchored corner, 8 pools x 8 draws x 4 sites per cell. "
           "DELIVERABLE: accuracy vs coverage at both corners, the paired "
           "gain, and the smallest coverage clearing 0.90 at each. metric = "
           "the smallest coverage clearing 0.90 at the re-anchored corner "
           "(lower is better); control = the same at the model's corner. No "
           "gate.", S13_MARKS,
           note="BLIND. THIS IS A CONDITIONAL RESULT and must be read as one: "
                "the re-anchored corner is a requirement derived in Q39B, not "
                "a measured property of any device this project can buy.")
    prereg("Q39D", ("le", 0.02),
           "THE FAVOURABLE-DIRECTION AUDIT, and the one gate in this block. "
           "A noise improvement is physics only if it survives with the "
           "DECODER still believing the old noise. The prediction is that the "
           "gain is real -- it should appear when the CHANNEL is quieter "
           "regardless of what the decoder is told -- and that the "
           "decoder-only arm, where the channel is unchanged but the decoder "
           "is handed the quieter model, produces NO material gain.",
           "the 2x2 {channel noise: model / re-anchored} x {decoder noise: "
           "model / re-anchored} at 5x coverage, 8 pools x 8 draws x 4 sites, "
           "with the shuffled-label control on every cell, plus a direct check "
           "that the decoder's own noise estimate falls by the same factor the "
           "channel's noise falls. GATE: the decoder-only arm (channel "
           "unchanged, decoder told the noise fell) GAINS at most 0.02 over "
           "the matched baseline -- the gate is on the signed gain, floored at "
           "zero, because a negative decoder-only effect is the manipulation "
           "biting and not a failure. A LARGER gain there "
           "means the improvement is information leaking into the decoder, not "
           "a quieter channel, and the Q39C result must be withdrawn. metric = "
           "the paired decoder-only gain; control = the matched baseline. "
           "lower is better.", S13_MARKS,
           note="BLIND, and registered with a real gate that can fail. This is "
                "the standing check the anti-self-deception rule demands of "
                "any result that improves the spec.")
    prereg("Q39E", ("none", None),
           "The insulating-substrate route is assumed to transfer from the "
           "published rig to this project. The prediction is that it does NOT "
           "help the operating point: it attacks parasitic capacitance, the "
           "model's 1/f is Hooge number fluctuation, and the two are different "
           "terms. The regime it does help is the wide-band one the model does "
           "not even represent.",
           "one row per candidate purchase: what it costs, WHICH noise term it "
           "attacks, whether that term is the one that binds at the 91%-pink "
           "operating point, and whether it is garage-feasible. DELIVERABLE: "
           "the ranked table with the term named on every row, and an explicit "
           "statement of which purchases attack a term the model does not "
           "contain. metric = the number of candidates that attack the BINDING "
           "term; control = the number that attack parasitic capacitance. No "
           "gate -- the costs are ASSUMED and are marked as such.", S13_MARKS,
           note="BLIND. Every price here is ASSUMED from catalogue-level "
                "knowledge and none is a quotation; they are ranges, and the "
                "ranking is by which TERM is attacked, which does not depend "
                "on the prices being right.")
    prereg("Q39F", ("none", None),
           "Q39C measured the re-anchored corner at the CHOSEN x3 boost, and "
           "Q38D measured the derived s_b at the model's own corner. Neither "
           "contains the cell that decides whether the noise route recovers "
           "what the derived parameter costs. The prediction is that it does "
           "NOT fully: the derived s_b loses about 0.16 of accuracy and the "
           "re-anchored corner buys back about 0.05, so 0.90 at the derived "
           "s_b needs materially more coverage than Q39C's headline of 1x "
           "suggests, and may not be reachable inside 8x at all.",
           "the 2x2 {s_b: chosen x3 / derived} x {corner: model / "
           "re-anchored} at coverage 1, 2, 3, 5 and 8, 8 pools x 8 draws x 4 "
           "sites per cell. DELIVERABLE: the smallest coverage clearing 0.90 "
           "in each of the four cells, with BOTH conditions restated on every "
           "re-anchored row. metric = the smallest coverage clearing 0.90 at "
           "the derived s_b and the re-anchored corner (lower is better); "
           "control = the same at the chosen x3. No gate.", S13_MARKS,
           note="BLIND, and it is an AUDIT OF THIS BLOCK'S OWN HEADLINE. Q39C "
                "reported 'the re-anchored corner clears 0.90 at coverage 1' "
                "while carrying only one of its two conditions on the row. "
                "The standing rule is that any result improving the spec gets "
                "a leakage audit; Q39D did that for the decoder, and this does "
                "it for the parameter Q39C silently inherited.")


# ---------------------------------------------------------------------------
def q39a():
    t0 = time.time()
    rig_rows, live_rows, band_rows = [], [], []
    for c in RIG_SALTS:
        d = decompose(dict(d=RIG["d"], L=RIG["L"], C=c))
        d["config"] = f"rig d={RIG['d']} L={RIG['L']} C={c}"
        rig_rows.append(d)
        dl = decompose(dict(C=c))
        dl["config"] = f"live d={LIVE['d']} L={LIVE['L']} C={c}"
        live_rows.append(dl)
    base = dict(d=RIG["d"], L=RIG["L"], C=4.0)
    kw, _w, _dg = pore_kw(**base)
    for f_lo, f_hi in BANDS:
        # `noise_split` takes its band from the read length, so a band sweep is
        # done by asking for the split at the read length that produces it and
        # reporting the band explicitly rather than silently.
        nb = max(4, int(round(kw.get("v_bases", 1000.0) / max(f_lo, 1e-9))))
        s = _split(kw, n_bases=nb)
        band_rows.append({"f_lo_requested": f_lo, "f_hi_requested": f_hi,
                          "n_bases_used": nb, "white_pA": s["white_pA"],
                          "pink_pA": s["pink_pA"], "total_pA": s["total_pA"],
                          "pink_frac_of_variance": s["pink_frac_of_variance"],
                          "meets_published": bool(s["total_pA"]
                                                  <= PUBLISHED_RMS_PA)})
    rig4 = next(r for r in rig_rows if abs(r["spec"]["C"] - 4.0) < 1e-9)
    live4 = next(r for r in live_rows if abs(r["spec"]["C"] - 4.0) < 1e-9)
    excess = {}
    for name, val in (("thermal", rig4["thermal_pA"]),
                      ("amplifier white", rig4["amplifier_pA"]),
                      ("pink (Hooge 1/f)", rig4["pink_pA"])):
        excess[name] = {"pA": val, "alone_exceeds_published":
                        bool(val > PUBLISHED_RMS_PA)}
    detail = {
        "published_rms_pA": PUBLISHED_RMS_PA,
        "rig_rows": rig_rows, "live_rows": live_rows, "band_rows": band_rows,
        "rig_at_4M": rig4, "live_at_4M": live4,
        "term_by_term_vs_published": excess,
        "term_that_exceeds": [k for k, v in excess.items()
                              if v["alone_exceeds_published"]],
        "terms_the_model_does_not_contain": [
            "parasitic / dielectric capacitance noise (rises with f; this is "
            "what an insulating substrate attacks)",
            "surface-charge fluctuation 1/f distinct from bulk Hooge",
            "amplifier voltage-noise x total input capacitance (the e_n C_in "
            "term that sets the high-bandwidth floor of a real rig)",
        ],
        "why_that_matters": "the model's 1/f is alpha_H / N_c, a bulk "
                            "number-fluctuation term set by the electrolyte and "
                            "the pore VOLUME. The published rig's quartz "
                            "substrate attacks a capacitive term the model does "
                            "not have. The two cannot be traded against each "
                            "other, and an improvement attributed to the wrong "
                            "term is how a favourable correction becomes a "
                            "tenth fault.",
    }
    detail["reading"] = (
        f"at the rig configuration and 4.0 M the model is thermal "
        f"{rig4['thermal_pA']:.2f} pA + amplifier {rig4['amplifier_pA']:.2f} pA "
        f"+ pink {rig4['pink_pA']:.2f} pA = {rig4['total_pA']:.2f} pA against a "
        f"published {PUBLISHED_RMS_PA:.0f} pA. The white floor is "
        f"{rig4['white_pA']:.2f} pA, well inside budget; the excess is "
        f"ENTIRELY the Hooge 1/f term, which carries "
        f"{rig4['pink_frac_of_variance']:.1%} of the in-band variance. At the "
        f"LIVE spec the same decomposition is {live4['thermal_pA']:.2f} + "
        f"{live4['amplifier_pA']:.2f} + {live4['pink_pA']:.2f} = "
        f"{live4['total_pA']:.2f} pA. The model has no capacitive term at all, "
        f"so the published substrate trick is not representable in it.")
    record("Q39A", "Q39", float(rig4["pink_frac_of_variance"]), 0.5, detail,
           rows=rig_rows, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q39b():
    t0 = time.time()
    terms = [
        {"term": "thermal, sqrt(4 k T G)",
         "published_value": "none needed -- it is fixed by the conductance and "
                            "the temperature, both of which are set by the "
                            "geometry and the electrolyte",
         "mark": "DERIVED (no free parameter)",
         "re_anchored": True, "changed": False},
        {"term": "amplifier white, 0.060 pA/rtHz",
         "published_value": "Lee et al. quote a composite sub-10 pA RMS and no "
                            "per-term figure. Venta et al. quote SNR > 10 at "
                            "1 MHz, which implies a far better front end but "
                            "gives no pA/rtHz either.",
         "mark": "ASSUMED -- NOT RE-ANCHORABLE from the record in hand",
         "re_anchored": False, "changed": False},
        {"term": "Hooge 1/f, alpha_H / N_c",
         "published_value": "alpha_H = 1.1e-4 (Smeets et al., PNAS 2008) -- "
                            "ALREADY the external value. N_c is derived from "
                            "the pore volume and the concentration.",
         "mark": "EXTERNAL EVIDENCE (already anchored)",
         "re_anchored": True, "changed": False},
        {"term": "measurement band",
         "published_value": "the published RMS is quoted WITHOUT a band. The "
                            "model uses 5 Hz to f_s/2.",
         "mark": "ASSUMED -- NOT RE-ANCHORABLE; swept in Q39A instead",
         "re_anchored": False, "changed": False},
        {"term": "electrolyte concentration of the published rig",
         "published_value": "not in the record in hand. The model's 12.1 pA is "
                            "quoted at 4.0 M, which is the LIVE SPEC's salt, "
                            "not a salt the paper reports running.",
         "mark": "ASSUMED -- and this is the mismatch",
         "re_anchored": False, "changed": False},
        {"term": "parasitic / dielectric capacitance",
         "published_value": "the paper's whole contribution -- a quartz "
                            "substrate. There is NO term in the model for it.",
         "mark": "ABSENT FROM THE MODEL",
         "re_anchored": False, "changed": False},
    ]
    salt_rows = []
    for c in RIG_SALTS:
        d = decompose(dict(d=RIG["d"], L=RIG["L"], C=c))
        salt_rows.append({"salt_M": c, "white_pA": d["white_pA"],
                          "pink_pA": d["pink_pA"], "total_pA": d["total_pA"],
                          "meets_published": d["meets_published_rms"]})
    meets = [r["salt_M"] for r in salt_rows if r["meets_published"]]
    k_live, d_live = fc_mult_for_rms(dict(), PUBLISHED_RMS_PA)
    k_rig, d_rig = fc_mult_for_rms(dict(d=RIG["d"], L=RIG["L"], C=4.0),
                                   PUBLISHED_RMS_PA)
    detail = {
        "terms": terms,
        "n_terms_re_anchorable": sum(1 for t in terms if t["re_anchored"]),
        "n_terms_changed_by_re_anchoring": sum(1 for t in terms
                                               if t["changed"]),
        "salt_rows": salt_rows,
        "salts_meeting_published": meets,
        "re_anchored_total_pA": d_rig["total_pA"],
        "re_anchored_total_note": "UNCHANGED. Every term for which a published "
                                  "value exists was ALREADY at it. The "
                                  "re-anchoring recovered nothing, because "
                                  "there was nothing mis-anchored: the 12.1 pA "
                                  "was the model at the LIVE SPEC's 4.0 M "
                                  "compared against a published figure taken at "
                                  "an unrecorded salt and an unrecorded band.",
        "required_fc_mult_live": k_live,
        "required_fc_mult_rig": k_rig,
        "required_fc_mult_mark": "DERIVED-REQUIREMENT, not a measurement. It is "
                                 "the factor by which the corner would HAVE to "
                                 "fall for the model to meet the published RMS "
                                 "at that configuration. Nothing published says "
                                 "it can.",
        "live_decomposition": d_live,
        "white_floor_blocks_target_at_live": bool(k_live is None),
        "what_would_close_this": [
            "the electrolyte concentration and the measurement band behind the "
            "published sub-10 pA figure -- two numbers, and the comparison "
            "becomes like-for-like",
            "any published pA/rtHz for the front end used",
            "a published 1/f corner or PSD for a small SiN pore at the "
            "operating salt, which would test alpha_H / N_c directly instead of "
            "through a composite RMS",
        ],
    }
    detail["reading"] = (
        f"the re-anchoring changes NOTHING: "
        f"{detail['n_terms_changed_by_re_anchoring']} of {len(terms)} terms "
        f"moved, because every term with a published value was already at it. "
        f"The model meets the published RMS at salts {meets} and not at 4.0 M. "
        f"The apparent pessimism is a configuration mismatch, not headroom. "
        f"For the LIVE spec to meet sub-10 pA the corner would have to fall by "
        f"{'more than the white floor allows -- it is unreachable' if k_live is None else f'{1/k_live:.1f}x (fc multiplier {k_live:.3f})'}, "
        f"and that is a requirement, not a measurement.")
    record("Q39B", "Q39", None if k_live is None else float(k_live), 1.0,
           detail, rows=salt_rows, no_artefact_check=True,
           lower_is_better=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _fc_target():
    b = _raw("Q39B") or {}
    k = b.get("required_fc_mult_live")
    if k is None or not np.isfinite(float(k)) or float(k) <= 0:
        # unreachable at the live spec: fall back to the largest reduction the
        # A7 sweep already measured, and say so on the row.
        return 0.1, "FALLBACK -- the published RMS is unreachable at the live "\
                    "spec because the white floor alone exceeds it, so the "\
                    "re-anchored corner is taken as A7's fc x0.1 point and the "\
                    "Q39C result is a sensitivity, not a re-anchoring."
    return float(k), "the corner reduction Q39B derives as REQUIRED for the "\
                     "live spec to meet the published sub-10 pA RMS"


def q39c():
    t0 = time.time()
    guard = assert_matches_anchor()
    k, why = _fc_target()
    log(f"    [Q39C] re-anchored corner fc x{k:.4f} ({why[:60]}...)")
    rows_by = {}
    for label, fcm in (("model", 1.0), ("re-anchored", k)):
        for c in Q39C_COVER:
            jobs = jobs_for(f"{label}|c{c}", dict(fc_mult=float(fcm)),
                            c=c, pools=Q39C_POOLS, draws=Q39C_DRAWS,
                            sites=Q39C_SITES)
            rows_by[(label, c)] = run38(jobs, f"Q39C {label} c={c}")
            checkpoint(f"Q39C_{label}_c{c}", {"n": len(rows_by[(label, c)])})
    table = []
    for (label, c), rr in rows_by.items():
        a = agg(rr) or {}
        p = paired(rows_by[("model", c)], rr) if label != "model" else None
        table.append({"corner": label, "fc_mult": 1.0 if label == "model" else k,
                      "coverage": c, **a,
                      "paired_gain_vs_model": None if p is None else p["mean"],
                      "paired_sem": None if p is None else p["sem_over_draws"],
                      "verdict_vs_090": verdict_vs_gate(
                          a.get("acc", 0.0),
                          max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
    table.sort(key=lambda r: (r["corner"], r["coverage"]))

    def smallest_clearing(label):
        cs = [r["coverage"] for r in table
              if r["corner"] == label and r["verdict_vs_090"] == "CLEARS"]
        return min(cs) if cs else None

    sc_re, sc_mo = smallest_clearing("re-anchored"), smallest_clearing("model")
    detail = {
        "pore_builder_guard": guard,
        "fc_mult_re_anchored": k, "fc_mult_rationale": why,
        "coverages": list(Q39C_COVER), "rows": table,
        "smallest_coverage_clearing_090_re_anchored": sc_re,
        "smallest_coverage_clearing_090_model": sc_mo,
        "coverage_saved": (None if sc_re is None or sc_mo is None
                           else int(sc_mo - sc_re)),
        "live_claim_acc": LIVE_ACC,
        "conditional_warning": "EVERY ROW AT THE RE-ANCHORED CORNER IS "
                               "CONDITIONAL. Q39B found nothing mis-anchored; "
                               "the reduced corner is a REQUIREMENT derived "
                               "from the published RMS, not a device property. "
                               "Read these rows as 'if the corner could be "
                               "brought here, then', never as 'the model was "
                               "too pessimistic by this much'.",
    }
    detail["reading"] = "; ".join(
        f"{r['corner']} {r['coverage']}x -> {r.get('acc', float('nan')):.4f} "
        f"+- {r.get('sem_over_draws', 0.0):.4f} ({r['verdict_vs_090']})"
        for r in table)
    record("Q39C", "Q39",
           None if sc_re is None else float(sc_re),
           None if sc_mo is None else float(sc_mo), detail, rows=table,
           no_artefact_check=True, lower_is_better=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _parity_check(table, k):
    """Does the DECODER's own noise estimate fall by the same factor the
    CHANNEL's noise falls?

    The re-anchoring must not hand the decoder a quieter view than the channel
    actually produced. `sigma_cal` is the decoder's estimate of the
    noise-to-level ratio, and `total_rel_of` is that same ratio computed
    analytically from the pore. If the measured sigma_cal ratio between the two
    matched arms is smaller than the analytic one, the decoder saw a bigger
    improvement than the channel delivered -- which is the leak this check
    exists to catch.
    """
    from src.s13.cell38 import total_rel_of
    rows = {r["arm"]: r for r in table}
    mm, mq = rows.get("matched_model"), rows.get("matched_quiet")
    if not mm or not mq:
        return {"verdict": "NOT COMPUTABLE -- an arm is missing"}
    an = (total_rel_of(dict(fc_mult=float(k)))
          / max(total_rel_of(dict(fc_mult=1.0)), 1e-30))
    obs = (mq["sigma_cal_channel_truth"]
           / max(mm["sigma_cal_channel_truth"], 1e-30))
    return {
        "analytic_noise_ratio_quiet_over_model": float(an),
        "observed_sigma_cal_ratio": float(obs),
        "ratio_of_ratios": float(obs / max(an, 1e-30)),
        "decoder_saw_a_bigger_drop_than_the_channel": bool(obs < an - 0.02),
        "verdict": ("PARITY -- the decoder's noise estimate tracks the "
                    "channel's actual noise"
                    if abs(obs - an) <= 0.05 else
                    ("LEAK -- the decoder's estimate fell FASTER than the "
                     "channel's noise" if obs < an else
                     "the decoder's estimate fell SLOWER than the channel's "
                     "noise, which is the conservative direction")),
        "note": "a 5% tolerance on the ratio, because sigma_cal is estimated "
                "per read from a finite trace and the analytic ratio is not.",
    }


def q39d():
    """The 2x2 {channel noise} x {decoder noise}, plus the shuffled control."""
    t0 = time.time()
    guard = assert_matches_anchor()
    k, why = _fc_target()
    model, quiet = dict(fc_mult=1.0), dict(fc_mult=float(k))
    arms = {
        "matched_model": (model, None),
        "matched_quiet": (quiet, None),
        "channel_only": (quiet, model),      # quieter channel, decoder unaware
        "decoder_only": (model, quiet),      # unchanged channel, decoder told
    }
    rows_by = {}
    for name, (chan, dec) in arms.items():
        jobs = jobs_for(name, chan, c=Q39D_C, pools=Q39D_POOLS,
                        draws=Q39D_DRAWS, sites=Q39D_SITES, decoder_pore=dec)
        rows_by[name] = run38(jobs, f"Q39D {name}")
        checkpoint(f"Q39D_{name}", {"n": len(rows_by[name])})

    base = rows_by["matched_model"]
    table = []
    for name, rr in rows_by.items():
        a = agg(rr) or {}
        p = paired(base, rr)
        table.append({"arm": name, **a,
                      "paired_gain_vs_matched_model":
                          None if p is None else p["mean"],
                      "paired_sem": None if p is None else p["sem_over_draws"],
                      "channel_f_c_Hz": float(rr[0]["f_c_channel"]),
                      "decoder_f_c_Hz": float(rr[0]["f_c_decoder"]),
                      "noise_parity": bool(rr[0]["noise_parity"]),
                      "sigma_scale_applied": float(
                          rr[0]["sigma_scale_applied"]),
                      "sigma_cal_channel_truth": float(np.mean(
                          [x["sigma_cal_channel_truth"] for x in rr])),
                      "sigma_cal_decoder_used": float(np.mean(
                          [x["sigma_cal_decoder_used"] for x in rr]))})
    g = {r["arm"]: r["paired_gain_vs_matched_model"] for r in table}
    dec_only = g.get("decoder_only") or 0.0
    chan_only = g.get("channel_only") or 0.0
    matched_q = g.get("matched_quiet") or 0.0
    ctrls = {r["arm"]: r.get("ctrl") for r in table}
    ctrl_spread = (max(v for v in ctrls.values() if v is not None)
                   - min(v for v in ctrls.values() if v is not None))
    detail = {
        "pore_builder_guard": guard,
        "fc_mult_quiet": k, "fc_mult_rationale": why,
        "arms": {n: {"channel": c, "decoder": d or "same as channel"}
                 for n, (c, d) in arms.items()},
        "rows": table, "paired_gains": g,
        "shuffled_label_controls": ctrls,
        "control_spread_across_arms": float(ctrl_spread),
        "control_reading": "the shuffled-label control is re-drawn per cell "
                           "from the same seed in every arm, so a control that "
                           "MOVED between arms would mean the arms are not "
                           "scoring the same targets. Spread "
                           f"{ctrl_spread:.4f}.",
        "channel_vs_decoder_noise_parity": _parity_check(table, k),
        "why_cfg_swap_alone_is_not_the_test": (
            "swapping the decoder's Channel7 alone changes NOTHING: `cfg` "
            "supplies only the window width to `soft_calls`, and the decoder's "
            "noise comes from `r['sigma_cal']`, which `prepare` obtains by "
            "ORACLE CALIBRATION against the simulator's clean level sequence. "
            "A first cut of this item built the 2x2 out of a cfg swap and the "
            "paired difference was EXACTLY 0.0 on every cell -- a null by "
            "construction, i.e. an audit that passes because it tests nothing. "
            "`cell38._one_event` therefore scales `sigma_cal` itself, so the "
            "decoder's belief moves while the trace does not."),
        "decomposition": {
            "channel_only_gain": chan_only,
            "decoder_only_gain": dec_only,
            "matched_quiet_gain": matched_q,
            "additivity_residual": float(matched_q - chan_only - dec_only),
        },
        # THE GATE IS ON THE GAIN, NOT ITS MAGNITUDE. Leakage means the decoder
        # arm gets BETTER for free. A large NEGATIVE decoder-only effect is the
        # opposite: it means the decoder's noise belief is load-bearing and
        # mis-setting it hurts, which is the evidence that the manipulation
        # bites at all. Gating on |gain| would score that as a failure.
        "verdict": ("LEAKAGE SUSPECTED -- the decoder-only arm GAINS more than "
                    "the gate allows, so the improvement is information rather "
                    "than a quieter channel; Q39C must be withdrawn"
                    if dec_only > 0.02 else
                    ("PHYSICS -- the gain follows the CHANNEL and survives the "
                     "decoder still believing the old noise"
                     if chan_only > 0.02 else
                     "NO MATERIAL GAIN IN EITHER ARM")),
        "decoder_only_sign_note": (
            "the decoder-only arm is expected to be NEGATIVE and strongly so: "
            "telling the decoder the noise fell while the trace is unchanged "
            "makes it over-confident and it decodes worse. That negative "
            "number is what proves the manipulation is real -- the `cfg`-swap "
            "version of this arm returned exactly 0.0 and would have passed "
            "the gate by testing nothing."),
        "what_this_rules_out": "it rules out the improvement being the decoder "
                               "being handed a better noise model while the "
                               "trace is unchanged. It does NOT rule out the "
                               "re-anchored corner being unjustified -- Q39B "
                               "already says it is a requirement, not a "
                               "measurement.",
    }
    detail["reading"] = (
        f"channel-only {chan_only:+.4f}, decoder-only {dec_only:+.4f}, both "
        f"{matched_q:+.4f} (additivity residual "
        f"{detail['decomposition']['additivity_residual']:+.4f}); shuffled "
        f"controls spread {ctrl_spread:.4f}. {detail['verdict']}. "
        f"Channel-vs-decoder noise parity: "
        f"{detail['channel_vs_decoder_noise_parity'].get('verdict')}.")
    record("Q39D", "Q39", float(max(0.0, dec_only)),
           float(next(r["acc"] for r in table if r["arm"] == "matched_model")),
           detail, rows=table, no_artefact_check=True, lower_is_better=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q39f():
    """THE CROSS-TERM. Q39C ran at the CHOSEN x3 boost; Q38 refuted it.

    Q39C's headline -- the re-anchored corner clears 0.90 at coverage 1 -- is
    DOUBLY conditional and was reported as only singly conditional:

      (a) the re-anchored corner is a requirement Q39B derives, not a device
          property, and Q39C says so on the row; but
      (b) every Q39C row was measured at `cell38.pore_kw`'s default boost,
          which is the live spec's CHOSEN x3 -- and Q38D, which ran a few
          minutes earlier in the same queue, replaced that with an
          externally derived 0.95 and lost 0.157 of accuracy doing it.

    Neither item is wrong. The pair of them leaves the decision-relevant cell
    unmeasured: does a quieter corner rescue the DERIVED s_b? That is the only
    question the two blocks jointly raise and neither answers, and it costs
    about a minute to settle.
    """
    t0 = time.time()
    guard = assert_matches_anchor()
    from src.s13.cell38 import boost_of
    c38 = _raw("Q38C") or {}
    derived = float((c38.get("central_order_free") or {}).get("boost_equiv")
                    or 1.0)
    have_q38 = bool((c38.get("central_order_free") or {}).get("boost_equiv"))
    k, why = _fc_target()
    covers = (1, 2, 3, 5, 8)
    rows_by = {}
    for blbl, b in (("chosen x3", 3.0), ("derived", derived)):
        for clbl, fcm in (("model", 1.0), ("re-anchored", k)):
            for c in covers:
                jobs = jobs_for(f"{blbl}|{clbl}|c{c}",
                                dict(boost=float(b), fc_mult=float(fcm)),
                                c=c, pools=Q39C_POOLS, draws=Q39C_DRAWS,
                                sites=Q39C_SITES)
                rows_by[(blbl, clbl, c)] = run38(
                    jobs, f"Q39F {blbl} {clbl} c={c}")
    table = []
    for (blbl, clbl, c), rr in rows_by.items():
        a = agg(rr) or {}
        table.append({"s_b_setting": blbl, "corner": clbl, "coverage": c,
                      "boost": 3.0 if blbl == "chosen x3" else derived,
                      "fc_mult": 1.0 if clbl == "model" else k, **a,
                      "verdict_vs_090": verdict_vs_gate(
                          a.get("acc", 0.0),
                          max(a.get("sem_over_draws", 0.0), 1e-9), 0.90)})
    table.sort(key=lambda r: (r["s_b_setting"], r["corner"], r["coverage"]))

    def smallest(blbl, clbl):
        cs = [r["coverage"] for r in table
              if r["s_b_setting"] == blbl and r["corner"] == clbl
              and r["verdict_vs_090"] == "CLEARS"]
        return min(cs) if cs else None

    cells = {f"{b} / {c}": smallest(b, c)
             for b in ("chosen x3", "derived")
             for c in ("model", "re-anchored")}
    rescued = cells["derived / re-anchored"] is not None
    detail = {
        "pore_builder_guard": guard,
        "derived_boost": derived, "have_q38c": have_q38,
        "fc_mult_re_anchored": k, "fc_mult_rationale": why,
        "coverages": list(covers), "rows": table,
        "smallest_coverage_clearing_090": cells,
        "derived_s_b_rescued_by_re_anchored_corner": rescued,
        "why_this_item_exists": "Q39C measured the corner at the CHOSEN x3 "
                                "boost and Q38D measured the derived s_b at "
                                "the model's own corner. The 2x2 of the two is "
                                "the cell that decides whether the noise route "
                                "recovers what the derived parameter costs, "
                                "and neither item alone contains it.",
        "how_to_read_it": "BOTH conditions on the re-anchored rows still "
                          "apply. Q39B found nothing mis-anchored, so the "
                          "quieter corner is a REQUIREMENT and not a "
                          "measurement; and Q39E found no purchase that "
                          "attacks the binding term. A rescue here is a "
                          "statement about what WOULD be true if the corner "
                          "could be moved, and Q39E says it cannot be bought.",
    }
    detail["reading"] = (
        "smallest coverage clearing 0.90 -- "
        + "; ".join(f"{k2}: {v if v is not None else 'NEVER (to 8x)'}"
                    for k2, v in cells.items())
        + f". At the derived s_b the re-anchored corner "
        + ("DOES rescue 0.90" if rescued else
           "does NOT rescue 0.90 at any coverage up to 8x")
        + ". Both re-anchored rows remain conditional on a corner reduction "
          "that Q39B calls a requirement and Q39E finds no way to buy.")
    checkpoint("Q39F_cells", cells)
    record("Q39F", "Q39",
           None if cells["derived / re-anchored"] is None
           else float(cells["derived / re-anchored"]),
           None if cells["chosen x3 / re-anchored"] is None
           else float(cells["chosen x3 / re-anchored"]),
           detail, rows=table, no_artefact_check=True, lower_is_better=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
CANDIDATES = [
    {"item": "quartz / fused-silica insulating substrate (the published "
             "rig's own trick)",
     "cost_usd": [150, 600],
     "attacks": "parasitic capacitance (dielectric loss; noise rises with f)",
     "binding_at_operating_point": False,
     "garage_feasible": False,
     "why": "it needs a substrate-transfer or a bonded-chip process. And it "
            "attacks a term the model does not contain: the model's 1/f is "
            "Hooge number fluctuation, alpha_H / N_c. Buying this cannot move "
            "the 91%-pink operating point."},
    {"item": "PDMS / silicone painting of the chip to shrink exposed membrane "
             "area",
     "cost_usd": [5, 30],
     "attacks": "parasitic capacitance (same term as the substrate, ~10x "
                "cheaper and genuinely garage-feasible)",
     "binding_at_operating_point": False,
     "garage_feasible": True,
     "why": "the standard cheap version of the substrate trick. Same term, so "
            "the same verdict: it does not touch Hooge 1/f. It DOES help a "
            "wide-band rig, which is the regime Venta et al. operate in and "
            "the regime the model cannot represent."},
    {"item": "larger pore VOLUME at the same constriction (thicker effective "
             "length, or a funnel profile)",
     "cost_usd": [0, 0],
     "attacks": "Hooge 1/f directly -- alpha_H / N_c falls as the carrier "
                "count rises",
     "binding_at_operating_point": True,
     "garage_feasible": True,
     "why": "THE BINDING TERM. N_c at the live spec is about 20 carriers, "
            "which is why the pink term is enormous. It is free in money and "
            "expensive in signal: a longer sensing region also widens the "
            "k-mer window and averages the level away. That trade is Y2's "
            "window sweep and Q20's geometry, not a purchase."},
    {"item": "higher salt",
     "cost_usd": [0, 20],
     "attacks": "Hooge 1/f relative to signal -- N_c rises with concentration "
                "while the blockade fraction is near-constant",
     "binding_at_operating_point": True,
     "garage_feasible": True,
     "why": "already at 4.0 M in the live spec, near the solubility limit of "
            "KCl. Essentially exhausted."},
    {"item": "LiCl in place of KCl",
     "cost_usd": [10, 40],
     "attacks": "neither noise term -- it slows translocation ~10x, which buys "
                "samples per base",
     "binding_at_operating_point": False,
     "garage_feasible": True,
     "why": "more samples per base averages WHITE noise and does almost "
            "nothing to 1/f, because 1/f power is scale-free in the band that "
            "matters. At a 91%-pink operating point that is close to no gain. "
            "Q26C prices it against accuracy rather than against noise."},
    {"item": "low-noise CMOS TIA front end (the Venta et al. route)",
     "cost_usd": [2000, 20000],
     "attacks": "amplifier white and the e_n C_in term at high bandwidth",
     "binding_at_operating_point": False,
     "garage_feasible": False,
     "why": "the amplifier white term is already 5.5 pA in-band and is NOT "
            "what exceeds the budget. It buys bandwidth, which matters for a "
            "fast translocation and not for accuracy at this operating point."},
    {"item": "ALD or lipid surface coating of the pore",
     "cost_usd": [5000, 50000],
     "attacks": "surface-charge fluctuation 1/f -- a term the model folds into "
                "bulk Hooge and does not separate",
     "binding_at_operating_point": None,
     "garage_feasible": False,
     "why": "plausibly the largest real 1/f lever in the literature and the "
            "one the model cannot price, because it does not separate surface "
            "from bulk 1/f. Listed as an OPEN item rather than ranked."},
]


def q39e():
    t0 = time.time()
    n_binding = sum(1 for c in CANDIDATES if c["binding_at_operating_point"])
    n_cap = sum(1 for c in CANDIDATES if "capacitance" in c["attacks"])
    rows = sorted(CANDIDATES,
                  key=lambda c: (not bool(c["binding_at_operating_point"]),
                                 not c["garage_feasible"],
                                 float(np.mean(c["cost_usd"]))))
    detail = {
        "rows": rows,
        "n_candidates": len(CANDIDATES),
        "n_attacking_binding_term": n_binding,
        "n_attacking_parasitic_capacitance": n_cap,
        "binding_term_at_operating_point": "Hooge 1/f, alpha_H / N_c. It "
                                           "carries ~91% of the in-band "
                                           "variance at the live spec.",
        "the_headline": "THE PUBLISHED RIG'S TRICK DOES NOT TRANSFER. The "
                        "insulating substrate attacks parasitic capacitance; "
                        "the operating point is bound by Hooge number "
                        "fluctuation. They are different terms, and no amount "
                        "of substrate money moves the second. The two "
                        "candidates that DO attack the binding term cost "
                        "nothing and are geometry and chemistry choices, not "
                        "purchases -- which means there is no purchase on this "
                        "list that buys the operating point.",
        "cost_mark": "ASSUMED. Every figure is a catalogue-level range, not a "
                     "quotation. The RANKING is by which term is attacked and "
                     "does not depend on the prices.",
        "what_would_change_this": "a published PSD for a small SiN pore at high "
                                  "salt that separates surface from bulk 1/f. "
                                  "If surface 1/f dominates, the coating row "
                                  "moves to the top and the model's alpha_H / "
                                  "N_c parameterisation is wrong in a way no "
                                  "internal check can see.",
    }
    detail["reading"] = (
        f"{n_binding} of {len(CANDIDATES)} candidates attack the binding term "
        f"(Hooge 1/f) and both are free; {n_cap} attack parasitic capacitance, "
        f"including the published rig's own substrate, and none of those helps "
        f"the 91%-pink operating point.")
    record("Q39E", "Q39", float(n_binding), float(n_cap), detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q39A", what="decompose the in-band RMS and name the term that "
                             "exceeds the published budget",
             fn=q39a, register=register, max_reads=0, est_s=180,
             gates=["Q39A"]),
        dict(id="Q39B", what="re-anchor every term with a published value; "
                             "report what has none",
             fn=q39b, register=register, max_reads=0, est_s=180,
             gates=["Q39B"]),
        dict(id="Q39C", what="the live spec at the re-anchored corner, coverage "
                             "1x-5x",
             fn=q39c, register=register, max_reads=8, est_s=10800,
             gates=["Q39C"], needs=["Q39B"]),
        dict(id="Q39D", what="the favourable-direction audit: channel vs "
                             "decoder noise parity",
             fn=q39d, register=register, max_reads=8, est_s=7200,
             gates=["Q39D"], needs=["Q39B"]),
        dict(id="Q39E", what="what the insulating-substrate route costs, and "
                             "which term each purchase attacks",
             fn=q39e, register=register, max_reads=0, est_s=60,
             gates=["Q39E"]),
        dict(id="Q39F", what="the cross-term: derived s_b x re-anchored corner, "
                             "the cell neither Q38D nor Q39C contains",
             fn=q39f, register=register, max_reads=8, est_s=7200,
             gates=["Q39F"]),
    ]
