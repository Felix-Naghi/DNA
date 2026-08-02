"""The session-13 NINTH-BRIEF worker cell: THE 2D MEMBRANE, and a reading head
that can be made shorter than the model has ever run it.

WHY A SIXTH CELL MODULE AND NOT AN EDIT TO `cell38`/`cell45`/`cell50`/`cell59`.
All four are imported by items that are `done` or in flight (Q54A was running
under a live Pool when this brief arrived). This session has four times refused
to put two briefs' numbers on two versions of one file. So all four are imported
here and never touched: at the SiN defaults a cell run here is bit-identical to
one run there, and `assert_two_d_matches_anchor` proves it field for field
before any 2D number is scored.

WHAT IS ACTUALLY NEW. Four things, and nothing else.

  1. A `two_d` PORE CLASS. Single-layer MoS2 is ~0.65 nm thick -- about ONE
     base at 0.34 nm rise -- against the 2.4 nm (7-base) effective sensing
     length Lee MEASURED for the 5 nm SiN membrane this project has been
     costing. The class carries its own thickness, its own blockade, its own
     noise type and its own level spread, each as a separate field so that no
     two can be confounded.

  2. A TRUE CHANNEL/DECODER WINDOW SPLIT. `job["decoder_w"]` gives the decoder a
     Channel7 AND a level table of a DIFFERENT width from the one that generated
     the trace. This matters because Q54A's "mismatch" arm was not one: setting
     `w` in `pore_kw` sets `pore.w`, and `_cell59` uses `pore.w` for the
     simulator AND the decoder, so both arms moved together. Here they do not.
     Without this there is no way to tell a sharper CHANNEL from a decoder that
     was handed a smaller state space, and the whole w_eff -> 1 claim is exactly
     that distinction.

  3. `job["sigma_scale"]`, the leakage handle from `cell38._one_event`, carried
     through to the 2D arm. `prepare` obtains the decoder's noise estimate by
     ORACLE CALIBRATION against the simulator's own clean level sequence. That
     is a real information channel from the truth into the decoder, and the
     brief's standing rule says every favourable 2D result gets it perturbed
     before it is quoted.

  4. `contrast_multiplier` / `s_b_at_w`, and a warning that is load-bearing:

     THE MODEL'S LEVEL TABLE IS STANDARDISED TO UNIT SPREAD AT EVERY w.
     `coh2.map_table` ends with `(lv - lv.mean()) / lv.std()`, so the k-mer
     level spread the simulator uses is `spread_frac * I_dc` REGARDLESS of the
     window width. The 1/sqrt(w_eff) contrast gain Q49D computed is therefore
     NOT in the simulator: it has to be applied explicitly as a multiplier on
     s_b, and any sweep that varies w at FIXED s_b is measuring the k-mer
     DEGENERACY term alone with the contrast term held at 1. Both arms are run
     for that reason and they are never added up silently.

THE PICKLE TRAP. This module is NOT in `q13items.PARTS` and is therefore never
reloaded, so `_init60` and `_cell60` keep stable qualified names for
multiprocessing -- see `cell38._init38` for the failure this avoids.
"""
from __future__ import annotations

import time
from dataclasses import replace
from multiprocessing import Pool

import numpy as np

from src.s10.partA import K_B, T_K
from src.s10.partC import V_BIAS
from src.s13.cell38 import boost_of, pore_kw, s_b_of  # noqa: F401
from src.s13.cell45 import agg45, paired  # noqa: F401  (re-exported)
from src.s13.cell59 import workers_for_w  # noqa: F401  (re-exported)
from src.s13.common13 import log
from src.s13.part_q34 import (ARM_SPEC, FRAG_LEN, HMM_Q, OFF_SALT,
                              PER_MOL_OFF, SHOT_HI, SHOT_LO, SPAN_HI, SPAN_LO,
                              TARGET, _event_seed, _ref_consensus,
                              score_vs_target)

BASE_RISE_NM = 0.34                 # EXTERNAL EVIDENCE
SIN_L_EFF_NM = 2.40                 # MEASURED (Lee 2014), the reference head
SIN_W_EFF = 7                       # round(2.40 / 0.34)


# ---------------------------------------------------------------------------
# THE EXTERNAL EVIDENCE THIS BRIEF ADDS. Quoted, marked, and never paraphrased
# into something stronger than it is.
# ---------------------------------------------------------------------------
FENG = {
    "citation": "Feng et al., 'Identification of single nucleotides in MoS2 "
                "nanopores', Nature Nanotechnology 10, 1070 (2015)",
    "mark": "EXTERNAL EVIDENCE, EXPERIMENTAL",
    "translocation_nt_per_ms": (3.0e3, 5.0e4),
    "translocation_note": "translocation through atomically thin membranes runs "
                          "at 3,000-50,000 nt/ms, i.e. 3e6-5e7 bases/s -- one "
                          "to three decades FASTER than the unbraked "
                          "1e4-1e6 b/s this project swept in Q59B.",
    "brake": "a VISCOSITY GRADIENT SYSTEM based on ROOM-TEMPERATURE IONIC "
             "LIQUIDS controls translocation dynamics. No enzyme motor.",
    "result": "the approach STATISTICALLY DETECTS ALL FOUR NUCLEOTIDES from "
              "current signatures during transient residence in the pore.",
    "THE_CAVEAT_CARRIED_EVERYWHERE": (
        "Feng et al. detected nucleotides STATISTICALLY -- single FREE "
        "nucleotides in transient residence -- NOT de-novo sequencing of a "
        "threaded polymer. It is never to be cited as evidence of sequencing. "
        "It is evidence that FOUR-BASE IONIC DISCRIMINATION IS ACHIEVABLE IN A "
        "2D SOLID-STATE PORE, which is a different and weaker claim, and Q63D "
        "quantifies the distance between the two."),
}

FARIMANI = {
    "citation": "Farimani, Min, Aluru (Farimani/Aluru et al.), ACS Nano 8, "
                "7914 (2014)",
    "mark": "SIMULATED-SOURCE (molecular dynamics), NEEDS VERIFICATION",
    "snr_mos2": 15.0,
    "snr_mos2_note": "single-layer MoS2 simulated SNR > 15 for single-nucleobase "
                     "detection; four distinct ionic current signals.",
    "snr_graphene": 3.0,
    "snr_sweep": (10.0, 15.0, 20.0),
    "thickness_claim": "solid-state and biological pores are stated to be "
                       ">5 nm thick and thus unable to read at single-base "
                       "resolution -- THE THICKNESS IS THE BARRIER.",
    "why_not_graphene": (
        "graphene fails for a SPECIFIC reason: ssDNA adsorbs on graphene and "
        "cannot energetically desorb to traverse. MoS2 is more hydrophilic and "
        "does not stick. The two are NOT interchangeable and nothing in this "
        "module models them as such."),
    "amino_acid_note": "MoS2 nanopores have identified single amino acids at "
                       "sub-1 Dalton resolution, indicating an atomically "
                       "confined sensing region. Qualitative support for a "
                       "1-base head; NOT used as a numeric endpoint.",
}

# ---------------------------------------------------------------------------
# THE 2D PARAMETER BLOCK. Every entry carries its own mark and every one that
# is not measured is a RANGE and is swept.
# ---------------------------------------------------------------------------
TWO_D = {
    "membrane_nm": 0.65,
    "membrane_mark": "EXTERNAL EVIDENCE. Single-layer MoS2 is ~0.65-0.7 nm "
                     "thick (S-Mo-S trilayer). At a 0.34 nm base rise that is "
                     "ONE base, against the 7 bases Lee MEASURED for the 5 nm "
                     "SiN membrane this project has been costing.",
    "L_eff_nm": (0.65, 1.20),
    "L_eff_mark": "ASSUMED RANGE. The lower end is the bare membrane thickness "
                  "(w_eff = 1-2); the upper end allows for an access/Debye "
                  "region that extends the sensing volume beyond the membrane. "
                  "Lee's MEASURED effective/physical ratio for SiN is 0.48, "
                  "which does not transfer to a monolayer and is not used. "
                  "NEEDS VERIFICATION -- no 2D effective-sensing-length "
                  "measurement was read for this run.",
    "d_nm": (1.4, 2.5),
    "d_mark": "ASSUMED RANGE. Reported MoS2 nanopores span sub-1 nm to tens of "
              "nm; 1.4-2.5 nm brackets the single-base regime. NEEDS "
              "VERIFICATION.",
    "blockade": (0.25, 0.50),
    "blockade_mark": "ASSUMED RANGE. The 0.25 lower end is Lee's MEASURED SiN "
                     "value carried over UNCHANGED, which is the conservative "
                     "choice; a thinner membrane concentrates the potential "
                     "drop into the pore and plausibly deepens the blockade, "
                     "which the 0.50 upper end allows. The transfer of a SiN "
                     "measurement to MoS2 is itself ASSUMED and is named as "
                     "such rather than buried.",
    "mult_frac": 1.0,
    "mult_frac_mark": "MODELLED. MoS2 is a solid-state surface with "
                      "surface-charge flicker, so the noise TYPE stays "
                      "multiplicative, as for SiN. Reported 1/f noise in 2D "
                      "membranes is generally HIGHER than in SiN, not lower; "
                      "`fc_mult` sweeps that and the favourable direction is "
                      "never assumed.",
    "fc_mult": (1.0, 3.0),
    "fc_mark": "ASSUMED RANGE, and deliberately UNFAVOURABLE at the top: 2D "
               "membranes are reported noisier at low frequency than SiN. A "
               "sweep that only allowed the corner to fall would be motivated "
               "reasoning.",
    "conductivity_ratio_KCl": 1.0,
    "salt": "KCl",
    "acq_mark": "the session's live spec unless a kinetics override says "
                "otherwise; the 2D class does NOT silently inherit a brake.",
}

# ---------------------------------------------------------------------------
# ROOM-TEMPERATURE IONIC LIQUIDS -- the chemistry that replaces the motor.
# Every number ASSUMED, order-of-magnitude, swept.
# ---------------------------------------------------------------------------
IONIC_LIQUIDS = {
    "water_cP": 0.89,
    "candidates": [
        {"name": "EMIM-BF4", "viscosity_cP": 37.0,
         "conductivity_mS_cm": 14.0,
         "note": "low-viscosity RTIL, comparatively high conductivity"},
        {"name": "BMIM-BF4", "viscosity_cP": 104.0,
         "conductivity_mS_cm": 3.5,
         "note": "mid-range"},
        {"name": "BMIM-PF6", "viscosity_cP": 280.0,
         "conductivity_mS_cm": 1.4,
         "note": "high-viscosity, low conductivity -- the strongest brake and "
                 "the worst signal"},
    ],
    "reference_electrolyte_mS_cm": 350.0,
    "reference_note": "4 M KCl is ~350 mS/cm at 25 C. The RTIL conductivities "
                      "above are 25-250x lower, and the open-pore current "
                      "scales with the conductivity of the medium in the pore.",
    "mark": "ASSUMED. Viscosities and conductivities are order-of-magnitude "
            "textbook values for the named liquids at ~25 C, not re-read from "
            "a primary source in this run. NEEDS VERIFICATION.",
    "slowdown_sweep": (10.0, 30.0, 100.0, 300.0, 1000.0),
    "slowdown_mark": "ASSUMED. Stokes drag makes electrophoretic mobility "
                     "inversely proportional to viscosity, so a viscosity "
                     "ratio R gives a slowdown of order R in the viscous "
                     "region. A GRADIENT (viscous trans, aqueous cis) delivers "
                     "less than the full ratio because only part of the "
                     "molecule is in the viscous phase, so the sweep spans "
                     "well below and somewhat above the neat-liquid ratios.",
}


# ---------------------------------------------------------------------------
# geometry helpers
# ---------------------------------------------------------------------------
def w_from_L(L_nm) -> int:
    """Bases in the reading head. UNCLIPPED at the bottom, unlike
    `cell38.pore_kw`'s `w_phys`, which clips at 2 -- a monolayer is one base and
    clipping it at two would silently delete the thing this brief measures."""
    return int(max(1, round(float(L_nm) / BASE_RISE_NM)))


def L_from_w(w) -> float:
    return float(int(w) * BASE_RISE_NM)


def contrast_multiplier(w, w_ref: int = SIN_W_EFF) -> float:
    """Q49D's geometric term: the per-k-mer level spread scales as 1/sqrt(w).

    MODELLED, and NOT present in the simulator -- `coh2.map_table` standardises
    the level table to unit spread at every w, so this multiplier has to be
    applied to s_b explicitly. Q60B measures whether the simulated w-dependence
    is consistent with it or exceeds it.
    """
    return float(np.sqrt(float(w_ref) / max(float(w), 1e-9)))


def s_b_at_w(s_b_ref: float, w, w_ref: int = SIN_W_EFF) -> float:
    """s_b at a w-base head, given s_b measured with a w_ref-base head."""
    return float(s_b_ref) * contrast_multiplier(w, w_ref)


def snr_to_s_b(snr: float, spec: dict, n_bases: int = 200) -> dict:
    """INVERT a published SNR into this project's s_b.

    snr = sigma_level / sigma_noise_in_band, and sigma_noise does not depend on
    s_b, so the inversion is exact in one step:

        s_b = snr * sigma_noise_in_band / I_dc

    The noise is computed from the SAME pore builder every other item uses, so
    the resulting s_b is on the same axis as the SiN bracket and the protein
    bracket and can be compared with them without conversion.
    """
    from src.s13.part_q18 import noise_split
    probe = dict(spec)
    probe.setdefault("s_b", 0.03)
    kw, _w, dg = class_pore_kw60(probe)
    ns = noise_split(kw, n_bases)
    i_dc = float(kw["i_open"]) * (1.0 - float(kw["blockade"]))
    sigma_noise = float(ns["total_pA"])
    s_b = float(snr) * sigma_noise / max(i_dc, 1e-12)
    return {"snr_target": float(snr), "s_b": s_b,
            "sigma_noise_in_band_pA": sigma_noise,
            "white_pA": ns["white_pA"], "pink_pA": ns["pink_pA"],
            "i_dc_pA": i_dc, "i_open_pA": float(kw["i_open"]),
            "w": int(kw["w"]), "f_c_Hz": float(kw["f_c"]),
            "v_bases": float(kw["v_bases"]),
            "f_sample": float(kw["f_sample"]),
            "level_headroom": float(1.0 / max(s_b, 1e-12)),
            "physical": bool(1.0 / max(s_b, 1e-12) >= 3.0),
            "definition": "snr = sigma_level / sigma_noise_in_band, the "
                          "definition `MPore.snr` already uses. A source that "
                          "defines SNR as a peak-to-peak separation over a "
                          "peak-to-peak noise would invert to a DIFFERENT s_b, "
                          "and that ambiguity is the largest single weakness of "
                          "this inversion."}


# ---------------------------------------------------------------------------
# the 2D pore
# ---------------------------------------------------------------------------
def two_d_pore_kw(s_b: float = None, w: int = 1, L_eff_nm: float = None,
                  blockade: float = None, i_white_amp: float = None,
                  fc_mult: float = 1.0, i_open_scale: float = 1.0,
                  d: float = None, C: float = None, salt: str = "KCl",
                  mult_frac: float = None, v_bases: float = None,
                  f_sample: float = None, motion: str = None,
                  dwell_cv: float = None, boost: float = None,
                  nc_block_exp: float = None):
    """(kw, w_phys, diag) for a 2D-membrane pore at an explicit level spread.

    Built by taking `cell38.pore_kw` -- so the conductance, the thermal floor,
    the 1/f corner and every kinetics field are derived by exactly the code the
    SiN arm uses -- and replacing only the fields that make it a 2D membrane.
    `assert_two_d_matches_anchor` proves that at SiN inputs the result is
    bit-identical to `pore_kw`, so a 2D-vs-SiN difference is the membrane and
    cannot be the builder.

    `i_open_scale` multiplies the open-pore current. It is how a LOW-CONDUCTIVITY
    electrolyte (an ionic liquid) is priced: the signal falls with the medium's
    conductivity while the amplifier's white floor does not move, which is
    exactly the trade an ionic-liquid brake makes.
    """
    L = float(TWO_D["membrane_nm"] if L_eff_nm is None else L_eff_nm)
    w = int(max(1, w))
    kwargs = dict(L=L, w=w, fc_mult=float(fc_mult))
    if boost is not None:
        kwargs["boost"] = float(boost)
    else:
        kwargs["boost"] = 1.0                 # overwritten by s_b below
    if d is not None:
        kwargs["d"] = float(d)
    if C is not None:
        kwargs["C"] = float(C)
    if blockade is not None:
        kwargs["blockade"] = float(blockade)
    if i_white_amp is not None:
        kwargs["i_white_amp"] = float(i_white_amp)
    if mult_frac is not None:
        kwargs["mult_frac"] = float(mult_frac)
    kwargs["salt"] = str(salt)
    kw, w_phys, dg = pore_kw(**kwargs)
    kw = dict(kw)
    if s_b is not None:
        kw["spread_frac"] = float(s_b)
        kw["spread_ref"] = "blocked"
    if abs(float(i_open_scale) - 1.0) > 1e-12:
        kw["i_open"] = float(kw["i_open"]) * float(i_open_scale)
    if v_bases is not None:
        kw["v_bases"] = float(v_bases)
    if f_sample is not None:
        kw["f_sample"] = float(f_sample)
    if motion is not None:
        kw["motion"] = str(motion)
    if dwell_cv is not None:
        kw["dwell_cv"] = float(dwell_cv)
    if nc_block_exp is not None:
        kw["nc_block_exp"] = float(nc_block_exp)
    kw["w"] = int(w)
    i_dc = float(kw["i_open"]) * (1.0 - float(kw["blockade"]))
    dg = dict(dg)
    dg.update(pore_class="two_d", membrane_nm=float(TWO_D["membrane_nm"]),
              L_eff_nm=L, w_head=int(w), w_dec=int(kw["w"]),
              s_b=float(kw["spread_frac"]), blockade=float(kw["blockade"]),
              i_open_pA=float(kw["i_open"]), i_open_scale=float(i_open_scale),
              i_dc_pA=i_dc,
              sigma_level_pA=float(kw["spread_frac"]) * i_dc,
              i_white_pA=float(kw["i_white"]), f_c_Hz=float(kw["f_c"]),
              mult_frac=float(kw["mult_frac"]),
              v_bases=float(kw["v_bases"]), f_sample=float(kw["f_sample"]),
              motion=str(kw["motion"]), dwell_cv=float(kw["dwell_cv"]),
              samples_per_base=float(kw["f_sample"])
              / max(float(kw["v_bases"]), 1e-12),
              level_headroom=float(1.0 / max(float(kw["spread_frac"]), 1e-12)),
              physical=bool(1.0 / max(float(kw["spread_frac"]), 1e-12) >= 3.0),
              marks={k: v for k, v in TWO_D.items() if k.endswith("mark")})
    return kw, w_phys, dg


def class_pore_kw60(spec: dict):
    """Dispatch on `spec["pore_class"]`, with `two_d` added.

    `protein` and `solid_state` are delegated to `cell50.class_pore_kw`
    UNCHANGED, so the three classes stay on one implementation and a
    cross-class comparison is not a comparison of builders.
    """
    s = dict(spec)
    cls = str(s.pop("pore_class", "two_d"))
    if cls in ("two_d", "2d", "mos2"):
        return two_d_pore_kw(**s)
    if cls == "solid_state_sweep":
        # the SiN arm with the SAME free axes as the 2D one (w, L, i_open_scale,
        # kinetics), so Q60A's w sweep can be run on SiN without borrowing the
        # 2D class's blockade or thickness.
        s.pop("membrane_nm", None)
        kw, ww, dg = two_d_pore_kw(**s)
        dg = dict(dg)
        dg.update(pore_class="solid_state_sweep")
        return kw, ww, dg
    from src.s13.cell50 import class_pore_kw
    return class_pore_kw({**s, "pore_class": cls})


def assert_two_d_matches_anchor() -> dict:
    """THE W0 GUARD. At SiN inputs the 2D builder must reproduce
    `cell38.pore_kw` FIELD FOR FIELD.

    Without it every 2D difference could be measuring the builder rather than
    the membrane. Raises rather than warns.
    """
    from src.s13.cell38 import assert_matches_anchor
    from src.s13.part_q24 import WIN, W_WIN
    inner = assert_matches_anchor()
    a_kw, a_w, _ = pore_kw(boost=3.0)
    b_kw, b_w, _ = two_d_pore_kw(s_b=s_b_of(3.0), w=int(W_WIN),
                                 L_eff_nm=float(WIN["L"]), blockade=0.25,
                                 d=float(WIN["d"]), C=float(WIN["C"]))
    if int(a_w) != int(b_w):
        raise RuntimeError(f"w_phys mismatch: pore_kw={a_w} two_d={b_w}")
    bad = [(k, a_kw.get(k, "<absent>"), b_kw.get(k, "<absent>"))
           for k in sorted(set(a_kw) | set(b_kw))
           if not (a_kw.get(k, "<absent>") == b_kw.get(k, "<absent>")
                   or (isinstance(a_kw.get(k), float)
                       and isinstance(b_kw.get(k), float)
                       and abs(a_kw[k] - b_kw[k])
                       <= 1e-12 * max(1.0, abs(a_kw[k]))))]
    if bad:
        raise RuntimeError(f"two_d_pore_kw does not reproduce pore_kw at the "
                           f"SiN inputs: {bad}")
    # and the level table really is standardised at every w -- the fact the
    # whole contrast argument turns on, asserted rather than believed
    from src.s12.coh2 import map_spec, map_table
    sds = {int(w): float(map_table(w, dict(map_spec("s10", 0, 0.55))).std())
           for w in (1, 2, 4, 7)}
    if not all(abs(v - 1.0) < 1e-9 for v in sds.values()):
        raise RuntimeError(f"level table is NOT unit-standardised at every w: "
                           f"{sds} -- the contrast argument in this module "
                           f"assumes it is")
    return {**inner,
            "two_d_class_builder": "bit-identical to cell38.pore_kw at the SiN "
                                   "inputs (L 1.36 nm, w 4, blockade 0.25, "
                                   "d 1.5 nm, C 4.0 M, s_b = s_b_of(3.0))",
            "n_fields_checked": len(a_kw),
            "level_table_sd_by_w": sds,
            "why_the_sd_check_is_here": (
                "the level table is standardised to unit spread at every w, so "
                "the simulator carries NO 1/sqrt(w) contrast term. Every item "
                "that sweeps w must apply the contrast multiplier explicitly or "
                "state that it is holding it at 1. This guard makes a silent "
                "change to that behaviour impossible.")}


# ---------------------------------------------------------------------------
# one cell
# ---------------------------------------------------------------------------
def _build60(spec: dict):
    from src.s10.runner import build_pore
    s = dict(spec)
    ov = dict(s.pop("override", {}) or {})
    kw, ww, dg = class_pore_kw60(s)
    kw = dict(kw)
    kw.update({k: v for k, v in ov.items() if v is not None})
    dg = dict(dg)
    dg.update(override=ov, v_bases=float(kw.get("v_bases", np.nan)),
              motion=str(kw.get("motion", "")),
              dwell_cv=float(kw.get("dwell_cv", np.nan)),
              f_sample=float(kw.get("f_sample", np.nan)),
              samples_per_base=float(kw.get("f_sample", np.nan))
              / max(float(kw.get("v_bases", 1.0)), 1e-12))
    pore, _ = build_pore({"pore": kw, "w_phys": ww})
    return pore, dg


def _event60(bases, pore, lv_ch, cfg_dec, lv_dec, seed, sigma_scale=None):
    """One event with the CHANNEL's level table separable from the DECODER's.

    `cell38._one_event` uses one `lv` for both. That is right when the two
    windows agree and wrong when the question is whether a shorter head helps
    the CHANNEL or merely gives the decoder a smaller state space -- which is
    the whole of Q60. Everything else (the simulator, the reference, the
    calibration, the oracle-calibration leakage handle) is `cell38`'s, unchanged.
    """
    from src.reg.s8_partB import soft_calls
    from src.s10.mchannel import (apply_ratio, make_reference, prepare,
                                  simulate_mult)
    rng = np.random.default_rng(int(seed))
    sim = simulate_mult(np.asarray(bases, dtype=np.int8), pore, rng, lv_ch)
    ref, _ = make_reference("none", sim, pore, rng)
    x = apply_ratio(sim, ref, pore)
    r = prepare(sim, x, pore)
    sig_true = float(r["sigma_cal"])
    sig_used = sig_true
    if sigma_scale is not None and abs(float(sigma_scale) - 1.0) > 1e-12:
        r = dict(r)
        sig_used = float(np.clip(sig_true * float(sigma_scale), 0.02, 0.98))
        r["sigma_cal"] = sig_used
    calls, posts = soft_calls(r, cfg_dec, lv_dec, *HMM_Q)
    return (np.asarray(calls, dtype=np.int8),
            np.asarray(posts, dtype=np.float64), sig_true, sig_used)


def _cell60(job):
    """One (arm, coverage, pool, draw, site) cell on the 2D axis.

      job["pore"]        spec for `class_pore_kw60`, plus an optional
                         "override" dict applied after the build (kinetics).
      job["decoder_w"]   decoder window, if it differs from the channel's.
      job["sigma_scale"] multiplier on the decoder's OWN noise belief.
      job["draws"]       several map draws = several PORES sharing the coverage.
    """
    t0 = time.time()
    from src.reg.align import error_profile
    from src.reg.s8_partB import soft_consensus
    from src.s12.coh2 import _mt, map_spec
    from src.s13.part_q34 import regions
    arm = str(job["arm"])
    off_mode, cons_mode = ARM_SPEC[arm]
    c = int(job["c"])
    pool, draw, site = int(job["pool"]), int(job["draw"]), int(job["site"])
    draws = [int(x) for x in (job.get("draws") or [draw])]
    pore, dg = _build60(dict(job.get("pore") or {}))
    w_ch = int(pore.w)
    w_dec = int(job.get("decoder_w") or w_ch)
    sigma_scale = job.get("sigma_scale")
    lvs_ch = [_mt(w_ch, dict(map_spec("s10", int(d), 0.55))) for d in draws]
    if w_dec == w_ch:
        lvs_dec, cfg = lvs_ch, pore.as_channel7()
    else:
        lvs_dec = [_mt(w_dec, dict(map_spec("s10", int(d), 0.55)))
                   for d in draws]
        cfg = replace(pore, w=w_dec).as_channel7()
    region = np.asarray(regions(pool)[site], dtype=np.int8)
    target = region[TARGET]

    orng = np.random.default_rng(int(90_000_000 + 1009 * pool + 31 * draw
                                     + 7 * site + OFF_SALT[off_mode]))
    reads, singles, sig_true, sig_used = [], [], [], []
    for ev in range(c):
        if off_mode == "fixed":
            off = PER_MOL_OFF
        elif off_mode == "span":
            off = int(orng.integers(SPAN_LO, SPAN_HI + 1))
        else:
            off = int(orng.integers(SHOT_LO, SHOT_HI + 1))
        bases = region[off:off + FRAG_LEN]
        k = ev % len(lvs_ch)
        calls, posts, s_t, s_u = _event60(
            bases, pore, lvs_ch[k], cfg, lvs_dec[k],
            _event_seed(pool, draw, site, ev), sigma_scale=sigma_scale)
        reads.append((calls, posts))
        sig_true.append(s_t)
        sig_used.append(s_u)
        singles.append(float(error_profile(bases, calls)["acc"]))

    if cons_mode == "denovo":
        cons = np.asarray(soft_consensus([r[0] for r in reads],
                                         [r[1] for r in reads]), dtype=np.int8)
        cov_mean, cov_frac = float(c), 1.0
    else:
        cons, tcov, _mapped = _ref_consensus(region, reads)
        cov_mean = float(np.mean(tcov))
        cov_frac = float(np.mean(tcov > 0))

    ep = score_vs_target(target, cons)
    sh = target.copy()
    np.random.default_rng(_event_seed(pool, draw, site, 999)).shuffle(sh)
    ctrl = float(score_vs_target(sh, cons)["acc"])
    return {"tag": job.get("tag", ""), "arm": arm, "c": c, "pool": pool,
            "draw": draw, "site": site, "draws": draws, "n_pores": len(draws),
            "acc": float(ep["acc"]), "ctrl": ctrl,
            "sub_rate": float(ep["sub_rate"]),
            "ins_rate": float(ep["ins_rate"]),
            "del_rate": float(ep["del_rate"]),
            "single_read_acc": float(np.mean(singles)),
            "mean_coverage_on_target": cov_mean,
            "frac_target_covered": cov_frac,
            "n_cons": int(cons.shape[0]), "n_target": int(target.shape[0]),
            "pore_class": str(dg.get("pore_class", "")),
            "s_b_channel": float(dg["s_b"]),
            "w_channel": w_ch, "w_decoder": w_dec,
            "window_parity": bool(w_ch == w_dec),
            "L_eff_nm": float(dg.get("L_eff_nm", np.nan)),
            "i_open_pA": float(dg.get("i_open_pA", np.nan)),
            "f_c_Hz": float(dg.get("f_c_Hz", np.nan)),
            "level_headroom": float(dg.get("level_headroom", np.nan)),
            "physical": bool(dg.get("physical", True)),
            "v_bases": float(dg["v_bases"]), "motion": str(dg["motion"]),
            "dwell_cv": float(dg["dwell_cv"]),
            "samples_per_base": float(dg["samples_per_base"]),
            "sigma_scale_applied": float(sigma_scale or 1.0),
            "sigma_cal_channel_truth": float(np.mean(sig_true)),
            "sigma_cal_decoder_used": float(np.mean(sig_used)),
            "secs": time.time() - t0}


def _init60(pool_ids):
    from src.s13.part_q34 import _init34
    _init34(pool_ids)


def run60(jobs, label="", n_workers=None):
    if not jobs:
        return []
    pool_ids = sorted({int(j["pool"]) for j in jobs})
    import pickle
    for f in (_init60, _cell60):
        try:
            pickle.dumps(f)
        except Exception as e:                               # noqa: BLE001
            raise RuntimeError(
                f"run60: {getattr(f, '__qualname__', f)} is not picklable "
                f"({type(e).__name__}: {e}). See `cell38._init38`.") from e
    if n_workers is None:
        w = max(int((jobs[0].get("pore") or {}).get("w") or 4),
                int(jobs[0].get("decoder_w") or 1))
        n_workers = workers_for_w(w)
    n_workers = max(1, int(n_workers))
    t0 = time.time()
    rows = []
    log(f"    [{label}] {len(jobs)} cells / "
        f"{sum(int(j['c']) for j in jobs)} events / {n_workers} workers")
    with Pool(n_workers, initializer=_init60, initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_cell60, jobs, 1)):
            rows.append(r)
            step = max(1, len(jobs) // 4)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                    f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


def jobs60(tag, pore_spec, arm="cross_span_denovo", c=5, pools=range(8),
           draws=range(8), sites=range(4), n_pores=1, n_draws_total=8,
           decoder_w=None, sigma_scale=None):
    """`cell59.jobs59`'s signature plus the two audit handles."""
    out = []
    for p in pools:
        for d in draws:
            ds = [int((int(d) + k) % int(n_draws_total))
                  for k in range(int(n_pores))]
            for s in sites:
                j = dict(tag=tag, arm=arm, c=int(c), pool=int(p), draw=int(d),
                         site=int(s), draws=ds, pore=dict(pore_spec))
                if decoder_w is not None:
                    j["decoder_w"] = int(decoder_w)
                if sigma_scale is not None:
                    j["sigma_scale"] = float(sigma_scale)
                out.append(j)
    return out


# ---------------------------------------------------------------------------
# analytic screens (no simulation): used to bound the joint sweep
# ---------------------------------------------------------------------------
def screen(spec: dict, n_bases: int = 200) -> dict:
    """Everything about a configuration that can be known WITHOUT simulating.

    `total_rel` (in-band noise as a multiple of the level spread) and
    `samples_per_base` are the two quantities that have ordered accuracy in
    every session-13 sweep, and they cost microseconds. Q62 screens the joint
    grid on them and simulates a stratified subset, rather than pretending to
    simulate a four-axis grid it cannot afford.
    """
    from src.s13.part_q18 import noise_split
    s = dict(spec)
    ov = dict(s.pop("override", {}) or {})
    kw, _w, dg = class_pore_kw60(s)
    kw = dict(kw)
    kw.update({k: v for k, v in ov.items() if v is not None})
    spb = float(kw["f_sample"]) / max(float(kw["v_bases"]), 1e-12)
    # THE INVERTED BAND. `MPore.band` is (v_bases/n_bases, f_sample/2): the
    # signal band's lower edge against the Nyquist frequency. At Feng's reported
    # 3e6-5e7 bases/s into a 16 kHz acquisition the lower edge is ABOVE Nyquist,
    # the 1/f integral goes negative and `noise_split` returns NaN through a
    # sqrt of a negative number. That is not a numerical accident: it is the
    # statement that the acquisition cannot see the signal band at all. It is
    # flagged rather than propagated, because a NaN silently ordering as
    # "smallest" in a max() is exactly how a favourable result gets fabricated.
    f_lo, f_hi = float(kw["v_bases"]) / float(n_bases), float(kw["f_sample"]) / 2
    if not (f_lo < f_hi):
        return {"total_rel": float("inf"), "white_rel": float("inf"),
                "pink_rel": float("inf"), "pink_frac_of_variance": float("nan"),
                "snr_model": 0.0, "sigma_level_pA": float("nan"),
                "i_dc_pA": float(kw["i_open"]) * (1.0 - float(kw["blockade"])),
                "samples_per_base": spb, "readable_in_principle": False,
                "band_inverted": True,
                "band_Hz": [f_lo, f_hi],
                "why_unreadable": (
                    f"the signal band starts at {f_lo:.3g} Hz and Nyquist is at "
                    f"{f_hi:.3g} Hz. The acquisition cannot represent the "
                    f"trace, so no noise figure for it is meaningful and none "
                    f"is reported."),
                "w": int(kw["w"]), "s_b": float(kw["spread_frac"]),
                "i_white_pA_rtHz": float(kw["i_white"]),
                "f_c_Hz": float(kw["f_c"]),
                "v_bases": float(kw["v_bases"]),
                "level_headroom": float(1.0
                                        / max(float(kw["spread_frac"]), 1e-12)),
                "physical": bool(1.0 / max(float(kw["spread_frac"]), 1e-12)
                                 >= 3.0),
                "pore_class": str(dg.get("pore_class", ""))}
    ns = noise_split(kw, n_bases)
    return {"total_rel": float(ns["total_rel"]),
            "white_rel": float(ns["white_rel"]),
            "pink_rel": float(ns["pink_rel"]),
            "pink_frac_of_variance": float(ns["pink_frac_of_variance"]),
            "snr_model": float(ns["snr_model"]),
            "sigma_level_pA": float(ns["sigma_level_pA"]),
            "i_dc_pA": float(ns["i_dc_pA"]),
            "samples_per_base": spb,
            "readable_in_principle": bool(spb >= 2.0),
            "band_inverted": False, "band_Hz": [f_lo, f_hi],
            "w": int(kw["w"]), "s_b": float(kw["spread_frac"]),
            "i_white_pA_rtHz": float(kw["i_white"]),
            "f_c_Hz": float(kw["f_c"]),
            "v_bases": float(kw["v_bases"]),
            "level_headroom": float(1.0 / max(float(kw["spread_frac"]), 1e-12)),
            "physical": bool(1.0 / max(float(kw["spread_frac"]), 1e-12) >= 3.0),
            "pore_class": str(dg.get("pore_class", ""))}


def level_stats(w: int, draw: int = 0, rho: float = 0.55,
                sigma_lv: float = None) -> dict:
    """k-mer level-table geometry at one window width.

    At w = 1 the table has FOUR entries and there is no k-mer degeneracy at all;
    at w = 7 it has 16384 in the same standardised span, so the nearest-neighbour
    gap falls by orders of magnitude. That is the quantity Q60C is about, and it
    is computed here from the model's own table rather than argued.
    """
    from src.s12.coh2 import map_properties, map_spec, map_table
    lv = map_table(int(w), dict(map_spec("s10", int(draw), float(rho))))
    sig = float(sigma_lv if sigma_lv is not None else 1.0)
    p = dict(map_properties(lv, sig))
    p.update(w=int(w), n_kmers=int(lv.size), draw=int(draw), rho=float(rho))
    return p


# ---------------------------------------------------------------------------
def viscosity_brake(viscosity_cP: float, conductivity_mS_cm: float,
                    fraction_in_viscous_phase: float = 1.0) -> dict:
    """The ionic-liquid brake, priced on BOTH sides.

    slowdown  ~ (eta_IL / eta_water) weighted by the fraction of the molecule's
                path that is actually in the viscous phase. Stokes drag:
                electrophoretic mobility is inversely proportional to viscosity.
    signal    ~ the conductivity ratio. The open-pore current scales with the
                conductivity of the medium in the pore, and the amplifier's
                white floor does NOT move with it -- so a brake bought this way
                is paid for in SNR.

    Both are ASSUMED, order-of-magnitude, and the whole point of returning them
    together is that no item can quote the slowdown without the signal cost.
    """
    eta_w = float(IONIC_LIQUIDS["water_cP"])
    ratio = float(viscosity_cP) / eta_w
    f = float(np.clip(fraction_in_viscous_phase, 0.0, 1.0))
    # harmonic mixing: the transit time is the sum of the time spent in each
    # phase, so the effective slowdown is 1 / (f/ratio_inv + (1-f)) -- i.e. a
    # molecule half in water is at most 2x slowed however viscous the other half.
    slow = 1.0 / max((1.0 - f) + f / ratio, 1e-12)
    cond = float(conductivity_mS_cm) / float(
        IONIC_LIQUIDS["reference_electrolyte_mS_cm"])
    # the SAME series form on the signal side, and it has to be the same or the
    # accounting is dishonest: if only a fraction f of the path is ionic liquid
    # then only that fraction of the RESISTANCE is the liquid's, so the
    # conductance ratio is 1 / ((1-f) + f/cond). A model that took the full
    # slowdown penalty at partial f but the full conductivity penalty as well
    # would be pessimistic on both axes at once and would not describe any real
    # cell.
    cond_eff = 1.0 / max((1.0 - f) + f / max(cond, 1e-12), 1e-12)
    return {"viscosity_cP": float(viscosity_cP),
            "viscosity_ratio_vs_water": ratio,
            "fraction_in_viscous_phase": f,
            "slowdown_factor": float(slow),
            "conductivity_mS_cm": float(conductivity_mS_cm),
            "conductivity_ratio_vs_4M_KCl": cond,
            "conductivity_ratio_effective": float(cond_eff),
            "i_open_scale": float(cond_eff),
            "mark": IONIC_LIQUIDS["mark"],
            "the_trade": "a slowdown of {:.0f}x costs a signal factor of "
                         "{:.4f}x, and the amplifier floor does not fall with "
                         "it.".format(slow, cond_eff)}


if __name__ == "__main__":
    print(assert_two_d_matches_anchor())
    print(screen(dict(pore_class="two_d", s_b=0.05, w=1)))
    print(level_stats(1)["n_kmers"], level_stats(7)["n_kmers"])
