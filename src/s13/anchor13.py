"""THE MEASURED BLOCKADE ANCHOR, and the pore builders that carry it.

EXTERNAL EVIDENCE -- Lee, Ahn, Kim, Jeon, Lee, Kim, Yoon, Kim, Ha, Kim,
"A Low-Noise Solid-State Nanopore Platform Based on a Highly Insulating
Substrate", Scientific Reports 4:7448 (2014).

  MEASURED blockade fraction dI_B / I_0 for 40 nt ssDNA through ~2.5 nm pores

        20 nm SiN membrane     29.5 +- 5.7 %
        10 nm SiN membrane     25.4 +- 4.5 %
         5 nm SiN membrane     25.3 +- 3.3 %

  Near-independent of membrane thickness. A 1.5 nm pore in 5 nm SiN, with an
  effective thickness of 2.4 nm estimated from the ionic current, DISCRIMINATED
  poly-A40 from poly-T40. Quartz substrate held ionic-current RMS below 10 pA.

WHAT THIS RETIRES. The tree carried TWO undecided blockade conventions and
0.06 of accuracy rode on the choice between them (session-12 W5/W5b):

    src/s11/part1.blk_of        clip((2.2/d)**2 * 0.5, 0.02, 0.95) -> 0.95
    src/s12/coherent            clip(min(1,(2.2/d)**2) * 0.5, ...) -> 0.50

Both are ASSUMED, and BOTH ARE WRONG against the measurement. 0.95 is 3.8x the
measured value; 0.50 is 2.0x it. Every accuracy number in sessions 6 to 12 used
one of them, so every accuracy number in sessions 6 to 12 is quoted at a
blockade the literature does not support. They are retired here: `RETIRED`
records them, `assert_not_retired` refuses to build a session-13 pore at either.

WHY THE MEASUREMENT BEATS THE HEURISTIC. Both conventions extrapolate an
area-ratio heuristic into a regime where it is undefined -- at d = 1.5 nm the
dsDNA cross-section (2.2 nm) does not fit the pore at all, so the ratio exceeds
1 and the two forms are two different guesses about what happens next. The
measurement is of ssDNA (which is what threads a 1.5 nm pore) through a
comparable pore, so it replaces the guess rather than constraining it.

WHAT IS STILL NOT MEASURED. The blockade is now anchored; the LEVEL SPREAD
about that blocked level (s_b, and its assumed x3 small-pore boost) is not.
That is the remaining first-order unmeasured quantity and it is what the $335
histogram still has to settle -- see Q21.
"""
from __future__ import annotations

import numpy as np

# --- the anchor -------------------------------------------------------------
BLOCKADE_MEAN = 0.25          # MEASURED (Lee 2014, 10 nm and 5 nm rows)
BLOCKADE_SD = 0.045           # MEASURED (the reported spread, 3.3-5.7 %)
BLOCKADE_SWEEP = [0.15, 0.20, 0.25, 0.30, 0.35, 0.40]
BLOCKADE_CITATION = ("Lee et al., Sci Rep 4:7448 (2014), Table/Fig blockade "
                     "fractions for 40 nt ssDNA through ~2.5 nm pores")

# the published rig, for Q19
RIG = dict(d_nm=1.5, membrane_nm=5.0, L_eff_nm=2.4, v_bias_V=0.20,
           rms_noise_pA_max=10.0, n_nt=40, blockade=BLOCKADE_MEAN)

# MEASURED effective/physical sensing-length ratio, from the same paper:
# 2.4 nm effective estimated from the ionic current through a 5 nm membrane.
L_EFF_RATIO = 2.4 / 5.0       # 0.48

RETIRED = {
    0.95: ("session-10/11 `blk_of`: clip((2.2/d)^2 * 0.5, 0.02, 0.95). "
           "3.8x the measured 0.25. RETIRED 2026-07-29."),
    0.50: ("session-12 `coherent_pore`: clip(min(1,(2.2/d)^2) * 0.5, ...). "
           "2.0x the measured 0.25. RETIRED 2026-07-29."),
}


def assert_not_retired(blockade: float) -> None:
    """Refuse to build a session-13 headline pore at a retired convention.

    The sweep still visits values NEAR them -- 0.40 is the top of the measured
    envelope -- so the test is on the exact retired constants, which is what a
    copy-paste from session 12 would carry through.
    """
    for b, why in RETIRED.items():
        if abs(float(blockade) - b) < 1e-9:
            raise RuntimeError(
                f"blockade {b} is a RETIRED convention: {why} Use "
                f"anchor13.BLOCKADE_MEAN ({BLOCKADE_MEAN}) or an explicit "
                f"point on BLOCKADE_SWEEP.")


def blockade_draws(n: int, seed: int = 20140_7448) -> np.ndarray:
    """n draws from the MEASURED blockade distribution, truncated to the range
    the paper actually reports (mean +- ~2 sd, and physically in (0, 1))."""
    rng = np.random.default_rng(seed)
    x = rng.normal(BLOCKADE_MEAN, BLOCKADE_SD, int(n))
    return np.clip(x, 0.10, 0.45)


# --- pore builders ----------------------------------------------------------
def anchored_pore(d, L_eff, C, boost, w=None, salt="KCl",
                  blockade: float = BLOCKADE_MEAN, mult_frac: float = 1.0,
                  check_retired: bool = True):
    """`coh2.pore_for` with the blockade REPLACED by the measured value.

    Everything else -- conductance, carrier count, 1/f corner, thermal floor,
    the low-salt blockade collapse, the level spread -- is re-derived from
    (d, L_eff, C, boost) by the same code session 12 used, so this is exactly
    session 12's pore with one field corrected. Returns (kw, w, diag).
    """
    from src.s12.coh2 import pore_for
    if check_retired:
        assert_not_retired(blockade)
    kw, ww, dg = pore_for(d, L_eff, C, boost, w=w, salt=salt)
    kw["blockade"] = float(blockade)
    kw["mult_frac"] = float(mult_frac)
    dg = dict(dg)
    dg.update(blockade=float(blockade), blockade_mark="MEASURED",
              blockade_source=BLOCKADE_CITATION,
              blockade_prior_convention_retired=list(RETIRED.values()),
              I_blocked_pA=float(dg.get("I_open_pA", 0.0) * (1.0 - blockade)),
              mult_frac=float(mult_frac))
    return kw, ww, dg


def rig_pore(C=4.0, boost=3.0, w=None, blockade: float = BLOCKADE_MEAN,
             d=None, L_eff=None):
    """The PUBLISHED rig: 1.5 nm pore, 5 nm SiN, 2.4 nm effective, 200 mV.

    `partC.V_BIAS` is already 0.2 V and `partC.build_point`'s white-noise
    amplitude of 0.060 pA/rtHz over a 8 kHz band is 5.4 pA RMS, i.e. already
    inside the paper's sub-10 pA figure -- both are asserted by Q19a rather
    than assumed here.
    """
    d = RIG["d_nm"] if d is None else d
    L_eff = RIG["L_eff_nm"] if L_eff is None else L_eff
    return anchored_pore(d, L_eff, C, boost, w=w, blockade=blockade)


def anchor_record() -> dict:
    """The whole anchor as a serialisable block, for the report."""
    return {
        "blockade_mean": BLOCKADE_MEAN, "blockade_sd": BLOCKADE_SD,
        "blockade_sweep": list(BLOCKADE_SWEEP),
        "mark": "MEASURED", "citation": BLOCKADE_CITATION,
        "reported_rows": {"20 nm SiN": [0.295, 0.057],
                          "10 nm SiN": [0.254, 0.045],
                          "5 nm SiN": [0.253, 0.033]},
        "thickness_independence": "the three rows overlap within 1 sd, so the "
                                  "blockade fraction is near-independent of "
                                  "membrane thickness over 5-20 nm",
        "retired": {str(k): v for k, v in RETIRED.items()},
        "ratio_retired_to_measured": {"0.95": 0.95 / BLOCKADE_MEAN,
                                      "0.50": 0.50 / BLOCKADE_MEAN},
        "L_eff_ratio_measured": L_EFF_RATIO,
        "L_eff_ratio_source": "2.4 nm effective from 5 nm physical SiN, "
                              "estimated from the ionic current (Lee 2014)",
        "rig": dict(RIG),
    }
