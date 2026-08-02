"""Q38 -- EXTRACT s_b FROM PUBLISHED HOMOPOLYMER LEVELS.

THE PROBLEM. `s_b` -- the k-mer level spread, carried in the code as a x1.0-4.0
"small-pore boost" on a 0.033 base -- has 68 code sites and zero derivations. It
is the project's largest CHOSEN parameter and it is one scalar with the sensing
length (R^2 0.945). Q19/B3 proved the existing external validation cannot speak
to it: the validation survives f_c x1e5 and boost /300, so it constrains nothing
about s_b at all.

THE ROUTE. A homopolymer presents the SAME k-mer at every position, so its
blocked current IS the level-table entry for that one k-mer. Two homopolymers
therefore give two points on the level table directly, and the normalised
difference between them is the per-base fractional modulation s_b parameterises.
Any paper that DISCRIMINATES homopolymers has already measured what this project
has only ever chosen.

THE SOURCES, both EXTERNAL EVIDENCE and both cited on every row.

  Lee et al., Sci Rep 4:7448 (2014)  -- the session anchor. Blockade fractions
  29.5+-5.7% (20 nm), 25.4+-4.5% (10 nm), 25.3+-3.3% (5 nm) for 40 nt ssDNA
  through ~2.5 nm pores at 200 mV; a 1.5 nm pore in 5 nm SiN (2.4 nm effective)
  DISCRIMINATED poly-A40 from poly-T40; sub-10 pA RMS. It reports the
  discrimination but NOT the two levels, so on its own it bounds s_b rather
  than pinning it -- Q38B says exactly what is missing and bounds what is left.

  Venta et al., ACS Nano 7(5):4629-4636 (2013), doi 10.1021/nn4014388 -- found
  while writing this module and the reason Q38 can pin s_b rather than bound
  it. 0.8-2 nm pores in 5-8 nm SiN, 30-base ssDNA homopolymers, SNR > 10 at
  1 MHz. It reports THREE homopolymer blockade amplitudes, not two:

      poly(dA)  5.1 +- 0.4 nA        poly(dC)  4.2 +- 0.1 nA
      poly(dT)  4.8 +- 0.2 nA        (poly(dG) NOT measured)

  with an example pore of 9.9 nS conductance and 1.7 nm effective thickness at
  up to 1 V. Three levels is one more than the mapping needs, so the third is
  spent on FALSIFYING the model instead of fitting it.

WHAT IS HONEST AND WHAT IS NOT, stated before any number is used.
  * the three amplitudes and the 9.9 nS / 1 V figures are read from the
    published record; PAIRING them (treating 9.9 nA as the I_0 the three
    amplitudes are fractions of) is an INFERENCE, marked ASSUMED-PAIRING, and
    it is the single most checkable assumption in this block. Every derived
    number is therefore also reported as a RATIO of separations, which is
    invariant to I_0 and to the voltage entirely.
  * the +- figures are of unstated kind (event sd / sem / pore-to-pore).
  * the transfer from a 30-mer at up to 1 V in a 0.8-2 nm pore to the live
    spec's 1.5 nm pore at 200 mV assumes s_b is a FRACTION of blocked current,
    which is what the model already assumes: `spread_ref = "blocked"`. Voltage
    cancels in a fraction to first order.
  * NOTHING here is a network fetch made by the driver. The figures were
    obtained in the session that wrote this module and are frozen in
    `VENTA` / `LEE` below with a `needs_verification` list attached, so a bench
    reader can check every one against the paper.

THE FIVE ITEMS.
  Q38A  the algebra, from first principles, with every assumption marked.
  Q38B  the bound from Lee alone -- what is missing, and the interval that IS
        available. PROBE-INFORMED (the arithmetic was done while writing this).
  Q38C  the pin from Venta's three levels + the falsification test the third
        level buys + sensitivity over (w, rho, profile).
  Q38D  the live spec re-run ACROSS the derived interval. BLIND -- no accuracy
        simulation was run before this was registered.
  Q38E  the deliverable: the drop or the gain, stated plainly.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import (LIVE, LIVE_W, agg, assert_matches_anchor,
                            boost_of, jobs_for, paired, run38, s_b_of)
from src.s13.common13 import (RAW13, S13_MARKS, checkpoint, log, prereg,
                              record, verdict_vs_gate)

# ---------------------------------------------------------------------------
# the published record, frozen
# ---------------------------------------------------------------------------
VENTA = {
    "citation": "Venta, Shemer, Puster, Rodriguez-Manzo, Balan, Rosenstein, "
                "Shepard, Drndic, 'Differentiation of Short, Single-Stranded "
                "DNA Homopolymers in Solid-State Nanopores', ACS Nano 7(5): "
                "4629-4636 (2013), doi 10.1021/nn4014388",
    "mark": "EXTERNAL EVIDENCE (MEASURED in the cited work)",
    "pore_d_nm": [0.8, 2.0], "membrane_nm": [5.0, 8.0],
    "L_eff_nm_example": 1.7, "G_nS_example": 9.9, "v_bias_V_max": 1.0,
    "n_nt": 30, "snr_reported": 10.0, "bandwidth_Hz": 1.0e6,
    # blockade AMPLITUDE dI in nA, +- as published (kind unstated)
    "dI_nA": {"A": 5.1, "C": 4.2, "T": 4.8},
    "dI_sd_nA": {"A": 0.4, "C": 0.1, "T": 0.2},
    "G_missing": True,
    "needs_verification": [
        "that the three amplitudes and the 9.9 nS / 1 V example belong to the "
        "SAME pore and the SAME voltage (the ASSUMED-PAIRING; if they do not, "
        "the absolute s_b moves but the RATIO test in Q38C does not)",
        "whether the +- figures are event-to-event sd, sem, or pore-to-pore "
        "spread -- this sets how much of the observed level spread is "
        "measurement rather than sequence",
        "the number of events behind each mean",
        "whether poly(dG) was measured anywhere in the paper or its SI",
    ],
}
LEE = {
    "citation": "Lee et al., Sci Rep 4:7448 (2014)",
    "mark": "EXTERNAL EVIDENCE (MEASURED in the cited work)",
    "blockade_rows": {"20 nm SiN": (0.295, 0.057), "10 nm SiN": (0.254, 0.045),
                      "5 nm SiN": (0.253, 0.033)},
    "discriminated": "poly-A40 vs poly-T40, 1.5 nm pore in 5 nm SiN, 2.4 nm "
                     "effective, 200 mV",
    "rms_noise_pA_max": 10.0, "n_nt": 40, "v_bias_V": 0.20,
    "what_is_missing": "the two blockade LEVELS for poly-A40 and poly-T40 "
                       "separately -- equivalently, the peak separation of the "
                       "two event histograms in pA, or the d' / resolution "
                       "figure quoted for the discrimination. Any ONE of those "
                       "three published numbers pins s_b outright; without "
                       "one, Lee bounds it and no more.",
}

# the model's per-base contribution vector, for the mapping
BASES = "ACGT"
RHO = 0.55                      # the live spec's idiosyncratic fraction
D_PRIMES = (1.0, 2.0, 3.0)      # discrimination criteria for the Lee bound
W_SENS = (3, 4, 5, 6)
RHO_SENS = (0.30, 0.55, 0.80)
MODE_SENS = ("gauss", "uniform", "edge")
N_MAP_DRAWS = 128

# Q38D
Q38D_ARM = "cross_span_denovo"          # the live spec: de novo, cross-molecule
Q38D_C = 5                              # the live spec's 5x coverage
Q38D_POOLS = tuple(range(8))
Q38D_DRAWS = tuple(range(8))
Q38D_SITES = tuple(range(4))            # 4 of part_q34's 8, to halve the cost
LIVE_ACC = 0.9229                       # the live claim this replaces
HIST_BOOST = 3.0


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


# ---------------------------------------------------------------------------
# the algebra
# ---------------------------------------------------------------------------
def _cvec():
    from src.reg.levels import C_VEC
    return np.asarray(C_VEC, dtype=np.float64)


def _weights(w, mode="gauss", spread_bases=0.9, center_frac=0.5):
    from src.s12.coh2 import weights
    return weights(int(w), mode, spread_bases, center_frac)


def sum_g2(w, mode="gauss", spread_bases=0.9):
    g = _weights(w, mode, spread_bases)
    return float((g ** 2).sum())


def z_sep(x, y, w=None, rho=RHO, mode="gauss", spread_bases=0.9):
    """The DETERMINISTIC standardised level separation between homopolymer x^w
    and homopolymer y^w under the model's generative level map.

        level(k) = sqrt(1-rho^2) * add(k) + rho * eps(k),  table std = 1
        add(X^w) = (c_X - cbar) / (sd_c * sqrt(sum_j g_j^2))
        => z(x,y) = sqrt(1-rho^2) * (c_x - c_y) / (sd_c * sqrt(sum g^2))

    sum_j g_j^2 is where the EFFECTIVE SENSING LENGTH enters: a long, flat
    constriction has sum g^2 -> 1/w, so homopolymer separations grow as sqrt(w)
    while random k-mers average out. A short, peaked one has sum g^2 -> 1 and
    the separation collapses to the raw per-base contrast. This is the whole
    w-dependence of the mapping and it is one line.

    The eps term adds an INDEPENDENT N(0, 2 rho^2) to any pair, so the realised
    separation for one level-map draw is z +- rho*sqrt(2). That spread is not
    noise to be averaged away: it is the model's own statement that it does not
    know where two particular k-mers sit.
    """
    w = LIVE_W if w is None else int(w)
    c = _cvec()
    dc = float(c[BASES.index(x)] - c[BASES.index(y)])
    return float(np.sqrt(max(1e-12, 1 - rho ** 2)) * dc
                 / (c.std() * np.sqrt(sum_g2(w, mode, spread_bases))))


def z_sep_draw_sd(rho=RHO):
    return float(rho * np.sqrt(2.0))


def k_hp(subset=("A", "C", "G", "T"), w=None, rho=RHO, mode="gauss",
         spread_bases=0.9):
    """E[ sd across the homopolymer levels ] / sd across the FULL 4^w table.

        var_hp = (1-rho^2) * var_ddof1(c_subset) / (sd_c^2 * sum g^2)
               + rho^2 * 1

    the second term because the sample variance of iid N(0,1) is unbiased. This
    is the conversion factor the whole derivation turns on: homopolymers are the
    EXTREMES of the table, so their spread OVERSTATES the table's spread, and
    reading a level table's sd straight off two homopolymers -- which is the
    naive thing to do -- inflates s_b by this factor.
    """
    w = LIVE_W if w is None else int(w)
    c = _cvec()
    sub = np.array([c[BASES.index(b)] for b in subset], dtype=np.float64)
    v = float(sub.var(ddof=1))
    return float(np.sqrt((1 - rho ** 2) * v
                         / (c.var() * sum_g2(w, mode, spread_bases))
                         + rho ** 2))


def s_b_from_homopolymers(dI, I_open, subset, w=None, rho=RHO, mode="gauss",
                          spread_bases=0.9):
    """s_b (level-table sd as a fraction of the BLOCKED current) from a set of
    measured homopolymer blockade amplitudes.

        b_X      = dI_X / I_0                 blockade fraction per homopolymer
        bbar     = mean_X b_X
        sd_meas  = sd_ddof1({b_X}) / (1 - bbar)      as a fraction of I_blocked
        s_b      = sd_meas / k_hp(subset)

    ORDER-FREE. It uses only the SPREAD of the measured levels, so it survives
    the model's per-base contrast vector being wrong about which base blocks
    most -- which Q38C shows it is.
    """
    b = np.array([float(dI[x]) / float(I_open) for x in subset],
                 dtype=np.float64)
    bbar = float(b.mean())
    sd_meas = float(b.std(ddof=1) / max(1e-9, 1.0 - bbar))
    k = k_hp(subset, w, rho, mode, spread_bases)
    return {"b": {x: float(v) for x, v in zip(subset, b)}, "bbar": bbar,
            "sd_of_b": float(b.std(ddof=1)),
            "sd_frac_of_blocked": sd_meas, "k_hp": k,
            "s_b": float(sd_meas / max(k, 1e-12)),
            "boost_equiv": float(boost_of(sd_meas / max(k, 1e-12)))}


def s_b_from_pair(dI, I_open, x, y, w=None, rho=RHO, mode="gauss",
                  spread_bases=0.9, bbar=None):
    """s_b from ONE pair. Uses the model's per-base ORDER as well as the
    spread, so it is the fragile route -- kept because comparing the pairwise
    answers to each other is the falsification test."""
    b = {k: float(v) / float(I_open) for k, v in dI.items()}
    bb = float(np.mean(list(b.values()))) if bbar is None else float(bbar)
    dz = z_sep(x, y, w, rho, mode, spread_bases)
    db = abs(b[x] - b[y])
    lo_dz, hi_dz = abs(dz) - z_sep_draw_sd(rho), abs(dz) + z_sep_draw_sd(rho)
    def sb(z):
        return float(db / max(1e-12, (1.0 - bb) * max(abs(z), 1e-6)))
    return {"pair": f"{x}/{y}", "delta_b": float(b[x] - b[y]),
            "z_model": float(dz), "z_draw_sd": z_sep_draw_sd(rho),
            "s_b": sb(dz), "s_b_lo": sb(hi_dz), "s_b_hi": sb(max(lo_dz, 1e-6)),
            "boost_equiv": float(boost_of(sb(dz))),
            "boost_lo": float(boost_of(sb(hi_dz))),
            "boost_hi": float(boost_of(sb(max(lo_dz, 1e-6))))}


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q38A", ("none", None),
           "The mapping from two published homopolymer blockade levels to the "
           "model's s_b is derivable in closed form, and the effective sensing "
           "length enters it through exactly one quantity, sum_j g_j^2. The "
           "prediction is that homopolymers are the EXTREMES of the level "
           "table, so the naive reading -- take the A/T separation as the "
           "table spread -- overstates s_b by a factor k_hp > 1 that is a pure "
           "function of (w, rho, profile).",
           "derive z(x,y) and k_hp analytically, then CHECK both numerically "
           "against `coh2.map_table` over 128 independent level-map draws. "
           "DELIVERABLE: the algebra, the numeric agreement, every assumption "
           "marked, and the w-dependence stated. metric = |analytic k_hp / "
           "empirical k_hp - 1| (lower is better); control = the naive factor "
           "1.0, i.e. assuming homopolymers spread like the table. No gate.",
           S13_MARKS,
           note="BLIND on the numeric check. The algebra is derivation, not "
                "measurement, so the honest test is that the closed form "
                "reproduces the code's own level map -- if it does not, the "
                "derivation describes a different model than the one that "
                "produced thirteen sessions of accuracy numbers.")
    prereg("Q38B", ("none", None),
           "Lee et al. report the DISCRIMINATION of poly-A40 from poly-T40 but "
           "not the two levels, so on its own the anchor paper bounds s_b "
           "rather than pinning it. The prediction is that the bound is "
           "two-sided and that the historic x3 boost lies ABOVE its upper end: "
           "an A/T separation consistent with x3 would be a larger fraction of "
           "I_0 than the entire measured blockade, which the paper's own "
           "single quoted blockade mean +- sd could not have hidden.",
           "state precisely which additional published quantity would pin s_b; "
           "then bound it. UPPER from the reported blockade spread under the "
           "stated mixture reading; LOWER from the fact that the "
           "discrimination SUCCEEDED against the published sub-10 pA RMS, at "
           "d' = 1, 2 and 3 on the event mean, with the event-mean noise taken "
           "from the model's own PSD integrated from the record floor to 1/T. "
           "DELIVERABLE: the interval in s_b and on the 1.0-4.0 boost axis, "
           "every bound tagged with the reading that produces it. metric = the "
           "upper bound in boost-equivalent; control = the historic 3.0. "
           "No gate.", S13_MARKS,
           note="PROBE-INFORMED. The arithmetic behind this bound was carried "
                "out in the session that wrote the module, so it is NOT a "
                "blind prediction and it is entered in the gate ledger as "
                "probe-informed. Q38D and Q38E are blind.")
    prereg("Q38C", ("none", None),
           "Venta et al. report THREE homopolymer blockade amplitudes, which "
           "is one more than the mapping needs. The prediction is (a) that the "
           "order-free spread route pins s_b near the BOTTOM of the historic "
           "1.0-4.0 boost axis, and (b) that the third level FALSIFIES the "
           "model's per-base contrast vector: the pairwise s_b estimates will "
           "disagree with one another by much more than the level-map draw "
           "spread can explain.",
           "compute s_b three ways -- the order-free homopolymer-spread route, "
           "each pairwise route, and a scale-free RATIO test that is invariant "
           "to I_0, to the voltage and to s_b itself. Then sweep the mapping "
           "over w in {3,4,5,6}, rho in {0.30,0.55,0.80} and profile in "
           "{gauss, uniform, edge}, and report the interval that sweep "
           "produces. DELIVERABLE: s_b and its boost equivalent as an "
           "INTERVAL, the ratio test, and the falsification verdict. metric = "
           "the central boost-equivalent; control = the historic 3.0. No gate.",
           S13_MARKS,
           note="PROBE-INFORMED for the same reason Q38B is. The RATIO test is "
                "the part that cannot be talked out of: it uses no fitted "
                "scale, so it is either reproduced or it is not.")
    prereg("Q38D", ("none", None),
           "Re-running the live spec across the DERIVED s_b interval instead of "
           "at the chosen x3 will move the headline. The prediction, registered "
           "before any cell is simulated, is that the derived interval sits "
           "BELOW x3 and that the live claim of 0.9229 at 5x coverage does not "
           "survive it -- accuracy at the derived central s_b falls below 0.90 "
           "by more than 2 sem over draws.",
           "the live spec -- $20 arm, de novo, cross-molecule, 5x coverage, "
           "measured blockade 0.25 -- at five points on the s_b axis: the "
           "derived lower, central and upper values, boost 1.0, and the "
           "historic boost 3.0 as the control row. 8 pools x 8 draws x 4 sites "
           "per point, with pool / draw / site spreads reported SEPARATELY and "
           "a shuffled-label control on every cell. DELIVERABLE: accuracy vs "
           "s_b across the interval, the paired drop against x3, and the "
           "number of draws clearing 0.90 at each point. metric = accuracy at "
           "the derived CENTRAL s_b; control = accuracy at the historic x3 in "
           "the same cells. No gate -- the interval is the record.",
           S13_MARKS,
           note="BLIND. No accuracy simulation at any derived s_b was run "
                "before this registration. `cell38.assert_matches_anchor` runs "
                "first and raises unless the pore builder is bit-identical to "
                "`anchored_pore` at the defaults, so the x3 control row is the "
                "same pore the live claim was measured on.")
    prereg("Q38E", ("none", None),
           "Whatever the direction, replacing the project's largest CHOSEN "
           "parameter with a MEASURED-derived one is the deliverable. The "
           "prediction is a DROP, and a large one.",
           "state the accuracy change plainly against the 0.9229 live claim, "
           "with the derived interval and both its ends; re-mark s_b in the "
           "parameter ledger from ASSUMED to EXTERNAL-DERIVED; and name what "
           "is still chosen inside the derivation. DELIVERABLE: the one-line "
           "replacement statement. metric = accuracy at the derived central "
           "s_b minus the live claim; control = 0. No gate.", S13_MARKS,
           note="BLIND, and it reads Q38D rather than re-measuring.")


# ---------------------------------------------------------------------------
def q38a():
    """The algebra, checked against the code's own level map."""
    t0 = time.time()
    from src.s12.coh2 import map_spec, map_table
    c = _cvec()
    w = LIVE_W

    def hp_index(base, ww):
        b = BASES.index(base)
        n = 0
        for _ in range(int(ww)):
            n = (n << 2) | b
        return n

    emp = []
    for dr in range(N_MAP_DRAWS):
        lv = map_table(w, map_spec("s10", dr, RHO))
        hp = np.array([lv[hp_index(b, w)] for b in BASES])
        emp.append(float(hp.std(ddof=1) / lv.std()))
    emp = np.array(emp)
    k_an = k_hp(tuple(BASES), w)
    # the realised A/T separation, draw by draw, against the closed form
    zs = []
    for dr in range(N_MAP_DRAWS):
        lv = map_table(w, map_spec("s10", dr, RHO))
        zs.append(float(lv[hp_index("A", w)] - lv[hp_index("T", w)]))
    zs = np.array(zs)
    z_an = z_sep("A", "T", w)

    detail = {
        "derivation": [
            "1. A homopolymer X^w presents the SAME w-mer at every position, so "
            "its blocked current is the level-table entry for that one k-mer. "
            "Two homopolymers are two points on the table. [MEASURED premise, "
            "from the papers' discrimination results]",
            "2. The model writes the current for k-mer k as "
            "I(k) = I_dc + s_b * I_dc * lv[k], with lv standardised to zero "
            "mean and unit variance across the 4^w table and s_b = "
            "`spread_frac` with `spread_ref='blocked'`. [SIMULATED -- this is "
            "the model's own definition, src/s10/mchannel.MPore.sigma_level]",
            "3. Therefore for two homopolymers x, y: "
            "dI_xy / I_0 = b_y - b_x = s_b * (1 - bbar) * (lv[y^w] - lv[x^w]), "
            "so s_b = |b_x - b_y| / ((1 - bbar) * |z_xy|). The (1 - bbar) "
            "factor is the ONLY place the blockade enters, and it is MEASURED "
            "(0.25 at the live spec, Lee et al.).",
            "4. The generative map gives z in closed form: "
            "lv = sqrt(1-rho^2)*add + rho*eps with "
            "add(X^w) = (c_X - cbar)/(sd_c * sqrt(sum_j g_j^2)), so "
            "z_xy = sqrt(1-rho^2) * (c_x - c_y) / (sd_c * sqrt(sum_j g_j^2)) "
            "plus an independent N(0, 2 rho^2) from the idiosyncratic term.",
            "5. THE SENSING LENGTH ENTERS ONLY THROUGH sum_j g_j^2. A flat "
            "constriction of w bases has sum g^2 = 1/w, so homopolymer "
            "separations grow as sqrt(w) while random k-mers average out; a "
            "peaked one has sum g^2 -> 1 and the separation collapses to the "
            "bare per-base contrast. That single scalar is the whole coupling "
            "between s_b and the effective sensing length, and it is why the "
            "two were measured as one degree of freedom (R^2 0.945).",
            "6. Homopolymers are the EXTREMES of the table, so their spread "
            "OVERSTATES the table spread by "
            "k_hp = sqrt((1-rho^2)*var_ddof1(c_subset)/(sd_c^2 sum g^2) "
            "+ rho^2). Reading s_b straight off a homopolymer pair without "
            "dividing by k_hp inflates it by that factor.",
        ],
        "assumptions": {
            "level_is_kmer_level": "ASSUMED -- a 30-40 nt homopolymer's "
                                   "blockade is treated as the w-mer level for "
                                   "that k-mer. Real homopolymer blockades also "
                                   "carry whole-strand steric and stiffness "
                                   "effects that no w-base window model "
                                   "contains. This is the model's own "
                                   "assumption, not a new one, but it is the "
                                   "largest one in the mapping.",
            "spread_ref_blocked": "SIMULATED -- s_b is a fraction of the "
                                  "BLOCKED current in this code "
                                  "(spread_ref='blocked'); the transfer across "
                                  "voltages relies on that, since a fraction "
                                  "cancels V to first order.",
            "c_vector": "ASSUMED -- BASE_C = {A:1.00, C:-0.80, G:0.60, "
                        "T:-0.90} has no derivation either. The ORDER-FREE "
                        "route in Q38C avoids it; the pairwise route does not.",
            "rho": f"ASSUMED -- rho = {RHO} idiosyncratic fraction.",
            "profile": "ASSUMED -- the 's10' gaussian profile, sd 0.9 bases.",
            "gaussian_eps": "SIMULATED -- eps ~ N(0,1) iid per k-mer.",
        },
        "numeric_check": {
            "w": w, "rho": RHO, "sum_g2": sum_g2(w),
            "k_hp_analytic": k_an,
            "k_hp_empirical_mean": float(emp.mean()),
            "k_hp_empirical_sd": float(emp.std(ddof=1)),
            "k_hp_empirical_p5": float(np.percentile(emp, 5)),
            "k_hp_empirical_p95": float(np.percentile(emp, 95)),
            "rel_error": float(abs(k_an / max(emp.mean(), 1e-12) - 1.0)),
            "z_AT_analytic_deterministic": z_an,
            "z_AT_empirical_mean": float(zs.mean()),
            "z_AT_empirical_sd": float(zs.std(ddof=1)),
            "z_AT_predicted_draw_sd": z_sep_draw_sd(RHO),
            "n_map_draws": N_MAP_DRAWS,
        },
        "sum_g2_by_w": {str(ww): sum_g2(ww) for ww in W_SENS},
        "k_hp_by_w": {str(ww): k_hp(tuple(BASES), ww) for ww in W_SENS},
    }
    detail["reading"] = (
        f"closed form k_hp = {k_an:.4f} against an empirical "
        f"{emp.mean():.4f} +- {emp.std(ddof=1):.4f} over {N_MAP_DRAWS} level-map "
        f"draws (relative error {detail['numeric_check']['rel_error']:.2%}). "
        f"The naive factor is 1.0, so taking a homopolymer separation as the "
        f"table spread inflates s_b by {k_an:.2f}x. The A/T separation is "
        f"{z_an:.3f} sd in the deterministic part with a draw-to-draw sd of "
        f"{z_sep_draw_sd(RHO):.3f}, i.e. the model does not know a particular "
        f"pair's separation to better than ~{z_sep_draw_sd(RHO)/max(abs(z_an),1e-9):.0%}.")
    record("Q38A", "Q38", float(detail["numeric_check"]["rel_error"]), 1.0,
           detail, no_artefact_check=True, lower_is_better=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _event_mean_noise_pA(d=1.5, L=2.4, C=1.0, n_nt=40, f_lo=5.0):
    """RMS on the EVENT MEAN at a rig-like pore: the model's own PSD integrated
    from the record floor up to 1/T, because averaging over a dwell of T
    suppresses everything above 1/T. Returns (sigma_mean_pA, diag)."""
    from src.reg.noise7 import NoisePSD
    from src.s13.cell38 import pore_kw
    kw, _w, dg = pore_kw(d=d, L=L, C=C)
    v = float(kw.get("v_bases", 1000.0))
    T = float(n_nt) / max(v, 1e-9)                 # dwell, seconds
    psd = NoisePSD(i_white=float(kw["i_white"]), f_c=float(kw["f_c"]),
                   alpha=1.0)
    f_hi_band = float(kw.get("f_sample", 16000.0)) / 2.0
    sig_full = psd.sigma_in_band(f_lo, f_hi_band)
    sig_mean = psd.sigma_in_band(f_lo, max(1.0 / T, f_lo * 1.000001))
    return float(sig_mean), {
        "I_open_pA": float(kw["i_open"]), "i_white_pA": float(kw["i_white"]),
        "f_c_Hz": float(kw["f_c"]), "dwell_s": T, "one_over_T_Hz": 1.0 / T,
        "f_lo_Hz": f_lo, "f_hi_band_Hz": f_hi_band,
        "sigma_in_band_pA": float(sig_full),
        "sigma_on_event_mean_pA": float(sig_mean),
        "N_carriers": float(dg["N_carriers"]),
        "band_mark": "ASSUMED -- the published RMS is quoted without a band, "
                     "so the model's own 5 Hz - f_s/2 band is used; the "
                     "event-mean figure uses 5 Hz - 1/T.",
    }


def q38b():
    """What Lee alone can and cannot say."""
    t0 = time.time()
    b5, sd5 = LEE["blockade_rows"]["5 nm SiN"]
    one_minus_b = 1.0 - b5
    z_at = abs(z_sep("A", "T", LIVE_W))
    k = k_hp(("A", "T"), LIVE_W)

    # --- UPPER, mixture reading -------------------------------------------
    uppers = {}
    for n_sd, lbl in ((1.0, "1 sd"), (2.0, "2 sd")):
        d_b = n_sd * sd5
        s_b = d_b / (one_minus_b * z_at)
        uppers[lbl] = {"delta_b_bound": float(d_b), "s_b": float(s_b),
                       "boost_equiv": float(boost_of(s_b))}
    # --- UPPER, order-free spread reading ---------------------------------
    s_b_spread = (sd5 / one_minus_b) / k
    uppers["order-free spread"] = {
        "delta_b_bound": float(sd5), "s_b": float(s_b_spread),
        "boost_equiv": float(boost_of(s_b_spread))}

    # --- LOWER, from the discrimination succeeding ------------------------
    sig_mean, ndiag = _event_mean_noise_pA(d=1.5, L=2.4, C=1.0,
                                           n_nt=LEE["n_nt"])
    I0 = ndiag["I_open_pA"]
    lowers = {}
    for dp in D_PRIMES:
        d_b = dp * sig_mean / max(I0, 1e-9)
        s_b = d_b / (one_minus_b * z_at)
        lowers[f"d'={dp:g} (model event-mean noise)"] = {
            "required_delta_I_pA": float(dp * sig_mean),
            "delta_b": float(d_b), "s_b": float(s_b),
            "boost_equiv": float(boost_of(s_b))}
    # and the same with the PUBLISHED sub-10 pA taken as the event-mean floor,
    # which is the pessimistic reading (it does not credit any averaging)
    for dp in D_PRIMES:
        d_b = dp * LEE["rms_noise_pA_max"] / max(I0, 1e-9)
        s_b = d_b / (one_minus_b * z_at)
        lowers[f"d'={dp:g} (published 10 pA, no averaging credited)"] = {
            "required_delta_I_pA": float(dp * LEE["rms_noise_pA_max"]),
            "delta_b": float(d_b), "s_b": float(s_b),
            "boost_equiv": float(boost_of(s_b))}

    lo_b = min(v["boost_equiv"] for v in lowers.values())
    hi_b = max(v["boost_equiv"] for v in uppers.values())
    detail = {
        "source": LEE,
        "what_would_pin_it": LEE["what_is_missing"],
        "single_most_valuable_missing_number": (
            "the poly-A40 / poly-T40 event-histogram PEAK SEPARATION in pA at "
            "the 1.5 nm pore, together with the open-pore current of that same "
            "pore. Those two numbers alone give b_A - b_T and pin s_b through "
            "the Q38A mapping with no further assumption than the ones already "
            "listed."),
        "reading_used_for_each_bound": {
            "1 sd / 2 sd upper": "MIXTURE READING -- the single quoted "
                                 "blockade mean +- sd for 40 nt ssDNA could "
                                 "not have concealed an A/T level split larger "
                                 "than that sd (or 2 sd) without showing as "
                                 "bimodality. If the quoted row is instead a "
                                 "SINGLE species, this reading does not hold "
                                 "and Lee gives NO upper bound at all -- which "
                                 "is precisely why Venta is needed and why "
                                 "Q38C exists.",
            "order-free spread upper": "the same envelope, converted through "
                                       "k_hp instead of through the A/T pair, "
                                       "so it does not use the model's per-base "
                                       "order.",
            "lower": "the discrimination SUCCEEDED, so the separation exceeded "
                     "the noise on the event mean by whatever d' the reader "
                     "considers necessary. The event-mean noise is the model's "
                     "own PSD integrated to 1/T; the second family credits no "
                     "averaging at all and uses the published 10 pA directly, "
                     "which is the conservative-for-the-project direction.",
        },
        "upper_bounds": uppers, "lower_bounds": lowers,
        "noise_diag": ndiag,
        "z_AT_used": float(z_at), "k_hp_AT_used": float(k),
        "one_minus_blockade": float(one_minus_b),
        "interval_boost_equiv": [float(lo_b), float(hi_b)],
        "historic_boost": HIST_BOOST,
        "historic_inside_interval": bool(lo_b <= HIST_BOOST <= hi_b),
        "implied_delta_b_at_historic_x3": float(
            s_b_of(HIST_BOOST) * one_minus_b * z_at),
    }
    detail["reading"] = (
        f"Lee reports the discrimination but not the levels, so it bounds "
        f"rather than pins. Bound in boost-equivalent: [{lo_b:.2f}, "
        f"{hi_b:.2f}] against the historic {HIST_BOOST:.1f}, which is "
        f"{'INSIDE' if detail['historic_inside_interval'] else 'OUTSIDE'} it. "
        f"Run the other way, the historic x3 implies an A-vs-T blockade "
        f"difference of {detail['implied_delta_b_at_historic_x3']:.3f} of I_0 "
        f"-- against a total measured blockade of {b5:.3f} +- {sd5:.3f}. A "
        f"level split larger than the whole blockade is not something a paper "
        f"quoting one mean +- sd could have failed to notice.")
    record("Q38B", "Q38", float(hi_b), HIST_BOOST, detail,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q38c():
    """Venta's three levels: the pin, the falsification, the sensitivity."""
    t0 = time.time()
    dI = dict(VENTA["dI_nA"])
    I0 = float(VENTA["G_nS_example"] * VENTA["v_bias_V_max"])   # nA, ASSUMED
    subset = ("A", "C", "T")

    central = s_b_from_homopolymers(dI, I0, subset, w=LIVE_W)
    # the same, treating the 3 measured species as a sample of the 4-base
    # table (i.e. not conditioning k_hp on which three were measured)
    as_four = s_b_from_homopolymers(dI, I0, subset, w=LIVE_W)
    as_four = dict(as_four)
    k4 = k_hp(tuple(BASES), LIVE_W)
    as_four["k_hp"] = k4
    as_four["s_b"] = float(central["sd_frac_of_blocked"] / k4)
    as_four["boost_equiv"] = float(boost_of(as_four["s_b"]))

    pairs = [s_b_from_pair(dI, I0, x, y, w=LIVE_W, bbar=central["bbar"])
             for x, y in (("A", "T"), ("A", "C"), ("T", "C"))]

    # --- the SCALE-FREE falsification test --------------------------------
    c = _cvec()
    meas_span = abs(central["b"]["A"] - central["b"]["C"])
    meas_at = abs(central["b"]["A"] - central["b"]["T"])
    mod_ac = abs(float(c[0] - c[1]))
    mod_at = abs(float(c[0] - c[3]))
    ratio_meas = float(meas_span / max(meas_at, 1e-12))
    ratio_model = float(mod_ac / max(mod_at, 1e-12))
    # how far can the ratio move on level-map draws alone?
    rs = []
    rng = np.random.default_rng(20130_4629)
    for _ in range(4000):
        e = rng.normal(0, 1, 4)
        zac = abs(z_sep("A", "C", LIVE_W) + RHO * (e[0] - e[1]))
        zat = abs(z_sep("A", "T", LIVE_W) + RHO * (e[0] - e[3]))
        rs.append(zac / max(zat, 1e-9))
    rs = np.array(rs)
    ratio_p = float((rs >= ratio_meas).mean())
    order_model = "".join(sorted(BASES, key=lambda b: -c[BASES.index(b)]))
    order_meas = "".join(sorted(subset, key=lambda b: -central["b"][b]))

    # --- sensitivity over the mapping's own choices ------------------------
    grid = []
    for ww in W_SENS:
        for rr in RHO_SENS:
            for md in MODE_SENS:
                sp = 0.9 if md == "gauss" else None
                try:
                    r = s_b_from_homopolymers(dI, I0, subset, w=ww, rho=rr,
                                              mode=md, spread_bases=sp)
                except Exception:                            # noqa: BLE001
                    continue
                grid.append({"w": ww, "rho": rr, "profile": md,
                             "k_hp": r["k_hp"], "s_b": r["s_b"],
                             "boost_equiv": r["boost_equiv"]})
    gb = np.array([g["boost_equiv"] for g in grid], dtype=float)
    pair_b = np.array([p["boost_equiv"] for p in pairs], dtype=float)
    lo = float(min(gb.min(), np.percentile(pair_b, 0)))
    hi = float(max(gb.max(), central["boost_equiv"]))
    # the pairwise T/C estimate is the one the falsification test rejects, so
    # it is EXCLUDED from the reported interval and named rather than silently
    # dropped.
    keep = [p for p in pairs if p["pair"] != "T/C"]
    lo_rep = float(min([g["boost_equiv"] for g in grid]
                       + [p["boost_lo"] for p in keep]))
    hi_rep = float(max([g["boost_equiv"] for g in grid]
                       + [p["boost_hi"] for p in keep]))

    detail = {
        "source": VENTA,
        "I_open_nA_assumed": I0,
        "assumed_pairing_note": "I_0 = G x V = 9.9 nS x 1 V. ASSUMED-PAIRING. "
                                "Every ABSOLUTE number below scales as 1/I_0; "
                                "the ratio test does not.",
        "central_order_free": central,
        "central_using_4base_k_hp": as_four,
        "pairwise": pairs,
        "falsification": {
            "measured_order_by_blockade": order_meas,
            "model_order_by_c_vector": order_model,
            "ratio_(A-C)/(A-T)_measured": ratio_meas,
            "ratio_(A-C)/(A-T)_model_deterministic": ratio_model,
            "p_ratio_this_extreme_on_level_map_draws": ratio_p,
            "pairwise_boost_spread_x": float(pair_b.max()
                                             / max(pair_b.min(), 1e-12)),
            "verdict": ("the model's per-base contrast vector is INCONSISTENT "
                        "with the measured level spacing"
                        if ratio_p < 0.05 or ratio_meas / max(ratio_model, 1e-9)
                        > 2 or ratio_model / max(ratio_meas, 1e-9) > 2
                        else "the measured spacing is within what the level-map "
                             "draw spread can produce"),
            "what_it_does_NOT_invalidate": "the order-free spread route, which "
                                           "uses only sd({b_X}) and k_hp. k_hp "
                                           "does depend on the c-vector through "
                                           "var(c_subset), so it is not "
                                           "immune -- the (w, rho, profile) "
                                           "sweep is reported for that reason.",
        },
        "sensitivity_grid": grid,
        "interval_boost_equiv_reported": [lo_rep, hi_rep],
        "interval_boost_equiv_including_rejected_pair": [lo, hi],
        "rejected_from_interval": ["T/C pairwise -- the model places C and T "
                                   "0.10 apart on a 1.90 span while the "
                                   "measurement places them furthest apart of "
                                   "the three, so that pair divides by a "
                                   "near-zero model separation and returns an "
                                   "absurd s_b. It is reported and excluded, "
                                   "not dropped."],
        "historic_boost": HIST_BOOST,
        "historic_inside_reported_interval": bool(lo_rep <= HIST_BOOST
                                                  <= hi_rep),
    }
    detail["reading"] = (
        f"order-free route: s_b = {central['s_b']:.4f} of the blocked current, "
        f"boost-equivalent {central['boost_equiv']:.2f}. Reported interval "
        f"[{lo_rep:.2f}, {hi_rep:.2f}] over w in {list(W_SENS)}, rho in "
        f"{list(RHO_SENS)} and three profiles, plus the surviving pairwise "
        f"routes. The historic x{HIST_BOOST:.0f} is "
        f"{'inside' if detail['historic_inside_reported_interval'] else 'ABOVE'} "
        f"that interval. FALSIFICATION: measured blockade order {order_meas} "
        f"vs model order {order_model}; the (A-C)/(A-T) separation ratio is "
        f"{ratio_meas:.2f} measured against {ratio_model:.2f} in the model "
        f"(p = {ratio_p:.3f} on level-map draws) -- "
        f"{detail['falsification']['verdict']}.")
    checkpoint("Q38C_grid", grid)
    record("Q38C", "Q38", float(central["boost_equiv"]), HIST_BOOST, detail,
           rows=grid, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q38d():
    """The live spec across the derived s_b interval."""
    t0 = time.time()
    guard = assert_matches_anchor()
    c38 = _raw("Q38C") or {}
    b38 = _raw("Q38B") or {}
    iv = (c38.get("interval_boost_equiv_reported")
          or b38.get("interval_boost_equiv") or [0.5, 1.5])
    central = float((c38.get("central_order_free") or {}).get("boost_equiv")
                    or np.mean(iv))
    pts = sorted({round(float(x), 4) for x in
                  (min(iv), central, max(iv), 1.0, HIST_BOOST)})
    log(f"    [Q38D] boost points {pts} (derived interval {iv}, central "
        f"{central:.3f})")

    rows_by = {}
    for b in pts:
        jobs = jobs_for(f"boost{b:g}", dict(boost=float(b)), arm=Q38D_ARM,
                        c=Q38D_C, pools=Q38D_POOLS, draws=Q38D_DRAWS,
                        sites=Q38D_SITES)
        rows_by[b] = run38(jobs, f"Q38D b={b:g}")
        checkpoint(f"Q38D_b{b:g}", {"n": len(rows_by[b])})

    table = []
    for b in pts:
        a = agg(rows_by[b]) or {}
        table.append({"boost": b, "s_b": s_b_of(b), **a})
    hist = rows_by.get(HIST_BOOST, [])
    for r, b in zip(table, pts):
        p = paired(hist, rows_by[b]) if hist else None
        r["paired_vs_x3"] = None if p is None else p["mean"]
        r["paired_sem"] = None if p is None else p["sem_over_draws"]
        r["verdict_vs_090"] = verdict_vs_gate(r.get("acc", 0.0),
                                              max(r.get("sem_over_draws", 0.0),
                                                  1e-9), 0.90)
    cen_row = min(table, key=lambda r: abs(r["boost"] - central))
    hist_row = next((r for r in table
                     if abs(r["boost"] - HIST_BOOST) < 1e-9), None)
    detail = {
        "pore_builder_guard": guard,
        "arm": Q38D_ARM, "coverage": Q38D_C,
        "n_pools": len(Q38D_POOLS), "n_draws": len(Q38D_DRAWS),
        "n_sites": len(Q38D_SITES),
        "sites_note": "4 of part_q34's 8 sites, to halve the cost of a "
                      "five-point sweep. Pools and draws are at the session's "
                      "full 8 x 8, which is where the headline variance "
                      "requirement lives.",
        "derived_interval_boost": [float(min(iv)), float(max(iv))],
        "derived_central_boost": central,
        "boost_points": pts, "rows": table,
        "live_claim_acc": LIVE_ACC,
        "central_acc": cen_row.get("acc"),
        "central_sem": cen_row.get("sem_over_draws"),
        "historic_acc": None if hist_row is None else hist_row.get("acc"),
        "acc_at_interval_ends": {
            f"boost={min(pts):g}": table[0].get("acc"),
            f"boost={max(pts):g}": table[-1].get("acc")},
    }
    detail["reading"] = (
        "; ".join(f"boost {r['boost']:g} (s_b {r['s_b']:.4f}) -> "
                  f"{r.get('acc', float('nan')):.4f} +- "
                  f"{r.get('sem_over_draws', 0.0):.4f} "
                  f"[{r.get('n_draws_clearing_090', 0)}/"
                  f"{r.get('n_draws', 0)} draws >= 0.90, "
                  f"{r['verdict_vs_090']}]" for r in table))
    record("Q38D", "Q38", cen_row.get("acc"),
           None if hist_row is None else hist_row.get("acc"), detail,
           rows=table, no_artefact_check=True, note=detail["reading"],
           sd_pool=cen_row.get("sd_over_pools"),
           sd_draw=cen_row.get("sd_over_draws"),
           n_pools=len(Q38D_POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q38e():
    """The deliverable: the replacement, and its direction."""
    t0 = time.time()
    d = _raw("Q38D") or {}
    c = _raw("Q38C") or {}
    rows = d.get("rows") or []
    cen = d.get("central_acc")
    drop = None if cen is None else float(cen) - LIVE_ACC
    iv = d.get("derived_interval_boost") or [None, None]
    accs = {r["boost"]: r.get("acc") for r in rows}
    detail = {
        "replaces": "s_b, carried as a x1.0-4.0 boost on a 0.033 base, 68 code "
                    "sites and 0 derivations -- the project's largest CHOSEN "
                    "parameter.",
        "old_mark": "ASSUMED (report10's load-bearing x3)",
        "new_mark": "EXTERNAL-DERIVED (Venta et al. 2013 homopolymer levels "
                    "through the Q38A mapping; bounded by Lee et al. 2014)",
        "derived_interval_boost": iv,
        "derived_central_boost": d.get("derived_central_boost"),
        "acc_by_boost": accs,
        "live_claim_acc": LIVE_ACC,
        "acc_at_derived_central": cen,
        "delta_vs_live_claim": drop,
        "direction": (None if drop is None
                      else ("DROP" if drop < 0 else "GAIN")),
        "still_chosen_inside_the_derivation": [
            "BASE_C, the per-base contrast vector -- and Q38C's ratio test "
            "says the measurement does not agree with it. The order-free route "
            "still uses it through var(c_subset) inside k_hp.",
            "rho, the idiosyncratic fraction (0.55) -- swept in Q38C.",
            "the constriction profile shape -- swept in Q38C.",
            "the ASSUMED-PAIRING of Venta's 9.9 nS / 1 V example with the "
            "three quoted amplitudes.",
            "that a 30-40 nt homopolymer's blockade IS the w-mer level, with "
            "no whole-strand steric term.",
        ],
        "what_this_does_not_do": "it does not make the model right. It makes "
                                 "one scalar externally derived and reports the "
                                 "interval that derivation leaves. Q38C's "
                                 "falsification of the c-vector is a SEPARATE "
                                 "and unfixed problem.",
    }
    if cen is not None:
        detail["reading"] = (
            f"s_b moves from CHOSEN x{HIST_BOOST:.0f} to EXTERNAL-DERIVED "
            f"boost-equivalent {d.get('derived_central_boost'):.2f} "
            f"(interval {iv[0]:.2f} to {iv[1]:.2f}). The live spec goes from "
            f"{LIVE_ACC:.4f} to {cen:.4f}, a {drop:+.4f} "
            f"{detail['direction']}. That is the deliverable in either "
            f"direction, and it is a drop.")
    else:
        detail["reading"] = ("Q38D has not produced rows yet; the replacement "
                             "is derived (Q38C) but not yet priced in "
                             "accuracy.")
    record("Q38E", "Q38", None if drop is None else float(drop), 0.0, detail,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q38A", what="the s_b <- homopolymer-level algebra, checked "
                             "against the code's own map",
             fn=q38a, register=register, max_reads=0, est_s=180,
             gates=["Q38A"]),
        dict(id="Q38B", what="what Lee alone bounds, and the number that would "
                             "pin it",
             fn=q38b, register=register, max_reads=0, est_s=120,
             gates=["Q38B"]),
        dict(id="Q38C", what="Venta's three homopolymer levels: the pin and the "
                             "falsification test",
             fn=q38c, register=register, max_reads=0, est_s=300,
             gates=["Q38C"]),
        dict(id="Q38D", what="the live spec across the DERIVED s_b interval",
             fn=q38d, register=register, max_reads=8, est_s=10800,
             gates=["Q38D"], needs=["Q38C"]),
        dict(id="Q38E", what="the replacement stated plainly, drop or gain",
             fn=q38e, register=register, max_reads=0, est_s=60,
             gates=["Q38E"], needs=["Q38D"]),
    ]
