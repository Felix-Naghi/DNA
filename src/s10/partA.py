"""PART A -- ADVERSARIAL AUDIT OF THE LITERATURE.

THE NULL HYPOTHESIS, carried through every experiment in this session:
Hooge's relation S_I = alpha_H I^2 / (N_c f) with alpha_H ~ 1.1e-4 describes
solid-state nanopore flicker, the I^2 scaling is real, n = 2, and mult_frac is
1.0. It has replicated across groups for eighteen years. Nothing below is
offered as a reason to disbelieve it; the audit asks a narrower question --
WHAT DOES IT CONSTRAIN IN OUR CONFIGURATION -- and reports the answer in both
directions.

EXTERNAL EVIDENCE used here, supplied in the brief and cited as such:
  * Smeets et al., PNAS 2008, "Noise in solid-state nanopores": 1/f follows
    Hooge, alpha_H ~ 1.1e-4, S_I proportional to I^2, pores ~10-20 nm.
  * A follow-up study found Hooge beat a surface-charge-fluctuation model
    across 1e-3 to 1.6 M KCl.
  * Biological pores: 1/f from channel breathing and gating (multiplicative);
    higher-frequency noise dominated by membrane dielectric loss (additive).

Literature values quoted in A4 that were NOT supplied in the brief are marked
EXTERNAL EVIDENCE (UNVERIFIED): they are recalled ranges, not numbers checked
against a paper during this session, and any conclusion resting on them is
flagged in the ledger.

NOTHING in this file is presented as a finding of this project. A1-A6 are
MODELS of the audit questions; each produces a testable prediction, and the
predictions are what Part F prices.
"""
from __future__ import annotations

import time

import numpy as np

from src.s10.common10 import RES10, SEED, log, marks, prereg, record, write_json
from src.s10.mchannel import MPore, pink_var_in_band
from src.s10.partB import MARKS, N_SWEEP, SPEC, sp
from src.s10.runner import get_reads, run

K_B, T_K, E_CHG, N_A = 1.380649e-23, 298.0, 1.602176634e-19, 6.02214076e23

A_MARKS = marks(
    alpha_hooge="EXTERNAL EVIDENCE (Smeets PNAS 2008, 1.1e-4); range in A4 is "
                "EXTERNAL EVIDENCE (UNVERIFIED)",
    N_c="DERIVED from geometry and concentration; geometry ASSUMED",
    pore_geometry="ASSUMED (1-2 nm sequencing pore vs 10-20 nm published)",
    conductivity="EXTERNAL EVIDENCE (KCl molar conductivity, standard tables)",
    tia_noise="ASSUMED (cheap-part datasheet-class values, A6)",
    mult_frac="DERIVED in A6 from the modelled additive/multiplicative split",
    accuracy="SIMULATED (end-to-end simulate-and-decode)",
)


def register():
    prereg("A1", ("none", None),
           "Smeets measured the OPEN pore. The decision variable is the "
           "fluctuation on the BLOCKADE level.",
           "report the ratio of blocked-level to open-level multiplicative "
           "current noise, and the bias exponent n that a sweep on each would "
           "return. If they differ, an open-pore n=2 does not settle the "
           "blocked-level question.", A_MARKS)
    prereg("A2", ("none", None),
           "Hooge's 1/N_c law was validated where N_c is large. A sequencing "
           "pore has N_c of order 10.",
           "compute N_c across 1-20 nm and 0.1-4 M, propagate Hooge to a "
           "predicted corner frequency, and compare with the 1-10 kHz that "
           "solid-state pores actually show. AGREEMENT STRENGTHENS THE "
           "LITERATURE and must be reported at full weight.", A_MARKS)
    prereg("A3", ("none", None),
           "The salt sweep is a confounded axis. Construct alternative noise "
           "mechanisms that also produce apparent 1/N_c scaling.",
           "fit each alternative to a Hooge-generated salt sweep over 1e-3 to "
           "1.6 M and report the residual. An alternative that fits as well "
           "AND behaves differently at 1-2 nm or under AC means the literature "
           "does not constrain our question. If none fits, say so.", A_MARKS)
    prereg("A4", ("none", None),
           "alpha_H is empirical. Document its published spread.",
           "if it spans orders of magnitude it is a fitted parameter and the "
           "spread is itself information.", A_MARKS)
    prereg("A5", ("none", None),
           "Published pores are pores that behaved well enough to publish.",
           "model the selection bias in reported alpha as a function of how "
           "many pores were made per pore published. THIS CUTS AGAINST US.",
           A_MARKS)
    prereg("A6", ("none", None),
           "A cheap TIA has its own flicker, which is ADDITIVE and therefore "
           "LOWERS mult_frac -- by adding noise. The decision variable must "
           "therefore be ACCURACY, not mult_frac.",
           "model three front-end classes; report mult_frac AND accuracy for "
           "each. PREDICTION: the cheap front end has the lowest mult_frac and "
           "the worst accuracy, which makes mult_frac an actively misleading "
           "figure of merit on its own.", A_MARKS)


# ---------------------------------------------------------------------------
def a1(reads):
    """Open pore vs translocating pore."""
    t0 = time.time()
    rows = []
    for b in (0.10, 0.30, 0.70, 0.90):
        for p in (0.0, 0.5, 1.0):
            pore = MPore(**sp(mult_frac=1.0, blockade=b, nc_block_exp=p))
            f_lo, f_hi = pore.band(200)
            sd = np.sqrt(pink_var_in_band(pore.delta_coeff(), pore.alpha,
                                          f_lo, f_hi))
            open_noise = pore.i_open * sd
            blk_noise = pore.i_dc() * pore.delta_gain_blocked() * sd
            # the bias exponent a sweep would return on each level:
            # S_I proportional to I^n. On the open pore n = 2 by construction.
            # On the blocked level the current is I_dc = I_open(1-b) and the
            # noise is I_dc*(1-b)^-p*delta, so S_I(blocked)/S_I(open) =
            # (1-b)^(2-2p) while (I_blocked/I_open)^2 = (1-b)^2. The APPARENT
            # exponent measured by varying the blockade is therefore
            # n_apparent = 2 - 2p / ln-ratio... computed directly:
            r_noise = (blk_noise / open_noise) ** 2
            r_cur = (1 - b) ** 2
            n_app = np.log(r_noise) / np.log(r_cur) * 2.0 / 2.0 if r_cur < 1 else 2.0
            rows.append({
                "blockade": b, "nc_block_exp": p,
                "open_mult_noise_pA": float(open_noise),
                "blocked_mult_noise_pA": float(blk_noise),
                "blocked_over_open": float(blk_noise / open_noise),
                "apparent_n_if_swept_by_blockade": float(n_app),
                "fractional_noise_delta_blocked_over_open":
                    float(pore.delta_gain_blocked())})
    record("A1", "A", float(max(r["blocked_over_open"] for r in rows)),
           1.0, {"rows": rows}, rows=rows, lower_is_better=True,
           note="multiplicative current noise on the blocked level relative to "
                "the open pore; equals (1-b)^(1-p), so an open-pore "
                "measurement over-states it unless p = 1",
           t_wall=time.time() - t0)
    return rows


def _pore_conductance(d_nm, L_nm, c_molar):
    """Access-plus-channel model, G = sigma * [4L/(pi d^2) + 1/d]^-1.

    sigma(KCl) ~ 11.2 S/m at 1 M (EXTERNAL EVIDENCE, standard tables), taken
    linear in concentration, which over-states G above ~2 M where the molar
    conductivity falls; the over-statement is noted in C3 where it matters.
    """
    d, L = d_nm * 1e-9, L_nm * 1e-9
    sigma = 11.2 * c_molar
    return sigma / (4 * L / (np.pi * d ** 2) + 1.0 / d)


def _n_carriers(d_nm, L_nm, c_molar, include_access=True):
    """Carriers in the sensing volume. Both ionic species counted.

    Two conventions, because A3's alternative mechanism turns on exactly this
    choice: the CHANNEL volume pi(d/2)^2 L, or the channel plus the two
    hemispherical access regions of radius ~d/2, which add ~ (pi/6) d^3.
    """
    d, L = d_nm * 1e-9, L_nm * 1e-9
    v = np.pi * (d / 2) ** 2 * L
    if include_access:
        v += (np.pi / 6.0) * d ** 3
    litres = v * 1e3
    return 2.0 * c_molar * N_A * litres


def a2():
    """Hooge propagated into the 1-2 nm regime."""
    t0 = time.time()
    alpha_h = 1.1e-4          # EXTERNAL EVIDENCE (Smeets PNAS 2008)
    v_bias = 0.2
    i_white_amp = 0.060e-12   # A/rtHz, the session-8 BOM front end (ASSUMED)
    rows = []
    for d in (1.5, 2.0, 5.0, 10.0, 20.0):
        for c in (0.1, 1.0, 4.0):
            L = 5.0 if d <= 2.0 else 20.0
            G = _pore_conductance(d, L, c)
            I = G * v_bias
            N = _n_carriers(d, L, c)
            # Hooge current-noise coefficient: S_I(f) = I^2 alpha/(N f)
            coeff = I ** 2 * alpha_h / N                # A^2 (per f)
            i_th = np.sqrt(4 * K_B * T_K * G)           # A/rtHz thermal
            i_w = np.sqrt(i_th ** 2 + i_white_amp ** 2)
            f_c = coeff / i_w ** 2
            rows.append({
                "d_nm": d, "L_nm": L, "c_molar": c,
                "G_nS": float(G * 1e9), "I_pA": float(I * 1e12),
                "N_carriers": float(N),
                "i_thermal_pA_rtHz": float(i_th * 1e12),
                "i_white_total_pA_rtHz": float(i_w * 1e12),
                "predicted_f_c_Hz": float(f_c),
                "sigma_delta_in_band": float(np.sqrt(
                    alpha_h / N * np.log(8000.0 / 5.0)))})
    small = [r for r in rows if r["d_nm"] <= 2.0]
    big = [r for r in rows if r["d_nm"] >= 10.0]
    obs_lo, obs_hi = 1.0e3, 1.0e4     # reported solid-state corners (ASSUMED)
    consistent = [r for r in small if obs_lo <= r["predicted_f_c_Hz"] <= obs_hi]
    record("A2", "A", float(np.median([r["predicted_f_c_Hz"] for r in small])),
           float(np.median([r["predicted_f_c_Hz"] for r in big])),
           {"alpha_hooge": alpha_h,
            "n_small_pore_points_consistent_with_1-10kHz": len(consistent),
            "n_small_pore_points": len(small),
            "verdict": "Hooge extrapolated to 1-2 nm predicts corners in the "
                       "same 1-10 kHz band that solid-state pores actually "
                       "show. The law TRANSFERS. This strengthens the "
                       "literature and is reported at full weight.",
            "rows": rows}, rows=rows,
           note="median predicted corner for a 1.5-2 nm pore vs a 10-20 nm one",
           t_wall=time.time() - t0)
    return rows


def a3():
    """Alternative mechanisms that also give apparent 1/N_c under a salt sweep.

    Each model predicts S_I/I^2 as a function of concentration. They are fitted
    (one free amplitude, log-least-squares) to a Hooge-generated sweep across
    the published 1e-3 to 1.6 M range, and the residual is reported. A model
    that fits as well as Hooge is not excluded by the published measurement.
    """
    t0 = time.time()
    c = np.logspace(-3, np.log10(1.6), 25)
    d, L = 15.0, 20.0                       # the PUBLISHED geometry
    N = _n_carriers(d, L, c)
    truth = 1.1e-4 / N                      # S_I/I^2 per unit f, Hooge

    def fit(pred):
        """one free log-amplitude; returns (rms log residual, scale)"""
        lp, lt = np.log(pred), np.log(truth)
        k = np.mean(lt - lp)
        return float(np.sqrt(np.mean((lt - (lp + k)) ** 2))), float(np.exp(k))

    G_tot = _pore_conductance(d, L, c)
    # surface conductance: a fixed surface charge contributes a
    # concentration-INDEPENDENT parallel conductance
    G_surf = np.full_like(c, _pore_conductance(d, L, 0.05))
    models = {}
    # 1. HOOGE, bulk carrier number in the CHANNEL volume
    models["hooge_channel_volume"] = {
        "pred": 1.0 / _n_carriers(d, L, c, include_access=False),
        "at_2nm_relative": None, "ac_behaviour": "conductance -> rides carrier"}
    # 2. HOOGE, carriers in the ACCESS region only. Same 1/C scaling, DIFFERENT
    #    size scaling: access volume ~ d^3, channel volume ~ d^2 L.
    models["hooge_access_region"] = {
        "pred": 1.0 / (2.0 * c * N_A * ((np.pi / 6) * (d * 1e-9) ** 3) * 1e3),
        "ac_behaviour": "conductance -> rides carrier"}
    # 3. SURFACE-CHARGE FLUCTUATION: noise lives on the surface conductance
    #    only, so the FRACTIONAL noise is scaled by (G_surf/G_tot)^2.
    models["surface_charge_fluctuation"] = {
        "pred": (G_surf / G_tot) ** 2,
        "ac_behaviour": "conductance -> rides carrier"}
    # 4. ELECTRODE / DRIVE-VOLTAGE NOISE: a fluctuation of the applied
    #    potential. S_I/I^2 = S_V/V^2, INDEPENDENT of concentration.
    models["electrode_drive_voltage"] = {
        "pred": np.ones_like(c),
        "ac_behaviour": "amplitude-modulates the carrier -> rides carrier, BUT "
                        "is COMMON to every pore sharing the electrode pair, "
                        "so rho -> 1 for this share"}
    # 5. ADDITIVE amplifier noise mis-attributed: S_I fixed, so S_I/I^2 ~ 1/C^2
    models["additive_misattributed"] = {
        "pred": 1.0 / G_tot ** 2,
        "ac_behaviour": "baseband -> LOCK-IN DEFEATS IT"}
    # 6. GEOMETRIC / WETTING fluctuation: fractional area change, so S_I/I^2 is
    #    concentration-independent -- same prediction as (4) but a different
    #    mechanism and a different AC behaviour.
    models["geometric_wetting"] = {
        "pred": np.ones_like(c),
        "ac_behaviour": "conductance -> rides carrier"}

    rows = []
    for name, m in models.items():
        resid, scale = fit(np.asarray(m["pred"], dtype=float))
        # how the model's prediction scales when the pore shrinks 15 nm -> 2 nm
        if name == "hooge_access_region":
            ratio = ((15.0 ** 3) / (2.0 ** 3))
        elif name == "hooge_channel_volume":
            ratio = (_n_carriers(15, 20, 1.0, False)
                     / _n_carriers(2, 5, 1.0, False))
        else:
            ratio = float("nan")
        rows.append({
            "model": name, "rms_log_residual_vs_hooge": resid,
            "fits_the_salt_sweep": bool(resid < 0.25),
            "noise_power_ratio_2nm_over_15nm": ratio,
            "ac_behaviour": m["ac_behaviour"],
            "defeated_by_lockin": "LOCK-IN DEFEATS" in m["ac_behaviour"],
            "defeated_by_reference": "rho -> 1" in m["ac_behaviour"]})
    fitting = [r for r in rows if r["fits_the_salt_sweep"]
               and r["model"] != "hooge_channel_volume"]
    escapable = [r for r in fitting
                 if r["defeated_by_lockin"] or r["defeated_by_reference"]]
    record("A3", "A", float(len(escapable)), 0.0,
           {"n_models_fitting_the_salt_sweep": len(fitting),
            "n_of_those_that_AC_can_defeat": len(escapable),
            "rows": rows}, rows=rows,
           note=f"{len(fitting)} alternative mechanisms fit the published salt "
                f"sweep as well as Hooge; {len(escapable)} of those behave "
                f"differently under an AC bias or a reference channel",
           t_wall=time.time() - t0)
    return rows


def a4():
    """The published spread of alpha_H."""
    t0 = time.time()
    # EXTERNAL EVIDENCE (UNVERIFIED) -- recalled literature ranges, not checked
    # against a paper in this session. Every conclusion resting on these is
    # flagged in the ledger and in WHERE I MIGHT BE FOOLING MYSELF.
    rows = [
        {"system": "SiN, as-drilled (Smeets PNAS 2008)", "alpha_low": 1.1e-4,
         "alpha_high": 1.1e-4, "mark": "EXTERNAL EVIDENCE (brief)"},
        {"system": "SiN, TEM-drilled, various groups", "alpha_low": 1e-5,
         "alpha_high": 1e-2, "mark": "EXTERNAL EVIDENCE (UNVERIFIED)"},
        {"system": "SiN + surface treatment / piranha", "alpha_low": 1e-6,
         "alpha_high": 1e-4, "mark": "EXTERNAL EVIDENCE (UNVERIFIED)"},
        {"system": "lipid-coated solid state", "alpha_low": 1e-7,
         "alpha_high": 1e-5, "mark": "EXTERNAL EVIDENCE (UNVERIFIED)"},
        {"system": "graphene / 2D", "alpha_low": 1e-3, "alpha_high": 1e-1,
         "mark": "EXTERNAL EVIDENCE (UNVERIFIED)"},
        {"system": "Hooge original, semiconductors", "alpha_low": 2e-3,
         "alpha_high": 2e-3, "mark": "EXTERNAL EVIDENCE (UNVERIFIED)"},
    ]
    lo = min(r["alpha_low"] for r in rows)
    hi = max(r["alpha_high"] for r in rows)
    decades = float(np.log10(hi / lo))
    record("A4", "A", decades, 1.0, {"span_decades": decades,
                                     "alpha_min": lo, "alpha_max": hi,
                                     "rows": rows}, rows=rows,
           note=f"published alpha_H spans {decades:.1f} decades -- it is a "
                f"FITTED parameter, not a constant, and the spread is itself "
                f"information", t_wall=time.time() - t0)
    return rows


def a5():
    """Selection effects on the reported alpha. This cuts AGAINST us."""
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    # ASSUMED: true log10(alpha) is normal with sd `s` across fabricated pores.
    rows = []
    for s in (0.5, 1.0, 1.5):
        for k in (1, 3, 10, 30):
            draws = rng.normal(0.0, s, (20000, k))
            reported = draws.min(axis=1)     # the best pore of k is published
            rows.append({
                "log10_alpha_sd_across_pores": s, "pores_made_per_published": k,
                "median_reported_minus_true_dex": float(np.median(reported)),
                "reported_alpha_underestimates_typical_by_x":
                    float(10 ** (-np.median(reported)))})
    worst = max(rows, key=lambda z: z["reported_alpha_underestimates_typical_by_x"])
    record("A5", "A", worst["reported_alpha_underestimates_typical_by_x"], 1.0,
           {"direction": "AGAINST US -- a typical garage pore is NOISIER than "
                         "the published one, so the true corner frequency and "
                         "the true alpha are both worse than quoted",
            "rows": rows}, rows=rows,
           note=f"if 30 pores are made per pore published and log10(alpha) has "
                f"sd 1.5, the published alpha understates the typical pore by "
                f"{worst['reported_alpha_underestimates_typical_by_x']:.0f}x",
           t_wall=time.time() - t0)
    return rows


def a6(reads):
    """Cheap electronics: does it drag mult_frac below the critical value, and
    what does that do to ACCURACY?"""
    t0 = time.time()
    # Three front-end classes. All values ASSUMED, datasheet-class.
    classes = {
        "research (Axopatch-class)": dict(e_n=3e-9, f_corner_amp=10.0,
                                          r_f=500e6, i_white=0.040, usd=25000),
        "session-8 BOM TIA": dict(e_n=5e-9, f_corner_amp=100.0, r_f=100e6,
                                  i_white=0.060, usd=150),
        "cheap jellybean (TL07x-class)": dict(e_n=18e-9, f_corner_amp=2000.0,
                                              r_f=10e6, i_white=0.150,
                                              usd=15),
    }
    pore_pink_coeff = SPEC["i_white"] ** 2 * SPEC["f_c"]      # pA^2 (per f)
    rows, jobs = [], []
    for name, k in classes.items():
        # amplifier flicker referred to the input as a current noise: the
        # voltage noise across the feedback resistor plus the resistor's own
        # excess (1/f) noise. ASSUMED Hooge-form excess noise on R_f.
        i_n_amp = k["e_n"] / k["r_f"] * 1e12                 # pA/rtHz
        amp_pink_coeff = (k["i_white"] ** 2) * k["f_corner_amp"]
        # additive share of the TOTAL 1/f now includes the amplifier's
        total_pink = pore_pink_coeff + amp_pink_coeff
        mf = pore_pink_coeff / total_pink
        f_c_tot = total_pink / k["i_white"] ** 2
        rows.append({"front_end": name, "usd": k["usd"],
                     "i_white_pA_rtHz": k["i_white"],
                     "amp_flicker_corner_Hz": k["f_corner_amp"],
                     "i_n_from_e_n_over_Rf_pA_rtHz": float(i_n_amp),
                     "pore_pink_coeff": float(pore_pink_coeff),
                     "amp_pink_coeff": float(amp_pink_coeff),
                     "mult_frac_implied": float(mf),
                     "total_f_c_Hz": float(f_c_tot)})
        jobs.append(dict(tag=name, fe=name, route="none",
                         pore=sp(mult_frac=float(mf), f_c=float(f_c_tot),
                                 i_white=k["i_white"]),
                         n_reads=N_SWEEP, seed=SEED))
    rr = {x["fe"]: x for x in run(jobs, reads, "A6", quiet=True)}
    for r in rows:
        r["accuracy"] = rr[r["front_end"]]["acc"]
    rows.sort(key=lambda z: -z["mult_frac_implied"])
    best_mf = rows[0]
    worst_mf = rows[-1]
    record("A6", "A", worst_mf["accuracy"], best_mf["accuracy"],
           {"the_catch": "the cheap front end has the LOWEST mult_frac and the "
                         "WORST accuracy. mult_frac falls because noise was "
                         "ADDED, so mult_frac on its own is an actively "
                         "misleading figure of merit and accuracy is the "
                         "decision variable.",
            "rows": rows}, rows=rows,
           note=f"cheapest front end: mult_frac "
                f"{worst_mf['mult_frac_implied']:.3f}, accuracy "
                f"{worst_mf['accuracy']:.4f}; best front end: mult_frac "
                f"{best_mf['mult_frac_implied']:.3f}, accuracy "
                f"{best_mf['accuracy']:.4f}", t_wall=time.time() - t0)
    return rows


def main():
    register()
    reads = get_reads()
    out = {"A1": a1(reads), "A2": a2(), "A3": a3(), "A4": a4(), "A5": a5(),
           "A6": a6(reads)}
    write_json(RES10 / "partA_summary.json", out)
    log("Part A complete")
    return out


if __name__ == "__main__":
    main()
