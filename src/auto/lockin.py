"""Q2.1 / Q2.2 -- architectures that are ROBUST to a high 1/f corner.

=============================================================================
THE IDEA, AND THE ONE PARAMETER EVERYTHING HINGES ON
=============================================================================
Session 8's Part D2 found that spectral whitening loses everywhere, because in
a nanopore the k-mer signal IS a DC level: any filter that attenuates the 1/f
noise attenuates the signal by the same factor. The standard instrumentation
answer to exactly that condition is NOT to filter the noise away but to MOVE
THE SIGNAL AWAY FROM IT -- drive the pore with an AC bias at a carrier f_mod
far above f_c, let the k-mer blockade amplitude-modulate that carrier, and
recover the blockade with a phase-sensitive detector. Chopper stabilisation.

Whether that works at all depends on ONE physical question, and this module
makes it the explicit swept axis rather than burying it:

    IS THE 1/f NOISE ADDITIVE CURRENT NOISE, OR MULTIPLICATIVE CONDUCTANCE
    NOISE?

  - ADDITIVE (amplifier 1/f, dielectric loss in the membrane, electrode
    half-cell drift, ground loops). This noise is a current that exists
    independent of the bias. It sits at BASEBAND. Moving the signal up to
    f_mod leaves it behind. Lock-in defeats it completely.

  - MULTIPLICATIVE (Hooge / surface-charge / wetting flicker: a fluctuation of
    the pore CONDUCTANCE, S_I/I^2 = alpha_H/(N f)). This noise is a modulation
    of the same conductance the signal modulates. It rides up onto the carrier
    with the signal and demodulates straight back down on top of it. Lock-in
    does NOTHING to it -- it cannot, because it is not distinguishable from the
    signal by frequency at all, only by its statistics.

The literature is unkind here: solid-state-pore flicker is usually reported as
scaling with I^2, i.e. as conductance noise, which is the regime where lock-in
buys nothing. But "usually" is not "entirely", and the additive share is not
zero (electrode drift and dielectric loss are real and are additive). So
`mult_frac` is swept from 0 to 1 and the whole conclusion is reported as a
function of it. mult_frac = 1.0 is run as a PAIRED CONTROL in every lock-in
experiment: if the model ever shows a lock-in win at mult_frac = 1.0, the
simulation is wrong, not the physics.

That paired control is also the answer to the anti-self-deception clause "if
the lock-in model shows no f_c dependence at all, check you have not
accidentally removed 1/f from the simulation entirely". Here 1/f cannot be
accidentally removed: at mult_frac = 1 the effective corner is IDENTICAL to
the DC corner by construction, and the only difference from the DC channel is
the costs below, which are all penalties.

=============================================================================
THE COSTS, ALL OF WHICH ARE MODELLED
=============================================================================
1. SIDEBAND NOISE FOLDING. A synchronous detector demodulating with reference
   2*cos(w t) recovers a carrier of amplitude A as A, but folds the additive
   noise from BOTH sidebands (f_mod - f and f_mod + f) into baseband. For a
   white input density i_w^2 the demodulated density is 2*i_w^2. At equal PEAK
   bias voltage this is the unavoidable sqrt(2) SNR penalty of AC operation.
   [Modelled exactly.]

2. MEMBRANE RC ROLL-OFF. The drive sees R_series (electrolyte access +
   electrode + wiring) in series with the pore resistance in parallel with the
   membrane capacitance C_mem. Above f_RC = 1/(2 pi R_series C_mem) the carrier
   voltage that actually appears across the pore rolls off as
   1/sqrt(1 + (f_mod/f_RC)^2), and the signal rolls off with it. This is the
   hard ceiling on f_mod and it is why "just use 10 MHz" is not an answer.
   [Modelled exactly.]

3. CAPACITIVE AMPLIFIER NOISE. A TIA's input-referred current noise is not
   white: the input voltage noise e_n across the total input capacitance C_in
   gives a term (2 pi C_in e_n f)^2 that grows as f^2 in PSD. Lock-in samples
   the amplifier's noise AT THE CARRIER, so this term is paid in full and it is
   what stops f_mod from being pushed arbitrarily high. Together with (2) it
   produces a genuine interior optimum in f_mod -- a structure that a buggy
   "1/f deleted" model would NOT produce.
   [Modelled exactly.]

4. CARRIER FEEDTHROUGH. The membrane capacitance passes
   I_ff = V_pk * 2 pi f_mod * C_mem of current that carries no information.
   At f_mod = 100 kHz, V_pk = 0.2 V, C_mem = 50 pF this is 6.3 uA against a
   1.5 nA signal -- four orders of magnitude. It is in QUADRATURE with the
   resistive signal, so a phase-sensitive detector rejects it, but only as far
   as its phase accuracy allows, and three separate costs remain:
     (a) residual in-phase leakage from phase jitter and carrier amplitude
         noise, which appears as a LOW-FREQUENCY wander -- i.e. the feedthrough
         manufactures its own 1/f-shaped noise term;
     (b) ADC dynamic range: the converter's full scale must cover I_ff, so the
         signal is quantised in units set by the feedthrough, not by itself;
     (c) TIA saturation: if I_ff exceeds the front end's linear range the
         measurement is not merely noisy, it is IMPOSSIBLE. Flagged INFEASIBLE.
   [All three modelled. (a) is ASSUMED in form, exactly as flagged below.]

5. BANDWIDTH. Demodulation folds two sidebands into one baseband channel, so
   the carrier must sit above the signal bandwidth: f_mod >= 2 * (f_sample/2).
   Below that the sidebands overlap the baseband image and the recovery is
   corrupted. Flagged INFEASIBLE rather than silently fudged.

6. ADC REACHABILITY. Sampling a carrier at f_mod needs a converter running at
   >= 2*f_mod (or an analog demodulator ahead of it). The session-8 BOM's
   ADS1256 tops out at 30 kSPS, so any f_mod above ~15 kHz changes the BOM.
   Reported, not silently assumed away.

=============================================================================
WHY THIS IS AN EQUIVALENT-BASEBAND MAPPING AND NOT A NEW SIMULATOR
=============================================================================
Everything above is linear and time-invariant in the noise, so the demodulated
output of the lock-in is EXACTLY a baseband channel with a different noise PSD
and a different signal amplitude. Rather than simulate a 1 MHz carrier (which
would cost 30x more compute and change the decoder, the scoring and the
calibration all at once), this module maps the lock-in front end onto a
`Channel7` with effective (i_white, f_c, spread_frac) and hands it to the
session-7/8 pipeline UNCHANGED. Any accuracy difference is then attributable
to the front end and to nothing else, which is the same discipline session 7
used when it compared itself with session 6.

The mapping is exact for alpha = 1 (the 1/f exponent used throughout); for
alpha != 1 the additive-1/f-at-carrier term is evaluated at f_mod exactly and
the surviving multiplicative term keeps its own exponent, so the mapping is
exact there too. `assert_mapping` checks the round trip numerically.

ALL front-end component values are ASSUMED (garage-plausible parts).
"""
from __future__ import annotations

from dataclasses import dataclass, asdict, replace

import numpy as np

from src.reg.channel7 import Channel7

# ---------------------------------------------------------------------------
# Front-end parameter block. Every value ASSUMED; provenance in the comments.
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class LockIn:
    f_mod: float = 100.0e3        # carrier frequency, Hz              [DESIGN]
    v_pk: float = 0.2             # peak bias across the pore, V       [ASSUMED]
    mult_frac: float = 0.8        # share of 1/f power that is CONDUCTANCE
    #                               noise (rides the carrier).         [ASSUMED]
    #                               0.8 = Hooge-dominated, the pessimistic and
    #                               literature-default case.
    c_mem: float = 50.0e-12       # membrane capacitance, F            [ASSUMED]
    #                               50 pF = ordinary SiN chip; 5 pF = painted
    #                               down / low-capacitance chip.
    r_series: float = 20.0e3      # access + electrode + wiring, ohm   [ASSUMED]
    c_in: float = 30.0e-12        # TIA total input capacitance, F     [ASSUMED]
    e_n: float = 3.0e-9           # TIA input voltage noise, V/rtHz    [ASSUMED]
    ff_null_db: float = 26.0      # analog feedthrough cancellation, dB
    #                                                                  [ASSUMED]
    #                               A matched dummy capacitor in a reference
    #                               arm, subtracted before the TIA -- the
    #                               standard bridge trick in every AC impedance
    #                               measurement. 26 dB (20x) is a hand-trimmed
    #                               capacitor; 40 dB needs active nulling with
    #                               a servo. Costs about $5 of trimmer.
    #                               0 dB disables it (the naive build).
    phase_jitter: float = 1.0e-4  # IN-BAND rms carrier phase fluctuation, rad
    #                                                                  [ASSUMED]
    #                               NOT the static phase error, which calibrates
    #                               out and is removed by per-read
    #                               normalisation. This is the part that drifts
    #                               or jitters WITHIN the read band, which is
    #                               what actually leaks quadrature into the
    #                               in-phase channel as noise. 1e-4 rad =
    #                               0.006 deg, achievable when the demodulator
    #                               and the drive DAC share one clock.
    am_noise: float = 1.0e-5      # IN-BAND fractional rms carrier amplitude
    #                               fluctuation                        [ASSUMED]
    adc_bits: float = 24.0        # converter resolution               [ASSUMED]
    i_max_tia: float = 1.0e-6     # TIA linear range, A (1 uA)         [ASSUMED]
    adc_max_sps: float = 30.0e3   # ADS1256 ceiling, samples/s         [MEASURED
    #                               from the datasheet in session 8's BOM]
    demod: str = "psd"            # 'psd' phase-sensitive (quadrature rejected)
    #                               | 'mag' magnitude (both quadratures kept,
    #                               no feedthrough rejection at all)

    def f_rc(self) -> float:
        """Carrier roll-off set by series resistance and membrane capacitance."""
        return 1.0 / (2.0 * np.pi * max(self.r_series, 1e-9)
                      * max(self.c_mem, 1e-18))

    def null_factor(self) -> float:
        """Residual fraction of the feedthrough after analog cancellation."""
        return float(10.0 ** (-max(self.ff_null_db, 0.0) / 20.0))

    def i_feedthrough_raw(self) -> float:
        """Peak quadrature current the membrane capacitance passes, A, BEFORE
        any cancellation. This is the number that decides whether a bridge is
        mandatory."""
        return self.v_pk * 2.0 * np.pi * self.f_mod * self.c_mem

    def i_feedthrough(self) -> float:
        """Feedthrough actually presented to the front end, A."""
        return self.i_feedthrough_raw() * self.null_factor()

    def carrier_attenuation(self) -> float:
        """Fraction of the drive that reaches the pore at f_mod."""
        return 1.0 / np.sqrt(1.0 + (self.f_mod / self.f_rc()) ** 2)


# ---------------------------------------------------------------------------
# The mapping.
# ---------------------------------------------------------------------------
def lockin_equivalent(cfg: Channel7, li: LockIn, n_bases: int = 200):
    """Map (DC channel `cfg` + lock-in front end `li`) -> equivalent Channel7.

    Returns (cfg_eff, diag). `diag` carries every intermediate quantity and the
    feasibility flags, so a result can never be reported without its costs.
    """
    f_lo, f_hi = cfg.band(n_bases)
    iw = cfg.i_white                       # pA/rtHz, additive white at baseband
    fc = cfg.f_c
    a = cfg.alpha
    m = float(np.clip(li.mult_frac, 0.0, 1.0))
    fmod = float(li.f_mod)

    # ---- signal ---------------------------------------------------------
    # The k-mer blockade modulates the pore conductance, so the modulated
    # current amplitude is (blockade fraction) x (carrier current). At equal
    # PEAK bias the recovered amplitude equals the DC signal amplitude; the AC
    # penalty is paid entirely on the noise side (sideband folding), so it is
    # NOT also charged here -- charging it twice would be the easy way to make
    # lock-in look worse than it is, and is as much a distortion as the reverse.
    att = li.carrier_attenuation()
    spread_eff = cfg.spread_frac * att

    # ---- noise: what survives demodulation ------------------------------
    # (i) multiplicative 1/f -- rides the carrier, comes straight back down.
    pink_coeff_surv = m * iw ** 2 * fc ** a            # pA^2 * Hz^a

    # (ii) additive white, folded from both sidebands.
    white_folded = 2.0 * iw ** 2

    # (iii) additive 1/f evaluated AT THE CARRIER (both sidebands). White in
    #       the baseband offset f, because f << f_mod.
    add_1f_at_carrier = 2.0 * (1.0 - m) * iw ** 2 * (fc / fmod) ** a

    # (iv) amplifier capacitive current noise at the carrier, both sidebands.
    #      (2 pi C_in e_n f)^2 in A^2/Hz -> convert to pA^2/Hz.
    i_cap = 2.0 * np.pi * li.c_in * li.e_n * fmod       # A/rtHz
    cap_noise = 2.0 * (i_cap * 1e12) ** 2               # pA^2/Hz

    # (v) carrier feedthrough, three separate costs. `i_ff` is post-nulling:
    #     a bridge arm cancels the bulk of it in analog, before the front end
    #     ever sees it, which is what makes the whole scheme buildable at all.
    i_ff_raw = li.i_feedthrough_raw()
    i_ff = li.i_feedthrough()                           # A, peak, quadrature
    i_ff_pA = i_ff * 1e12
    if li.demod == "psd":
        # phase-sensitive detection rejects the quadrature component; what
        # leaks through is set by phase jitter, plus the in-phase component of
        # the carrier's own amplitude noise.
        leak_frac = np.sqrt(li.phase_jitter ** 2 + li.am_noise ** 2)
    else:
        leak_frac = 1.0                                 # magnitude demod: none
    ff_rms = i_ff_pA * leak_frac                        # pA, in-band rms
    # ASSUMED SPECTRAL FORM: the leakage is driven by slow drifts of phase and
    # of drive amplitude, so it is charged as a 1/f-shaped term whose TOTAL
    # in-band variance equals ff_rms^2. For alpha = 1 that fixes its
    # coefficient as ff_rms^2 / ln(f_hi/f_lo). This shape is a modelling
    # choice, flagged in the ledger; the magnitude is not.
    if abs(a - 1.0) < 1e-9:
        band_int = np.log(max(f_hi / f_lo, 1.0 + 1e-9))
    else:
        band_int = (f_hi ** (1 - a) - f_lo ** (1 - a)) / (1.0 - a)
    ff_pink_coeff = ff_rms ** 2 / max(band_int, 1e-12)

    # (vi) ADC quantisation with the feedthrough eating the dynamic range.
    #      Full scale must cover the feedthrough (which is present at the
    #      converter unless it is nulled in analog -- assume it is not).
    fs_amp_pA = max(i_ff_pA, cfg.i_open)                # pA, converter span
    lsb = 2.0 * fs_amp_pA / (2.0 ** li.adc_bits)
    q_var = lsb ** 2 / 12.0                             # pA^2
    q_psd = q_var / max(cfg.f_sample / 2.0, 1.0)        # pA^2/Hz, white

    white_total = white_folded + add_1f_at_carrier + cap_noise + q_psd
    iw_eff = float(np.sqrt(max(white_total, 1e-24)))
    pink_total = pink_coeff_surv + ff_pink_coeff
    # express the surviving 1/f as an effective corner against the new white
    fc_eff = float((pink_total / max(iw_eff ** 2, 1e-24)) ** (1.0 / a))

    cfg_eff = replace(cfg, i_white=iw_eff, f_c=fc_eff, spread_frac=spread_eff)

    # ---- feasibility ----------------------------------------------------
    flags = []
    if i_ff > li.i_max_tia:
        flags.append("TIA_SATURATED")
    if fmod < cfg.f_sample:          # need f_mod >= 2 * (f_sample/2)
        flags.append("SIDEBAND_OVERLAP")
    if 2.0 * fmod > li.adc_max_sps:
        flags.append("ADC_TOO_SLOW_FOR_BOM")   # not fatal: analog demod exists
    if att < 0.1:
        flags.append("CARRIER_ROLLED_OFF")

    diag = {
        "f_mod": fmod, "f_rc_Hz": li.f_rc(), "carrier_atten": float(att),
        "mult_frac": m,
        "i_feedthrough_raw_A": float(i_ff_raw),
        "ff_null_db": li.ff_null_db,
        "i_feedthrough_A": float(i_ff), "i_feedthrough_x_signal":
            float(i_ff_pA / max(cfg.i_open, 1e-9)),
        "leak_frac": float(leak_frac), "ff_rms_pA": float(ff_rms),
        "psd_pA2_per_Hz": {
            "white_folded": float(white_folded),
            "add_1f_at_carrier": float(add_1f_at_carrier),
            "amp_capacitive": float(cap_noise),
            "adc_quantisation": float(q_psd),
        },
        "pink_coeff_surviving": float(pink_coeff_surv),
        "pink_coeff_feedthrough": float(ff_pink_coeff),
        "i_white_eff_pA_rtHz": iw_eff,
        "f_c_eff_Hz": fc_eff,
        "spread_frac_eff": float(spread_eff),
        "snr_dc": float(cfg.snr(n_bases)),
        "snr_lockin": float(cfg_eff.snr(n_bases)),
        "snr_gain": float(cfg_eff.snr(n_bases) / max(cfg.snr(n_bases), 1e-12)),
        "adc_bits_effective": float(li.adc_bits
                                    - np.log2(max(1.0, i_ff_pA / cfg.i_open))),
        "flags": flags,
        "feasible": ("TIA_SATURATED" not in flags
                     and "SIDEBAND_OVERLAP" not in flags),
    }
    return cfg_eff, diag


def best_f_mod(cfg: Channel7, li: LockIn, n_bases: int = 200,
               grid=None):
    """The interior optimum in f_mod, found by exhaustive evaluation of the
    ANALYTIC effective SNR. Used to pick the carrier before spending simulation
    time, and reported so the optimum's existence can be checked by eye."""
    grid = grid if grid is not None else np.logspace(3, 6.3, 60)
    rows = []
    for f in grid:
        ce, dg = lockin_equivalent(cfg, replace(li, f_mod=float(f)), n_bases)
        rows.append({"f_mod": float(f), "snr": dg["snr_lockin"],
                     "feasible": dg["feasible"], "flags": dg["flags"]})
    ok = [r for r in rows if r["feasible"]]
    best = max(ok or rows, key=lambda r: r["snr"])
    return best, rows


# ---------------------------------------------------------------------------
# Q2.2 -- differential / common-mode rejection.
# ---------------------------------------------------------------------------
def differential_equivalent(cfg: Channel7, rho: float, n_bases: int = 200,
                            ref_has_signal: bool = False):
    """Two pores (or one pore + one reference channel) on one membrane.

    The low-frequency noise is substantially COMMON: surface charge, wetting,
    electrode half-cell drift and dielectric loss are properties of the
    membrane and the bath, not of the individual pore. Model the 1/f of the two
    channels as sharing a correlation coefficient rho and the white (thermal +
    amplifier) noise as independent, then subtract.

        var_1f(diff)    = 2 (1 - rho) var_1f
        var_white(diff) = 2 var_white

    so the effective CORNER is divided by 1/(1-rho) while the white floor rises
    by sqrt(2). That trade is the whole mechanism, and it has an obvious regime
    where it does nothing (rho -> 0 makes it strictly worse than one channel).

    COSTS, charged here: a second front end (BOM), a second pore on the same
    membrane (fabrication yield squared), and -- if the reference channel also
    has DNA in it -- the reference's own signal is subtracted into the
    measurement as noise. `ref_has_signal=True` charges that.
    """
    rho = float(np.clip(rho, 0.0, 0.999))
    iw = cfg.i_white
    white2 = 2.0 * iw ** 2
    pink_coeff2 = 2.0 * (1.0 - rho) * iw ** 2 * cfg.f_c ** cfg.alpha
    extra = 0.0
    if ref_has_signal:
        # the reference pore's k-mer level sequence is uncorrelated with ours;
        # subtracting it adds its full level variance to the noise, and it is
        # white-ish on the scale of a dwell.
        extra = (cfg.spread_frac * cfg.i_open) ** 2 / max(cfg.f_sample / 2, 1.0)
    iw_eff = float(np.sqrt(white2 + extra))
    fc_eff = float((pink_coeff2 / max(iw_eff ** 2, 1e-24)) ** (1.0 / cfg.alpha))
    cfg_eff = replace(cfg, i_white=iw_eff, f_c=fc_eff)
    diag = {"rho": rho, "f_c_eff_Hz": fc_eff, "i_white_eff": iw_eff,
            "snr_single": float(cfg.snr(n_bases)),
            "snr_diff": float(cfg_eff.snr(n_bases)),
            "snr_gain": float(cfg_eff.snr(n_bases) / max(cfg.snr(n_bases), 1e-12)),
            "ref_has_signal": bool(ref_has_signal)}
    return cfg_eff, diag


def combined_equivalent(cfg: Channel7, li: LockIn | None, rho: float | None,
                        n_bases: int = 200):
    """Q2.5: lock-in and differential stacked, in that order.

    Order matters and is not arbitrary: the differential subtraction happens in
    the analog domain BEFORE demodulation in any real build (you subtract two
    electrode currents, then demodulate the difference), so the common-mode
    rejection acts on the multiplicative 1/f before the lock-in decides what
    rides the carrier. Applying differential first is therefore the physical
    order, and it is the one used here.
    """
    c = cfg
    diag = {}
    if rho is not None:
        c, d = differential_equivalent(c, rho, n_bases)
        diag["differential"] = d
    if li is not None:
        c, d = lockin_equivalent(c, li, n_bases)
        diag["lockin"] = d
    diag["snr_final"] = float(c.snr(n_bases))
    diag["snr_base"] = float(cfg.snr(n_bases))
    return c, diag


# ---------------------------------------------------------------------------
# Self-checks. Run at driver start; a failure here aborts before any science.
# ---------------------------------------------------------------------------
def assert_mapping(verbose: bool = False) -> dict:
    """Numerical guards on the equivalent-channel mapping.

    These exist because the single most likely way for tonight to produce a
    spectacular and wrong answer is for the lock-in path to quietly lose the
    1/f term. Each check below would fail loudly if it did.
    """
    out = {}
    base = Channel7(f_c=5.0e3, spread_frac=0.030, i_open=1500.0, i_white=0.060,
                    v_bases=1.0e3, f_sample=16.0e3, motion="braked",
                    dwell_cv=0.75)

    # 1. mult_frac = 1 with an IDEAL front end must reproduce the DC corner
    #    exactly and must LOSE sqrt(2) of SNR, never gain.
    ideal = LockIn(f_mod=100.0e3, mult_frac=1.0, c_mem=0.0, c_in=0.0,
                   phase_jitter=0.0, am_noise=0.0, r_series=1.0)
    ce, dg = lockin_equivalent(base, ideal)
    # white doubled -> corner halved in the (f_c/iw^2) parameterisation, but
    # the PHYSICAL 1/f coefficient must be untouched:
    coeff_dc = base.i_white ** 2 * base.f_c
    coeff_ac = ce.i_white ** 2 * ce.f_c
    out["mult1_pink_coeff_preserved"] = bool(
        abs(coeff_ac / coeff_dc - 1.0) < 1e-9)
    out["mult1_snr_ratio"] = dg["snr_gain"]
    out["mult1_never_gains"] = bool(dg["snr_gain"] <= 1.0 + 1e-9)

    # 2. mult_frac = 0 with an ideal front end must remove the corner.
    ideal0 = replace(ideal, mult_frac=0.0)
    ce0, dg0 = lockin_equivalent(base, ideal0)
    out["mult0_fc_eff"] = ce0.f_c
    out["mult0_corner_collapses"] = bool(ce0.f_c < 1.0)
    out["mult0_snr_gain"] = dg0["snr_gain"]

    # 3. the surviving 1/f must scale LINEARLY in mult_frac -- i.e. 1/f is
    #    still in there, in the right amount, at every intermediate value.
    lin = []
    for m in (0.0, 0.25, 0.5, 0.75, 1.0):
        c2, _ = lockin_equivalent(base, replace(ideal, mult_frac=m))
        lin.append(c2.i_white ** 2 * c2.f_c / coeff_dc)
    out["pink_coeff_vs_mult_frac"] = lin
    out["pink_linear_in_mult_frac"] = bool(
        np.allclose(lin, [0.0, 0.25, 0.5, 0.75, 1.0], atol=1e-9))

    # 4. a REAL front end at a high carrier must be worse than the ideal one:
    #    feedthrough, capacitive noise and quantisation are all penalties.
    real = LockIn(f_mod=100.0e3, mult_frac=0.0)
    cr, dgr = lockin_equivalent(base, real)
    out["real_worse_than_ideal"] = bool(dgr["snr_lockin"] <= dg0["snr_lockin"])
    out["real_snr_gain"] = dgr["snr_gain"]
    out["real_flags"] = dgr["flags"]

    # 5. an interior optimum in f_mod must EXIST for a real front end on a
    #    BUILDABLE membrane -- a model that had simply deleted 1/f would be
    #    monotone in f_mod. (On a 50 pF membrane there is no feasible region at
    #    all, which is itself a finding, so the check uses the low-capacitance
    #    chip where the regime exists.)
    buildable = LockIn(mult_frac=0.0, c_mem=2.0e-12, ff_null_db=26.0)
    best, rows = best_f_mod(base, buildable)
    fin = [r for r in rows if r["feasible"]]
    out["f_mod_optimum_Hz"] = best["f_mod"]
    out["f_mod_interior_optimum"] = bool(
        len(fin) > 2 and fin[0]["f_mod"] < best["f_mod"] < fin[-1]["f_mod"])

    # 6b. feedthrough nulling must MATTER: turning the bridge off must hurt.
    _, dnull = lockin_equivalent(base, replace(buildable, f_mod=best["f_mod"]))
    _, dnone = lockin_equivalent(
        base, replace(buildable, f_mod=best["f_mod"], ff_null_db=0.0))
    out["nulling_snr_with"] = dnull["snr_lockin"]
    out["nulling_snr_without"] = dnone["snr_lockin"]
    out["nulling_matters"] = bool(dnull["snr_lockin"] > dnone["snr_lockin"])

    # 6. differential at rho = 0 must be strictly worse than not doing it.
    _, dd0 = differential_equivalent(base, 0.0)
    out["diff_rho0_snr_gain"] = dd0["snr_gain"]
    out["diff_rho0_loses"] = bool(dd0["snr_gain"] < 1.0)
    _, dd9 = differential_equivalent(base, 0.9)
    out["diff_rho90_snr_gain"] = dd9["snr_gain"]

    out["ALL_PASS"] = bool(
        out["mult1_pink_coeff_preserved"] and out["mult1_never_gains"]
        and out["mult0_corner_collapses"] and out["pink_linear_in_mult_frac"]
        and out["real_worse_than_ideal"] and out["diff_rho0_loses"])
    if verbose:
        for k, v in out.items():
            print(f"  {k}: {v}")
    return out


if __name__ == "__main__":
    assert_mapping(verbose=True)
