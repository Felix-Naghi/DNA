"""SESSION 7 -- a nanopore noise model with an EXPLICIT CORNER FREQUENCY.

Session 6's channel had no corner frequency. Its 1/f component was a pure
1/f-shaped series whose total variance was a free parameter (`pink_frac`),
rescaled by a log-bandwidth factor. That is enough to show 1/f *hurts*, but it
cannot answer "at what corner frequency does the conclusion flip", because the
corner was never represented.

Here the noise is specified the way a bench measurement specifies it -- as a
current-noise POWER SPECTRAL DENSITY in absolute units:

    S_I(f) = i_w^2 * (1 + (f_c / f)^alpha)          [pA^2 / Hz]

  i_w    white current-noise density                [pA / sqrt(Hz)]
  f_c    1/f CORNER FREQUENCY: the frequency at which the 1/f term equals the
         white term. This is THE number Part A sweeps.                  [Hz]
  alpha  1/f exponent (1.0 = pure flicker; solid-state pores are often
         measured at 1.0-1.5).

The variance a system actually sees is the integral of S_I over the band it
observes, [f_lo, f_hi]:

    var = i_w^2 * [ (f_hi - f_lo) + f_c * ln(f_hi/f_lo) ]        (alpha = 1)
    var = i_w^2 * [ (f_hi - f_lo) + f_c^a/(1-a) * (f_hi^(1-a) - f_lo^(1-a)) ]

with f_hi = f_sample/2 (anti-alias) and f_lo = 1/T_read (the read duration --
1/f power below that frequency is indistinguishable from a constant offset and
is absorbed by per-read normalisation).

THE IN-BAND 1/f-TO-WHITE POWER RATIO IS THEREFORE NOT AN INDEPENDENT KNOB.
Given a band, it is a deterministic function of f_c:

    R(f_c) = f_c * ln(f_hi/f_lo) / (f_hi - f_lo)                 (alpha = 1)

Part A sweeps f_c across 1 Hz .. 100 kHz and REPORTS the induced R at every
point, rather than pretending the two are separable. The genuinely independent
second axis is the total noise level relative to the signal, which is what the
k-mer level-spread sweep (A2) varies.

SIGNAL SIDE, in the same absolute units:

    sigma_level = spread_frac * I_open                            [pA]

  I_open       open-pore current                                  [pA]
  spread_frac  std of the 4^w k-mer level table as a FRACTION of the open-pore
               current. This is the physically interpretable form Part A2 asks
               for, and it is directly measurable on a bench.

SNR is then DERIVED, not assumed:

    snr = sigma_level / sqrt(var_noise_in_band)

Literature-plausible anchors (ASSUMED, marked as such everywhere):
  I_open       150 pA   protein pore, ~180 mV, ~0.4 M KCl (ONT-like).
                        Solid-state pores run 1-10 nA but with proportionally
                        larger noise, so spread_frac is the portable axis.
  i_w          0.05 pA/sqrt(Hz)  integrated CMOS front end. (Axopatch-class
                        headstages on solid-state pores measure ~0.1; the ONT
                        ASIC is better than that in-band.)
  f_c          1 Hz - 100 kHz. Protein pores in a lipid/triblock membrane are
                        low-noise, corners of order 10-100 Hz. Solid-state
                        SiN pores are notoriously flicker-dominated with
                        corners reported from ~1 kHz to >10 kHz, improving by
                        an order of magnitude with surface treatment / thick
                        dielectric / low-capacitance membranes.
  spread_frac  0.01 - 0.20. ONT k-mer tables span ~40-60 pA of a ~150-200 pA
                        open pore -> std across k-mers ~0.05-0.10 of I_open.
                        Solid-state pores with a thicker sensing volume have
                        far lower relative modulation, hence the low end.

With the defaults (I_open 150, spread_frac 0.08, i_w 0.05, f_c 1 kHz,
f_hi = 15 kHz), sigma_level = 12 pA and the in-band noise is ~5.6 pA
-> snr ~ 2.1, i.e. the same order as session 6's baseline SNR 3. The two
parameterisations are deliberately anchored to each other so the phase diagram
can be read against session 6's tables.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class NoisePSD:
    """Current-noise PSD  S(f) = i_w^2 (1 + (f_c/f)^alpha)  in pA^2/Hz."""
    i_white: float = 0.05      # pA/sqrt(Hz)
    f_c: float = 1.0e3         # Hz  -- the corner. 0 disables the 1/f term.
    alpha: float = 1.0

    # ---------------------------------------------------------------- band
    def var_in_band(self, f_lo: float, f_hi: float) -> float:
        """Analytic integral of S(f) over [f_lo, f_hi], in pA^2."""
        f_lo = max(float(f_lo), 1e-9)
        f_hi = max(float(f_hi), f_lo * (1 + 1e-9))
        white = f_hi - f_lo
        if self.f_c <= 0:
            pink = 0.0
        elif abs(self.alpha - 1.0) < 1e-9:
            pink = self.f_c * np.log(f_hi / f_lo)
        else:
            a = self.alpha
            pink = self.f_c ** a / (1.0 - a) * (f_hi ** (1 - a) - f_lo ** (1 - a))
        return float(self.i_white ** 2 * (white + pink))

    def sigma_in_band(self, f_lo: float, f_hi: float) -> float:
        return float(np.sqrt(self.var_in_band(f_lo, f_hi)))

    def pink_white_ratio(self, f_lo: float, f_hi: float) -> float:
        """In-band 1/f power / white power. Derived from f_c, not free."""
        f_lo = max(float(f_lo), 1e-9)
        f_hi = max(float(f_hi), f_lo * (1 + 1e-9))
        white = f_hi - f_lo
        if self.f_c <= 0:
            return 0.0
        if abs(self.alpha - 1.0) < 1e-9:
            pink = self.f_c * np.log(f_hi / f_lo)
        else:
            a = self.alpha
            pink = self.f_c ** a / (1.0 - a) * (f_hi ** (1 - a) - f_lo ** (1 - a))
        return float(pink / white)

    def pink_frac(self, f_lo: float, f_hi: float) -> float:
        """Fraction of in-band noise VARIANCE that is 1/f -- session 6's
        `pink_frac`, here a derived quantity. Lets the two models be compared."""
        r = self.pink_white_ratio(f_lo, f_hi)
        return float(r / (1.0 + r))

    # -------------------------------------------------------------- realise
    def generate(self, n: int, f_sample: float, rng) -> np.ndarray:
        """n samples of noise with this PSD, sampled at f_sample. Units: pA.

        Realised by FFT shaping of a white series whose variance is already
        the correct i_w^2 * f_sample/2. Multiplying bin k by
        sqrt(1 + (f_c/f_k)^alpha) then gives exactly the target PSD, and by
        Parseval the resulting variance equals var_in_band(f_s/n, f_s/2) --
        i.e. the low-frequency cutoff is the read duration, automatically and
        correctly, with no hand-applied log-bandwidth fudge factor.
        """
        n = int(n)
        sigma_w = self.i_white * np.sqrt(f_sample / 2.0)
        if n < 8 or self.f_c <= 0:
            return rng.normal(0.0, sigma_w, n)
        w = rng.normal(0.0, sigma_w, n)
        X = np.fft.rfft(w)
        f = np.arange(X.shape[0], dtype=np.float64) * (f_sample / n)
        f[0] = f[1]                       # DC gets the f_lo = 1/T gain
        H = np.sqrt(1.0 + (self.f_c / f) ** self.alpha)
        return np.fft.irfft(X * H, n=n)


def snr_from_physical(spread_frac: float, i_open: float, psd: NoisePSD,
                      f_lo: float, f_hi: float) -> float:
    """DERIVED signal-to-noise ratio: level spread / in-band noise sigma."""
    return float(spread_frac * i_open / max(psd.sigma_in_band(f_lo, f_hi), 1e-12))


def spread_frac_for_snr(snr: float, i_open: float, psd: NoisePSD,
                        f_lo: float, f_hi: float) -> float:
    """Inverse of `snr_from_physical` -- the level spread a target SNR needs."""
    return float(snr * psd.sigma_in_band(f_lo, f_hi) / max(i_open, 1e-12))
