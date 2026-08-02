"""SESSION 7 forward model: same physics as session 6, but in ABSOLUTE UNITS
and with a real noise PSD (corner frequency), simulated at the FULL ADC rate.

Two methodological changes from `channel.py`, both of which session 6 flagged
as limitations of its own:

1. NOISE HAS A CORNER. session 6: 1/f amplitude set by a free `pink_frac` with
   a hand-applied log-bandwidth rescale. Here: S(f) = i_w^2 (1 + (f_c/f)^a),
   integrated honestly over [1/T_read, f_sample/2]. See noise7.py.

2. NO SAMPLE-RATE CAP. session 6 simulated heavily oversampled configurations
   at f_eff = min(f_sample, 16*v) and argued this was exact for white noise and
   "accurate to a log factor" for pink. It is NOT exact for pink, and Part A is
   entirely about pink, so here the trace is generated at the TRUE f_sample and
   then block-averaged. Block-averaging is a real (if crude) anti-alias filter
   and is what a real pipeline does; the 1/f power that survives it survives it
   for the right reason.

   Cost: a 200-base read at v = 30 b/s and 30 kSPS is 200,000 samples. The
   generation is O(n log n) (one rfft) and the decode runs on the decimated
   trace, so this is cheap. `max_samples` still guards the pathological corner.

Everything else -- motion models, level table, OU baseline drift, per-read gain
and offset, median/MAD normalisation, oracle calibration, the HMM -- is
IMPORTED UNCHANGED from session 6 so that any difference in the numbers is
attributable to the two changes above and nothing else.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict, replace

import numpy as np

from .channel import motion_path, normalise_trace, decimate
from .levels import kmer_index, level_table
from .noise7 import NoisePSD, snr_from_physical


@dataclass
class Channel7:
    # ---- level table / window
    w: int = 4
    levelfn: str = "full4"
    rho: float = 0.55

    # ---- kinetics
    v_bases: float = 1.0e4          # translocation rate, bases/s
    motion: str = "braked"          # 'fixed' | 'free' | 'braked' | 'ratchet'
    dwell_cv: float = 1.5
    ratchet_cv: float = 0.6
    p_stay: float = 0.10
    p_skip: float = 0.03
    p_back: float = 0.01

    # ---- acquisition
    f_sample: float = 30.0e3        # ADC rate, samples/s

    # ---- ABSOLUTE signal/noise (the Part A axes)
    i_open: float = 150.0           # open-pore current, pA          [ASSUMED]
    spread_frac: float = 0.08       # k-mer level std / I_open       [ASSUMED]
    i_white: float = 0.05           # pA/sqrt(Hz)                    [ASSUMED]
    f_c: float = 1.0e3              # 1/f corner frequency, Hz       [ASSUMED]
    alpha: float = 1.0              # 1/f exponent

    # ---- analog nuisance (in units of the LEVEL SPREAD, as in session 6)
    drift_sigma: float = 0.05
    drift_tau: float = 1.0
    gain_sigma: float = 0.05
    offset_sigma: float = 0.05

    max_samples: int = 1_200_000

    # ------------------------------------------------------------- derived
    def sigma_level(self) -> float:
        """k-mer level spread in pA."""
        return float(self.spread_frac * self.i_open)

    def psd(self) -> NoisePSD:
        return NoisePSD(self.i_white, self.f_c, self.alpha)

    def samples_per_base(self) -> float:
        return self.f_sample / self.v_bases

    def read_duration(self, n_bases: int) -> float:
        return float(n_bases / max(self.v_bases, 1e-9))

    def band(self, n_bases: int = 200):
        """(f_lo, f_hi) actually observed: read duration to Nyquist."""
        return 1.0 / self.read_duration(n_bases), self.f_sample / 2.0

    def snr(self, n_bases: int = 200) -> float:
        """DERIVED raw SNR at the ADC, before any decimation."""
        f_lo, f_hi = self.band(n_bases)
        return snr_from_physical(self.spread_frac, self.i_open, self.psd(),
                                 f_lo, f_hi)

    def snr_decimated(self, n_bases: int = 200, target_spb: float = 32.0) -> float:
        """SNR after block-averaging down to `target_spb` samples/base -- the
        SNR the decoder actually faces. White noise falls as 1/sqrt(D); 1/f
        power below the new Nyquist is untouched, which is the whole point."""
        f_lo, f_hi = self.band(n_bases)
        spb = self.samples_per_base()
        D = 1.0 if spb <= target_spb else float(np.ceil(spb / target_spb))
        f_hi_eff = max(f_hi / D, f_lo * 1.000001)
        return snr_from_physical(self.spread_frac, self.i_open, self.psd(),
                                 f_lo, f_hi_eff)

    def pink_white_ratio(self, n_bases: int = 200) -> float:
        f_lo, f_hi = self.band(n_bases)
        return self.psd().pink_white_ratio(f_lo, f_hi)

    def pink_frac(self, n_bases: int = 200) -> float:
        f_lo, f_hi = self.band(n_bases)
        return self.psd().pink_frac(f_lo, f_hi)

    def as_dict(self, n_bases: int = 200):
        d = asdict(self)
        d.update(samples_per_base=self.samples_per_base(),
                 sigma_level_pA=self.sigma_level(),
                 snr_raw=self.snr(n_bases),
                 snr_decimated=self.snr_decimated(n_bases),
                 pink_white_ratio=self.pink_white_ratio(n_bases),
                 pink_frac=self.pink_frac(n_bases))
        return d

    # --------------------------------------------------- session-6 adapter
    def as_cfg6(self, n_bases: int = 200):
        """A session-6 ChannelConfig with the equivalent snr / pink_frac, for
        strictly side-by-side runs of the OLD model at the SAME operating
        point. Used only in the model-comparison table."""
        from .channel import ChannelConfig
        return ChannelConfig(
            w=self.w, levelfn=self.levelfn, rho=self.rho,
            v_bases=self.v_bases, f_sample=self.f_sample,
            snr=self.snr(n_bases), pink_frac=self.pink_frac(n_bases),
            motion=self.motion, dwell_cv=self.dwell_cv,
            ratchet_cv=self.ratchet_cv, p_stay=self.p_stay,
            p_skip=self.p_skip, p_back=self.p_back,
            drift_sigma=self.drift_sigma, drift_tau=self.drift_tau,
            gain_sigma=self.gain_sigma, offset_sigma=self.offset_sigma)


def _ou_baseline(n_samp, f_sample, sigma, tau, rng):
    """Bounded Ornstein-Uhlenbeck baseline on a coarse grid, interpolated.
    Identical construction to session 6 (channel.simulate_read)."""
    if sigma <= 0 or n_samp < 2:
        return np.zeros(n_samp)
    tau = max(tau, 1e-9)
    dur = n_samp / f_sample
    n_c = int(np.clip(round(dur / tau * 20) + 2, 2, 20000))
    dtc = dur / (n_c - 1)
    a = float(np.exp(-dtc / tau))
    s = sigma * np.sqrt(max(1e-12, 1 - a * a))
    e = rng.normal(0, s, n_c)
    dc = np.empty(n_c)
    dc[0] = rng.normal(0, sigma)
    for i in range(1, n_c):
        dc[i] = a * dc[i - 1] + e[i]
    return np.interp(np.arange(n_samp), np.linspace(0, n_samp - 1, n_c), dc)


def simulate_read7(bases: np.ndarray, cfg: Channel7, rng,
                   lv: np.ndarray | None = None, return_path: bool = False):
    """One pass of one molecule through the session-7 channel. Trace in pA."""
    if lv is None:
        lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    n_bases = int(bases.shape[0])
    kidx = kmer_index(bases, cfg.w)

    # motion model is imported verbatim from session 6
    from .channel import ChannelConfig
    mcfg = ChannelConfig(w=cfg.w, v_bases=cfg.v_bases, motion=cfg.motion,
                         dwell_cv=cfg.dwell_cv, ratchet_cv=cfg.ratchet_cv,
                         p_stay=cfg.p_stay, p_skip=cfg.p_skip,
                         p_back=cfg.p_back)
    t_edges, pos = motion_path(n_bases, mcfg, rng)
    T_total = float(t_edges[-1])

    n_samp = int(np.floor(T_total * cfg.f_sample))
    truncated = False
    if n_samp > cfg.max_samples:
        n_samp = cfg.max_samples
        truncated = True
    n_samp = max(n_samp, 1)

    t = (np.arange(n_samp) + 0.5) / cfg.f_sample
    step_of_sample = np.searchsorted(t_edges, t, side="right") - 1
    np.clip(step_of_sample, 0, pos.shape[0] - 1, out=step_of_sample)
    pos_of_sample = pos[step_of_sample]
    k_of_sample = kidx[pos_of_sample - (cfg.w - 1)]

    sig_lv = cfg.sigma_level()
    clean = lv[k_of_sample] * sig_lv                     # pA

    noise = cfg.psd().generate(n_samp, cfg.f_sample, rng)             # pA
    drift = _ou_baseline(n_samp, cfg.f_sample, cfg.drift_sigma * sig_lv,
                         cfg.drift_tau, rng)                          # pA
    gain = 1.0 + rng.normal(0, cfg.gain_sigma) if cfg.gain_sigma > 0 else 1.0
    offset = (rng.normal(0, cfg.offset_sigma) * sig_lv
              if cfg.offset_sigma > 0 else 0.0)

    trace = gain * (clean + drift + noise) + offset

    out = {
        "trace": trace.astype(np.float32),
        "n_samples": n_samp,
        "duration_s": T_total,
        "samples_per_base": cfg.samples_per_base(),
        "true_bases": bases,
        "n_bases": n_bases,
        "frac_bases_presented": float(np.unique(pos).shape[0]
                                      / max(1, n_bases - cfg.w + 1)),
        "truncated": truncated,
        "gain": float(gain), "offset": float(offset),
        "sigma_level_pA": sig_lv,
        "snr_raw": cfg.snr(n_bases),
    }
    if return_path:
        out["pos"] = pos
        out["t_edges"] = t_edges
        out["pos_of_sample"] = pos_of_sample
        out["k_of_sample"] = k_of_sample
        out["clean"] = clean.astype(np.float32)
        out["noise"] = noise.astype(np.float32)
        out["drift"] = drift.astype(np.float32)
    return out


def with_snr(cfg: Channel7, snr_target: float, n_bases: int = 200) -> Channel7:
    """Return a copy whose LEVEL SPREAD is set to hit a target raw SNR.
    Used to express the physical grid in session-6-comparable units."""
    from .noise7 import spread_frac_for_snr
    f_lo, f_hi = cfg.band(n_bases)
    sf = spread_frac_for_snr(snr_target, cfg.i_open, cfg.psd(), f_lo, f_hi)
    return replace(cfg, spread_frac=sf)
