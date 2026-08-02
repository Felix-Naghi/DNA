"""PART 1 -- forward model with a TIME AXIS: genome -> sampled current trace.

The old symbolic model emitted one symbol per base and therefore could not
represent registry at all. This one has an explicit clock:

    bases --(motion model: dwell times)--> position(t) --(level table)-->
    current(t) --(ADC at f_sample, + noise/drift/gain)--> trace[n]

Central derived quantity, printed everywhere:

    samples_per_base = f_sample / v_bases

MOTION MODELS
  fixed    deterministic dwell 1/v (used only for the w=1 equivalence gate)
  free     Poissonian/diffusive translocation, no motor: dwell ~ Exp(1/v),
           i.e. dwell CV = 1. Strictly forward (see R-ORDER, Part 2a).
  braked   free but viscously slowed; the slowdown itself is expressed by a
           lower v_bases, and braking is modelled as ADDED dwell variance:
           dwell ~ Gamma(mean 1/v, CV = dwell_cv, default 1.5).
  ratchet  enzyme-like discrete stepping. Each step is a Gamma-distributed
           interval (CV = 0.6, enzymes are more regular than free diffusion)
           and each step advances by
               +1 with prob 1-p_stay-p_skip-p_back
                0 with prob p_stay      (re-reads the same k-mer)
               +2 with prob p_skip      (a base is never presented)
               -1 with prob p_back      (back-step, k-mer re-presented)
           Defaults p_stay=0.10, p_skip=0.03, p_back=0.01 -- literature-plausible
           for ONT-style helicase ratcheting (published basecaller state models
           carry stay probabilities of order 5-15% and skip of order 2-5%; the
           exact values are a documented modelling choice, swept in Part 8/RO2).
           The step RATE is set so the NET base rate equals v_bases:
               net_advance = 1 - p_stay + p_skip - p_back
               step_rate   = v_bases / net_advance
           so RATCHET and BRAKED can be compared at MATCHED effective rate
           (this is exactly outlet RO2).

NOISE
  Gaussian white + 1/f pink, split by pink_frac (fraction of noise VARIANCE
  that is pink AT THE REFERENCE RATE f_ref = 30 kSPS). Total sigma at f_ref is
  1/snr, since the level table has unit spread by construction. Bandwidth
  scaling is applied to each component with its own physics:

      white:  variance is proportional to bandwidth ->  sigma_w(f) = sigma_w(f_ref) * sqrt(f/f_ref)
      pink :  1/f power per decade is constant      ->  sigma_p(f) = sigma_p(f_ref)

  This is the physically honest convention -- it is what makes "buy a faster
  ADC" a non-trivial trade rather than free accuracy, and it has an exact and
  useful consequence: block-averaging D samples of an f-rate trace gives
  EXACTLY the white-noise variance of an (f/D)-rate trace. Simulating a heavily
  oversampled configuration at a capped rate is therefore not an approximation
  for the white component and is accurate to a log factor for the pink one
  (see evaluate.SPB_CAP). Set bandwidth_scaled=False for the fixed-sigma
  sensitivity check.

READ-LEVEL NUISANCE
  per-read gain ~ N(1, gain_sigma), offset ~ N(0, offset_sigma), and a slow
  baseline modelled as an Ornstein-Uhlenbeck process with stationary std
  drift_sigma (default 0.05 = 5% of the k-mer level spread) and correlation
  time drift_tau (default 1 s). These are analog-front-end properties,
  INDEPENDENT of the registry question, so their effect is swept and reported
  separately rather than being allowed to masquerade as a registry limit.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict, field

import numpy as np

from .levels import kmer_index, level_table


@dataclass
class ChannelConfig:
    w: int = 4
    levelfn: str = "full4"          # 'sw' | 'swpos' | 'full4'
    rho: float = 0.55               # non-additive weight of the level table
    v_bases: float = 1e4            # translocation rate, bases/s  (SWEEP VAR)
    f_sample: float = 30e3          # ADC rate, samples/s
    snr: float = 3.0                # level spread / noise sigma @ f_ref
    pink_frac: float = 0.30         # fraction of noise VARIANCE that is 1/f
    bandwidth_scaled: bool = True
    f_ref: float = 30e3
    motion: str = "braked"          # 'fixed' | 'free' | 'braked' | 'ratchet'
    dwell_cv: float = 1.5           # braked dwell CV
    ratchet_cv: float = 0.6         # ratchet step-interval CV
    p_stay: float = 0.10
    p_skip: float = 0.03
    p_back: float = 0.01
    drift_sigma: float = 0.05       # stationary std of the OU baseline
    drift_tau: float = 1.0          # OU correlation time, seconds
    gain_sigma: float = 0.05
    offset_sigma: float = 0.05
    max_samples: int = 400_000      # safety cap per read

    def samples_per_base(self) -> float:
        return self.f_sample / self.v_bases

    def sigma_components(self):
        """(sigma_white, sigma_pink) at this sample rate."""
        tot = 1.0 / self.snr
        sw = tot * np.sqrt(1.0 - self.pink_frac)
        sp = tot * np.sqrt(self.pink_frac)
        if self.bandwidth_scaled:
            sw *= np.sqrt(self.f_sample / self.f_ref)
        return float(sw), float(sp)

    def noise_sigma(self) -> float:
        sw, sp = self.sigma_components()
        return float(np.sqrt(sw ** 2 + sp ** 2))

    def net_advance(self) -> float:
        if self.motion == "ratchet":
            return 1.0 - self.p_stay + self.p_skip - self.p_back
        return 1.0

    def as_dict(self):
        d = asdict(self)
        d["samples_per_base"] = self.samples_per_base()
        d["noise_sigma"] = self.noise_sigma()
        return d


def gamma_dwells(n, mean, cv, rng):
    """Gamma dwell times with given mean and coefficient of variation."""
    if cv <= 1e-9:
        return np.full(n, mean)
    shape = 1.0 / cv ** 2
    return rng.gamma(shape, mean / shape, size=n)


def motion_path(n_bases, cfg: ChannelConfig, rng):
    """Generate the translocation trajectory.

    Returns (t_edges, pos) where pos[i] is the index of the NEWEST base in the
    constriction during [t_edges[i], t_edges[i+1]).  pos starts at w-1 and the
    walk ends when pos reaches n_bases-1.
    """
    w = cfg.w
    start = w - 1
    end = n_bases - 1
    if cfg.motion in ("fixed", "free", "braked"):
        n_steps = end - start
        mean = 1.0 / cfg.v_bases
        if cfg.motion == "fixed":
            dw = np.full(n_steps + 1, mean)
        elif cfg.motion == "free":
            dw = gamma_dwells(n_steps + 1, mean, 1.0, rng)      # exponential
        else:
            dw = gamma_dwells(n_steps + 1, mean, cfg.dwell_cv, rng)
        pos = np.arange(start, end + 1, dtype=np.int64)
        t_edges = np.concatenate([[0.0], np.cumsum(dw)])
        return t_edges, pos
    if cfg.motion == "ratchet":
        p1 = 1.0 - cfg.p_stay - cfg.p_skip - cfg.p_back
        if p1 <= 0:
            raise ValueError("ratchet step probabilities exceed 1")
        step_rate = cfg.v_bases / cfg.net_advance()
        mean = 1.0 / step_rate
        # generous over-allocation, then trim at the first arrival at `end`
        n_alloc = int(max(16, (end - start) / max(cfg.net_advance(), 1e-3) * 2 + 64))
        moves = rng.choice(np.array([0, 1, 2, -1]), size=n_alloc,
                           p=[cfg.p_stay, p1, cfg.p_skip, cfg.p_back])
        pos = start + np.concatenate([[0], np.cumsum(moves)])
        pos = np.clip(pos, start, end)   # cannot un-thread, cannot overrun
        hit = np.flatnonzero(pos >= end)
        cut = (hit[0] + 1) if hit.size else pos.shape[0]
        pos = pos[:cut]
        dw = gamma_dwells(pos.shape[0], mean, cfg.ratchet_cv, rng)
        t_edges = np.concatenate([[0.0], np.cumsum(dw)])
        return t_edges, pos
    raise ValueError(f"unknown motion {cfg.motion!r}")


def pink_noise(n, rng):
    """Unit-variance 1/f noise via FFT shaping (amplitude ~ 1/sqrt(f))."""
    if n < 4:
        return rng.normal(0, 1, n)
    x = rng.normal(0, 1, n)
    X = np.fft.rfft(x)
    f = np.arange(X.shape[0], dtype=np.float64)
    f[0] = 1.0
    X = X / np.sqrt(f)
    y = np.fft.irfft(X, n=n)
    s = y.std()
    return y / (s if s > 1e-12 else 1.0)


def simulate_read(bases: np.ndarray, cfg: ChannelConfig, rng,
                  lv: np.ndarray | None = None, return_path: bool = False):
    """Simulate one pass of one molecule.

    bases : int8 codes 0..3, the TRUE sequence (ground truth)
    Returns dict with the sampled trace and bookkeeping.
    """
    if lv is None:
        lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    n_bases = int(bases.shape[0])
    kidx = kmer_index(bases, cfg.w)             # index j <-> newest base j+w-1

    t_edges, pos = motion_path(n_bases, cfg, rng)
    T_total = float(t_edges[-1])
    n_samp = int(np.floor(T_total * cfg.f_sample))
    truncated = False
    if n_samp > cfg.max_samples:
        n_samp = cfg.max_samples
        truncated = True
    if n_samp < 1:
        n_samp = 1
    t = (np.arange(n_samp) + 0.5) / cfg.f_sample
    step_of_sample = np.searchsorted(t_edges, t, side="right") - 1
    np.clip(step_of_sample, 0, pos.shape[0] - 1, out=step_of_sample)
    pos_of_sample = pos[step_of_sample]
    k_of_sample = kidx[pos_of_sample - (cfg.w - 1)]

    clean = lv[k_of_sample]

    sig_w, sig_p = cfg.sigma_components()
    noise = sig_w * rng.normal(0, 1, n_samp)
    if sig_p > 0:
        # 1/f noise has a FIXED PSD, not a fixed total variance: its variance
        # over a band is proportional to ln(f_hi/f_lo). pink_noise() returns a
        # unit-variance series over whatever band is simulated, so widening the
        # band at constant total variance would wrongly move power down into
        # the low frequencies that survive per-base averaging. Rescale by the
        # log-bandwidth ratio against the reference rate, keeping f_lo = 1/T
        # (the read duration) fixed.
        n_ref = max(4.0, n_samp * cfg.f_ref / cfg.f_sample)
        band = np.log(max(2.0, n_samp / 2.0)) / np.log(max(2.0, n_ref / 2.0))
        noise = noise + sig_p * np.sqrt(band) * pink_noise(n_samp, rng)

    drift = np.zeros(n_samp)
    if cfg.drift_sigma > 0:
        # Ornstein-Uhlenbeck baseline: a real analog baseline wanders within a
        # bounded range with a finite correlation time, it does not random-walk
        # without limit. An unbounded walk would make slow reads arbitrarily
        # bad purely as an artifact of read duration.
        # The baseline is slow (tau ~ 1 s) compared with the sample interval,
        # so the OU process is generated on a COARSE grid (>= 20 points per
        # correlation time) and interpolated. Pure numpy: importing
        # scipy.signal into every worker process is expensive in memory.
        tau = max(cfg.drift_tau, 1e-9)
        dur = n_samp / cfg.f_sample
        n_c = int(np.clip(round(dur / tau * 20) + 2, 2, 20000))
        dtc = dur / (n_c - 1)
        a = float(np.exp(-dtc / tau))
        s = cfg.drift_sigma * np.sqrt(max(1e-12, 1 - a * a))
        e = rng.normal(0, s, n_c)
        dc = np.empty(n_c)
        dc[0] = rng.normal(0, cfg.drift_sigma)     # start from stationarity
        for i in range(1, n_c):
            dc[i] = a * dc[i - 1] + e[i]
        drift = np.interp(np.arange(n_samp), np.linspace(0, n_samp - 1, n_c), dc)
    gain = 1.0 + rng.normal(0, cfg.gain_sigma) if cfg.gain_sigma > 0 else 1.0
    offset = rng.normal(0, cfg.offset_sigma) if cfg.offset_sigma > 0 else 0.0

    trace = gain * (clean + drift + noise) + offset

    # bases actually PRESENTED to the pore (a skipped base is never seen)
    seen = np.unique(pos)
    out = {
        "trace": trace.astype(np.float32),
        "n_samples": n_samp,
        "duration_s": T_total,
        "samples_per_base": cfg.samples_per_base(),
        "true_bases": bases,
        "n_bases": n_bases,
        "frac_bases_presented": float(seen.shape[0] / max(1, n_bases - cfg.w + 1)),
        "truncated": truncated,
        "gain": float(gain), "offset": float(offset),
    }
    if return_path:
        out["pos"] = pos
        out["t_edges"] = t_edges
        out["pos_of_sample"] = pos_of_sample
        out["k_of_sample"] = k_of_sample
        out["clean"] = clean.astype(np.float32)
    return out


def normalise_trace(x: np.ndarray) -> np.ndarray:
    """Median/MAD normalisation -- the standard nanopore fix for per-read gain
    and offset. Decoders see only this, never the true gain/offset."""
    med = np.median(x)
    mad = np.median(np.abs(x - med))
    scale = 1.4826 * mad
    if scale < 1e-9:
        scale = x.std() + 1e-9
    return (x - med) / scale


def detrend(x: np.ndarray, spb: float, win_bases: float = 60.0):
    """Remove slow baseline wander with a piecewise-median baseline.

    Standard nanopore practice: the analog baseline drifts on timescales far
    longer than one base, so a running median over ~`win_bases` bases is signal
    -free (k-mer levels average to a constant over that many bases) but tracks
    the drift. Without this the decoder pays for drift by over-segmenting --
    and the penalty grows with the number of samples, which would make a faster
    ADC look harmful for the wrong reason.
    """
    n = x.shape[0]
    win = int(max(64, min(n, round(win_bases * max(spb, 1.0)))))
    if n < 2 * win:
        return x - np.median(x)
    nb = n // win
    centers = np.arange(nb) * win + win // 2
    meds = np.array([np.median(x[i * win:(i + 1) * win]) for i in range(nb)])
    base = np.interp(np.arange(n), centers, meds)
    return x - base


def decimate(x: np.ndarray, spb: float, target_spb: float = 16.0):
    """Block-mean the trace down towards `target_spb` samples per base.

    Under white noise the block mean is a sufficient statistic for a segment,
    so this loses nothing while cutting decode cost by the decimation factor;
    correlated (pink) noise is carried through the averaging faithfully because
    we average the ACTUAL noisy samples rather than re-deriving sigma.
    Returns (x_dec, spb_dec, factor).
    """
    factor = int(max(1, np.floor(spb / target_spb)))
    if factor <= 1:
        return x, spb, 1
    n = (x.shape[0] // factor) * factor
    if n < factor:
        return x, spb, 1
    xd = x[:n].reshape(-1, factor).mean(axis=1)
    return xd.astype(np.float32), spb / factor, factor
