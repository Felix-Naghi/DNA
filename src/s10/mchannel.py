"""A TRUE MULTIPLICATIVE-NOISE NANOPORE CHANNEL, and the ratiometric front ends.

=============================================================================
WHY THIS FILE HAD TO EXIST
=============================================================================
Sessions 6-9 all simulate the trace as

        x(t) = s(t) + n(t)

with s the k-mer level modulation and n an ADDITIVE noise process whose PSD is
i_w^2 (1 + (f_c/f)^a). Session 9's `mult_frac` never entered that simulation:
it was a bookkeeping term inside the lock-in equivalent-baseband MAPPING, which
decided how much 1/f power survived demodulation. It could not decide anything
else, because the simulated trace has no multiplicative structure to exploit or
to fail to exploit. Ratiometric detection is therefore INEXPRESSIBLE in the
session-9 code, and the question the session-10 brief asks cannot be answered
with it.

Here the trace is built the way the physics writes it:

        I(t) = ( I_dc + s(t) ) * ( 1 + delta(t) )  +  n_add(t)

  I_dc      the DC current with the molecule threaded, = I_open * (1 - b)
  s(t)      k-mer level modulation, sigma_level = spread_frac * I_open
  delta(t)  DIMENSIONLESS fractional conductance fluctuation, 1/f-shaped.
            This is Hooge / surface-charge / wetting flicker.
  n_add(t)  additive current noise: amplifier white, amplifier flicker,
            membrane dielectric loss, electrode drift. Independent of I.

=============================================================================
THE CALIBRATION THAT MAKES THE COMPARISON FAIR
=============================================================================
`mult_frac` = m splits the SAME total 1/f power measured on the OPEN PORE:

  multiplicative share   I_open^2 * S_delta(f) = m * i_w^2 * (f_c/f)^a
  additive share         S_add(f) = i_w^2 * (1 + (1-m) * (f_c/f)^a)

so the OPEN-PORE current-noise PSD is i_w^2 (1 + (f_c/f)^a) for EVERY m. Any
difference between two values of m is therefore a difference of noise TYPE, not
of noise AMOUNT. `selfcheck()` verifies this numerically; if it ever fails the
whole session's comparison is void.

Two consequences fall straight out, and both are load-bearing later:

 1. WITH NO REFERENCE, MULTIPLICATIVE AND ADDITIVE 1/f ARE NEARLY THE SAME
    CHANNEL. At b = 0 the multiplicative term is I_open*delta(t), which is an
    additive 1/f current of exactly the calibrated size; the only genuinely
    multiplicative part is the cross term s(t)*delta(t), whose rms is
    sigma_level*sigma_delta -- about 0.4 pA against 11 pA of noise at the
    session-8 spec. So single-channel accuracy must be almost independent of m.
    That is a PREDICTION of this model and it is tested, not assumed.

 2. THE MULTIPLICATIVE TERM SCALES WITH THE CURRENT THAT CARRIES IT. Deepen the
    blockade and I_dc falls, so the multiplicative noise falls with it while the
    signal (set by sigma_level) does not. This is the mechanism by which a deep-
    blockade pore is intrinsically protected from Hooge noise, and it has no
    analogue under additive noise.

=============================================================================
A1 -- OPEN PORE vs TRANSLOCATING PORE
=============================================================================
Smeets measured the OPEN pore. With a polymer threaded, the carrier number in
the sensing volume falls roughly with the displaced volume, and Hooge says
S/I^2 = alpha_H/(N_c f), so delta itself GROWS as N_c shrinks:

        delta_blocked = delta_open * (1 - b)^(-p),      p = nc_block_exp

  p = 0    ASSUMED: the fluctuation is a property of the surface, unchanged by
           threading. Multiplicative current noise then falls as (1-b).
  p = 0.5  Hooge carrier-number scaling with N_c proportional to free volume.
           Multiplicative current noise then falls only as sqrt(1-b).
  p = 1.0  pessimistic: the polymer both displaces carriers and adds its own
           fluctuating interaction, so the fractional noise grows as fast as
           the current falls and the multiplicative current noise is FLAT.

Both p = 0 and p = 0.5 are carried through every downstream experiment, and
p = 1.0 is run as the pessimistic bound. Nobody has measured p.

ALL pore parameters here are ASSUMED unless a call site says otherwise.
"""
from __future__ import annotations

from dataclasses import dataclass, replace, asdict

import numpy as np

from src.reg.channel import motion_path, normalise_trace, ChannelConfig
from src.reg.channel7 import Channel7
from src.reg.decoders import oracle_calibration
from src.reg.evaluate7 import decimate_cap, _dec_mean
from src.reg.levels import kmer_index, level_table
from src.reg.noise7 import NoisePSD


# ---------------------------------------------------------------------------
# noise realisation
# ---------------------------------------------------------------------------
def pink_series(n: int, f_sample: float, coeff: float, alpha: float, rng):
    """n samples of a PURE 1/f^alpha process with one-sided PSD coeff / f^alpha.

    Same FFT-shaping construction as `NoisePSD.generate`, with the white term
    removed: a white series of variance sigma_w^2 has one-sided PSD
    sigma_w^2 * 2/f_s, so shaping bin k by H_k gives PSD sigma_w^2*2/f_s*|H_k|^2.
    Setting sigma_w^2 = f_s/2 and H = sqrt(coeff/f^alpha) gives exactly
    coeff/f^alpha. The DC bin takes the f_lo = f_s/n gain, so the low-frequency
    cutoff is the record duration -- automatically and correctly.
    """
    n = int(n)
    if n < 8 or coeff <= 0:
        return np.zeros(n)
    w = rng.normal(0.0, np.sqrt(f_sample / 2.0), n)
    X = np.fft.rfft(w)
    f = np.arange(X.shape[0], dtype=np.float64) * (f_sample / n)
    f[0] = f[1]
    H = np.sqrt(coeff / f ** alpha)
    return np.fft.irfft(X * H, n=n)


def pink_var_in_band(coeff, alpha, f_lo, f_hi):
    if abs(alpha - 1.0) < 1e-9:
        return coeff * np.log(f_hi / f_lo)
    return coeff / (1 - alpha) * (f_hi ** (1 - alpha) - f_lo ** (1 - alpha))


# ---------------------------------------------------------------------------
# the pore
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class MPore:
    """Everything the multiplicative channel needs. All ASSUMED by default."""
    # ---- signal
    i_open: float = 1500.0        # pA, OPEN-pore current
    blockade: float = 0.10        # fraction of I_open removed while threaded
    spread_frac: float = 0.030    # k-mer level std / reference current
    spread_ref: str = "open"      # what spread_frac is a fraction OF.
    #   'open'    sigma_level = spread_frac * I_open. The sessions 6-9
    #             convention. CORRECT ONLY FOR A SHALLOW BLOCKADE: it lets
    #             sigma_level exceed the residual current when the blockade is
    #             deep, which is unphysical (levels would go negative).
    #   'blocked' sigma_level = spread_frac * I_dc. The k-mer modulates the
    #             RESIDUAL conductance, which is what a deep-blockade pore
    #             actually does, and it is the parameterisation in which
    #             published pore numbers are comparable: ONT-class protein
    #             pores run sigma_level/I_blocked ~ 0.10-0.15, solid-state SiN
    #             ~ 0.03. EXTERNAL EVIDENCE for those two ratios; the mapping
    #             itself is ASSUMED.
    # ---- noise, all referred to the OPEN pore
    i_white: float = 0.060        # pA/rtHz additive white floor
    f_c: float = 5000.0           # 1/f corner of the OPEN-pore current noise
    alpha: float = 1.0
    mult_frac: float = 1.0        # share of the 1/f power that is delta
    nc_block_exp: float = 0.0     # A1: delta_blocked = delta_open*(1-b)^-p
    # ---- kinetics / acquisition (session 8 spec defaults)
    v_bases: float = 1.0e3
    f_sample: float = 16.0e3
    dwell_cv: float = 0.75
    motion: str = "braked"
    p_stay: float = 0.10
    p_skip: float = 0.03
    p_back: float = 0.01
    w: int = 4
    levelfn: str = "full4"
    rho_lv: float = 0.55
    drift_sigma: float = 0.05
    drift_tau: float = 1.0
    gain_sigma: float = 0.05
    offset_sigma: float = 0.05

    # ------------------------------------------------------------- derived
    def i_dc(self) -> float:
        return float(self.i_open * (1.0 - self.blockade))

    def sigma_level(self) -> float:
        base = self.i_dc() if self.spread_ref == "blocked" else self.i_open
        return float(self.spread_frac * base)

    def level_headroom(self) -> float:
        """I_dc / sigma_level. Below ~3 the k-mer levels reach zero current and
        the parameterisation has left physics behind. Reported on every row so
        an unphysical point can never be quoted as a result."""
        return float(self.i_dc() / max(self.sigma_level(), 1e-12))

    def physical(self) -> bool:
        return self.level_headroom() >= 3.0

    def delta_coeff(self) -> float:
        """PSD coefficient of delta: S_delta(f) = coeff / f^alpha."""
        return float(self.mult_frac * self.i_white ** 2
                     * self.f_c ** self.alpha / max(self.i_open ** 2, 1e-30))

    def delta_gain_blocked(self) -> float:
        return float((1.0 - self.blockade) ** (-self.nc_block_exp))

    def add_psd(self) -> NoisePSD:
        """Additive noise PSD: white plus the additive share of the flicker."""
        fc_add = self.f_c * (1.0 - self.mult_frac) ** (1.0 / self.alpha)
        return NoisePSD(self.i_white, fc_add, self.alpha)

    def band(self, n_bases=200):
        return self.v_bases / n_bases, self.f_sample / 2.0

    def noise_sigma_in_band(self, n_bases=200):
        """rms of the TOTAL noise the decoder sees, in pA, with the molecule
        in the pore. Additive share + multiplicative share scaled by the
        blockade and by the A1 carrier-number exponent."""
        f_lo, f_hi = self.band(n_bases)
        v_add = self.add_psd().var_in_band(f_lo, f_hi)
        i_eff = self.i_dc() * self.delta_gain_blocked()
        v_mult = i_eff ** 2 * pink_var_in_band(self.delta_coeff(), self.alpha,
                                               f_lo, f_hi)
        return float(np.sqrt(v_add + v_mult))

    def snr(self, n_bases=200) -> float:
        return float(self.sigma_level() / max(self.noise_sigma_in_band(n_bases),
                                              1e-12))

    def as_channel7(self) -> Channel7:
        """The session-7 channel with the SAME kinetics/acquisition, used for
        the decoder's transition model and for cross-checks against session 9.
        Its noise fields are the additive-equivalent ones."""
        return Channel7(
            w=self.w, levelfn=self.levelfn, rho=self.rho_lv,
            v_bases=self.v_bases, motion=self.motion, dwell_cv=self.dwell_cv,
            p_stay=self.p_stay, p_skip=self.p_skip, p_back=self.p_back,
            f_sample=self.f_sample, i_open=self.i_open,
            spread_frac=self.spread_frac, i_white=self.i_white, f_c=self.f_c,
            alpha=self.alpha, drift_sigma=self.drift_sigma,
            drift_tau=self.drift_tau, gain_sigma=self.gain_sigma,
            offset_sigma=self.offset_sigma)


# ---------------------------------------------------------------------------
# the simulation
# ---------------------------------------------------------------------------
def simulate_mult(bases, pore: MPore, rng, lv=None, flank_frac: float = 0.5,
                  kmer_delta_gain=None):
    """One pass of one molecule, with flanking OPEN-PORE segments.

    The flanks are simulated from the SAME delta and additive realisations that
    run through the read, because a 1/f process does not know where the event
    starts. Every reference route below is therefore built from one identical
    noise realisation and the arms differ ONLY in how the reference is formed.
    That is the tightest available control on a comparison of estimators.

    `kmer_delta_gain` (E2): optional array over k-mer indices giving a
    per-k-mer multiplier on the LOCAL delta amplitude, i.e. state-correlated
    multiplicative noise. None = delta independent of the k-mer (the default
    and the null).
    """
    if lv is None:
        lv = level_table(pore.w, pore.levelfn, pore.rho_lv)
    n_bases = int(np.asarray(bases).shape[0])
    kidx = kmer_index(np.asarray(bases, dtype=np.int8), pore.w)

    mcfg = ChannelConfig(w=pore.w, v_bases=pore.v_bases, motion=pore.motion,
                         dwell_cv=pore.dwell_cv, ratchet_cv=0.6,
                         p_stay=pore.p_stay, p_skip=pore.p_skip,
                         p_back=pore.p_back)
    t_edges, pos = motion_path(n_bases, mcfg, rng)
    T = float(t_edges[-1])

    n_in = max(int(np.floor(T * pore.f_sample)), 8)
    n_fl = int(np.floor(n_in * flank_frac))
    n_tot = n_in + 2 * n_fl

    t = (np.arange(n_in) + 0.5) / pore.f_sample
    step = np.clip(np.searchsorted(t_edges, t, side="right") - 1,
                   0, pos.shape[0] - 1)
    pos_s = pos[step]
    k_s = kidx[pos_s - (pore.w - 1)]

    sig_lv = pore.sigma_level()
    s_in = lv[k_s] * sig_lv                                   # pA, zero-mean

    # --- noise, generated once over the whole record --------------------
    delta = pink_series(n_tot, pore.f_sample, pore.delta_coeff(), pore.alpha,
                        rng)
    n_add = pore.add_psd().generate(n_tot, pore.f_sample, rng)

    # --- assemble ---------------------------------------------------------
    i_dc = pore.i_dc()
    dc = np.full(n_tot, pore.i_open)          # open pore in the flanks
    dc[n_fl:n_fl + n_in] = i_dc
    sig = np.zeros(n_tot)
    sig[n_fl:n_fl + n_in] = s_in

    # delta amplitude: open pore in the flanks, A1-scaled while threaded
    dg = np.ones(n_tot)
    dg[n_fl:n_fl + n_in] = pore.delta_gain_blocked()
    if kmer_delta_gain is not None:
        dg[n_fl:n_fl + n_in] *= np.asarray(kmer_delta_gain)[k_s]

    drift = _ou(n_tot, pore.f_sample, pore.drift_sigma * sig_lv,
                pore.drift_tau, rng)
    trace_full = (dc + sig) * (1.0 + dg * delta) + n_add + drift

    gain = 1.0 + rng.normal(0, pore.gain_sigma) if pore.gain_sigma > 0 else 1.0
    offset = (rng.normal(0, pore.offset_sigma) * sig_lv
              if pore.offset_sigma > 0 else 0.0)
    trace_full = gain * trace_full + offset

    return {
        "trace_full": trace_full, "n_in": n_in, "n_fl": n_fl, "n_tot": n_tot,
        "delta": delta, "dg": dg, "gain": gain, "offset": offset,
        "clean_in": s_in, "k_of_sample": k_s, "pos_of_sample": pos_s,
        "sigma_level_pA": sig_lv, "i_dc": i_dc, "i_open": pore.i_open,
        "samples_per_base": pore.f_sample / pore.v_bases,
        "true_bases": np.asarray(bases), "n_bases": n_bases,
        "duration_s": T,
        "frac_bases_presented": float(np.unique(pos).shape[0]
                                      / max(1, n_bases - pore.w + 1)),
    }


def _ou(n, f_sample, sigma, tau, rng):
    if sigma <= 0 or n < 2:
        return np.zeros(n)
    tau = max(tau, 1e-9)
    dur = n / f_sample
    n_c = int(np.clip(round(dur / tau * 20) + 2, 2, 20000))
    a = float(np.exp(-(dur / (n_c - 1)) / tau))
    s = sigma * np.sqrt(max(1e-12, 1 - a * a))
    e = rng.normal(0, s, n_c)
    dc = np.empty(n_c)
    dc[0] = rng.normal(0, sigma)
    for i in range(1, n_c):
        dc[i] = a * dc[i - 1] + e[i]
    return np.interp(np.arange(n), np.linspace(0, n - 1, n_c), dc)


# ---------------------------------------------------------------------------
# B2 -- the four (five) reference routes
# ---------------------------------------------------------------------------
def _runmean(x, win):
    win = int(max(1, win))
    if win <= 1:
        return np.asarray(x, dtype=np.float64)
    k = np.ones(win) / win
    pad = win // 2
    xp = np.concatenate([x[:pad][::-1], x, x[-pad:][::-1]])
    y = np.convolve(xp, k, mode="same")[pad:pad + x.shape[0]]
    return y


def make_reference(route: str, sim: dict, pore: MPore, rng, **kw):
    """Return (ref_pA over the IN-READ samples, cost dict).

    Every route returns a reference on the SAME sample grid as the read, in pA,
    normalised so that a perfect reference equals I_dc*(1+delta) exactly.
    """
    n_fl, n_in = sim["n_fl"], sim["n_in"]
    sl = slice(n_fl, n_fl + n_in)
    full = sim["trace_full"]
    i_dc, i_open = sim["i_dc"], sim["i_open"]
    b = pore.blockade
    cost = {"route": route, "extra_front_ends": 0, "read_len_multiplier": 1.0,
            "usd_extra": 0.0}

    if route == "none":
        return np.full(n_in, i_dc), cost

    if route == "oracle":
        # the unbuildable upper bound: the true delta, simultaneously known.
        # Reported to bound every buildable route; never quoted as achievable.
        return i_dc * (1.0 + sim["dg"][sl] * sim["delta"][sl]), cost

    if route == "interp":
        # (a) FREE. Open-pore current before and after the event, averaged over
        #     the last/first `avg_frac` of each flank, linearly interpolated.
        af = float(kw.get("avg_frac", 0.25))
        m = max(4, int(n_fl * af))
        pre = float(np.mean(full[n_fl - m:n_fl]))
        post = float(np.mean(full[n_fl + n_in:n_fl + n_in + m]))
        r_open = np.linspace(pre, post, n_in)
        return r_open * (1.0 - b), cost

    if route == "refpore":
        # (b) a second pore / reference channel on the same membrane.
        rho = float(np.clip(kw.get("rho", 0.9), 0.0, 0.9999))
        d = sim["delta"][sl]
        d_ind = pink_series(n_in, pore.f_sample, pore.delta_coeff(),
                            pore.alpha, rng)
        d_ref = rho * d + np.sqrt(1.0 - rho ** 2) * d_ind
        n_ref = pore.add_psd().generate(n_in, pore.f_sample, rng)
        cost.update(extra_front_ends=1, usd_extra=185.0)
        return i_dc * (1.0 + d_ref) + (i_dc / i_open) * n_ref, cost

    if route == "twofreq":
        # (c) two carriers, one front end, ratio of the two demodulated
        #     amplitudes. `kappa` is the share of delta common to both
        #     carriers and `s_share` the share of the k-mer signal present at
        #     the reference carrier. For an ohmic pore BOTH are 1.
        kappa = float(kw.get("kappa", 1.0))
        s_share = float(kw.get("s_share", 1.0))
        d = sim["dg"][sl] * sim["delta"][sl]
        n_ref = pore.add_psd().generate(n_in, pore.f_sample, rng)
        cost.update(usd_extra=15.0)
        return (i_dc + s_share * sim["clean_in"]) * (1.0 + kappa * d) + n_ref, cost

    if route == "selfwin":
        # (e) FREE, no hardware: divide by a running mean of the trace itself.
        #     This is the operation report9's ADDITIVE baseline tracking is
        #     often confused with, and it carries the same hazard: the window
        #     mean contains signal, so dividing by it removes signal too.
        win_s = float(kw.get("win_s", 0.02))
        win = int(round(win_s * pore.f_sample))
        return _runmean(full, win)[sl], cost

    if route == "intref":
        # (d) DESIGNED TEMPLATE: every `l_pay` payload bases are followed by
        #     `l_ref` known reference bases whose level is known a priori. The
        #     measured/known ratio at those positions samples delta directly;
        #     interpolate between samples.
        l_pay = int(kw.get("l_pay", 8))
        l_ref = int(kw.get("l_ref", 4))
        per = (l_pay + l_ref) / pore.v_bases          # s between ref samples
        step = max(2, int(round(per * pore.f_sample)))
        idx = np.arange(0, n_in, step)
        # a reference block is a known k-mer: its true level is known, so the
        # measurement there estimates i_dc*(1+delta) directly, averaged over
        # the l_ref bases of the block.
        m = max(2, int(round(l_ref / pore.v_bases * pore.f_sample)))
        est = np.array([np.mean(full[sl][i:i + m]) for i in idx])
        ref = np.interp(np.arange(n_in), idx, est)
        cost.update(read_len_multiplier=(l_pay + l_ref) / l_pay)
        return ref, cost

    raise ValueError(f"unknown reference route {route!r}")


def apply_ratio(sim: dict, ref: np.ndarray, pore: MPore):
    """Form r(t) = I(t)/ref(t) and rescale to pA so the downstream calibration,
    decoder and scoring are byte-for-byte the ones sessions 7-9 used."""
    n_fl, n_in = sim["n_fl"], sim["n_in"]
    x = sim["trace_full"][n_fl:n_fl + n_in]
    ref = np.asarray(ref, dtype=np.float64)
    med = float(np.median(np.abs(ref)))
    ref = np.where(np.abs(ref) < 0.05 * max(med, 1e-9),
                   np.sign(ref) * 0.05 * max(med, 1e-9) + 1e-12, ref)
    return x / ref * sim["i_dc"]


# ---------------------------------------------------------------------------
# decode
# ---------------------------------------------------------------------------
def prepare(sim: dict, x_pA: np.ndarray, pore: MPore, target_spb: float = 32.0):
    """Mirror of `evaluate7.simulate_and_prepare7` on an externally supplied
    trace. Same decimation, same normalisation, same oracle calibration."""
    x, spb, factor = decimate_cap(np.asarray(x_pA, dtype=np.float32),
                                  sim["samples_per_base"], target_spb)
    clean = _dec_mean(sim["clean_in"], factor) / max(sim["sigma_level_pA"], 1e-12)
    xn = normalise_trace(x)
    n = min(xn.shape[0], clean.shape[0])
    sigma, scale, shift = oracle_calibration(xn[:n], clean[:n])
    return {"x": x, "xn": xn, "spb_dec": spb, "dec_factor": factor,
            "sigma_cal": sigma, "scale_cal": scale, "shift_cal": shift,
            "clean_dec": clean, "samples_per_base": sim["samples_per_base"],
            "true_bases": sim["true_bases"], "n_bases": sim["n_bases"],
            "frac_bases_presented": sim["frac_bases_presented"]}


def decode_read(r, pore: MPore, lv, kind="hmm_tuned", st=None):
    from src.reg.s8_decoders2 import decode_variant, prep_stats
    cfg = pore.as_channel7()
    st = st if st is not None else prep_stats(r)
    return decode_variant(r, cfg, lv, kind, st, None)


# ---------------------------------------------------------------------------
# lock-in composition (B4)
# ---------------------------------------------------------------------------
def with_lockin(pore: MPore, li_kw: dict, n_bases: int = 200):
    """Compose the session-9 lock-in front end with the multiplicative channel.

    The lock-in mapping is imported UNCHANGED from `src.auto.lockin` and applied
    to the ADDITIVE part of the channel only, with its own `mult_frac` set to 0
    -- because in this model the multiplicative part is not a PSD term at all,
    it is delta(t), and delta rides the carrier and demodulates straight back
    down untouched. That is the physically correct composition: the lock-in
    acts on n_add, and does nothing whatever to delta.

    Returns a new MPore whose additive noise is the demodulated one and whose
    level spread carries the carrier roll-off, with delta unchanged.
    """
    from src.auto.lockin import LockIn, lockin_equivalent
    add = pore.add_psd()
    cfg = pore.as_channel7()
    cfg = replace(cfg, i_white=add.i_white, f_c=add.f_c)
    li = LockIn(**{**li_kw, "mult_frac": 0.0})
    cfg_eff, diag = lockin_equivalent(cfg, li, n_bases)
    # cfg_eff.i_white / f_c now describe the demodulated ADDITIVE noise.
    # Re-express as an MPore: keep delta's coefficient exactly as it was, which
    # means keeping mult_frac*i_white^2*f_c^a invariant while i_white changes.
    coeff = pore.delta_coeff()
    new_iw = float(cfg_eff.i_white)
    new_fc_add = float(cfg_eff.f_c)
    # store delta by solving mult_frac' * new_iw^2 * f_c'^a == coeff with the
    # SAME reported f_c: we keep f_c and set mult_frac' accordingly.
    fc_keep = pore.f_c
    mf_new = coeff * pore.i_open ** 2 / max(new_iw ** 2 * fc_keep ** pore.alpha,
                                            1e-30)
    p2 = replace(pore, i_white=new_iw, f_c=fc_keep, mult_frac=mf_new,
                 spread_frac=float(cfg_eff.spread_frac))
    # the additive corner after demodulation is new_fc_add, which is NOT
    # f_c*(1-mult_frac'): carry it explicitly.
    return p2, new_fc_add, diag


@dataclass(frozen=True)
class MPoreLI(MPore):
    """MPore with an explicitly overridden additive corner (post-demodulation)."""
    fc_add_override: float = -1.0

    def add_psd(self) -> NoisePSD:
        if self.fc_add_override >= 0:
            return NoisePSD(self.i_white, self.fc_add_override, self.alpha)
        return super().add_psd()


def lockin_pore(pore: MPore, li_kw: dict, n_bases: int = 200):
    p2, fc_add, diag = with_lockin(pore, li_kw, n_bases)
    d = asdict(p2)
    d["fc_add_override"] = fc_add
    return MPoreLI(**d), diag


# ---------------------------------------------------------------------------
# self-checks. Run before any science; a failure aborts the session.
# ---------------------------------------------------------------------------
def selfcheck(verbose=False):
    out = {}
    rng = np.random.default_rng(20251337)
    base = MPore()
    f_lo, f_hi = base.band(200)

    # 1. total OPEN-PORE noise power must be invariant in mult_frac.
    tot = []
    for m in (0.0, 0.25, 0.5, 0.75, 1.0):
        p = replace(base, mult_frac=m, blockade=0.0, nc_block_exp=0.0)
        tot.append(p.noise_sigma_in_band(200))
    out["open_pore_noise_vs_mult_frac"] = tot
    out["noise_power_invariant"] = bool(
        np.allclose(tot, tot[0], rtol=1e-9))

    # 2. the realised delta must have the PSD it claims: check the in-band
    #    variance of a long realisation against the analytic integral.
    n = 2 ** 18
    fs = base.f_sample
    d = pink_series(n, fs, base.delta_coeff(), 1.0, rng)
    var_emp = float(np.var(d))
    var_an = pink_var_in_band(base.delta_coeff(), 1.0, fs / n, fs / 2)
    out["delta_var_empirical"] = var_emp
    out["delta_var_analytic"] = var_an
    out["delta_psd_correct"] = bool(abs(var_emp / var_an - 1.0) < 0.15)

    # 3. the realised TRACE noise must match the analytic sigma, at m=0 and m=1.
    for m in (0.0, 1.0):
        p = replace(base, mult_frac=m, blockade=0.0)
        nn = 2 ** 16
        dd = pink_series(nn, fs, p.delta_coeff(), 1.0, rng)
        aa = p.add_psd().generate(nn, fs, rng)
        emp = float(np.std(p.i_open * dd + aa))
        an = float(np.sqrt(p.add_psd().var_in_band(fs / nn, fs / 2)
                           + p.i_open ** 2
                           * pink_var_in_band(p.delta_coeff(), 1.0,
                                              fs / nn, fs / 2)))
        out[f"trace_sigma_m{int(m)}_emp"] = emp
        out[f"trace_sigma_m{int(m)}_analytic"] = an
        out[f"trace_sigma_m{int(m)}_ok"] = bool(abs(emp / an - 1) < 0.15)

    # 4. deepening the blockade must scale the MULTIPLICATIVE current noise as
    #    (1-b)^(1-p) exactly. Checked on the multiplicative term in isolation,
    #    NOT on the total: `i_white` cannot be used to suppress the additive
    #    floor here because delta's coefficient is defined FROM i_white, so
    #    lowering it scales both terms together.
    row, ok4 = {}, True
    for pexp in (0.0, 0.5, 1.0):
        v = []
        for b in (0.0, 0.5, 0.9):
            p = replace(base, mult_frac=1.0, blockade=b, nc_block_exp=pexp)
            i_eff = p.i_dc() * p.delta_gain_blocked()
            v.append(float(i_eff * np.sqrt(pink_var_in_band(
                p.delta_coeff(), 1.0, f_lo, f_hi))))
        row[str(pexp)] = v
        for b, got in zip((0.0, 0.5, 0.9), v):
            want = v[0] * (1 - b) ** (1 - pexp)
            ok4 &= abs(got / want - 1) < 1e-9
    out["mult_noise_pA_vs_blockade"] = row
    out["blockade_scaling_exact"] = bool(ok4)
    out["blockade_helps_at_p0"] = bool(row["0.0"][2] < row["0.0"][0] * 0.11)
    out["blockade_flat_at_p1"] = bool(abs(row["1.0"][2] / row["1.0"][0] - 1)
                                      < 1e-9)

    # 5. a PERFECT (oracle) reference must remove essentially all of delta,
    #    and the 'none' route must not.
    lv = level_table(base.w, base.levelfn, base.rho_lv)
    bases = rng.integers(0, 4, 200).astype(np.int8)
    p = replace(base, mult_frac=1.0, blockade=0.10, gain_sigma=0.0,
                offset_sigma=0.0, drift_sigma=0.0)
    sim = simulate_mult(bases, p, np.random.default_rng(7), lv)
    sl = slice(sim["n_fl"], sim["n_fl"] + sim["n_in"])
    x_none = apply_ratio(sim, make_reference("none", sim, p, rng)[0], p)
    x_or = apply_ratio(sim, make_reference("oracle", sim, p, rng)[0], p)
    res_none = x_none - sim["clean_in"] - sim["i_dc"]
    res_or = x_or - sim["clean_in"] - sim["i_dc"]
    out["resid_sd_none"] = float(np.std(res_none))
    out["resid_sd_oracle"] = float(np.std(res_or))
    # the STRONG form of the check: with a perfect simultaneous reference the
    # residual must fall to the pure ADDITIVE floor and no lower. At m = 1 the
    # additive floor is white only, so its analytic sigma is known exactly.
    fl2, fh2 = p.band(200)
    add_floor = float(np.sqrt(p.add_psd().var_in_band(fl2, fh2)))
    out["additive_floor_analytic"] = add_floor
    out["oracle_reaches_additive_floor"] = bool(
        abs(out["resid_sd_oracle"] / add_floor - 1.0) < 0.12)
    out["oracle_cancels_delta"] = bool(
        out["resid_sd_oracle"] < 0.6 * out["resid_sd_none"]
        and out["oracle_reaches_additive_floor"])

    # 6. at mult_frac = 0 the oracle reference must buy NOTHING (there is no
    #    delta to cancel). If it does, delta has leaked into the additive path.
    p0 = replace(p, mult_frac=0.0)
    sim0 = simulate_mult(bases, p0, np.random.default_rng(7), lv)
    x0n = apply_ratio(sim0, make_reference("none", sim0, p0, rng)[0], p0)
    x0o = apply_ratio(sim0, make_reference("oracle", sim0, p0, rng)[0], p0)
    out["resid_sd_none_m0"] = float(np.std(x0n - sim0["clean_in"] - sim0["i_dc"]))
    out["resid_sd_oracle_m0"] = float(np.std(x0o - sim0["clean_in"] - sim0["i_dc"]))
    out["oracle_does_nothing_at_m0"] = bool(
        abs(out["resid_sd_oracle_m0"] / out["resid_sd_none_m0"] - 1) < 0.02)

    out["ALL_PASS"] = bool(
        out["noise_power_invariant"] and out["delta_psd_correct"]
        and out["trace_sigma_m0_ok"] and out["trace_sigma_m1_ok"]
        and out["blockade_scaling_exact"]
        and out["blockade_helps_at_p0"] and out["blockade_flat_at_p1"]
        and out["oracle_cancels_delta"] and out["oracle_does_nothing_at_m0"])
    if verbose:
        for k, v in out.items():
            print(f"  {k}: {v}")
    return out


if __name__ == "__main__":
    selfcheck(verbose=True)
