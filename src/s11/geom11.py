"""PART 2 machinery -- pore GEOMETRY, effective sensing length, and a k-mer
window that actually smears.

TWO SEPARATE THINGS REPORT10 CALLED "L".
-----------------------------------------
`src/s10/partC.py` uses `L_nm` in exactly three places:

  conductance()   G = sigma / (4 L /(pi d^2) + 1/d)      -> a CYLINDER of
                  physical length L through the membrane
  _n_carriers()   V = pi/4 d^2 L + pi/6 d^3              -> the same cylinder
  partC2.w_of_length()   w = round(L / 0.34 nm)          -> the k-mer window

So session 10's "1.4 nm membrane" is a PHYSICAL MEMBRANE THICKNESS in the
model: a free-standing 1.4 nm SiN film. EXTERNAL EVIDENCE (controlled
dielectric breakdown, Kwok/Tabard-Cossa PLoS ONE 2014 and follow-ups) says
CBD is done in ~10 nm SiN. A 1.4 nm free-standing SiN membrane is not the
thing anyone fabricates. The spec is only buildable if 1.4 nm is an EFFECTIVE
SENSING LENGTH set by the constriction profile of a pore through a ~10 nm
film -- which is a different quantity with a different conductance and a
different carrier count.

THE SECOND MISSING COUPLING.
----------------------------
`levels.constriction_profile(w, center_frac=0.5, width=0.9)` puts a Gaussian
of fixed sd = 0.9 BASES over the w window positions, whatever w is. So at
w = 6 the two outermost bases carry weight 0.0094 each. Session 10's repair
coupled L to w, but w with a fixed-width profile does not implement SMEARING:
adding sensing length adds carriers (good) and adds only decorative window
positions (no cost). That is why C4b found "length is close to neutral". The
physical statement is that a longer sensing region averages the current over
more bases, i.e. the sensitivity profile must SPAN the sensing region.

    profile sd (bases) = w / 4        so +-2 sd spans the window   [ASSUMED]

At w = 4 this gives sd = 1.0 against session 10's 0.9, so the session-10
winner is essentially untouched and the comparison against it is clean; at
w = 12 it gives sd = 3.0 instead of 0.9, which is where the two models part.

LARGE w.
--------
4**w level tables die at w ~ 12. `levels_ondemand` reproduces `full4`
semantics for any w <= 31 by computing the additive part analytically and
drawing the idiosyncratic part from a counter-based hash of the k-mer index,
so the sweep can run to w = 29 (10 nm / 0.34).
"""
from __future__ import annotations

import numpy as np

from src.reg.levels import C_VEC, kmer_index, level_table
from src.s10.mchannel import MPore, _ou, pink_series
from src.s10.partA import N_A
from src.s10.partC import sigma_kcl

BASE_RISE_NM = 0.34
MEMBRANE_NM = 10.0          # EXTERNAL EVIDENCE: CBD is done in ~10 nm SiN
C_MEAN = float(C_VEC.mean())
C_VAR = float(C_VEC.var())


# ---------------------------------------------------------------------------
# 2b -- hourglass / double-cone geometry
# ---------------------------------------------------------------------------
def d_of_z(z_nm, d_min, theta_deg):
    """Double cone: waist d_min at z = 0, opening with half-angle theta to
    both faces. ASSUMED profile; CBD and TEM pores are routinely modelled this
    way and TEM tomography shows an hourglass rather than a cylinder."""
    return d_min + 2.0 * np.abs(z_nm) * np.tan(np.deg2rad(theta_deg))


def L_eff_double_cone(d_min, theta_deg, H_nm=MEMBRANE_NM):
    """EFFECTIVE SENSING LENGTH, defined as the length of a CYLINDER of
    diameter d_min carrying the same channel resistance as the real profile:

        L_eff = int (d_min / d(z))^2 dz  over the membrane

    which for the double cone integrates in closed form to

        L_eff = H / (1 + H tan(theta) / d_min).

    This is the region where the field and the ion-flux constriction sit -- the
    bases outside it are in a part of the pore that carries a small share of
    the potential drop and therefore modulates the current weakly. Marked
    ASSUMED: the SHAPE is assumed, the integral is exact given the shape.
    """
    t = np.tan(np.deg2rad(theta_deg))
    return float(H_nm / (1.0 + H_nm * t / d_min))


def theta_for_L_eff(L_eff, d_min, H_nm=MEMBRANE_NM):
    """Inverse of the above: what cone angle does a target L_eff demand?"""
    if L_eff >= H_nm:
        return 0.0
    t = (H_nm / L_eff - 1.0) * d_min / H_nm
    return float(np.rad2deg(np.arctan(t)))


def pore_volume_double_cone(d_min, theta_deg, H_nm=MEMBRANE_NM):
    """Full lumen volume of the hourglass, nm^3 (both cones)."""
    t = np.tan(np.deg2rad(theta_deg))
    h = H_nm / 2.0
    r0 = d_min / 2.0
    r1 = r0 + h * t
    # two frusta of height h, radii r0 -> r1
    return float(2.0 * np.pi * h / 3.0 * (r0 ** 2 + r0 * r1 + r1 ** 2))


def n_carriers_sensing(d_min, L_eff, c_molar):
    """Carriers in the SENSING region only: the equivalent d_min x L_eff
    cylinder plus the two access hemispheres. ASSUMED -- Hooge noise is taken
    to come from the constriction, which is where the resistance is. The
    whole-lumen alternative is carried as a sensitivity arm."""
    d, L = d_min * 1e-9, L_eff * 1e-9
    v = np.pi * (d / 2) ** 2 * L + (np.pi / 6.0) * d ** 3
    return float(2.0 * c_molar * N_A * v * 1e3)


def n_carriers_lumen(d_min, theta_deg, c_molar, H_nm=MEMBRANE_NM):
    v = pore_volume_double_cone(d_min, theta_deg, H_nm) * 1e-27      # m^3
    return float(2.0 * c_molar * N_A * v * 1e3)


def conductance_eff(d_min, L_eff, c_molar, salt="KCl"):
    """G with the channel term taken at the EFFECTIVE length -- which is what
    L_eff was constructed to make true -- plus the usual access term."""
    d, L = d_min * 1e-9, L_eff * 1e-9
    return sigma_kcl(c_molar, salt) / (4 * L / (np.pi * d ** 2) + 1.0 / d)


def w_of_sensing_length(L_eff_nm, wmax=64):
    return int(np.clip(round(L_eff_nm / BASE_RISE_NM), 2, wmax))


# ---------------------------------------------------------------------------
# the k-mer sensitivity profile that spans the sensing region
# ---------------------------------------------------------------------------
def profile_sd(w, span_sd=4.0):
    """Gaussian sd in BASES for a window of w bases: +-2 sd spans the window.
    At w = 4 this is 1.0 against session 10's fixed 0.9."""
    return float(max(0.5, w / span_sd))


def profile(w, sd=None, center_frac=0.5):
    j = np.arange(w, dtype=np.float64)
    c = center_frac * (w - 1)
    sd = profile_sd(w) if sd is None else sd
    g = np.exp(-0.5 * ((j - c) / max(sd, 1e-6)) ** 2)
    return g / g.sum()


def level_table_spanning(w, rho=0.55, seed=1337):
    """`full4` with the SPANNING profile instead of the fixed-width one.
    Only usable for w where 4**w fits in memory."""
    from src.reg.levels import kmer_bases
    kb = kmer_bases(w)
    g = profile(w)
    add = (C_VEC[kb] * g).sum(axis=1)
    add = (add - add.mean()) / (add.std() + 1e-12)
    eps = np.random.default_rng(seed + 991 * w).normal(0, 1, 4 ** w)
    lv = np.sqrt(max(1e-12, 1 - rho ** 2)) * add + rho * eps
    return (lv - lv.mean()) / (lv.std() + 1e-12)


# ---------------------------------------------------------------------------
# on-demand levels for any w (no 4**w table)
# ---------------------------------------------------------------------------
def _splitmix64(x):
    x = np.asarray(x, dtype=np.uint64)
    z = x + np.uint64(0x9E3779B97F4A7C15)
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return z ^ (z >> np.uint64(31))


def _hash_normal(idx, salt):
    """Two independent uniforms per element -> one standard normal, Box-Muller.
    Deterministic in (idx, salt), so the same k-mer always has the same level
    everywhere it appears -- which is the property a level TABLE has."""
    a = _splitmix64(np.asarray(idx, dtype=np.uint64) * np.uint64(2)
                    + np.uint64(salt))
    b = _splitmix64(np.asarray(idx, dtype=np.uint64) * np.uint64(2)
                    + np.uint64(salt) + np.uint64(0x1234567))
    u1 = (a >> np.uint64(11)).astype(np.float64) * (1.0 / 9007199254740992.0)
    u2 = (b >> np.uint64(11)).astype(np.float64) * (1.0 / 9007199254740992.0)
    u1 = np.clip(u1, 1e-12, 1.0)
    return np.sqrt(-2.0 * np.log(u1)) * np.cos(2.0 * np.pi * u2)


def levels_ondemand(kidx, w, rho=0.55, sd=None, seed=1337):
    """`full4` levels for the given k-mer indices, without a 4**w table.

    Additive part standardised ANALYTICALLY over uniform bases (mean = mean(c),
    var = var(c) * sum g_j^2), idiosyncratic part from a counter hash. Both
    unit variance, so the sum is unit variance as the table is.
    """
    g = profile(w) if sd is None else profile(w, sd)
    kidx = np.asarray(kidx, dtype=np.int64)
    add = np.zeros(kidx.shape[0], dtype=np.float64)
    for j in range(w):
        b = (kidx >> np.int64(2 * (w - 1 - j))) & np.int64(3)
        add += g[j] * C_VEC[b]
    mu = C_MEAN * g.sum()
    sg = np.sqrt(max(C_VAR * float((g ** 2).sum()), 1e-30))
    add = (add - mu) / sg
    eps = _hash_normal(kidx, seed + 991 * w)
    return np.sqrt(max(1e-12, 1 - rho ** 2)) * add + rho * eps


# ---------------------------------------------------------------------------
# simulation with w_phys decoupled from the decoder's w
# ---------------------------------------------------------------------------
def simulate_geo(bases, pore: MPore, rng, w_phys, sd_phys=None,
                 flank_frac=0.5):
    """`mchannel.simulate_mult`, with the SIGNAL built from a w_phys-base
    window and its own sensitivity profile, while `pore.w` stays whatever the
    DECODER is going to use. Every noise term is byte-for-byte the session-10
    one."""
    from src.reg.channel import ChannelConfig, motion_path

    bases = np.asarray(bases, dtype=np.int8)
    n_bases = int(bases.shape[0])
    kidx = kmer_index(bases, w_phys)

    mcfg = ChannelConfig(w=w_phys, v_bases=pore.v_bases, motion=pore.motion,
                         dwell_cv=pore.dwell_cv, ratchet_cv=0.6,
                         p_stay=pore.p_stay, p_skip=pore.p_skip,
                         p_back=pore.p_back)
    t_edges, pos = motion_path(n_bases, mcfg, rng)
    T = float(t_edges[-1])
    n_in = max(int(np.floor(T * pore.f_sample)), 8)
    n_fl = int(np.floor(n_in * flank_frac))
    n_tot = n_in + 2 * n_fl

    t = (np.arange(n_in) + 0.5) / pore.f_sample
    step = np.clip(np.searchsorted(t_edges, t, side="right") - 1, 0,
                   pos.shape[0] - 1)
    pos_s = pos[step]
    k_s = kidx[np.clip(pos_s - (w_phys - 1), 0, kidx.shape[0] - 1)]

    sig_lv = pore.sigma_level()
    s_in = levels_ondemand(k_s, w_phys, pore.rho_lv, sd_phys) * sig_lv

    delta = pink_series(n_tot, pore.f_sample, pore.delta_coeff(), pore.alpha,
                        rng)
    n_add = pore.add_psd().generate(n_tot, pore.f_sample, rng)
    i_dc = pore.i_dc()
    dc = np.full(n_tot, pore.i_open)
    dc[n_fl:n_fl + n_in] = i_dc
    sig = np.zeros(n_tot)
    sig[n_fl:n_fl + n_in] = s_in
    dg = np.ones(n_tot)
    dg[n_fl:n_fl + n_in] = pore.delta_gain_blocked()
    drift = _ou(n_tot, pore.f_sample, pore.drift_sigma * sig_lv,
                pore.drift_tau, rng)
    trace_full = (dc + sig) * (1.0 + dg * delta) + n_add + drift
    gain = 1.0 + rng.normal(0, pore.gain_sigma) if pore.gain_sigma > 0 else 1.0
    offset = (rng.normal(0, pore.offset_sigma) * sig_lv
              if pore.offset_sigma > 0 else 0.0)
    trace_full = gain * trace_full + offset

    return {"trace_full": trace_full, "n_in": n_in, "n_fl": n_fl,
            "n_tot": n_tot, "delta": delta, "dg": dg, "gain": gain,
            "offset": offset, "clean_in": s_in, "k_of_sample": k_s,
            "pos_of_sample": pos_s, "sigma_level_pA": sig_lv, "i_dc": i_dc,
            "i_open": pore.i_open,
            "samples_per_base": pore.f_sample / pore.v_bases,
            "true_bases": bases, "n_bases": n_bases, "duration_s": T,
            "frac_bases_presented": float(np.unique(pos).shape[0]
                                          / max(1, n_bases - w_phys + 1))}


def selfcheck(verbose=False):
    """Invariants for the new machinery. Nothing in Part 2 is scored until
    these pass."""
    out = {}
    # closed form vs numerical integral of the resistance definition
    for d_min, th in ((1.5, 15.0), (2.0, 30.0), (3.0, 5.0)):
        z = np.linspace(-MEMBRANE_NM / 2, MEMBRANE_NM / 2, 200001)
        num = np.trapezoid((d_min / d_of_z(z, d_min, th)) ** 2, z)
        cf = L_eff_double_cone(d_min, th)
        out[f"Leff_closed_form_d{d_min}_th{th}"] = float(abs(num - cf) / cf)
    # theta <-> L_eff round trip
    for d_min, Le in ((1.5, 1.4), (2.0, 3.0), (1.2, 6.0)):
        th = theta_for_L_eff(Le, d_min)
        out[f"roundtrip_d{d_min}_L{Le}"] = float(
            abs(L_eff_double_cone(d_min, th) - Le) / Le)
    # cylinder limit: theta = 0 -> L_eff = H
    out["cylinder_limit"] = float(abs(L_eff_double_cone(2.0, 0.0)
                                      - MEMBRANE_NM) / MEMBRANE_NM)
    # on-demand levels: unit variance, zero mean, and consistent with a table
    # NOTE on the mean: `level_table` standardises EMPIRICALLY over all 4**w
    # k-mers, so its mean is exactly 0. `levels_ondemand` standardises the
    # additive part ANALYTICALLY and draws the idiosyncratic part from a hash,
    # so its mean over the alphabet is a random O(rho / sqrt(4**w)) offset --
    # 0.034 at w = 4, 0.002 at w = 8. `prepare`'s normalisation and
    # `oracle_calibration`'s shift absorb a constant offset, so this is
    # documented rather than corrected; the tolerance below is that bound.
    for w in (4, 6, 8):
        k = np.random.default_rng(1).integers(0, 4 ** w, 200000)
        lv = levels_ondemand(k, w)
        out[f"ondemand_mean_w{w}"] = float(abs(lv.mean()))
        out[f"ondemand_mean_bound_w{w}"] = float(4 * 0.55 / np.sqrt(4 ** w))
        out[f"ondemand_sd_w{w}"] = float(abs(lv.std() - 1.0))
    # the same k-mer always gets the same level
    k = np.array([7, 7, 100, 7, 100], dtype=np.int64)
    lv = levels_ondemand(k, 6)
    out["ondemand_deterministic"] = float(abs(lv[0] - lv[3])
                                          + abs(lv[2] - lv[4]))
    # spanning profile matches session 10's at w = 4 to within 15%
    from src.reg.levels import constriction_profile
    out["profile_w4_vs_s10"] = float(np.max(np.abs(
        profile(4) - constriction_profile(4, 0.5, 0.9))))
    # and diverges at w = 12
    out["profile_w12_edge_weight_ratio"] = float(
        profile(12)[0] / constriction_profile(12, 0.5, 0.9)[0])
    # table built with the spanning profile is standardised
    t = level_table_spanning(5)
    out["spanning_table_mean"] = float(abs(t.mean()))
    out["spanning_table_sd"] = float(abs(t.std() - 1.0))
    ok = (all(v < 2e-3 for k2, v in out.items()
              if k2.startswith(("Leff", "roundtrip", "cylinder",
                                "ondemand_determin", "spanning_table")))
          and all(out[f"ondemand_mean_w{w}"] < out[f"ondemand_mean_bound_w{w}"]
                  for w in (4, 6, 8))
          and all(out[f"ondemand_sd_w{w}"] < 0.02 for w in (4, 6, 8))
          and out["profile_w4_vs_s10"] < 0.05
          and out["profile_w12_edge_weight_ratio"] > 50.0)
    if verbose:
        for k2, v in out.items():
            print(f"  {k2:42s} {v:.6g}")
    return bool(ok), out


if __name__ == "__main__":
    ok, o = selfcheck(verbose=True)
    print("selfcheck", ok)
