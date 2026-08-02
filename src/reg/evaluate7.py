"""SESSION 7 evaluation pipeline: simulate (full rate) -> decimate -> calibrate
-> decode -> score. Mirrors `evaluate.py` so numbers stay comparable.

Difference from session 6, stated once here and referenced from the report:

  session 6   simulate at f_eff = min(f_sample, 16*v); no further decimation.
              Exact for white noise, APPROXIMATE for 1/f (it truncates the 1/f
              band at f_eff/2 rather than filtering it).
  session 7   simulate at the true f_sample; block-average by
              D = ceil(spb / 16) so the decoder still sees <= 16 samples/base.
              Exact for white noise AND correct for 1/f: the high-frequency 1/f
              power is really attenuated by the averaging rather than being
              deleted from the simulation.

The decoder-side cap of ~16 samples/base is retained deliberately: the HMM
assumes independent per-sample noise, and feeding it more correlated samples
makes it explain 1/f excursions as extra state transitions. Part D attacks that
assumption directly with an AR-noise-aware emission model.
"""
from __future__ import annotations

import numpy as np

from .align import error_profile
from .channel import normalise_trace
from .channel7 import Channel7, simulate_read7
from .decoders import oracle_calibration
from .evaluate import decode
from .levels import level_table

# DECODER-SIDE DECIMATION TARGET.
#
# session 6 capped the decoder at ~16 samples/base. MEASURED here (see report7
# A0b): that cap costs 0.03-0.09 base accuracy, because block-averaging by
# D = spb/16 swallows every base whose dwell is shorter than D raw samples --
# and with a braked Gamma dwell at CV 1.5 that is ~20% of bases at v = 100 b/s.
# Raising the target to 32 recovers most of it. Raising it further recovers
# more under WHITE noise only; once 1/f is present accuracy saturates or falls,
# which is exactly the failure mode session 6 predicted for an HMM with an
# iid-noise emission model. 32 is therefore chosen by measurement, not taste,
# and the 16/32/64/128 comparison is reported.
DEC_TARGET_SPB = 32.0


def decimate_cap(x: np.ndarray, spb: float, target_spb: float = DEC_TARGET_SPB):
    """Block-mean so that the result has AT MOST `target_spb` samples/base."""
    if spb <= target_spb:
        return np.asarray(x), float(spb), 1
    factor = int(np.ceil(spb / target_spb))
    n = (x.shape[0] // factor) * factor
    if n < factor:
        return np.asarray(x), float(spb), 1
    xd = x[:n].reshape(-1, factor).mean(axis=1)
    return xd.astype(np.float32), float(spb / factor), factor


def _dec_mean(a, factor):
    if factor <= 1:
        return np.asarray(a)
    n = (a.shape[0] // factor) * factor
    return a[:n].reshape(-1, factor).mean(axis=1)


def simulate_and_prepare7(bases, cfg: Channel7, rng, lv=None,
                          target_spb=DEC_TARGET_SPB, keep_components=False):
    if lv is None:
        lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    r = simulate_read7(bases, cfg, rng, lv, return_path=True)
    x, spb, factor = decimate_cap(r["trace"], r["samples_per_base"], target_spb)
    # `clean` is in pA; the decoders' level model is the UNIT-SPREAD table, so
    # the calibration target must be divided by the level spread. Without this
    # the fitted scale is off by sigma_level and the decode is garbage.
    clean = _dec_mean(r["clean"], factor) / max(r["sigma_level_pA"], 1e-12)
    xn = normalise_trace(x)
    sigma, scale, shift = oracle_calibration(xn, clean)
    r.update({"x": x, "xn": xn, "spb_dec": spb, "dec_factor": factor,
              "sigma_cal": sigma, "scale_cal": scale, "shift_cal": shift,
              "clean_dec": clean})
    if keep_components:
        r["noise_dec"] = _dec_mean(r["noise"], factor)
        r["drift_dec"] = _dec_mean(r["drift"], factor)
    else:
        for k in ("trace", "noise", "drift"):
            r.pop(k, None)
    return r


def eval_config7(bases_list, cfg: Channel7, rng, decoder="hmm", lv=None,
                 log_prior=None, blind=False, target_spb=DEC_TARGET_SPB,
                 return_calls=False, shuffled_control=True):
    """Simulate + decode every read; return mean error profile + control."""
    if lv is None:
        lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    accs, subs, inss, dels, ctrl, spbs = [], [], [], [], [], []
    calls, reads = [], []
    for bases in bases_list:
        r = simulate_and_prepare7(bases, cfg, rng, lv, target_spb)
        call = decode(r, cfg, lv, decoder, log_prior, blind)
        p = error_profile(bases, call)
        accs.append(p["acc"]); subs.append(p["sub_rate"])
        inss.append(p["ins_rate"]); dels.append(p["del_rate"])
        spbs.append(r["spb_dec"])
        if shuffled_control:
            sh = bases.copy()
            rng.shuffle(sh)
            ctrl.append(error_profile(sh, call)["acc"])
        if return_calls:
            calls.append(call); reads.append(r)
    nb = int(np.mean([len(b) for b in bases_list]))
    out = {
        "acc": float(np.mean(accs)), "acc_sd": float(np.std(accs)),
        "sub_rate": float(np.mean(subs)), "ins_rate": float(np.mean(inss)),
        "del_rate": float(np.mean(dels)),
        "err": 1.0 - float(np.mean(accs)),
        "n_reads": len(accs),
        "samples_per_base": cfg.samples_per_base(),
        "spb_decoded": float(np.mean(spbs)),
        "snr_raw": cfg.snr(nb),
        "snr_decimated": cfg.snr_decimated(nb, target_spb),
        "pink_white_ratio": cfg.pink_white_ratio(nb),
        "pink_frac": cfg.pink_frac(nb),
        "sigma_level_pA": cfg.sigma_level(),
    }
    if shuffled_control:
        out["acc_shuffled_control"] = float(np.mean(ctrl))
    if return_calls:
        out["calls"] = calls
        out["reads"] = reads
    return out
