"""One place that ties simulate -> decimate -> calibrate -> decode -> score.

Every part of the session calls `eval_config`, so a change in methodology
cannot silently differ between parts.
"""
from __future__ import annotations

import numpy as np

from dataclasses import replace

from .align import error_profile
from .channel import (ChannelConfig, decimate, detrend, normalise_trace,
                      simulate_read)
from .decoders import decode_hmm, decode_threshold, oracle_calibration
from .levels import level_table

TARGET_SPB = 32.0     # decimation target (block-mean; see channel.decimate)

# Heavily oversampled configurations (f_sample >> v_bases) are simulated at a
# capped rate f_eff = min(f_sample, SPB_CAP * v_bases). Because white-noise
# variance scales with bandwidth, this is EXACTLY equivalent to simulating at
# the full rate and block-averaging (see channel.py NOISE), and it bounds the
# cost of the sweep. samples_per_base is always REPORTED at the true f_sample.
#
# SPB_CAP is also a DECODER RULE, not only a compute trick: block-averaging to
# ~16 samples per base is standard nanopore practice, and it matters because
# the HMM assumes independent per-sample noise. Under 1/f noise a long
# excursion looks exactly like a level change, so an HMM given ever more
# correlated samples per base explains those excursions as extra state
# transitions and inserts bases. Measured cap sensitivity is reported in Part
# 3b; the fix is a decoder that models the noise (Part 4b, CTC).
SPB_CAP = 16.0


def effective_cfg(cfg: ChannelConfig, spb_cap: float = SPB_CAP):
    f_eff = min(cfg.f_sample, spb_cap * cfg.v_bases)
    if f_eff >= cfg.f_sample:
        return cfg, 1.0
    return replace(cfg, f_sample=float(f_eff)), cfg.f_sample / f_eff


def _dec_clean(clean, factor):
    if factor <= 1:
        return clean
    n = (clean.shape[0] // factor) * factor
    return clean[:n].reshape(-1, factor).mean(axis=1)


def simulate_and_prepare(bases, cfg: ChannelConfig, rng, lv=None,
                         target_spb=TARGET_SPB, spb_cap=SPB_CAP):
    if lv is None:
        lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    cfg_eff, cap_factor = effective_cfg(cfg, spb_cap)
    r = simulate_read(bases, cfg_eff, rng, lv, return_path=True)
    r["samples_per_base_true"] = cfg.samples_per_base()
    r["cap_factor"] = cap_factor
    x, spb, factor = decimate(r["trace"], r["samples_per_base"], target_spb)
    clean = _dec_clean(r["clean"], factor)
    # NOTE: windowed detrending is deliberately NOT applied. With the short
    # reads used here (200 bases) any window short enough to track drift also
    # removes real signal -- the mean of 60 consecutive k-mer levels has a std
    # of 1/sqrt(60) = 0.13, comparable to the noise being fought. Drift is
    # instead modelled as a BOUNDED Ornstein-Uhlenbeck baseline (see channel).
    xn = normalise_trace(x)
    sigma, scale, shift = oracle_calibration(xn, clean)
    r.update({"x": x, "xn": xn, "spb_dec": spb, "dec_factor": factor,
              "sigma_cal": sigma, "scale_cal": scale, "shift_cal": shift,
              "clean_dec": clean})
    return r


def decode(r, cfg, lv, decoder="hmm", log_prior=None, blind=False,
           q_skip=0.05, q_back=0.05, posterior=False):
    """Decode a prepared read. `blind=True` uses trace-only calibration."""
    sig = None if blind else r["sigma_cal"]
    sca = None if blind else r["scale_cal"]
    shf = None if blind else r["shift_cal"]
    if decoder == "threshold":
        return decode_threshold(r["x"], r["spb_dec"], cfg.w, lv,
                                sigma_known=sig, scale_known=sca,
                                shift_known=shf)
    if decoder == "hmm":
        q_step = max(1e-6, 1.0 - q_skip - q_back)
        return decode_hmm(r["x"], r["spb_dec"], cfg.w, lv, log_prior=log_prior,
                          sigma_known=sig, scale_known=sca, shift_known=shf,
                          q_step=q_step, q_skip=q_skip, q_back=q_back,
                          posterior=posterior)
    raise ValueError(decoder)


def eval_config(bases_list, cfg: ChannelConfig, rng, decoder="hmm", lv=None,
                log_prior=None, blind=False, target_spb=TARGET_SPB,
                return_calls=False, shuffled_control=False, spb_cap=None):
    """Simulate + decode every read in `bases_list`; return mean error profile.

    shuffled_control: decode against a SHUFFLED version of the true sequence,
    i.e. score the same call against a random sequence of identical composition.
    This is the control every accuracy number is reported against.
    """
    if lv is None:
        lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    accs, subs, inss, dels, ctrl = [], [], [], [], []
    calls, reads = [], []
    cap = SPB_CAP if spb_cap is None else float(spb_cap)
    tgt = max(target_spb, cap)
    for bi, bases in enumerate(bases_list):
        r = simulate_and_prepare(bases, cfg, rng, lv, tgt, cap)
        call = decode(r, cfg, lv, decoder, log_prior, blind)
        p = error_profile(bases, call)
        accs.append(p["acc"]); subs.append(p["sub_rate"])
        inss.append(p["ins_rate"]); dels.append(p["del_rate"])
        if shuffled_control:
            sh = bases.copy()
            rng.shuffle(sh)
            ctrl.append(error_profile(sh, call)["acc"])
        if return_calls:
            calls.append(call); reads.append(r)
    out = {
        "acc": float(np.mean(accs)), "acc_sd": float(np.std(accs)),
        "sub_rate": float(np.mean(subs)), "ins_rate": float(np.mean(inss)),
        "del_rate": float(np.mean(dels)),
        "err": 1.0 - float(np.mean(accs)),
        "n_reads": len(accs),
        "samples_per_base": cfg.samples_per_base(),
    }
    if shuffled_control:
        out["acc_shuffled_control"] = float(np.mean(ctrl))
    if return_calls:
        out["calls"] = calls
        out["reads"] = reads
    return out


def read_sampler(seqs, n_reads, read_len, rng, min_len=None):
    """Draw random sub-sequences of real genomes as reads."""
    min_len = min_len or read_len
    out = []
    idx = rng.integers(0, len(seqs), size=n_reads * 4)
    for i in idx:
        s = seqs[int(i)]
        if s.shape[0] < min_len + 1:
            continue
        st = int(rng.integers(0, s.shape[0] - read_len))
        out.append(s[st:st + read_len].copy())
        if len(out) >= n_reads:
            break
    return out
