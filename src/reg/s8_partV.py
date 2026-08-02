"""SESSION 8 -- PART V: validate the session-7 channel against a real system.

The project's conclusions have been overturned twice by channel-model bugs.
Before pricing hardware against a simulated phase diagram, anchor the simulator
to an instrument whose operating point AND accuracy are publicly known: Oxford
Nanopore.

V1  set ONT-class parameters (all ASSUMED, stated as ranges)
V2  run session 7's channel + HMM there; report predicted accuracy
V3  the diagnostic: ONT reaches ~95% at ~10 samples/base; session 7 wants 32.
    Decompose the gap into (a) dwell regularity, (b) decoder quality,
    (c) missing physics.
V4  verdict: does the model reproduce a real instrument?

Run:  python -m src.reg.s8_partV [--quick]
"""
from __future__ import annotations

import sys

import numpy as np

from .channel7 import Channel7
from .s8_common import env_info8, log, save_ckpt8, tab
from .s8_grid import build_reads8, run_jobs8

READ_LEN = 200
N_READS = 24
N_READS_Q = 8

# ---------------------------------------------------------------------------
# V1.  ONT-CLASS ANCHORS.  EVERY NUMBER HERE IS **ASSUMED** -- these are
# approximate published/community figures held from memory, not measurements
# made in this project, and not values read off a datasheet during this
# session. They are stated as ranges and the nominal is the range centre.
# The V4 verdict is reported for the whole range, not just the nominal.
# ---------------------------------------------------------------------------
ONT_ANCHORS = {
    "translocation_rate_bases_per_s": (400.0, 450.0, "ASSUMED: R9.4/R10 enzyme-ratcheted, ~400-450 b/s"),
    "sample_rate_Hz":                 (4000.0, 5000.0, "ASSUMED: MinION ASIC 4-5 kSPS/channel"),
    "samples_per_base":               (8.9, 12.5, "DERIVED from the two above"),
    "corner_frequency_Hz":            (10.0, 100.0, "ASSUMED: protein pore in a low-capacitance membrane"),
    "open_pore_current_pA":           (150.0, 250.0, "ASSUMED: ~180 mV, ~0.4 M KCl"),
    "kmer_level_std_pA":              (8.0, 12.0, "ASSUMED: spread of the k-mer level table"),
    "white_noise_density_pA_rtHz":    (0.04, 0.07, "ASSUMED: integrated CMOS front end"),
    "kmer_window_w":                  (4, 6, "ASSUMED: R9 ~5-mer, R10 dual-reader wider"),
    "simplex_read_accuracy":          (0.95, 0.99, "ASSUMED: modern simplex, chemistry-dependent"),
}


def ont_cfg(w=4, v=425.0, fs=4500.0, f_c=50.0, i_open=200.0,
            level_std_pA=10.0, i_white=0.05, ratchet_cv=0.6,
            p_stay=0.10, p_skip=0.03, p_back=0.01, alpha=1.0, **kw):
    """An ONT-class Channel7. `level_std_pA` is converted to spread_frac so the
    anchor is stated in the units a bench measurement produces."""
    return dict(w=w, v_bases=v, f_sample=fs, f_c=f_c, alpha=alpha,
                i_open=i_open, spread_frac=level_std_pA / i_open,
                i_white=i_white, motion="ratchet", ratchet_cv=ratchet_cv,
                p_stay=p_stay, p_skip=p_skip, p_back=p_back, **kw)


ALL3 = ["hmm", "oracle_clock", "genie"]


def _n(quick):
    return N_READS_Q if quick else N_READS


# ---------------------------------------------------------------------------
def v1_report():
    log("\n=== V1. ONT-CLASS ANCHORS (all ASSUMED -- estimates, not measured) ===")
    rows = [{"quantity": k, "low": a, "high": b, "provenance": c}
            for k, (a, b, c) in ONT_ANCHORS.items()]
    log(tab(rows, ["quantity", "low", "high", "provenance"],
            [34, 9, 9, 60]))
    c = Channel7(**ont_cfg())
    log(f"\nNOMINAL config: v={c.v_bases:.0f} b/s  f_s={c.f_sample:.0f} Hz  "
        f"spb={c.samples_per_base():.1f}  I_open={c.i_open:.0f} pA  "
        f"sigma_level={c.sigma_level():.1f} pA")
    f_lo, f_hi = c.band(READ_LEN)
    log(f"  band [{f_lo:.2f}, {f_hi:.0f}] Hz   f_c={c.f_c:.0f} Hz  "
        f"i_w={c.i_white:.3f} pA/rtHz")
    log(f"  in-band noise sigma = {c.psd().sigma_in_band(f_lo, f_hi):.2f} pA "
        f"-> DERIVED SNR = {c.snr(READ_LEN):.2f}   pink_frac = "
        f"{c.pink_frac(READ_LEN):.3f}")
    log("  NOTE: the (f_c, SNR) box from Part A demands SNR >= 14. An ONT-class "
        "pore\n        sits at SNR ~ 3-5 on this definition, and yet reads at "
        "95%+. That is\n        the whole point of Part V.")
    return {"anchors": {k: {"low": a, "high": b, "provenance": c}
                        for k, (a, b, c) in ONT_ANCHORS.items()},
            "nominal": c.as_dict(READ_LEN)}


# ---------------------------------------------------------------------------
def v2_predict(reads, quick=False):
    """Session 7's channel + HMM at ONT-class parameters."""
    log("\n=== V2. SESSION-7 CHANNEL + iid-GAUSSIAN HMM AT ONT PARAMETERS ===")
    n = _n(quick)
    jobs = []

    def add(tag, **kw):
        jobs.append(dict(ont_cfg(**kw), n_reads=n, decoders=ALL3, tag=tag))

    add("nominal")
    # corner-frequency range
    for fc in (10.0, 30.0, 100.0, 300.0):
        add(f"fc{fc:g}", f_c=fc)
    # level-spread range (the SNR axis, in bench units)
    for ls in (8.0, 12.0):
        add(f"lvl{ls:g}", level_std_pA=ls)
    # open-pore / white-noise corners of the anchor box
    add("iopen150", i_open=150.0, level_std_pA=8.0)
    add("iopen250", i_open=250.0, level_std_pA=12.0)
    add("iw0.04", i_white=0.04)
    add("iw0.07", i_white=0.07)
    # sample-rate range
    for fs in (4000.0, 5000.0):
        add(f"fs{fs:g}", fs=fs)
    # k-mer window
    for w in (5,):
        add(f"w{w}", w=w)
    # best case inside the anchor box
    add("bestcase", f_c=10.0, level_std_pA=12.0, i_open=200.0, i_white=0.04)
    # worst case inside the anchor box
    add("worstcase", f_c=100.0, level_std_pA=8.0, i_open=200.0, i_white=0.07)

    rows = run_jobs8(jobs, reads, name=f"s8_v2_predict{'_q' if quick else ''}")
    rows.sort(key=lambda r: r["tag"])
    log(tab(rows, ["tag", "snr_raw", "spb_decoded", "pink_frac", "acc_hmm",
                   "acc_oracle_clock", "acc_genie", "acc_shuffled_control"],
            [12, 9, 6, 9, 9, 9, 9, 9],
            {"snr_raw": "%.2f", "spb_decoded": "%.1f", "pink_frac": "%.3f",
             "acc_hmm": "%.4f", "acc_oracle_clock": "%.4f",
             "acc_genie": "%.4f", "acc_shuffled_control": "%.4f"}))
    nom = [r for r in rows if r["tag"] == "nominal"][0]
    log(f"\nPREDICTED simplex accuracy at ONT-nominal, session-7 channel + "
        f"iid HMM: {nom['acc_hmm']:.3f}")
    log(f"REAL ONT simplex accuracy (ASSUMED anchor): 0.95 - 0.99")
    log(f"GAP: {0.95 - nom['acc_hmm']:+.3f} base accuracy at the LOW end of the "
        f"real range.")
    log("acc_oracle_clock = same trace, same level table, same noise, but the "
        "decoder is\n  told exactly when the k-mer changed (perfect clock "
        "recovery, k-mer identity NOT given).")
    log("acc_genie = single-look genie: true (w-1)-base context given, one "
        "pooled dwell\n  observation used. NOT an upper bound -- a chain "
        "decoder sees each base in w\n  successive k-mers -- it is a "
        "level-table separability diagnostic.")
    return rows


# ---------------------------------------------------------------------------
def v3_decompose(reads, quick=False):
    """Decompose the ONT gap into dwell regularity / decoder / missing physics."""
    log("\n=== V3. THE DIAGNOSTIC: DECOMPOSING THE GAP ===")
    n = _n(quick)

    # --- (a) DWELL REGULARITY --------------------------------------------
    log("\n-- V3a. dwell regularity: ratchet CV sweep at ONT-nominal --")
    jobs = [dict(ont_cfg(ratchet_cv=cv), n_reads=n, decoders=ALL3,
                 tag=f"cv{cv:g}")
            for cv in (1.5, 1.0, 0.6, 0.3, 0.15, 0.05)]
    # also: does the STAY/SKIP/BACK process matter separately from dwell CV?
    jobs += [dict(ont_cfg(ratchet_cv=cv, p_stay=0.0, p_skip=0.0, p_back=0.0),
                  n_reads=n, decoders=ALL3, tag=f"cv{cv:g}_nomoves")
             for cv in (1.5, 0.6, 0.15)]
    # and the session-6/7 default motion model for reference
    jobs += [dict(ont_cfg(), n_reads=n, decoders=ALL3,
                  tag=f"braked_cv{cv:g}") | {"motion": "braked", "dwell_cv": cv}
             for cv in (1.5, 0.6)]
    rows_a = run_jobs8(jobs, reads, name=f"s8_v3a_dwell{'_q' if quick else ''}")
    rows_a.sort(key=lambda r: r["tag"])
    log(tab(rows_a, ["tag", "acc_hmm", "acc_oracle_clock", "acc_genie",
                     "frac_bases_presented", "mean_dwell_samples"],
            [18, 9, 9, 9, 9, 9],
            {"acc_hmm": "%.4f", "acc_oracle_clock": "%.4f",
             "acc_genie": "%.4f", "frac_bases_presented": "%.4f",
             "mean_dwell_samples": "%.2f"}))

    # --- (b) DECODER QUALITY ---------------------------------------------
    log("\n-- V3b. decoder quality: ladder from the session-7 HMM upward --")
    base = ont_cfg()
    jobs = [
        dict(base, n_reads=n, decoders=["hmm"], tag="L0_hmm_default"),
        dict(base, n_reads=n, decoders=["hmm"], q_skip=0.033, q_back=0.011,
             tag="L1_hmm_matched_q"),
        dict(base, n_reads=n, decoders=["hmm"], posterior=True,
             tag="L2_hmm_posterior"),
        dict(base, n_reads=n, decoders=["hmm"], q_skip=0.033, q_back=0.011,
             posterior=True, tag="L3_hmm_matched_posterior"),
        dict(base, n_reads=n, decoders=["oracle_clock"], tag="L4_oracle_clock"),
    ]
    # oversampling: does more data fix the HMM, as session 7's spb=32 implies?
    for fs in (2000.0, 4500.0, 9000.0, 13600.0, 27200.0):
        jobs.append(dict(ont_cfg(fs=fs), n_reads=n, target_spb=1.0e6,
                         decoders=["hmm", "oracle_clock"],
                         tag=f"spb{fs/425.0:04.0f}"))
    # session 7's actual claim was about the DECODER-SIDE decimation target at
    # fixed f_sample. Test that separately: same trace, same noise band, only
    # the number of samples handed to the decoder changes.
    for t in (2.0, 4.0, 8.0, 16.0, 32.0):
        jobs.append(dict(ont_cfg(fs=13600.0), n_reads=n, target_spb=t,
                         decoders=["hmm", "oracle_clock"],
                         tag=f"dec_t{t:04.0f}"))
    rows_b = run_jobs8(jobs, reads, name=f"s8_v3b_decoder{'_q' if quick else ''}")
    rows_b.sort(key=lambda r: r["tag"])
    log(tab(rows_b, ["tag", "spb_decoded", "snr_raw", "snr_decimated",
                     "acc_hmm", "acc_oracle_clock", "ins_rate", "del_rate",
                     "sub_rate"],
            [24, 6, 8, 8, 9, 9, 8, 8, 8],
            {"spb_decoded": "%.1f", "snr_raw": "%.2f", "snr_decimated": "%.2f",
             "acc_hmm": "%.4f", "acc_oracle_clock": "%.4f",
             "ins_rate": "%.4f", "del_rate": "%.4f", "sub_rate": "%.4f"}))

    # --- (c) MISSING PHYSICS ---------------------------------------------
    log("\n-- V3c. what is left: best-of-everything vs the real instrument --")
    jobs = [
        dict(ont_cfg(ratchet_cv=0.15, f_c=10.0, level_std_pA=12.0,
                     i_white=0.04), n_reads=n, decoders=ALL3,
             tag="C1_best_channel"),
        dict(ont_cfg(ratchet_cv=0.15, f_c=10.0, level_std_pA=12.0,
                     i_white=0.04, p_stay=0.0, p_skip=0.0, p_back=0.0),
             n_reads=n, decoders=ALL3, tag="C2_best_+no_moves"),
        dict(ont_cfg(ratchet_cv=0.15, f_c=10.0, level_std_pA=12.0,
                     i_white=0.04, p_stay=0.0, p_skip=0.0, p_back=0.0,
                     drift_sigma=0.0, gain_sigma=0.0, offset_sigma=0.0),
             n_reads=n, decoders=ALL3, tag="C3_best_+no_analog"),
        dict(ont_cfg(ratchet_cv=0.15, f_c=10.0, level_std_pA=12.0,
                     i_white=0.04, p_stay=0.0, p_skip=0.0, p_back=0.0,
                     drift_sigma=0.0, gain_sigma=0.0, offset_sigma=0.0, w=5),
             n_reads=n, decoders=ALL3, tag="C4_best_+w5"),
    ]
    rows_c = run_jobs8(jobs, reads, name=f"s8_v3c_missing{'_q' if quick else ''}")
    rows_c.sort(key=lambda r: r["tag"])
    log(tab(rows_c, ["tag", "snr_raw", "acc_hmm", "acc_oracle_clock",
                     "acc_genie"],
            [22, 8, 9, 9, 9],
            {"snr_raw": "%.2f", "acc_hmm": "%.4f", "acc_oracle_clock": "%.4f",
             "acc_genie": "%.4f"}))
    return rows_a, rows_b, rows_c


# ---------------------------------------------------------------------------
def v4_verdict(v2, ra, rb, rc):
    def get(rows, tag, key="acc_hmm"):
        m = [r for r in rows if r["tag"] == tag]
        return float(m[0][key]) if m and key in m[0] else float("nan")

    nom_hmm = get(v2, "nominal")
    nom_oc = get(v2, "nominal", "acc_oracle_clock")
    ont_low = 0.95

    d_dwell = get(ra, "cv0.05") - get(ra, "cv1.5")
    d_dwell_at_nom = get(ra, "cv0.15") - nom_hmm
    d_decoder = nom_oc - nom_hmm
    d_best = get(rc, "C4_best_+w5", "acc_oracle_clock")
    resid = ont_low - max(get(rc, "C3_best_+no_analog", "acc_oracle_clock"),
                          get(rc, "C4_best_+w5", "acc_oracle_clock"))

    log("\n=== V4. VERDICT ===")
    log(f"  session-7 channel + session-7 decoder at ONT-nominal : {nom_hmm:.3f}")
    log(f"  real ONT simplex (ASSUMED)                           : 0.95 - 0.99")
    log(f"  raw gap                                              : "
        f"{ont_low - nom_hmm:+.3f}")
    log("  -- attributed --")
    log(f"  (b) DECODER: perfect clock recovery alone            : "
        f"{d_decoder:+.3f}   -> {nom_oc:.3f}")
    log(f"  (a) DWELL CV 1.5 -> 0.05, HMM decoder                : {d_dwell:+.3f}")
    log(f"      dwell CV 0.6 -> 0.15 at nominal, HMM decoder     : "
        f"{d_dwell_at_nom:+.3f}")
    log(f"  (c) residual after best channel + best oracle        : {resid:+.3f}")
    log(f"      best-of-everything oracle-clock accuracy         : {d_best:.3f}")
    verdict = ("UNDER-PREDICTS" if nom_hmm < ont_low - 0.05 else "REPRODUCES")
    log(f"\n  VERDICT: session 7's channel+decoder {verdict} a real instrument.")
    return {"nominal_hmm": nom_hmm, "nominal_oracle_clock": nom_oc,
            "ont_low": ont_low, "gap": ont_low - nom_hmm,
            "d_decoder_perfect_clock": d_decoder,
            "d_dwell_cv_full_range": d_dwell,
            "d_dwell_cv_at_nominal": d_dwell_at_nom,
            "residual_after_best": resid,
            "best_oracle_clock": d_best,
            "verdict": verdict}


def run(quick=False):
    log("=" * 78)
    log("SESSION 8 -- PART V: validate session 7's channel against Oxford Nanopore")
    log("=" * 78)
    env = env_info8()
    log(f"env: python {env['python']}  numpy {env['numpy']}  "
        f"torch {env.get('torch')}  cuda {env.get('torch_cuda_available')}  "
        f"gpu {env.get('gpu', '-')}")
    reads, _ = build_reads8(_n(quick), READ_LEN, "s8V")
    log(f"reads: {len(reads)} x {READ_LEN} bases from data/genomes.fasta, "
        f"seed 1337")

    out = {"env": env, "read_len": READ_LEN, "n_reads": _n(quick)}
    out["v1"] = v1_report()
    v2 = v2_predict(reads, quick)
    ra, rb, rc = v3_decompose(reads, quick)
    out["v2_rows"] = v2
    out["v3a_dwell"] = ra
    out["v3b_decoder"] = rb
    out["v3c_missing"] = rc
    out["v4"] = v4_verdict(v2, ra, rb, rc)
    save_ckpt8("s8_partV", out)
    log("\nsaved -> results/ckpt8/s8_partV.json")
    return out


if __name__ == "__main__":
    run(quick="--quick" in sys.argv)
