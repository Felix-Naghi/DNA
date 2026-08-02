"""SESSION 8 -- PART D': decoder-side SNR. The key deliverable.

D1  decompose the noise budget by source at the operating points that matter
D2  build and test five decoder-side attacks, measuring effective SNR gain
D3  redraw the (f_c, SNR) phase diagram with the best decoder; new 90% contour
D4  overlay real pore types; does anything sit inside the box
D5  re-price the BOM and answer the ADS1256 question

Run:  python -m src.reg.s8_dprime [--quick] [--only d1,d2,d3]
"""
from __future__ import annotations

import sys

import numpy as np

from .channel7 import Channel7, with_snr
from .noise7 import NoisePSD
from .s8_common import log, save_ckpt8, load_ckpt8, tab, env_info8
from .s8_grid import build_reads8, run_jobs8

READ_LEN = 200
N_READS = 16
N_READS_Q = 6

# operating points that matter, from Part A / Part V
POINTS = {
    # tag:            (v b/s, f_sample, f_c, snr_raw)
    "A-optimum":      (1.0e3, 30.0e3, 300.0, 14.0),
    "A-cheap-pore":   (1.0e3, 30.0e3, 3.0e3, 3.0),
    "ONT-class":      (425.0, 4.5e3, 50.0, 3.93),
    "SiN-untreated":  (1.0e3, 30.0e3, 5.0e3, 3.0),
}

DECODERS = ["hmm", "hmm_tuned", "erlang", "whiten", "denoise", "events",
            "oracle_clock"]


def _n(q):
    return N_READS_Q if q else N_READS


def cfg_at(v, fs, fc, snr, **kw):
    c = Channel7(v_bases=v, f_sample=fs, f_c=fc, **kw)
    c = with_snr(c, snr, READ_LEN)
    return {f: getattr(c, f) for f in Channel7.__dataclass_fields__}


# ===========================================================================
# D1. NOISE BUDGET BY SOURCE
# ===========================================================================
def d1_budget(reads, quick=False):
    log("\n=== D1. NOISE BUDGET BY SOURCE ===")
    n = _n(quick)

    # -- analytic share of the in-band noise VARIANCE (MEASURED from noise7) --
    log("\n-- analytic variance shares of the in-band electrical noise --")
    rows = []
    for tag, (v, fs, fc, snr) in POINTS.items():
        c = Channel7(**cfg_at(v, fs, fc, snr))
        f_lo, f_hi = c.band(READ_LEN)
        psd = c.psd()
        tot = psd.var_in_band(f_lo, f_hi)
        white = psd.i_white ** 2 * (f_hi - f_lo)
        pink = tot - white
        # OU baseline drift and per-read gain/offset are expressed in units of
        # the level spread, so convert to pA^2 for a like-for-like share.
        sl = c.sigma_level()
        drift = (c.drift_sigma * sl) ** 2
        off = (c.offset_sigma * sl) ** 2
        gain = (c.gain_sigma * sl) ** 2 * 0.5     # gain error acts on the signal
        grand = tot + drift + off + gain
        rows.append({"point": tag, "sigma_lvl_pA": sl,
                     "noise_pA": np.sqrt(grand),
                     "white_%": 100 * white / grand, "pink_%": 100 * pink / grand,
                     "drift_%": 100 * drift / grand, "offset_%": 100 * off / grand,
                     "gain_%": 100 * gain / grand, "SNR_raw": c.snr(READ_LEN)})
    log(tab(rows, ["point", "sigma_lvl_pA", "noise_pA", "SNR_raw", "white_%",
                   "pink_%", "drift_%", "offset_%", "gain_%"],
            [15, 12, 9, 8, 8, 8, 8, 9, 7],
            {k: "%.2f" for k in ("sigma_lvl_pA", "noise_pA", "SNR_raw")} |
            {k: "%.1f" for k in ("white_%", "pink_%", "drift_%", "offset_%",
                                 "gain_%")}))

    # -- ablation: what each source actually COSTS in accuracy --
    log("\n-- leave-one-out ablation (accuracy recovered by deleting a source) --")
    jobs = []
    for tag, (v, fs, fc, snr) in POINTS.items():
        base = cfg_at(v, fs, fc, snr)
        variants = {
            "as-is": {},
            "no 1/f": {"f_c": 0.0},
            "no drift": {"drift_sigma": 0.0},
            "no gain/offset": {"gain_sigma": 0.0, "offset_sigma": 0.0},
            "no dwell CV": {"motion": "fixed"},
            "electrical only": {"drift_sigma": 0.0, "gain_sigma": 0.0,
                                "offset_sigma": 0.0, "motion": "fixed"},
        }
        for vt, kw in variants.items():
            jobs.append(dict(base, **kw, n_reads=n,
                             decoders=["hmm", "hmm_tuned", "oracle_clock"],
                             tag=f"{tag}||{vt}"))
    rows = run_jobs8(jobs, reads, name=f"s8_d1_ablate{'_q' if quick else ''}")
    tblr = []
    for tag in POINTS:
        base = next((r for r in rows if r["tag"] == f"{tag}||as-is"), None)
        for vt in ("as-is", "no 1/f", "no drift", "no gain/offset",
                   "no dwell CV", "electrical only"):
            m = next((r for r in rows if r["tag"] == f"{tag}||{vt}"), None)
            if not m:
                continue
            tblr.append({"point": tag, "ablation": vt,
                         "hmm": m["acc_hmm"],
                         "d_hmm": m["acc_hmm"] - base["acc_hmm"],
                         "hmm_tuned": m["acc_hmm_tuned"],
                         "d_tuned": m["acc_hmm_tuned"] - base["acc_hmm_tuned"],
                         "oracle": m["acc_oracle_clock"],
                         "d_oracle": m["acc_oracle_clock"] - base["acc_oracle_clock"]})
    log(tab(tblr, ["point", "ablation", "hmm", "d_hmm", "hmm_tuned", "d_tuned",
                   "oracle", "d_oracle"],
            [15, 16, 8, 8, 10, 8, 8, 9],
            {k: "%.4f" for k in ("hmm", "hmm_tuned", "oracle")} |
            {k: "%+.4f" for k in ("d_hmm", "d_tuned", "d_oracle")}))
    return {"analytic": rows, "ablation": tblr}


# ===========================================================================
# D2. THE FIVE ATTACKS
# ===========================================================================
def d2_decoders(reads, quick=False):
    log("\n=== D2. DECODER-SIDE ATTACKS ===")
    log("  (a) spectral whitening front end       -> `whiten`")
    log("  (b) AR / noise-aware emissions         -> `whiten` (same operation;")
    log("      for AR(p) noise the exact k-mer-HMM emission with a constant")
    log("      state IS an iid Gaussian on the AR innovations)")
    log("  (c) wavelet / matched filtering        -> `denoise`, `events`")
    log("  (d) larger w                           -> w = 4, 5")
    log("  (e) joint velocity estimation          -> `erlang` (soft, Erlang")
    log("      dwell durations) and `events` (hard, change-point segmentation)")
    n = _n(quick)
    jobs = []
    for tag, (v, fs, fc, snr) in POINTS.items():
        for w in (4, 5):
            jobs.append(dict(cfg_at(v, fs, fc, snr, w=w), n_reads=n,
                             decoders=DECODERS, primary="hmm_tuned",
                             tag=f"{tag}|w{w}"))
    rows = run_jobs8(jobs, reads, name=f"s8_d2{'_q' if quick else ''}")
    rows.sort(key=lambda r: r["tag"])
    cols = ["tag", "snr_raw", "spb_decoded"] + [f"acc_{d}" for d in DECODERS]
    log(tab(rows, cols, [18, 8, 6] + [9] * len(DECODERS),
            {"snr_raw": "%.2f", "spb_decoded": "%.1f"} |
            {f"acc_{d}": "%.4f" for d in DECODERS}))

    # effective SNR gain: how much SNR would the BASELINE need to match this?
    log("\n-- effective SNR gain of each decoder (D2 deliverable) --")
    log("   measured by finding the SNR at which the session-7 baseline HMM")
    log("   reaches the accuracy the new decoder reaches at the base SNR.")
    ladder = []
    for tag, (v, fs, fc, snr) in POINTS.items():
        for s in np.round(np.geomspace(1.5, 60.0, 12), 3):
            ladder.append(dict(cfg_at(v, fs, fc, float(s)), n_reads=n,
                               decoders=["hmm"], primary="hmm",
                               tag=f"LAD|{tag}|{s:g}"))
    lrows = run_jobs8(ladder, reads, name=f"s8_d2_ladder{'_q' if quick else ''}")
    gains = []
    for tag, (v, fs, fc, snr) in POINTS.items():
        pts = sorted([(r["snr_raw"], r["acc_hmm"]) for r in lrows
                      if r["tag"].startswith(f"LAD|{tag}|")])
        xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
        base = next(r for r in rows if r["tag"] == f"{tag}|w4")
        for d in DECODERS:
            a = base.get(f"acc_{d}")
            if a is None:
                continue
            if a <= ys.min():
                need = xs.min()
            elif a >= ys.max():
                need = float("inf")
            else:
                need = float(np.interp(a, ys, xs))
            gains.append({"point": tag, "decoder": d, "acc": a,
                          "SNR_needed_by_baseline": need,
                          "eff_SNR_gain_x": need / max(base["snr_raw"], 1e-9)})
    log(tab(gains, ["point", "decoder", "acc", "SNR_needed_by_baseline",
                    "eff_SNR_gain_x"],
            [15, 14, 8, 22, 15],
            {"acc": "%.4f", "SNR_needed_by_baseline": "%.2f",
             "eff_SNR_gain_x": "%.2f"}))
    return {"matrix": rows, "ladder": lrows, "gains": gains}


# ===========================================================================
# D3. REDRAW THE PHASE DIAGRAM
# ===========================================================================
FC_GRID = [10.0, 30.0, 100.0, 300.0, 1.0e3, 3.0e3, 1.0e4, 3.0e4, 1.0e5]
SNR_GRID = [2.0, 3.0, 4.5, 7.0, 10.0, 14.0, 20.0, 30.0, 45.0]


def d3_phase(reads, quick=False, v=1.0e3, fs=30.0e3, decoders=None):
    log(f"\n=== D3. PHASE DIAGRAM REDRAWN  (v = {v:g} b/s, f_s = {fs:g} Hz) ===")
    n = _n(quick)
    decoders = decoders or ["hmm", "hmm_tuned", "erlang", "oracle_clock"]
    jobs = [dict(cfg_at(v, fs, fc, snr), n_reads=n, decoders=decoders,
                 primary="hmm_tuned", tag=f"P|{fc:g}|{snr:g}")
            for fc in FC_GRID for snr in SNR_GRID]
    rows = run_jobs8(jobs, reads,
                     name=f"s8_d3_phase_v{v:g}{'_q' if quick else ''}")
    grid = {}
    for r in rows:
        _, fc, snr = r["tag"].split("|")
        grid[(float(fc), float(snr))] = r
    contours = {}
    for d in decoders:
        key = f"acc_{d}"
        log(f"\n-- accuracy grid, decoder = {d} --")
        head = "  f_c \\ SNR   " + " ".join(f"{s:>6g}" for s in SNR_GRID)
        log(head)
        cont = {}
        for fc in FC_GRID:
            accs = [grid[(fc, s)].get(key, np.nan) for s in SNR_GRID]
            log(f"  {fc:>10g}   " + " ".join(f"{a:6.3f}" for a in accs))
            a = np.array(accs)
            ok = np.flatnonzero(a >= 0.90)
            if ok.size == 0:
                cont[fc] = float("inf")
            elif ok[0] == 0:
                cont[fc] = SNR_GRID[0]
            else:
                i = ok[0]
                x0, x1 = np.log(SNR_GRID[i - 1]), np.log(SNR_GRID[i])
                y0, y1 = a[i - 1], a[i]
                cont[fc] = float(np.exp(x0 + (0.90 - y0) / (y1 - y0) * (x1 - x0)))
        contours[d] = cont
        log(f"  90% contour (SNR_raw required): " +
            "  ".join(f"{fc:g}Hz:{('inf' if np.isinf(c) else f'{c:.1f}')}"
                      for fc, c in cont.items()))
    return {"rows": rows, "contours": contours, "v": v, "f_sample": fs}


# ===========================================================================
# D4. REAL PORE TYPES ON THE REDRAWN DIAGRAM
# ===========================================================================
# Every entry is ASSUMED. spread_frac is the k-mer level std as a fraction of
# the open-pore current -- the portable axis, because solid-state pores run
# 1-10 nA with proportionally larger noise. i_white is the current-noise
# density of the pore + front end together.
PORES = {
    "ONT-class protein pore": dict(f_c=50.0, spread_frac=0.050, i_white=0.050,
                                   i_open=200.0, note="triblock/lipid membrane, low capacitance"),
    "protein pore, best case": dict(f_c=10.0, spread_frac=0.060, i_white=0.040,
                                    i_open=200.0, note="optimistic end of the anchor box"),
    "SiN, untreated": dict(f_c=5.0e3, spread_frac=0.020, i_white=0.100,
                           i_open=1500.0, note="flicker-dominated, 1-10 kHz corner"),
    "SiN, surface-treated": dict(f_c=500.0, spread_frac=0.025, i_white=0.080,
                                 i_open=1500.0, note="coating + thick dielectric"),
    "SiN, low-cap + treated": dict(f_c=100.0, spread_frac=0.030, i_white=0.060,
                                   i_open=1500.0, note="small membrane, painted, PDMS"),
    "glass nanopipette": dict(f_c=1.0e3, spread_frac=0.018, i_white=0.090,
                              i_open=800.0, note="cheapest to fabricate"),
}


def d4_pores(reads, quick=False):
    log("\n=== D4. REAL PORE TYPES, DECODED ===")
    log("  Each pore is SIMULATED at its own physical parameters (all ASSUMED),")
    log("  at two operating points: v = 1000 b/s / 30 kSPS (the Part A grid) and")
    log("  v = 425 b/s / 4.5 kSPS (ONT-like, and what an ADS1256 can do easily).")
    n = _n(quick)
    log("  Motion matters as much as the pore (Part 0a/V3a), so each pore is")
    log("  run with an enzyme ratchet (CV 0.6), a well-regularised brake")
    log("  (CV 0.6) and an unregularised brake (CV 1.5).")
    jobs = []
    MOT = {"ratchet": dict(motion="ratchet", ratchet_cv=0.6),
           "brake cv0.6": dict(motion="braked", dwell_cv=0.6),
           "brake cv1.5": dict(motion="braked", dwell_cv=1.5)}
    for name, p in PORES.items():
        for lab, (v, fs) in (("v1000/30k", (1.0e3, 30.0e3)),
                             ("v425/4.5k", (425.0, 4.5e3))):
            kw = {k: v2 for k, v2 in p.items() if k != "note"}
            for mlab, mkw in MOT.items():
                jobs.append(dict(w=4, v_bases=v, f_sample=fs, **kw, **mkw,
                                 n_reads=n,
                                 decoders=["hmm", "hmm_tuned", "erlang",
                                           "oracle_clock"],
                                 primary="hmm_tuned",
                                 tag=f"{name}||{lab}||{mlab}"))
    rows = run_jobs8(jobs, reads, name=f"s8_d4_pores{'_q' if quick else ''}")
    rows.sort(key=lambda r: r["tag"])
    log(tab(rows, ["tag", "f_c", "snr_raw", "spb_decoded", "acc_hmm",
                   "acc_hmm_tuned", "acc_erlang", "acc_oracle_clock"],
            [40, 8, 8, 6, 9, 12, 9, 13],
            {"f_c": "%g", "snr_raw": "%.2f", "spb_decoded": "%.1f"} |
            {k: "%.4f" for k in ("acc_hmm", "acc_hmm_tuned", "acc_erlang",
                                 "acc_oracle_clock")}))
    return rows


def run(quick=False, only=None):
    log("=" * 78)
    log("SESSION 8 -- PART D': decoder-side SNR")
    log("=" * 78)
    env = env_info8()
    log(f"env: cuda {env.get('torch_cuda_available')}  gpu {env.get('gpu','-')}")
    reads, _ = build_reads8(_n(quick), READ_LEN, "s8D")
    out = load_ckpt8(f"s8_dprime{'_q' if quick else ''}") or {"env": env}
    only = only or ("d1", "d2", "d3")
    if "d1" in only:
        out["d1"] = d1_budget(reads, quick)
    if "d2" in only:
        out["d2"] = d2_decoders(reads, quick)
    if "d3" in only:
        out["d3_v1000"] = d3_phase(reads, quick, v=1.0e3, fs=30.0e3)
    save_ckpt8(f"s8_dprime{'_q' if quick else ''}", out)
    log("\nsaved -> results/ckpt8/s8_dprime.json")
    return out


if __name__ == "__main__":
    o = None
    for a in sys.argv[1:]:
        if a.startswith("--only"):
            o = a.split("=", 1)[1].split(",")
    run(quick="--quick" in sys.argv, only=o)
