"""SESSION 8 -- PART C: dwell regularity, with a concrete target.

Gated on Part 0a, which CONFIRMED RO2, so this part is live.

C1 what dwell CV is required at v ~ 1000 b/s with f_s <= 30 kSPS
C2 is dwell variance thermal (irreducible) or sequence-dependent (free to
   model in the decoder)? Run first -- it may collapse the part
C3 voltage / Peclet: higher voltage regularises dwell AND speeds translocation
   past the v ~ 1000 optimum. Find the joint optimum
C4 geometry: channel length and drag
C5 decoder-side regularisation -- already covered by D2(e)

Run:  python -m src.reg.s8_partC [--quick]
"""
from __future__ import annotations

import sys

import numpy as np

from .channel7 import Channel7, with_snr
from .s8_common import log, save_ckpt8, tab
from .s8_grid import build_reads8, run_jobs8

READ_LEN = 200
N_READS = 16


def _cfg(v, fs, fc, snr, **kw):
    c = with_snr(Channel7(w=4, v_bases=v, f_sample=fs, f_c=fc, **kw), snr,
                 READ_LEN)
    return {f: getattr(c, f) for f in Channel7.__dataclass_fields__}


def c1_required_cv(reads, quick=False):
    log("\n=== C1. THE REQUIRED DWELL CV AT v = 1000 b/s, f_s <= 30 kSPS ===")
    n = 6 if quick else N_READS
    CVS = [0.05, 0.15, 0.3, 0.6, 1.0, 1.5, 2.0]
    jobs = []
    for fc, snr in ((300.0, 14.0), (300.0, 7.0), (100.0, 7.0), (3.0e3, 7.0)):
        for cv in CVS:
            jobs.append(dict(_cfg(1.0e3, 30.0e3, fc, snr, motion="braked",
                                  dwell_cv=cv), n_reads=n,
                             decoders=["hmm", "hmm_tuned", "oracle_clock"],
                             primary="hmm_tuned",
                             tag=f"fc{fc:g}|snr{snr:g}|cv{cv:g}"))
    rows = run_jobs8(jobs, reads, name=f"s8_c1_cv{'_q' if quick else ''}")
    out = []
    for fc, snr in ((300.0, 14.0), (300.0, 7.0), (100.0, 7.0), (3.0e3, 7.0)):
        rec = {"point": f"f_c {fc:g}, SNR {snr:g}"}
        for cv in CVS:
            m = next(r for r in rows if r["tag"] == f"fc{fc:g}|snr{snr:g}|cv{cv:g}")
            rec[f"cv{cv:g}"] = m["acc_hmm_tuned"]
        out.append(rec)
    log(tab(out, ["point"] + [f"cv{c:g}" for c in CVS],
            [20] + [8] * len(CVS), {f"cv{c:g}": "%.4f" for c in CVS}))
    log("\n  required CV for 90% (tuned HMM), by interpolation:")
    req = {}
    for rec in out:
        xs = np.array(CVS)
        ys = np.array([rec[f"cv{c:g}"] for c in CVS])
        ok = np.flatnonzero(ys >= 0.90)
        if ok.size == 0:
            req[rec["point"]] = float("nan")
            log(f"    {rec['point']:22s} 90% NOT reached at any CV")
        else:
            i = int(ok[-1])
            if i == len(CVS) - 1:
                r = CVS[-1]
            else:
                x0, x1 = np.log(xs[i]), np.log(xs[i + 1])
                r = float(np.exp(x0 + (ys[i] - 0.90) / (ys[i] - ys[i + 1])
                                 * (x1 - x0)))
            req[rec["point"]] = r
            log(f"    {rec['point']:22s} CV <= {r:.2f}")
    return {"rows": rows, "table": out, "required_cv": req}


def c2_thermal_or_sequence(reads, quick=False):
    log("\n=== C2. IS DWELL VARIANCE THERMAL OR SEQUENCE-DEPENDENT? ===")
    log("  STATED PLAINLY: session 6/7's motion model draws every dwell from a")
    log("  Gamma distribution that does NOT depend on the sequence")
    log("  (src/reg/channel.py, gamma_dwells / motion_path). So the model")
    log("  ASSUMES the variance is thermal. It cannot answer C2 from the")
    log("  inside, and pretending otherwise would be circular.")
    log("  What the model CAN do is BOUND the prize: if dwell variance were")
    log("  entirely sequence-dependent, a decoder that had learned the")
    log("  sequence->dwell map would know every dwell exactly, which is the")
    log("  perfect-clock decoder already measured in Part V and D'.")
    n = 6 if quick else N_READS
    jobs = []
    for cv in (0.6, 1.5):
        jobs.append(dict(_cfg(1.0e3, 30.0e3, 300.0, 7.0, motion="braked",
                              dwell_cv=cv), n_reads=n,
                         decoders=["hmm", "hmm_tuned", "oracle_clock"],
                         primary="hmm_tuned", tag=f"cv{cv:g}"))
    rows = run_jobs8(jobs, reads, name=f"s8_c2{'_q' if quick else ''}")
    log(tab(rows, ["tag", "acc_hmm", "acc_hmm_tuned", "acc_oracle_clock"],
            [8, 10, 13, 16],
            {k: "%.4f" for k in ("acc_hmm", "acc_hmm_tuned",
                                 "acc_oracle_clock")}))
    for r in rows:
        log(f"    {r['tag']}: knowing every dwell exactly is worth "
            f"{r['acc_oracle_clock'] - r['acc_hmm_tuned']:+.4f}")
    log("\n  => the ENTIRE prize for perfectly predicting dwell -- whether by")
    log("     physics or by a learned sequence->dwell map -- is bounded above")
    log("     by that number. It is large, which is why D2(e) and Part E' are")
    log("     where the session spends its effort. Whether the variance is")
    log("     actually predictable is a BENCH question and goes on the")
    log("     falsification list, not into a simulation that assumed the")
    log("     answer.")
    return rows


def c3_voltage(reads, quick=False):
    log("\n=== C3. VOLTAGE / PECLET: THE JOINT OPTIMUM ===")
    log("  ASSUMED scaling, stated explicitly:")
    log("    v(V)  = v_ref * (V / V_ref)          drift-dominated translocation")
    log("    CV(V) = CV_ref * sqrt(V_ref / V)     Peclet number ~ V, and the")
    log("                                          dwell CV of a biased random")
    log("                                          walk falls as 1/sqrt(Pe)")
    log("    SNR is held at the pore's PHYSICAL value: raising V raises both")
    log("    the level spread and the current noise, so spread_frac is fixed")
    log("    and only the band changes. That is the conservative choice.")
    n = 6 if quick else N_READS
    V_REF, V_CV, V_V = 180.0, 1.5, 1.0e3
    jobs = []
    Vs = [45.0, 90.0, 180.0, 360.0, 720.0, 1440.0]
    for V in Vs:
        v = V_V * (V / V_REF)
        cv = V_CV * np.sqrt(V_REF / V)
        for fc in (100.0, 300.0, 3.0e3):
            jobs.append(dict(_cfg(v, 30.0e3, fc, 7.0, motion="braked",
                                  dwell_cv=float(cv)), n_reads=n,
                             decoders=["hmm", "hmm_tuned", "oracle_clock"],
                             primary="hmm_tuned",
                             tag=f"V{V:g}|fc{fc:g}"))
    rows = run_jobs8(jobs, reads, name=f"s8_c3_voltage{'_q' if quick else ''}")
    tbl = []
    for V in Vs:
        v = V_V * (V / V_REF)
        cv = V_CV * np.sqrt(V_REF / V)
        rec = {"V (mV)": V, "v (b/s)": v, "dwell CV": cv,
               "spb": 30.0e3 / v}
        for fc in (100.0, 300.0, 3.0e3):
            m = next(r for r in rows if r["tag"] == f"V{V:g}|fc{fc:g}")
            rec[f"acc fc{fc:g}"] = m["acc_hmm_tuned"]
            rec[f"orc fc{fc:g}"] = m["acc_oracle_clock"]
        tbl.append(rec)
    cols = ["V (mV)", "v (b/s)", "dwell CV", "spb"] + \
        [f"{p} fc{fc:g}" for fc in (100.0, 300.0, 3.0e3) for p in ("acc", "orc")]
    log(tab(tbl, cols, [8, 9, 9, 7] + [9] * 6,
            {"V (mV)": "%.0f", "v (b/s)": "%.0f", "dwell CV": "%.2f",
             "spb": "%.1f"} |
            {c: "%.4f" for c in cols if c.startswith(("acc", "orc"))}))
    for fc in (100.0, 300.0, 3.0e3):
        best = max(tbl, key=lambda r: r[f"acc fc{fc:g}"])
        bo = max(tbl, key=lambda r: r[f"orc fc{fc:g}"])
        log(f"    f_c {fc:g} Hz: tuned-HMM optimum at V = {best['V (mV)']:.0f} mV "
            f"(v = {best['v (b/s)']:.0f} b/s, CV {best['dwell CV']:.2f}) -> "
            f"{best[f'acc fc{fc:g}']:.4f}")
        log(f"                perfect-clock optimum at V = {bo['V (mV)']:.0f} mV "
            f"-> {bo[f'orc fc{fc:g}']:.4f}")
    return {"rows": rows, "table": tbl}


def c4_geometry(reads, quick=False):
    log("\n=== C4. GEOMETRY: CHANNEL LENGTH AND DRAG ===")
    log("  ASSUMED scaling: a longer / higher-drag channel slows the strand")
    log("  and averages more independent thermal kicks per base, so")
    log("    v ~ v_ref / L      and      CV ~ CV_ref / sqrt(L)")
    log("  with L the drag length in units of the reference pore. This is the")
    log("  same trade as C3 run in the other direction -- it buys regularity")
    log("  WITHOUT overshooting the v ~ 1000 optimum, which voltage cannot.")
    n = 6 if quick else N_READS
    jobs = []
    Ls = [0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
    for L in Ls:
        v = 4.0e3 / L
        cv = 1.5 / np.sqrt(L)
        for fc in (300.0,):
            jobs.append(dict(_cfg(v, 30.0e3, fc, 7.0, motion="braked",
                                  dwell_cv=float(cv)), n_reads=n,
                             decoders=["hmm", "hmm_tuned", "oracle_clock"],
                             primary="hmm_tuned", tag=f"L{L:g}"))
    rows = run_jobs8(jobs, reads, name=f"s8_c4_geom{'_q' if quick else ''}")
    tbl = [{"drag L": L, "v (b/s)": 4.0e3 / L, "dwell CV": 1.5 / np.sqrt(L),
            "spb": 30.0e3 / (4.0e3 / L),
            "tuned HMM": next(r for r in rows if r["tag"] == f"L{L:g}")["acc_hmm_tuned"],
            "perfect clock": next(r for r in rows if r["tag"] == f"L{L:g}")["acc_oracle_clock"]}
           for L in Ls]
    log(tab(tbl, ["drag L", "v (b/s)", "dwell CV", "spb", "tuned HMM",
                  "perfect clock"],
            [8, 9, 9, 7, 11, 14],
            {"drag L": "%.2f", "v (b/s)": "%.0f", "dwell CV": "%.2f",
             "spb": "%.1f", "tuned HMM": "%.4f", "perfect clock": "%.4f"}))
    best = max(tbl, key=lambda r: r["tuned HMM"])
    log(f"    optimum drag L = {best['drag L']:.2f} -> v = {best['v (b/s)']:.0f} "
        f"b/s, CV {best['dwell CV']:.2f}, acc {best['tuned HMM']:.4f}")
    return {"rows": rows, "table": tbl}


def run(quick=False):
    log("=" * 78)
    log("SESSION 8 -- PART C: dwell regularity (gated on 0a, which CONFIRMED RO2)")
    log("=" * 78)
    reads, _ = build_reads8(6 if quick else N_READS, READ_LEN, "s8C")
    out = {}
    out["c2"] = c2_thermal_or_sequence(reads, quick)
    out["c1"] = c1_required_cv(reads, quick)
    out["c3"] = c3_voltage(reads, quick)
    out["c4"] = c4_geometry(reads, quick)
    log("\n=== C5. DECODER-SIDE REGULARISATION ===")
    log("  Covered by D2(e): the Erlang-duration HMM and the duration-aware")
    log("  event decoder ARE decoder-side dwell regularisation, and both were")
    log("  measured there. Neither closes the gap to perfect clock recovery;")
    log("  the learned decoder in Part E' is the remaining candidate.")
    save_ckpt8(f"s8_partC{'_q' if quick else ''}", out)
    log("\nsaved -> results/ckpt8/s8_partC.json")
    return out


if __name__ == "__main__":
    run(quick="--quick" in sys.argv)
