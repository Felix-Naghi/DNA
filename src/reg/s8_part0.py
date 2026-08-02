"""SESSION 8 -- PART 0: re-derive what the broken session-6 channel corrupted.

Session 6's channel simulated at f_eff = min(f_sample, 16*v) and applied a
hand-tuned log-bandwidth rescale to a free `pink_frac`. Session 7 measured that
this was optimistic by up to +0.22 at the slow end -- i.e. exactly in the
HEAVY-BRAKING regime. Three session-6 headline results were computed there:

  0a  RO2  "the enzyme is a brake plus a dwell regulariser, not a pawl"
           (ratchet vs brake <= 0.044 at matched rate and CV; enzyme advantage
           +0.115 attributable to dwell regularity)
  0b  RO10 price gradients: SNR +0.206 / braking +0.019 / ADC rate -0.020 per
           doubling
  0c  the homopolymer ceiling 0.952, and whether an enzyme ratchet fixes
           homopolymers

Every one is re-run on session 7's channel, side by side with the session-6
number. Part V established that the iid-Gaussian HMM is the binding constraint
at ONT-class operating points, so every re-derivation is ALSO reported with the
perfect-clock-recovery decoder -- otherwise a decoder artefact is mistaken for
a physical gradient, which is how the BOM got priced in the first place.

Run:  python -m src.reg.s8_part0 [--quick]
"""
from __future__ import annotations

import sys

import numpy as np

from .align import homopolymer_runs, run_length_calls
from .channel7 import Channel7, with_snr
from .common import SEED, stable_hash
from .s8_common import env_info8, load_ckpt8, log, save_ckpt8, tab
from .s8_grid import build_reads8, run_jobs8

READ_LEN = 200
N_READS = 16
N_READS_Q = 6
RUN_LENS = list(range(1, 11))

# session-6 headline numbers, for the side-by-side column
S6 = {
    "ro2_mean_diff_vs_braked_cv1.5": 0.11546875,
    "ro2_max_abs_diff_vs_cv_matched": 0.04375,
    "ro2_by_point": {
        "v3000_snr3": (0.499375, 0.386875, 0.52125),
        "v3000_snr10": (0.88875, 0.700625, 0.9325),
        "v1000_snr3": (0.560000, 0.402500, 0.59375),
        "v1000_snr10": (0.883125, 0.771250, 0.87750),
        "v300_snr3": (0.578750, 0.494375, 0.615625),
        "v300_snr10": (0.847500, 0.757500, 0.862500),
        "v100_snr3": (0.620625, 0.485625, 0.625625),
        "v100_snr10": (0.768125, 0.723750, 0.768750),
    },
    "ro10_acc": {"base": 0.435, "brake2x": 0.45375, "snr2x": 0.64125,
                 "adc2x": 0.415, "pinkhalf": 0.473125},
    "ro10_grad": {"brake2x": 0.01875, "snr2x": 0.20625, "adc2x": -0.02000,
                  "pinkhalf": 0.038125},
    "ro10_costs": {"brake2x": 20.0, "snr2x": 150.0, "adc2x": 60.0,
                   "pinkhalf": 120.0},
    "homopolymer_ceilings": {
        "braked cv1.5, spb16, SNR10": 0.9524,   # see note in 0c
        "free (Poisson cv1), spb16, SNR10": 0.9528612666719679,
        "RATCHET (enzyme), spb16, SNR10": 0.9524016427378519,
    },
    "homopolymer_L90": {"braked cv1.5, spb16, SNR10": 1,
                        "free (Poisson cv1), spb16, SNR10": 2,
                        "RATCHET (enzyme), spb16, SNR10": 3,
                        "deterministic dwell cv0, spb16, SNR10": 3},
}

# session 6's default `pink_frac` was 0.30. In session 7's parameterisation the
# in-band pink fraction is DERIVED from f_c and the observed band, so the
# equivalent corner frequency depends on v. This helper reproduces it exactly,
# which is what makes the side-by-side comparison like-for-like.
def fc_for_pink_frac(pf, v_bases, f_sample=30e3, n_bases=READ_LEN):
    f_lo = v_bases / n_bases
    f_hi = f_sample / 2.0
    R = pf / (1.0 - pf)
    return float(R * (f_hi - f_lo) / np.log(f_hi / f_lo))


def _snr_job(v, snr, f_c, f_sample=30e3, w=4, **kw):
    """A Channel7 job dict whose LEVEL SPREAD is set to hit `snr` raw SNR."""
    c = Channel7(w=w, v_bases=v, f_sample=f_sample, f_c=f_c, **kw)
    c = with_snr(c, snr, READ_LEN)
    d = {f: getattr(c, f) for f in Channel7.__dataclass_fields__}
    d["snr_target"] = snr
    return d


def _n(quick):
    return N_READS_Q if quick else N_READS


# ===========================================================================
# 0a. RO2 -- THE HINGE
# ===========================================================================
def r0a(reads, quick=False):
    log("\n=== 0a. RO2 RE-DERIVED -- ratchet vs brake at matched rate ===")
    log("  session 6: |ratchet - braked_cv0.6| <= 0.044 (gate < 0.05, PASSED);")
    log("             enzyme advantage over braked_cv1.5 = +0.115, attributed")
    log("             to dwell regularity rather than to a pawl.")
    n = _n(quick)
    jobs = []
    VS = (3e3, 1e3, 3e2, 1e2)
    for v in VS:
        fc_match = fc_for_pink_frac(0.30, v)
        for snr in (3.0, 10.0):
            for fclab, fc in (("s6pink", fc_match), ("fc100", 100.0)):
                for tag, mk in (("ratchet", dict(motion="ratchet")),
                                ("braked_cv1.5", dict(motion="braked", dwell_cv=1.5)),
                                ("braked_cvmatched", dict(motion="braked", dwell_cv=0.6))):
                    jobs.append(dict(
                        _snr_job(v, snr, fc, **mk), n_reads=n,
                        decoders=["hmm", "oracle_clock"],
                        tag=f"{tag}|v{v:g}|snr{snr:g}|{fclab}"))
    rows = run_jobs8(jobs, reads, name=f"s8_0a_ro2{'_q' if quick else ''}")

    def acc(tag, key):
        m = [r for r in rows if r["tag"] == tag]
        return float(m[0][key]) if m else float("nan")

    out, table = {}, []
    for dec, key in (("iid HMM", "acc_hmm"),
                     ("perfect clock", "acc_oracle_clock")):
        diffs_cv15, diffs_cvm = [], []
        for v in VS:
            for snr in (3.0, 10.0):
                for fclab in ("s6pink", "fc100"):
                    sfx = f"|v{v:g}|snr{snr:g}|{fclab}"
                    a = {t: acc(t + sfx, key)
                         for t in ("ratchet", "braked_cv1.5", "braked_cvmatched")}
                    s6 = S6["ro2_by_point"].get(f"v{v:g}_snr{snr:g}")
                    table.append({
                        "decoder": dec, "point": f"v{v:g} snr{snr:g} {fclab}",
                        "ratchet": a["ratchet"], "braked1.5": a["braked_cv1.5"],
                        "brakedCVm": a["braked_cvmatched"],
                        "R-Bcvm": a["ratchet"] - a["braked_cvmatched"],
                        "R-B1.5": a["ratchet"] - a["braked_cv1.5"],
                        "s6 R-Bcvm": (s6[0] - s6[2]) if s6 else float("nan")})
                    diffs_cv15.append(a["ratchet"] - a["braked_cv1.5"])
                    diffs_cvm.append(a["ratchet"] - a["braked_cvmatched"])
        out[dec] = {
            "mean_diff_vs_braked_cv1.5": float(np.mean(diffs_cv15)),
            "mean_diff_vs_cv_matched": float(np.mean(diffs_cvm)),
            "max_abs_diff_vs_cv_matched": float(np.max(np.abs(diffs_cvm))),
            "gate_passed": bool(np.max(np.abs(diffs_cvm)) < 0.05)}

    log(tab(table, ["decoder", "point", "ratchet", "braked1.5", "brakedCVm",
                    "R-Bcvm", "R-B1.5", "s6 R-Bcvm"],
            [14, 22, 8, 9, 9, 8, 8, 10],
            {k: "%+.4f" for k in ("R-Bcvm", "R-B1.5", "s6 R-Bcvm")} |
            {k: "%.4f" for k in ("ratchet", "braked1.5", "brakedCVm")}))
    log("")
    for dec, o in out.items():
        log(f"  {dec:14s} gate |R - B(cv matched)| max = "
            f"{o['max_abs_diff_vs_cv_matched']:.4f}  "
            f"({'PASS' if o['gate_passed'] else 'FAIL'} vs 0.05)   "
            f"enzyme advantage over cv1.5 = "
            f"{o['mean_diff_vs_braked_cv1.5']:+.4f}")
    log(f"  session 6      gate = {S6['ro2_max_abs_diff_vs_cv_matched']:.4f} "
        f"(PASS)   enzyme advantage = "
        f"{S6['ro2_mean_diff_vs_braked_cv1.5']:+.4f}")
    return {"rows": rows, "summary": out, "table": table}


# ===========================================================================
# 0b. RO10 -- PRICE GRADIENTS AS A FUNCTION OF POSITION IN (f_c, SNR)
# ===========================================================================
def r0b(reads, quick=False):
    log("\n=== 0b. RO10 RE-DERIVED -- price gradients across (f_c, SNR) ===")
    log("  session 6 (single point, v=1000, SNR 3, 30 kSPS, pink_frac 0.30):")
    log("    SNR x2 +0.206 | braking x2 +0.019 | ADC x2 -0.020 | pink/2 +0.038")
    n = _n(quick)
    FCS = (30.0, 300.0, 3000.0, 1.0e5)
    SNRS = (3.0, 7.0, 14.0)
    jobs = []
    for fc in FCS:
        for snr in SNRS:
            base = dict(v=1e3, snr=snr, f_c=fc, f_sample=30e3)
            arms = {
                "base":     _snr_job(1e3, snr, fc, motion="braked"),
                "brake2x":  _snr_job(5e2, snr, fc, motion="braked"),
                "snr2x":    _snr_job(1e3, 2 * snr, fc, motion="braked"),
                "adc2x":    _snr_job(1e3, snr, fc, f_sample=60e3, motion="braked"),
                "corner/10": _snr_job(1e3, snr, fc / 10.0, motion="braked"),
            }
            for t, j in arms.items():
                jobs.append(dict(j, n_reads=n,
                                 decoders=["hmm", "oracle_clock"],
                                 tag=f"{t}|fc{fc:g}|snr{snr:g}"))
    rows = run_jobs8(jobs, reads, name=f"s8_0b_ro10{'_q' if quick else ''}")

    def acc(tag, key):
        m = [r for r in rows if r["tag"] == tag]
        return float(m[0][key]) if m else float("nan")

    # NOTE on `snr2x` and `adc2x`: with the SNR axis defined at the ADC band,
    # doubling f_sample at FIXED snr_raw means the level spread was doubled too.
    # That is not what buying a faster ADC does. `adc2x_honest` instead holds
    # the PHYSICAL pore (spread_frac, i_white, f_c) fixed and only raises
    # f_sample, letting snr_raw fall as the noise band widens -- which is what
    # actually happens on a bench. Both are reported.
    jobs2 = []
    for fc in FCS:
        for snr in SNRS:
            j = _snr_job(1e3, snr, fc, motion="braked")
            j2 = dict(j); j2["f_sample"] = 60e3
            jobs2.append(dict(j2, n_reads=n, decoders=["hmm", "oracle_clock"],
                              tag=f"adc2x_honest|fc{fc:g}|snr{snr:g}"))
    rows += run_jobs8(jobs2, reads,
                      name=f"s8_0b_ro10_adc{'_q' if quick else ''}")

    table, out = [], {}
    ARMS = ("brake2x", "snr2x", "adc2x", "adc2x_honest", "corner/10")
    for key, dec in (("acc_hmm", "iid HMM"),
                     ("acc_oracle_clock", "perfect clock")):
        for fc in FCS:
            for snr in SNRS:
                b = acc(f"base|fc{fc:g}|snr{snr:g}", key)
                row = {"decoder": dec, "f_c": fc, "SNR": snr, "base": b}
                for a in ARMS:
                    row[a] = acc(f"{a}|fc{fc:g}|snr{snr:g}", key) - b
                table.append(row)
                out[f"{dec}|fc{fc:g}|snr{snr:g}"] = row
    log(tab(table, ["decoder", "f_c", "SNR", "base"] + list(ARMS),
            [14, 8, 5, 7, 8, 8, 8, 12, 9],
            {"f_c": "%g", "SNR": "%g", "base": "%.4f"} |
            {a: "%+.4f" for a in ARMS}))
    log("\n  delta is the accuracy change from ONE DOUBLING (corner/10 is one "
        "decade).")
    log("  adc2x holds snr_raw fixed (session 6's convention: implicitly buys "
        "signal too);")
    log("  adc2x_honest holds the PHYSICAL pore fixed and lets the noise band "
        "widen.")
    return {"rows": rows, "table": table}


# ===========================================================================
# 0c. HOMOPOLYMER CEILING
# ===========================================================================
def plant_reads(n_reads, run_len, rng, spacer=12):
    """Verbatim from p5_homopolymer.plant_reads (same construction, same seed
    policy) so the ceilings are comparable."""
    out = []
    for _ in range(n_reads):
        parts = []
        for _ in range(10):
            parts.append(rng.integers(0, 4, spacer))
            b = int(rng.integers(0, 4))
            while parts[-1][-1] == b:
                parts[-1][-1] = int(rng.integers(0, 4))
            parts.append(np.full(run_len, b))
        parts.append(rng.integers(0, 4, spacer))
        out.append(np.concatenate(parts).astype(np.int8))
    return out


def _hp_job(args):
    from .evaluate import decode
    from .evaluate7 import simulate_and_prepare7
    from .levels import level_table
    from .s8_decoders import eval_ceilings, segments_from_pos, pool_segments, \
        oracle_clock_decode
    tag, cfgkw, run_len, n_reads, seed = args
    rng = np.random.default_rng(seed)
    cfg = Channel7(**cfgkw)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    reads = plant_reads(n_reads, run_len, rng)
    res = {}
    for dec in ("hmm", "oracle_clock"):
        correct, tot, called = 0, 0, []
        for b in reads:
            r = simulate_and_prepare7(b, cfg, rng, lv)
            if dec == "hmm":
                call = decode(r, cfg, lv, "hmm")
            else:
                factor = int(r.get("dec_factor", 1))
                xn = np.asarray(r["xn"], np.float64) - float(r["shift_cal"])
                s, e, pos = segments_from_pos(r["pos_of_sample"], factor)
                y, cnt, keep = pool_segments(xn, s, e)
                pos = pos[keep]
                if y.shape[0] < 2:
                    continue
                d = np.clip(np.concatenate([[0], np.diff(pos)]), -1, 2)
                call = oracle_clock_decode(y, cnt, d, cfg.w, lv,
                                           float(r["sigma_cal"]),
                                           float(r["scale_cal"]))
            rl = run_length_calls(b, call, min_len=run_len, max_len=run_len)
            for L, calls in rl.items():
                for c in calls:
                    tot += 1
                    called.append(c)
                    if c == L:
                        correct += 1
        res[dec] = {"n": tot, "p_correct": correct / max(tot, 1),
                    "mean_called": float(np.mean(called)) if called else np.nan}
    return {"tag": tag, "run_len": run_len, **res}


def r0c(quick=False):
    from multiprocessing import Pool
    log("\n=== 0c. HOMOPOLYMER CEILING RE-DERIVED ===")
    log("  session 6: ceiling 0.952 (braked and ratchet indistinguishable);")
    log("             L90 = 1 (braked cv1.5), 2 (free), 3 (ratchet).")
    n_reads = 3 if quick else 6
    cached = load_ckpt8(f"s8_0c_homopolymer{'_q' if quick else ''}")
    v16 = 30e3 / 16
    fc_m = fc_for_pink_frac(0.30, v16)
    conditions = {
        "braked cv1.5, spb16, SNR10": dict(
            _snr_job(v16, 10.0, fc_m, motion="braked", dwell_cv=1.5)),
        "free (Poisson cv1), spb16, SNR10": dict(
            _snr_job(v16, 10.0, fc_m, motion="free")),
        "RATCHET (enzyme), spb16, SNR10": dict(
            _snr_job(v16, 10.0, fc_m, motion="ratchet")),
        "deterministic dwell cv0, spb16, SNR10": dict(
            _snr_job(v16, 10.0, fc_m, motion="braked", dwell_cv=0.0)),
        "ONT-class ratchet, spb10.6, f_c 50": dict(
            w=4, v_bases=425.0, f_sample=4500.0, f_c=50.0, i_open=200.0,
            spread_frac=0.05, i_white=0.05, motion="ratchet", ratchet_cv=0.6,
            p_stay=0.10, p_skip=0.03, p_back=0.01),
    }
    if cached is not None:
        rows = cached["rows"]
    else:
        jobs = [(tag, {k: v for k, v in kw.items()
                       if k in Channel7.__dataclass_fields__},
                 L, n_reads, SEED + 31 * L + stable_hash(tag, 9999))
                for tag, kw in conditions.items() for L in RUN_LENS]
        log(f"  {len(jobs)} (condition x run length) jobs, {n_reads} reads each")
        with Pool(18) as p:
            rows = p.map(_hp_job, jobs, chunksize=1)
        save_ckpt8(f"s8_0c_homopolymer{'_q' if quick else ''}", {"rows": rows})

    # genome homopolymer content -- identical computation to session 6
    from .common import load_genomes
    _, seqs = load_genomes()
    hist = np.zeros(64, dtype=np.int64)
    total = 0
    for s in seqs:
        _, lens, _ = homopolymer_runs(s)
        total += int(s.shape[0])
        for L in lens:
            if L < 64:
                hist[L] += int(L)
    frac_exact = {L: float(hist[L] / total) for L in range(1, 16)}

    out, table = {}, []
    for dec in ("hmm", "oracle_clock"):
        for tag in conditions:
            p = {L: next((r[dec]["p_correct"] for r in rows
                          if r["tag"] == tag and r["run_len"] == L), 0.0)
                 for L in RUN_LENS}
            loss = sum(frac_exact.get(L, 0.0)
                       * (1.0 - (p.get(L, 0.0) if L <= max(RUN_LENS) else 0.0))
                       / max(L, 1) for L in range(1, 16))
            L90 = max([L for L in RUN_LENS if p[L] >= 0.90], default=0)
            L50 = max([L for L in RUN_LENS if p[L] >= 0.50], default=0)
            out[f"{dec}|{tag}"] = {"ceiling": 1.0 - loss, "L90": L90,
                                   "L50": L50, "p_correct": p}
            table.append({"decoder": dec, "condition": tag,
                          "ceiling": 1.0 - loss, "L90": L90, "L50": L50,
                          "s6 ceiling": S6["homopolymer_ceilings"].get(tag, ""),
                          "s6 L90": S6["homopolymer_L90"].get(tag, "")})
    log(tab(table, ["decoder", "condition", "ceiling", "L90", "L50",
                    "s6 ceiling", "s6 L90"],
            [14, 38, 8, 4, 4, 10, 7],
            {"ceiling": "%.4f", "s6 ceiling": "%.4f"}))
    log("\n  P(called run length == true length), by run length:")
    for dec in ("hmm", "oracle_clock"):
        log(f"  -- {dec} --")
        log("  " + "condition".ljust(38)
            + " ".join(f"L{L}".rjust(6) for L in RUN_LENS))
        for tag in conditions:
            cells = [f"{out[f'{dec}|{tag}']['p_correct'][L]:6.2f}"
                     for L in RUN_LENS]
            log("  " + tag.ljust(38) + " ".join(cells))
    return {"rows": rows, "summary": out, "frac_exact": frac_exact,
            "table": table}


# ===========================================================================
def run(quick=False):
    log("=" * 78)
    log("SESSION 8 -- PART 0: re-derive what the broken session-6 channel "
        "corrupted")
    log("=" * 78)
    env = env_info8()
    log(f"env: python {env['python']}  numpy {env['numpy']}  "
        f"cuda {env.get('torch_cuda_available')}")
    reads, _ = build_reads8(_n(quick), READ_LEN, "s80")
    log(f"reads: {len(reads)} x {READ_LEN} bases, seed 1337")
    out = {"env": env}
    out["a_ro2"] = r0a(reads, quick)
    out["b_ro10"] = r0b(reads, quick)
    out["c_homopolymer"] = r0c(quick)
    save_ckpt8(f"s8_part0{'_q' if quick else ''}", out)
    log("\nsaved -> results/ckpt8/s8_part0.json")
    return out


if __name__ == "__main__":
    run(quick="--quick" in sys.argv)
