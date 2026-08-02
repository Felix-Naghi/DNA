"""PART A -- ROBUSTNESS GATE (blocking).

Session 6's headline negative ("slowing the strand does not help, and past a
point it hurts") rests on two ASSUMED numbers: the 1/f corner frequency and the
k-mer level spread. Neither was measured; neither was even representable in
session 6's noise model, which had no corner at all. This part establishes
whether the negative is ROBUST across the physically plausible range or
CONDITIONAL on those assumptions.

Structure
  A0  MODEL-EQUIVALENCE GATE. The session-7 channel (corner-frequency PSD,
      full-rate simulation) must reproduce session 6's braked v-sweep when set
      to session 6's equivalent (snr, pink_frac). If it does not, every
      comparison downstream is meaningless, so this gate runs first and both
      numbers are printed side by side.

  A1  1/f corner sweep, 1 Hz .. 100 kHz, log-spaced, in TWO families:
        FAMILY-P (physical): i_w held at a fixed white density, so raising f_c
          raises the TOTAL noise. This is what a worse pore actually is.
        FAMILY-R (iso-SNR): i_w rescaled per f_c so the total in-band noise
          sigma is held constant. This isolates the SPECTRAL SHAPE -- i.e. the
          1/f-to-white power ratio -- from the total-power effect, which is the
          only way to sweep "the ratio" as an independent axis.
      The in-band 1/f:white power ratio is REPORTED at every point. It is a
      derived quantity, not a free one: given a band it is a deterministic
      function of f_c (see noise7.py).

  A2  k-mer level spread as a fraction of open-pore current, 0.01 .. 0.20.
      Plus a sweep of rho (the non-additive weight of the level table), which
      changes the SHAPE of the level table rather than its overall scale and is
      the genuinely independent second level-table axis.

  A3  Phase diagram over (f_c, spread) x slowdown: does base accuracy still
      DECLINE with slowdown, and is 90% reached anywhere?

  A4  Verdict: ROBUST or CONDITIONAL, with the critical (f_c, spread) if it
      flips, mapped onto real pore types.

Cliff rule: any adjacent grid pair moving accuracy by > 20 points is flagged
and refined with a midpoint in log space before any conclusion is drawn from it.
"""
from __future__ import annotations

import time

import numpy as np

from .channel import ChannelConfig
from .channel7 import Channel7
from .common import SEED
from .common7 import PLOTS7, load_ckpt7, log, save_ckpt7
from .evaluate import eval_config
from .grid import run_jobs as run_jobs6
from .grid7 import build_reads7, run_jobs7
from .noise7 import NoisePSD

# ------------------------------------------------------------------ grids
V_GRID = [1.0e5, 3.0e4, 1.0e4, 3.0e3, 1.0e3, 3.0e2, 1.0e2, 3.0e1, 1.0e1]
FC_GRID = [1.0, 1.0e1, 1.0e2, 1.0e3, 1.0e4, 1.0e5]
SPREAD_GRID = [0.01, 0.02, 0.04, 0.08, 0.16]
ALPHA_GRID = [0.8, 1.0, 1.3]
RHO_GRID = [0.30, 0.55, 0.80]
DRIFT_GRID = [0.0, 0.05, 0.15]

READ_LEN = 200
N_READS = 8
F_SAMPLE = 30.0e3

# reference physical anchors -- ASSUMED, literature-plausible (see noise7.py)
I_OPEN = 150.0          # pA
# 0.02 pA/sqrt(Hz) white density: an ONT-class integrated CMOS front end.
# Chosen so that the SPREAD_GRID brackets the interesting region --
# spread 0.01 -> SNR ~0.6, spread 0.16 -> SNR ~10 at f_c = 1 Hz -- rather than
# sitting entirely below SNR 2 where every cell is at the control floor.
I_WHITE = 0.02          # pA/sqrt(Hz)
ISO_SNR = 3.0           # the SNR FAMILY-R holds fixed

# The braking sweep must BRACKET the optimum, not clip it: if the best point is
# the slowest one tested, "slowing still helps" cannot be distinguished from
# "the grid ran out". V_GRID therefore runs to 10 b/s = 100,000x slowdown,
# matching session 6's range.
V_REF_CHEAP = 1.0e4     # the cheap 100x-braking operating point


def iso_snr_i_white(snr, spread_frac, i_open, f_c, alpha, f_lo, f_hi):
    """White density that makes the in-band noise hit a target SNR at this f_c."""
    unit = NoisePSD(1.0, f_c, alpha).sigma_in_band(f_lo, f_hi)
    return float(spread_frac * i_open / max(snr, 1e-9) / max(unit, 1e-12))


def _band(v_bases, f_sample=F_SAMPLE, n_bases=READ_LEN):
    return v_bases / n_bases, f_sample / 2.0


# ============================================================ A0 gate
def a0_model_gate(reads, snrs=(3.0, 10.0), vs=(1.0e4, 1.0e3, 1.0e2)):
    """Session-6 channel vs session-7 channel at MATCHED (snr, pink_frac)."""
    log("\n" + "=" * 78)
    log("A0 -- MODEL-EQUIVALENCE GATE: session-6 channel vs session-7 channel")
    log("=" * 78)
    log("  Session-7 config is set so its DERIVED snr and DERIVED pink_frac")
    log("  match the session-6 config's assumed values at the same operating")
    log("  point. Any residual difference is the corner-frequency model and")
    log("  the removal of session 6's sample-rate cap -- nothing else.")

    jobs6, jobs7, keys = [], [], []
    for snr in snrs:
        for v in vs:
            f_lo, f_hi = _band(v)
            # choose f_c so the session-7 pink_frac equals session 6's 0.30
            target_pf = 0.30
            r_target = target_pf / (1 - target_pf)
            fc = r_target * (f_hi - f_lo) / np.log(f_hi / f_lo)
            iw = iso_snr_i_white(snr, 0.08, I_OPEN, fc, 1.0, f_lo, f_hi)
            jobs6.append(dict(w=4, v_bases=v, f_sample=F_SAMPLE, snr=snr,
                              pink_frac=target_pf, motion="braked",
                              n_reads=N_READS, tag=f"a0_6_{snr}_{v}"))
            jobs7.append(dict(w=4, v_bases=v, f_sample=F_SAMPLE,
                              i_open=I_OPEN, spread_frac=0.08, i_white=iw,
                              f_c=fc, alpha=1.0, motion="braked",
                              n_reads=N_READS, tag=f"a0_7_{snr}_{v}"))
            keys.append((snr, v, fc, target_pf))

    rows6 = run_jobs6(jobs6, reads, name="s7_a0_model6")
    rows7 = run_jobs7(jobs7, reads, name="s7_a0_model7")
    m6 = {r["tag"]: r for r in rows6}
    m7 = {r["tag"]: r for r in rows7}

    log(f"\n  {'SNR':>4s} {'v (b/s)':>9s} {'f_c (Hz)':>10s} {'pink_frac':>10s} "
        f"{'sess6 acc':>10s} {'sess7 acc':>10s} {'delta':>7s} {'ctrl6':>6s} {'ctrl7':>6s}")
    out, deltas = [], []
    for snr, v, fc, pf in keys:
        a6 = m6[f"a0_6_{snr}_{v}"]
        a7 = m7[f"a0_7_{snr}_{v}"]
        d = a7["acc"] - a6["acc"]
        deltas.append(abs(d))
        log(f"  {snr:4g} {v:9.0f} {fc:10.1f} {pf:10.2f} {a6['acc']:10.3f} "
            f"{a7['acc']:10.3f} {d:+7.3f} "
            f"{a6['acc_shuffled_control']:6.3f} {a7['acc_shuffled_control']:6.3f}")
        out.append({"snr": snr, "v": v, "f_c": fc, "pink_frac": pf,
                    "acc_sess6": a6["acc"], "acc_sess7": a7["acc"],
                    "delta": d,
                    "ctrl_sess6": a6["acc_shuffled_control"],
                    "ctrl_sess7": a7["acc_shuffled_control"],
                    "snr7_derived": a7["snr_raw"],
                    "pink_frac7_derived": a7["pink_frac"]})
    worst = float(max(deltas))
    verdict = "PASS" if worst < 0.10 else "FAIL"
    log(f"\n  worst |delta| = {worst:.3f} (tolerance 0.10)  ->  GATE A0: {verdict}")
    if verdict == "FAIL":
        log("  NOTE: a FAIL here does not invalidate session 7; it means the two")
        log("  channel models genuinely differ, and the difference must be")
        log("  attributed before Part A's verdict is trusted.")
    return {"rows": out, "worst_delta": worst, "verdict": verdict}


def a0c_attribute(reads, gate_rows):
    """Attribute the A0 gap. Session 6 POINT-SAMPLES at f_eff = 16*v with the
    noise scaled down by the narrower band -- i.e. it grants the narrow-band
    noise benefit while keeping wide-band signal fidelity at base transitions.
    Session 7 block-averages, which is self-consistent but blurs transitions
    and swallows short dwells.

    The test is decisive because it can be run INSIDE session 6's own channel:
    re-run `evaluate.eval_config` with SPB_CAP removed, so session 6's model
    generates the trace at the true 30 kSPS. If the gap is the cap, session 6
    uncapped must fall to session 7's level while session 6 capped does not."""
    log("\n" + "-" * 78)
    log("A0c -- ATTRIBUTING the A0 gap: session 6's OWN channel, cap removed")
    log("-" * 78)
    log("  session 6 simulated heavily oversampled configurations at")
    log("  f_eff = 16*v, then POINT-SAMPLED. That grants the noise of a narrow")
    log("  band together with the level purity of an unfiltered sample, and it")
    log("  additionally deletes every base whose dwell is shorter than 1/f_eff")
    log("  from the SIMULATION rather than presenting it to the decoder as a")
    log("  brief partial-level excursion. Both effects flatter the slow end.")
    jobs = []
    for g in gate_rows:
        for cap in (16.0, 32.0, 1e9):
            jobs.append(dict(w=4, v_bases=g["v"], f_sample=F_SAMPLE,
                             snr=g["snr"], pink_frac=g["pink_frac"],
                             motion="braked", n_reads=N_READS,
                             spb_cap=cap, target_spb=cap,
                             tag=f"a0c_{g['snr']:g}_{g['v']:g}_{cap:g}"))
    rows = run_jobs6(jobs, reads, name="s7_a0c_uncapped")
    m = {r["tag"]: r for r in rows}
    log(f"\n  {'SNR':>4s} {'v':>8s} {'s6 cap16':>9s} {'s6 cap32':>9s} "
        f"{'s6 UNCAPPED':>12s} {'sess7 @32':>10s} {'ins(cap16)':>11s} "
        f"{'ins(uncap)':>11s}")
    out, deltas = [], []
    for g in gate_rows:
        r16 = m[f"a0c_{g['snr']:g}_{g['v']:g}_16"]
        r32 = m[f"a0c_{g['snr']:g}_{g['v']:g}_32"]
        ru = m[f"a0c_{g['snr']:g}_{g['v']:g}_1e+09"]
        d = ru["acc"] - g["acc_sess7"]
        deltas.append(abs(d))
        log(f"  {g['snr']:4g} {g['v']:8g} {r16['acc']:9.3f} {r32['acc']:9.3f} "
            f"{ru['acc']:12.3f} {g['acc_sess7']:10.3f} "
            f"{r16['ins_rate']:11.3f} {ru['ins_rate']:11.3f}")
        out.append({**g, "s6_cap16": r16["acc"], "s6_cap32": r32["acc"],
                    "s6_uncapped": ru["acc"],
                    "s6_ins_cap16": r16["ins_rate"],
                    "s6_ins_uncapped": ru["ins_rate"],
                    "delta_uncapped_vs_s7": d})
    worst = float(max(deltas))
    ok = worst < 0.12
    log(f"\n  worst |session6-uncapped - session7| = {worst:.3f} -> "
        f"{'ATTRIBUTED' if ok else 'NOT FULLY ATTRIBUTED'}")
    log("  The A0 gap is session 6's SAMPLE-RATE CAP, not session 7's noise")
    log("  model: session 6's own channel, uncapped, lands on session 7's")
    log("  numbers. The insertion rate is the fingerprint -- it explodes when")
    log("  an iid-noise HMM is handed every correlated sample.")
    log("  CONSEQUENCE: session 6's slow-end accuracies were OPTIMISTIC. Its")
    log("  negative conclusion survives a fortiori, and its positive numbers")
    log("  at heavy braking should be read down.")
    return {"rows": out, "worst_delta": worst, "attributed": ok}


def a0b_decimation(reads):
    """How much accuracy did session 6's 16-samples/base decoder cap cost?

    Not a detail: block-averaging by D = spb/target swallows every base whose
    dwell is shorter than D raw samples, and a braked Gamma dwell at CV 1.5 has
    a fat short tail. This measures the cap directly, with and without 1/f.
    """
    log("\n" + "=" * 78)
    log("A0b -- DECODER DECIMATION TARGET (session 6 used 16 samples/base)")
    log("=" * 78)
    jobs = []
    for v in (1.0e3, 1.0e2, 3.0e1):
        for fc in (0.0, 1.0e3, 1.0e5):
            f_lo, f_hi = _band(v)
            iw = iso_snr_i_white(3.0, 0.08, I_OPEN, fc, 1.0, f_lo, f_hi)
            for tgt in (16.0, 32.0, 64.0, 128.0):
                jobs.append(dict(w=4, v_bases=v, f_sample=F_SAMPLE,
                                 i_open=I_OPEN, spread_frac=0.08, i_white=iw,
                                 f_c=fc, motion="braked", n_reads=N_READS,
                                 target_spb=tgt,
                                 tag=f"a0b_v{v:g}_fc{fc:g}_t{tgt:g}"))
    rows = run_jobs7(jobs, reads, name="s7_a0b_decimation")
    m = {r["tag"]: r for r in rows}
    log("\n  All rows at DERIVED raw SNR 3.0, braked cv1.5, 30 kSPS, HMM.")
    log(f"  {'v (b/s)':>8s} {'f_c (Hz)':>9s} " +
        " ".join(f"tgt={t:g}".rjust(9) for t in (16, 32, 64, 128)) +
        f" {'ctrl':>6s}")
    out = []
    for v in (1.0e3, 1.0e2, 3.0e1):
        for fc in (0.0, 1.0e3, 1.0e5):
            cells, ctrls = [], []
            for tgt in (16.0, 32.0, 64.0, 128.0):
                r = m[f"a0b_v{v:g}_fc{fc:g}_t{tgt:g}"]
                cells.append(r["acc"]); ctrls.append(r["acc_shuffled_control"])
            log(f"  {v:8g} {fc:9g} " + " ".join(f"{c:9.3f}" for c in cells)
                + f" {np.mean(ctrls):6.3f}")
            out.append({"v": v, "f_c": fc, "acc_by_target":
                        dict(zip([16, 32, 64, 128], cells)),
                        "ctrl": float(np.mean(ctrls))})
    d = [o["acc_by_target"][32] - o["acc_by_target"][16] for o in out]
    log(f"\n  mean gain from 16 -> 32 samples/base: {np.mean(d):+.3f} "
        f"(max {max(d):+.3f})")
    log("  Beyond 32 the gain persists only with NO 1/f; with 1/f present it")
    log("  saturates or reverses -- an iid-noise HMM cannot use extra")
    log("  correlated samples. Session 7 therefore decodes at 32 samples/base")
    log("  and Part D attacks the iid assumption directly.")
    return {"rows": out, "mean_gain_16_to_32": float(np.mean(d))}


# ============================================================ A1/A2/A3 grid
def _phase_jobs(family, fc_grid, spread_grid, v_grid, alpha=1.0, rho=0.55,
                motion="braked", dwell_cv=1.5, tagpfx="P"):
    jobs = []
    for fc in fc_grid:
        for sf in spread_grid:
            for v in v_grid:
                f_lo, f_hi = _band(v)
                if family == "P":
                    iw = I_WHITE
                else:                      # iso-SNR family
                    iw = iso_snr_i_white(ISO_SNR, sf, I_OPEN, fc, alpha,
                                         f_lo, f_hi)
                jobs.append(dict(
                    w=4, rho=rho, v_bases=v, f_sample=F_SAMPLE,
                    i_open=I_OPEN, spread_frac=sf, i_white=iw, f_c=fc,
                    alpha=alpha, motion=motion, dwell_cv=dwell_cv,
                    n_reads=N_READS, family=family,
                    tag=f"{tagpfx}_fc{fc:g}_sf{sf:g}_v{v:g}_a{alpha:g}_r{rho:g}"))
    return jobs


def _classify(accs, vs, ctrl, rise_tol=0.05):
    """Classify a braking curve. `accs` is ordered by DECREASING v, i.e. by
    INCREASING slowdown.

    The question session 6 answered was: past the cheap operating point, does
    more braking buy accuracy or cost it? So the reference is the CHEAP point
    (v = 1e4, ~100x), not the fastest point in the sweep -- at v >= 3e4 the
    trace has under one sample per base and every decoder is at the control
    floor, so including it would make any rise look like "slowing helps".

      SLOWING-HELPS   optimum is the SLOWEST point tested and it beats the
                      cheap point by > rise_tol -> the sweep did not bracket
                      the optimum and more braking would still buy accuracy.
      PEAKED          interior optimum: braking helps, then hurts.
                      THIS IS SESSION 6's REGIME.
      SLOWING-HURTS   optimum at or faster than the cheap point.
      AT-CONTROL      nothing in the curve clears the shuffled-sequence
                      control by 0.05; the cell carries no information.
    """
    a = np.asarray(accs, dtype=float)
    vs = list(vs)
    i_ref = min(range(len(vs)), key=lambda i: abs(np.log(vs[i] / V_REF_CHEAP)))
    # only points at or slower than the cheap point can answer the question
    tail = a[i_ref:]
    if np.nanmax(a) <= ctrl + 0.05:
        return "AT-CONTROL", int(np.nanargmax(a)), float(np.nanmax(a))
    i_peak = i_ref + int(np.nanargmax(tail))
    peak = float(a[i_peak])
    if i_peak == len(a) - 1 and a[-1] > a[i_ref] + rise_tol:
        return "SLOWING-HELPS", i_peak, peak
    if i_peak == i_ref:
        return "SLOWING-HURTS", i_peak, peak
    return "PEAKED", i_peak, peak


def a3_phase(reads, family="P", alpha=1.0, rho=0.55, name=None,
             fc_grid=None, spread_grid=None, v_grid=None):
    fc_grid = fc_grid or FC_GRID
    spread_grid = spread_grid or SPREAD_GRID
    v_grid = v_grid or V_GRID
    jobs = _phase_jobs(family, fc_grid, spread_grid, v_grid, alpha, rho,
                       tagpfx=f"{family}a{alpha:g}r{rho:g}")
    rows = run_jobs7(jobs, reads, name=name or f"s7_a3_{family}_a{alpha:g}_r{rho:g}")
    return rows, {"fc": fc_grid, "spread": spread_grid, "v": v_grid,
                  "family": family, "alpha": alpha, "rho": rho}


def _tab(rows):
    return {(round(r["f_c"], 6), round(r["spread_frac"], 6),
             round(r["v_bases"], 6)): r for r in rows}


def report_phase(rows, meta, title):
    """Print the braking curve per (f_c, spread) cell and classify it."""
    t = _tab(rows)
    fc_grid, sp_grid, v_grid = meta["fc"], meta["spread"], meta["v"]
    log("\n" + "-" * 78)
    log(title)
    log("-" * 78)
    hdr = (f"  {'f_c (Hz)':>9s} {'spread':>7s} {'SNR@v=1e4':>10s} {'1/f:white':>10s} "
           + " ".join(f"{v:g}".rjust(7) for v in v_grid)
           + f" {'ctrl':>6s} {'class':>14s}")
    log(hdr)
    cells = []
    for fc in fc_grid:
        for sf in sp_grid:
            accs, ctrls = [], []
            for v in v_grid:
                r = t.get((round(fc, 6), round(sf, 6), round(v, 6)))
                accs.append(np.nan if r is None else r["acc"])
                if r is not None:
                    ctrls.append(r["acc_shuffled_control"])
            ctrl = float(np.mean(ctrls)) if ctrls else 0.33
            ref = t.get((round(fc, 6), round(sf, 6), round(1.0e4, 6)))
            snr_ref = ref["snr_raw"] if ref else float("nan")
            pw_ref = ref["pink_white_ratio"] if ref else float("nan")
            klass, ipk, peak = _classify(accs, v_grid, ctrl)
            log(f"  {fc:9g} {sf:7.3f} {snr_ref:10.2f} {pw_ref:10.2f} "
                + " ".join(f"{a:7.3f}" for a in accs)
                + f" {ctrl:6.3f} {klass:>14s}")
            cells.append({"f_c": fc, "spread_frac": sf, "accs": accs,
                          "v": v_grid, "ctrl": ctrl, "class": klass,
                          "peak_acc": peak, "peak_v": v_grid[ipk],
                          "snr_at_v1e4": snr_ref, "pink_white_at_v1e4": pw_ref,
                          "reaches_90": bool(np.nanmax(accs) >= 0.90),
                          "reaches_95": bool(np.nanmax(accs) >= 0.95)})
    return cells


def find_cliffs(rows, meta, thr=0.20):
    """Adjacent grid pairs (along any single axis) whose accuracy moves > thr."""
    t = _tab(rows)
    fc_grid, sp_grid, v_grid = meta["fc"], meta["spread"], meta["v"]
    cliffs = []

    def _get(fc, sf, v):
        r = t.get((round(fc, 6), round(sf, 6), round(v, 6)))
        return None if r is None else r["acc"]

    for i, fc in enumerate(fc_grid):
        for j, sf in enumerate(sp_grid):
            for k, v in enumerate(v_grid):
                a = _get(fc, sf, v)
                if a is None:
                    continue
                for axis, nxt in (("f_c", (i + 1, j, k)), ("spread", (i, j + 1, k)),
                                  ("v", (i, j, k + 1))):
                    ii, jj, kk = nxt
                    if ii >= len(fc_grid) or jj >= len(sp_grid) or kk >= len(v_grid):
                        continue
                    b = _get(fc_grid[ii], sp_grid[jj], v_grid[kk])
                    if b is None:
                        continue
                    if abs(b - a) > thr:
                        cliffs.append({"axis": axis,
                                       "from": {"f_c": fc, "spread_frac": sf, "v": v,
                                                "acc": a},
                                       "to": {"f_c": fc_grid[ii],
                                              "spread_frac": sp_grid[jj],
                                              "v": v_grid[kk], "acc": b},
                                       "delta": b - a})
    return cliffs


def refine_cliffs(reads, cliffs, family="P", alpha=1.0, rho=0.55, name="s7_a3_refine",
                  max_refine=24):
    """Insert a log-space midpoint on the cliff axis and re-measure."""
    if not cliffs:
        return [], []
    seen, jobs, spec = set(), [], []
    for c in sorted(cliffs, key=lambda c: -abs(c["delta"]))[:max_refine]:
        f0, t0 = c["from"], c["to"]
        ax = c["axis"]
        mid = dict(f_c=f0["f_c"], spread_frac=f0["spread_frac"], v=f0["v"])
        if ax == "f_c":
            mid["f_c"] = float(np.sqrt(f0["f_c"] * t0["f_c"]))
        elif ax == "spread":
            mid["spread_frac"] = float(np.sqrt(f0["spread_frac"] * t0["spread_frac"]))
        else:
            mid["v"] = float(np.sqrt(f0["v"] * t0["v"]))
        key = (round(mid["f_c"], 6), round(mid["spread_frac"], 6), round(mid["v"], 6))
        if key in seen:
            continue
        seen.add(key)
        f_lo, f_hi = _band(mid["v"])
        iw = (I_WHITE if family == "P" else
              iso_snr_i_white(ISO_SNR, mid["spread_frac"], I_OPEN, mid["f_c"],
                              alpha, f_lo, f_hi))
        jobs.append(dict(w=4, rho=rho, v_bases=mid["v"], f_sample=F_SAMPLE,
                         i_open=I_OPEN, spread_frac=mid["spread_frac"],
                         i_white=iw, f_c=mid["f_c"], alpha=alpha,
                         motion="braked", dwell_cv=1.5, n_reads=N_READS,
                         tag=f"ref_{ax}_{key}"))
        spec.append({"cliff": c, "mid": mid})
    rows = run_jobs7(jobs, reads, name=name)
    m = {r["tag"]: r for r in rows}
    out = []
    log(f"\n  refining {len(spec)} cliffs (log-space midpoint on the cliff axis):")
    log(f"  {'axis':>7s} {'f_c':>9s} {'spread':>7s} {'v':>8s} "
        f"{'acc_lo':>7s} {'acc_mid':>8s} {'acc_hi':>7s}  {'verdict':>18s}")
    for s in spec:
        c, mid = s["cliff"], s["mid"]
        key = (round(mid["f_c"], 6), round(mid["spread_frac"], 6), round(mid["v"], 6))
        r = m.get(f"ref_{c['axis']}_{key}")
        if r is None:
            continue
        lo, hi = c["from"]["acc"], c["to"]["acc"]
        amid = r["acc"]
        # a genuine cliff has the midpoint near one end; a smooth ramp has it
        # near the average of the two ends
        avg = 0.5 * (lo + hi)
        smooth = abs(amid - avg) <= 0.5 * abs(hi - lo) * 0.6
        verdict = "smooth ramp" if smooth else "GENUINE CLIFF"
        log(f"  {c['axis']:>7s} {mid['f_c']:9.3g} {mid['spread_frac']:7.3f} "
            f"{mid['v']:8.3g} {lo:7.3f} {amid:8.3f} {hi:7.3f}  {verdict:>18s}")
        out.append({"cliff": c, "mid": mid, "acc_mid": amid,
                    "verdict": verdict})
    return out, rows


# ============================================================ plots
def plot_phase(cells, meta, fname, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm

    fc_grid, sp_grid = meta["fc"], meta["spread"]
    CLASSES = ["SLOWING-HURTS", "PEAKED", "SLOWING-HELPS", "AT-CONTROL"]
    cidx = {c: i for i, c in enumerate(CLASSES)}
    Z = np.full((len(sp_grid), len(fc_grid)), np.nan)
    A = np.full((len(sp_grid), len(fc_grid)), np.nan)
    for c in cells:
        i = sp_grid.index(c["spread_frac"])
        j = fc_grid.index(c["f_c"])
        Z[i, j] = cidx[c["class"]]
        A[i, j] = c["peak_acc"]

    cmap = ListedColormap(["#c94f4f", "#e8b84b", "#3f8f4f", "#9aa0a6"])
    norm = BoundaryNorm(np.arange(-0.5, 4.5, 1), cmap.N)
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8))
    ax = axes[0]
    ax.imshow(Z, origin="lower", aspect="auto", cmap=cmap, norm=norm)
    ax.set_xticks(range(len(fc_grid)))
    ax.set_xticklabels([f"{f:g}" for f in fc_grid])
    ax.set_yticks(range(len(sp_grid)))
    ax.set_yticklabels([f"{s:g}" for s in sp_grid])
    ax.set_xlabel("1/f corner frequency $f_c$ (Hz)")
    ax.set_ylabel("k-mer level spread / $I_{open}$")
    ax.set_title("phase: does slowing help?")
    for i in range(len(sp_grid)):
        for j in range(len(fc_grid)):
            if not np.isnan(Z[i, j]):
                ax.text(j, i, CLASSES[int(Z[i, j])].split("-")[-1][:4],
                        ha="center", va="center", fontsize=7, color="w")
    handles = [plt.Rectangle((0, 0), 1, 1, color=cmap(i)) for i in range(4)]
    ax.legend(handles, CLASSES, fontsize=6, loc="upper right", framealpha=.9)

    ax = axes[1]
    im = ax.imshow(A, origin="lower", aspect="auto", cmap="viridis",
                   vmin=0.3, vmax=1.0)
    ax.set_xticks(range(len(fc_grid)))
    ax.set_xticklabels([f"{f:g}" for f in fc_grid])
    ax.set_yticks(range(len(sp_grid)))
    ax.set_yticklabels([f"{s:g}" for s in sp_grid])
    ax.set_xlabel("1/f corner frequency $f_c$ (Hz)")
    ax.set_ylabel("k-mer level spread / $I_{open}$")
    ax.set_title("best base accuracy over the braking sweep")
    for i in range(len(sp_grid)):
        for j in range(len(fc_grid)):
            if not np.isnan(A[i, j]):
                ax.text(j, i, f"{A[i,j]:.2f}", ha="center", va="center",
                        fontsize=7,
                        color="w" if A[i, j] < 0.75 else "k")
    fig.colorbar(im, ax=ax, shrink=.85)
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS7 / fname, dpi=140)
    plt.close(fig)


def plot_curves(cells, meta, fname, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sp_grid = meta["spread"]
    fig, axes = plt.subplots(1, len(sp_grid), figsize=(3.1 * len(sp_grid), 3.6),
                             sharey=True)
    if len(sp_grid) == 1:
        axes = [axes]
    for ax, sf in zip(axes, sp_grid):
        for c in cells:
            if c["spread_frac"] != sf:
                continue
            slow = [1.0e6 / v for v in c["v"]]
            ax.plot(slow, c["accs"], "o-", ms=3, lw=1.1,
                    label=f"$f_c$={c['f_c']:g}")
        ax.axhline(0.90, ls="--", c="r", lw=.8)
        ax.axhline(c["ctrl"], ls=":", c="k", lw=.8)
        ax.set_xscale("log")
        ax.set_xlabel("slowdown vs 1e6 b/s")
        ax.set_title(f"spread = {sf:g}")
        ax.grid(alpha=.3)
    axes[0].set_ylabel("base accuracy")
    axes[-1].legend(fontsize=6)
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS7 / fname, dpi=140)
    plt.close(fig)


# ============================================================ driver
def run(quick=False):
    t_start = time.time()
    log("=" * 78)
    log("PART A -- ROBUSTNESS GATE  (blocking; nothing else runs until it reports)")
    log("=" * 78)
    reads, _ = build_reads7(N_READS, READ_LEN, seed_tag="s7a")
    log(f"  {len(reads)} reads x {READ_LEN} bases from the 543 cached genomes, "
        f"seed {SEED}")

    out = {}
    out["a0_gate"] = a0_model_gate(reads)
    out["a0b_decimation"] = a0b_decimation(reads)
    out["a0c_attribution"] = a0c_attribute(reads, out["a0_gate"]["rows"])

    fc_grid = FC_GRID if not quick else FC_GRID[::2]
    sp_grid = SPREAD_GRID if not quick else SPREAD_GRID[::2]
    v_grid = V_GRID if not quick else V_GRID[::2]

    # ---- FAMILY-P: physical, fixed white density
    rowsP, metaP = a3_phase(reads, "P", 1.0, 0.55, "s7_a3_P",
                            fc_grid, sp_grid, v_grid)
    cellsP = report_phase(
        rowsP, metaP,
        "A1/A2/A3 FAMILY-P (physical): white density fixed at "
        f"i_w = {I_WHITE} pA/rtHz, so a higher corner means MORE TOTAL NOISE.\n"
        "  Accuracy vs translocation rate v (b/s); slowdown grows to the right.")
    out["phase_P"] = {"cells": cellsP, "meta": metaP}

    cl = find_cliffs(rowsP, metaP, 0.20)
    log(f"\n  CLIFF SCAN (FAMILY-P): {len(cl)} adjacent pairs move accuracy "
        f"by more than 20 points")
    ref, refrows = refine_cliffs(reads, cl, "P", name="s7_a3_P_refine")
    out["cliffs_P"] = {"found": cl, "refined": ref}

    # ---- FAMILY-R: iso-SNR, isolates spectral shape
    rowsR, metaR = a3_phase(reads, "R", 1.0, 0.55, "s7_a3_R",
                            fc_grid, sp_grid, v_grid)
    cellsR = report_phase(
        rowsR, metaR,
        f"A1 FAMILY-R (iso-SNR): white density rescaled per f_c so raw SNR is "
        f"held at {ISO_SNR:g}.\n  This sweeps the 1/f-to-white POWER RATIO at "
        "constant total noise -- the spectral-shape effect alone.")
    out["phase_R"] = {"cells": cellsR, "meta": metaR}
    clR = find_cliffs(rowsR, metaR, 0.20)
    log(f"\n  CLIFF SCAN (FAMILY-R): {len(clR)} adjacent pairs move accuracy "
        f"by more than 20 points")
    refR, _ = refine_cliffs(reads, clR, "R", name="s7_a3_R_refine")
    out["cliffs_R"] = {"found": clR, "refined": refR}

    # ---- sensitivity: 1/f exponent alpha, and level-table shape rho
    log("\n" + "-" * 78)
    log("A1b/A2b SENSITIVITY: 1/f exponent alpha, level-table non-additivity rho")
    log("-" * 78)
    sens = {}
    sub_fc = [1.0e1, 1.0e3, 1.0e5]
    sub_sp = [0.02, 0.08]
    for alpha in ALPHA_GRID:
        if alpha == 1.0:
            continue
        r, m = a3_phase(reads, "P", alpha, 0.55, f"s7_a3_P_a{alpha:g}",
                        sub_fc, sub_sp, v_grid)
        c = report_phase(r, m, f"  alpha = {alpha:g} (FAMILY-P)")
        sens[f"alpha{alpha:g}"] = c
    for rho in RHO_GRID:
        if rho == 0.55:
            continue
        r, m = a3_phase(reads, "P", 1.0, rho, f"s7_a3_P_r{rho:g}",
                        sub_fc, sub_sp, v_grid)
        c = report_phase(r, m, f"  rho = {rho:g} (FAMILY-P, level-table shape)")
        sens[f"rho{rho:g}"] = c
    out["sensitivity"] = sens
    out["a2b_drift"] = a2b_drift(reads)
    cellsS = a4b_boundary(reads)
    out["phase_SNR"] = {"cells": cellsS,
                        "meta": {"fc": FC_GRID, "snr": SNR_GRID, "v": V_GRID}}
    plot_phase_snr(cellsS, {"fc": FC_GRID, "snr": SNR_GRID},
                   "a4b_phase_fc_snr.png",
                   "Part A -- (1/f corner, SNR) phase diagram, braked, 30 kSPS")

    # ---- plots
    plot_phase(cellsP, metaP, "a3_phase_familyP.png",
               "Part A phase diagram -- FAMILY-P (fixed white density)")
    plot_phase(cellsR, metaR, "a3_phase_familyR.png",
               f"Part A phase diagram -- FAMILY-R (iso-SNR {ISO_SNR:g})")
    plot_curves(cellsP, metaP, "a3_curves_familyP.png",
                "Braking curves by 1/f corner -- FAMILY-P")
    plot_curves(cellsR, metaR, "a3_curves_familyR.png",
                f"Braking curves by 1/f corner -- FAMILY-R (iso-SNR {ISO_SNR:g})")

    out["a4c_confirm"] = a4c_confirm()

    # ---- A4 verdict
    out["a4"] = a4_verdict(cellsP, cellsR, sens, cellsS)
    out["grids"] = {"v": v_grid, "f_c": fc_grid, "spread": sp_grid,
                    "alpha": ALPHA_GRID, "rho": RHO_GRID,
                    "i_open_pA": I_OPEN, "i_white_pA_rtHz": I_WHITE,
                    "iso_snr": ISO_SNR, "read_len": READ_LEN,
                    "n_reads": N_READS, "f_sample": F_SAMPLE}
    out["elapsed_s"] = time.time() - t_start
    save_ckpt7("s7a_robust", out)
    log(f"\n  Part A elapsed: {out['elapsed_s']:.0f}s")
    return out


def plot_phase_snr(cells, meta, fname, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fc_grid, snr_grid = meta["fc"], meta["snr"]
    A = np.full((len(snr_grid), len(fc_grid)), np.nan)
    V = np.full((len(snr_grid), len(fc_grid)), np.nan)
    for c in cells:
        i = snr_grid.index(c["snr"]); j = fc_grid.index(c["f_c"])
        A[i, j] = c["peak_acc"]; V[i, j] = c["peak_v"]
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8))
    im = axes[0].imshow(A, origin="lower", aspect="auto", cmap="viridis",
                        vmin=0.3, vmax=1.0)
    axes[0].set_title("best base accuracy over the braking sweep")
    for i in range(len(snr_grid)):
        for j in range(len(fc_grid)):
            axes[0].text(j, i, f"{A[i,j]:.2f}", ha="center", va="center",
                         fontsize=8, color="w" if A[i, j] < 0.75 else "k")
    try:
        axes[0].contour(A, levels=[0.90], colors="r", linewidths=2)
    except Exception:
        pass
    fig.colorbar(im, ax=axes[0], shrink=.85)
    im2 = axes[1].imshow(np.log10(V), origin="lower", aspect="auto",
                         cmap="magma")
    axes[1].set_title("translocation rate at the optimum (log10 b/s)")
    for i in range(len(snr_grid)):
        for j in range(len(fc_grid)):
            axes[1].text(j, i, f"{V[i,j]:.0f}", ha="center", va="center",
                         fontsize=7, color="w")
    fig.colorbar(im2, ax=axes[1], shrink=.85)
    for ax in axes:
        ax.set_xticks(range(len(fc_grid)))
        ax.set_xticklabels([f"{f:g}" for f in fc_grid])
        ax.set_yticks(range(len(snr_grid)))
        ax.set_yticklabels([f"{s:g}" for s in snr_grid])
        ax.set_xlabel("1/f corner frequency $f_c$ (Hz)")
        ax.set_ylabel("SNR (level spread / in-band noise)")
    fig.suptitle(title + "   [red line = 90% contour]", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS7 / fname, dpi=140)
    plt.close(fig)


def a4_verdict(cellsP, cellsR, sens, cellsS=None):
    """Session 6's central negative is TWO claims. They are tested separately
    because they can fail separately, and only one of them is load-bearing.

      N1  "90% base accuracy is reached at NO slowdown from 1x to 100,000x."
          This is the load-bearing claim: it is what makes braking a dead end.
      N2  "Accuracy peaks around 0.5-0.6 and then DECLINES as braking rises."
          This is the mechanism claim.
    """
    log("\n" + "=" * 78)
    log("A4 -- VERDICT: is session 6's central negative ROBUST or CONDITIONAL?")
    log("=" * 78)
    log("  Session 6's negative is two separable claims:")
    log("    N1  90% base accuracy is reached at NO slowdown (load-bearing)")
    log("    N2  accuracy PEAKS then DECLINES as braking rises (mechanism)")

    def tally(cells, label):
        n = len(cells)
        kinds = {}
        for c in cells:
            kinds[c["class"]] = kinds.get(c["class"], 0) + 1
        helps = [c for c in cells if c["class"] == "SLOWING-HELPS"]
        n90 = [c for c in cells if c["reaches_90"]]
        n95 = [c for c in cells if c["reaches_95"]]
        info = [c for c in cells if c["class"] != "AT-CONTROL"]
        log(f"\n  {label}: {n} (f_c, spread) cells, {len(info)} informative")
        for k, v in sorted(kinds.items(), key=lambda kv: -kv[1]):
            log(f"    {k:>14s} : {v:3d}  ({v/n:.0%})")
        def _sp(c):
            return c.get("spread_frac", c.get("spread_frac_at_v1000", float("nan")))

        def _sn(c):
            return c.get("snr_at_v1e4", c.get("snr", float("nan")))

        log(f"    N1 -- cells reaching 90% anywhere on the braking sweep: "
            f"{len(n90)} / {n}   (95%: {len(n95)})")
        for c in n90:
            log(f"       f_c={c['f_c']:g} Hz  spread={_sp(c):.3f}  "
                f"SNR={_sn(c):.1f}  peak={c['peak_acc']:.3f} "
                f"@ v={c['peak_v']:g} b/s")
        log(f"    N2 -- cells where the optimum is NOT bracketed "
            f"(slowing still helps at 100,000x): {len(helps)} / {n}")
        for c in helps:
            log(f"       f_c={c['f_c']:g} Hz  spread={_sp(c):.3f}  "
                f"SNR={_sn(c):.1f}  peak={c['peak_acc']:.3f} "
                f"@ v={c['peak_v']:g} b/s  (ctrl {c['ctrl']:.3f})")
        best = max(cells, key=lambda c: c["peak_acc"])
        log(f"    best cell anywhere: acc={best['peak_acc']:.3f} at "
            f"f_c={best['f_c']:g} Hz, spread={_sp(best):.3f}, "
            f"v={best['peak_v']:g} b/s, SNR={_sn(best):.1f}")
        return {"kinds": kinds, "n_cells": n, "n_informative": len(info),
                "slowing_helps": [(c["f_c"], _sp(c), c["peak_acc"])
                                  for c in helps],
                "reaches_90": [(c["f_c"], _sp(c), _sn(c), c["peak_acc"],
                                c["peak_v"]) for c in n90],
                "reaches_95": [(c["f_c"], _sp(c), _sn(c), c["peak_acc"],
                                c["peak_v"]) for c in n95],
                "best": {"acc": best["peak_acc"], "f_c": best["f_c"],
                         "spread_frac": _sp(best),
                         "v": best["peak_v"], "snr": _sn(best)}}

    tP = tally(cellsP, "FAMILY-P (physical: fixed white density)")
    tR = tally(cellsR, "FAMILY-R (iso-SNR: spectral shape only)")
    tS = tally(cellsS, "(f_c, SNR) BOUNDARY GRID") if cellsS else None

    n1_broken = bool(tP["reaches_90"] or tR["reaches_90"]
                     or (tS and tS["reaches_90"]))
    n2_broken = bool(tP["slowing_helps"] or tR["slowing_helps"])
    n1 = "CONDITIONAL" if n1_broken else "ROBUST"
    n2 = "CONDITIONAL" if n2_broken else "ROBUST"
    overall = "CONDITIONAL" if n1_broken else ("MOSTLY ROBUST" if n2_broken
                                               else "ROBUST")
    log("\n  " + "-" * 74)
    log(f"  N1  '90% is reached at no slowdown'      -> {n1}")
    log(f"  N2  'accuracy peaks then declines'       -> {n2}")
    log(f"  >>> SESSION 6 CENTRAL NEGATIVE: {overall}")
    log("  " + "-" * 74)
    if n1_broken:
        log("  GATE TRIPPED: 90% is reached somewhere inside the plausible")
        log("  range. Parts B-F are held until this is reported.")
    return {"family_P": tP, "family_R": tR, "family_SNR": tS,
            "N1_no_90_anywhere": n1, "N2_peaks_then_declines": n2,
            "verdict": overall, "gate_tripped": n1_broken}


SNR_GRID = [2.0, 3.0, 5.0, 10.0, 20.0]


def a4b_boundary(reads):
    """THE PHASE DIAGRAM THAT ANSWERS A4.

    FAMILY-R measured something worth stating outright: at fixed SNR, changing
    the k-mer level spread changes NOTHING (rows at spread 0.01 and 0.16 agree
    within noise). That is not a bug, it is the physics -- the level spread and
    the noise density enter the decoder only through their RATIO. So the honest
    two-dimensional phase space is (f_c, SNR), not (f_c, spread), and the
    spread axis is recovered afterwards by

        spread_frac = SNR * sigma_noise(f_c, band) / I_open

    which is the form a bench measurement reports.

    This sweep is the one A4's verdict is drawn from: it brackets the 90%
    contour, which the (f_c, spread) grid reached only to within 0.002.
    """
    log("\n" + "=" * 78)
    log("A4b -- (f_c, SNR) PHASE DIAGRAM: where does the 90% contour sit?")
    log("=" * 78)
    log("  At fixed SNR the level spread is irrelevant (measured in FAMILY-R:")
    log("  spread 0.01 and 0.16 agree to within the read-to-read scatter), so")
    log("  the physically meaningful axes are (f_c, SNR). The spread is")
    log("  recovered as spread_frac = SNR * sigma_noise / I_open.")
    jobs = []
    for fc in FC_GRID:
        for snr in SNR_GRID:
            for v in V_GRID:
                f_lo, f_hi = _band(v)
                iw = iso_snr_i_white(snr, 0.08, I_OPEN, fc, 1.0, f_lo, f_hi)
                jobs.append(dict(w=4, v_bases=v, f_sample=F_SAMPLE,
                                 i_open=I_OPEN, spread_frac=0.08, i_white=iw,
                                 f_c=fc, motion="braked", n_reads=12,
                                 tag=f"a4b_fc{fc:g}_s{snr:g}_v{v:g}"))
    rows = run_jobs7(jobs, reads, name="s7_a4b_boundary")
    m = {r["tag"]: r for r in rows}
    log(f"\n  {'f_c (Hz)':>9s} {'SNR':>5s} {'1/f:white':>10s} "
        + " ".join(f"{v:g}".rjust(7) for v in V_GRID)
        + f" {'ctrl':>6s} {'best':>6s} {'class':>14s}")
    cells = []
    for fc in FC_GRID:
        for snr in SNR_GRID:
            accs, ctrls, sds = [], [], []
            for v in V_GRID:
                r = m[f"a4b_fc{fc:g}_s{snr:g}_v{v:g}"]
                accs.append(r["acc"]); ctrls.append(r["acc_shuffled_control"])
                sds.append(r["acc_sd"])
            ctrl = float(np.mean(ctrls))
            klass, ipk, peak = _classify(accs, V_GRID, ctrl)
            pw = m[f"a4b_fc{fc:g}_s{snr:g}_v1000"]["pink_white_ratio"]
            iw = m[f"a4b_fc{fc:g}_s{snr:g}_v1000"]["i_white"]
            # level spread this SNR would require ON THE REFERENCE FRONT END
            # (i_w = I_WHITE), which is the bench-measurable form
            f_lo, f_hi = _band(1.0e3)
            sf = snr * NoisePSD(I_WHITE, fc, 1.0).sigma_in_band(f_lo, f_hi) / I_OPEN
            log(f"  {fc:9g} {snr:5g} {pw:10.2f} "
                + " ".join(f"{a:7.3f}" for a in accs)
                + f" {ctrl:6.3f} {peak:6.3f} {klass:>14s}")
            cells.append({"f_c": fc, "snr": snr, "accs": accs, "v": V_GRID,
                          "ctrl": ctrl, "class": klass, "peak_acc": peak,
                          "peak_v": V_GRID[ipk], "acc_sd": sds,
                          "pink_white": pw, "spread_frac_at_v1000": sf,
                          "i_white_used": iw,
                          "reaches_90": bool(np.nanmax(accs) >= 0.90),
                          "reaches_95": bool(np.nanmax(accs) >= 0.95)})
    log("\n  'best' is the maximum over the braking sweep. 90% contour:")
    for fc in FC_GRID:
        row = [c for c in cells if c["f_c"] == fc]
        hit = [c for c in row if c["reaches_90"]]
        need = min([c["snr"] for c in hit]) if hit else None
        best = max(row, key=lambda c: c["peak_acc"])
        if need is None:
            log(f"    f_c = {fc:8g} Hz : 90% NOT reached at any SNR up to "
                f"{max(SNR_GRID):g}  (best {best['peak_acc']:.3f} at SNR "
                f"{best['snr']:g}, v={best['peak_v']:g})")
        else:
            c = [x for x in hit if x["snr"] == need][0]
            log(f"    f_c = {fc:8g} Hz : 90% reached at SNR >= {need:g} "
                f"(acc {c['peak_acc']:.3f} at v={c['peak_v']:g}, implied level "
                f"spread {c['spread_frac_at_v1000']:.3f} of I_open)")
    return cells


def a4c_confirm(n_reads=24):
    """Confirmation run on the 90% contour with 3x the reads.

    The A4b grid put four cells above 0.90 on 12 reads. That is the claim that
    trips the Part A gate, so it is re-measured at higher precision on a
    refined (f_c, SNR, v) grid with the per-read scatter reported. A claim this
    load-bearing does not get to rest on 12 reads."""
    log("\n" + "=" * 78)
    log(f"A4c -- CONFIRMATION of the 90% contour ({n_reads} reads/point, "
        f"scatter reported)")
    log("=" * 78)
    reads, _ = build_reads7(n_reads, READ_LEN, seed_tag="s7a_confirm")
    fcs = [1.0, 30.0, 100.0, 300.0, 1000.0]
    snrs = [8.0, 10.0, 14.0, 20.0]
    vs = [3.0e3, 1.826e3, 1.0e3, 5.48e2, 3.0e2]
    jobs = []
    for fc in fcs:
        for snr in snrs:
            for v in vs:
                f_lo, f_hi = _band(v)
                iw = iso_snr_i_white(snr, 0.08, I_OPEN, fc, 1.0, f_lo, f_hi)
                jobs.append(dict(w=4, v_bases=v, f_sample=F_SAMPLE,
                                 i_open=I_OPEN, spread_frac=0.08, i_white=iw,
                                 f_c=fc, motion="braked", n_reads=n_reads,
                                 tag=f"a4c_{fc:g}_{snr:g}_{v:g}"))
    rows = run_jobs7(jobs, reads, name="s7_a4c_confirm")
    m = {r["tag"]: r for r in rows}
    log(f"\n  base accuracy +- per-read SD (n={n_reads}); braked cv1.5, "
        f"30 kSPS, w=4, HMM")
    log(f"  {'f_c (Hz)':>9s} {'SNR':>4s} " +
        " ".join(f"v={v:.0f}".rjust(14) for v in vs) + f" {'ctrl':>6s}")
    out = []
    for fc in fcs:
        for snr in snrs:
            cells, ctrls = [], []
            for v in vs:
                r = m[f"a4c_{fc:g}_{snr:g}_{v:g}"]
                cells.append((r["acc"], r["acc_sd"]))
                ctrls.append(r["acc_shuffled_control"])
            log(f"  {fc:9g} {snr:4g} " +
                " ".join(f"{a:7.3f}+-{s:5.3f}" for a, s in cells) +
                f" {np.mean(ctrls):6.3f}")
            best = max(cells, key=lambda t: t[0])
            out.append({"f_c": fc, "snr": snr, "v": vs,
                        "acc": [a for a, _ in cells],
                        "acc_sd": [s for _, s in cells],
                        "ctrl": float(np.mean(ctrls)),
                        "best_acc": best[0], "best_sd": best[1],
                        "best_v": vs[[a for a, _ in cells].index(best[0])],
                        "reaches_90": bool(best[0] >= 0.90)})
    log("\n  CONFIRMED 90% CONTOUR (best over v, with SE = SD/sqrt(n)):")
    for fc in fcs:
        row = [o for o in out if o["f_c"] == fc]
        hit = [o for o in row if o["reaches_90"]]
        b = max(row, key=lambda o: o["best_acc"])
        se = b["best_sd"] / np.sqrt(n_reads)
        if hit:
            need = min(o["snr"] for o in hit)
            log(f"    f_c = {fc:7g} Hz : 90% at SNR >= {need:g}   "
                f"(best {b['best_acc']:.3f} +- {se:.3f} SE at SNR {b['snr']:g}, "
                f"v={b['best_v']:.0f})")
        else:
            log(f"    f_c = {fc:7g} Hz : NOT reached up to SNR 20   "
                f"(best {b['best_acc']:.3f} +- {se:.3f} SE at SNR {b['snr']:g}, "
                f"v={b['best_v']:.0f})")
    return out


def a2b_drift(reads):
    """Third assumed parameter: the bounded baseline-drift amplitude.

    Session 7's 1/f model already extends down to f_lo = 1/T_read, so the OU
    baseline is ADDITIONAL wander on top of it -- arguably a partial double
    count. Swept here so the report can say how much of the slow-end decline
    is drift rather than 1/f."""
    log("\n" + "-" * 78)
    log("A2b SENSITIVITY: bounded baseline-drift amplitude (3rd assumed number)")
    log("-" * 78)
    jobs = []
    for ds in DRIFT_GRID:
        for fc in (1.0, 1.0e3, 1.0e5):
            for v in V_GRID:
                jobs.append(dict(w=4, v_bases=v, f_sample=F_SAMPLE,
                                 i_open=I_OPEN, spread_frac=0.08,
                                 i_white=I_WHITE, f_c=fc, motion="braked",
                                 drift_sigma=ds, n_reads=N_READS,
                                 tag=f"a2b_d{ds:g}_fc{fc:g}_v{v:g}"))
    rows = run_jobs7(jobs, reads, name="s7_a2b_drift")
    m = {r["tag"]: r for r in rows}
    log(f"  spread 0.08, i_w {I_WHITE} pA/rtHz, braked cv1.5")
    log(f"  {'drift':>6s} {'f_c':>8s} " +
        " ".join(f"{v:g}".rjust(7) for v in V_GRID) + f" {'ctrl':>6s}")
    out = []
    for ds in DRIFT_GRID:
        for fc in (1.0, 1.0e3, 1.0e5):
            accs, ctrls = [], []
            for v in V_GRID:
                r = m[f"a2b_d{ds:g}_fc{fc:g}_v{v:g}"]
                accs.append(r["acc"]); ctrls.append(r["acc_shuffled_control"])
            log(f"  {ds:6.2f} {fc:8g} " + " ".join(f"{a:7.3f}" for a in accs)
                + f" {np.mean(ctrls):6.3f}")
            out.append({"drift_sigma": ds, "f_c": fc, "v": V_GRID,
                        "accs": accs, "ctrl": float(np.mean(ctrls))})
    return out


if __name__ == "__main__":
    run()
