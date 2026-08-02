"""Every session-9 experiment, one function each.

CONTRACT. Each function takes (params: dict, ctx: dict) and returns a dict
containing at least:
    metric    the single number the pre-registered gate is compared against
    control   the number `metric` must beat for the result to mean anything
    detail    everything else, dumped to results/auto/res/<id>.json
Optionally:
    rows      per-point rows, preserved raw
    note      a short string for the report
    artefact  True if the result did not clear its control

The GATE IS NOT HERE. It lives in the queue entry, written before the
experiment runs, and the driver compares against the stored value. This
module literally cannot see the gate, which is the point.
"""
from __future__ import annotations

import time
from dataclasses import replace
from multiprocessing import Pool

import numpy as np

from src.reg.align import error_profile
from src.reg.common import stable_hash
from src.reg.channel7 import Channel7, with_snr
from src.reg.evaluate7 import simulate_and_prepare7
from src.reg.levels import level_table
from src.reg.s8_partB import soft_calls, soft_consensus
from src.auto.barcodes import build_code, call_by_edit, call_by_match
from src.auto.common import SEED, log, wilson
from src.auto.lockin import (LockIn, best_f_mod, differential_equivalent,
                             lockin_equivalent)
from src.auto.pool import build_channel, run_jobs

# ---------------------------------------------------------------------------
# THE OPERATING POINTS. Session 8's Part F specs, carried forward verbatim.
# All pore parameters ASSUMED (session 8 D4); design variables MEASURED here.
# ---------------------------------------------------------------------------
SPEC = dict(f_c=100.0, spread_frac=0.030, i_open=1500.0, i_white=0.060,
            v_bases=1.0e3, f_sample=16.0e3, motion="braked", dwell_cv=0.75)

# "the spec, with only the corner moved" -- isolates the blocker
def spec_at(f_c, **kw):
    d = dict(SPEC); d["f_c"] = float(f_c); d.update(kw); return d


# session 8's S4: the $0 untreated pore, worse on every axis at once
UNTREATED = dict(f_c=5.0e3, spread_frac=0.020, i_open=1500.0, i_white=0.100,
                 v_bases=1.0e3, f_sample=16.0e3, motion="braked",
                 dwell_cv=0.75)

FC_LADDER = [100.0, 300.0, 1.0e3, 3.0e3, 5.0e3, 10.0e3]

# A buildable lock-in front end: low-capacitance chip + a trimmed bridge.
# Both are garage interventions already priced in session 8's A5.
LI_BUILDABLE = dict(c_mem=2.0e-12, ff_null_db=26.0, v_pk=0.2,
                    r_series=20.0e3, c_in=30.0e-12, e_n=3.0e-9,
                    phase_jitter=1.0e-4, am_noise=1.0e-5, adc_bits=24.0,
                    i_max_tia=1.0e-6)


def _li(**kw):
    d = dict(LI_BUILDABLE); d.update(kw); return d


def _acc(row, dec="hmm_tuned"):
    return float(row.get(f"acc_{dec}", np.nan))


def _mean_acc(rows, dec="hmm_tuned"):
    v = [_acc(r, dec) for r in rows]
    v = [x for x in v if np.isfinite(x)]
    return float(np.mean(v)) if v else float("nan")


# ===========================================================================
# Q0 -- BASELINE MAP. Establishes best-known accuracy vs f_c, which every
# breakthrough test is measured against. Runs first, always.
# ===========================================================================
def q0_baseline(params, ctx):
    reads = ctx["reads"]
    n = int(params.get("n_reads", 12))
    jobs = []
    for fc in FC_LADDER:
        jobs.append(dict(tag=f"spec|{fc:g}", cfg=spec_at(fc), n_reads=n,
                         seed=SEED + int(fc),
                         decoders=["hmm", "hmm_tuned", "oracle_clock"]))
    jobs.append(dict(tag="untreated|5000", cfg=dict(UNTREATED), n_reads=n,
                     seed=SEED + 77,
                     decoders=["hmm", "hmm_tuned", "oracle_clock"]))
    rows = run_jobs(jobs, reads, label="q0")
    by = {r["tag"]: r for r in rows}
    best_by_fc = {}
    for fc in FC_LADDER:
        r = by[f"spec|{fc:g}"]
        best_by_fc[f"{fc:g}"] = max(_acc(r, "hmm"), _acc(r, "hmm_tuned"))
    high = [v for k, v in best_by_fc.items() if float(k) >= 1000.0]
    return {
        "metric": float(max(high)) if high else float("nan"),
        "control": float(np.mean([r.get("acc_shuffled_control", 0.25)
                                  for r in rows])),
        "detail": {"best_by_fc": best_by_fc,
                   "best_known_high_fc": float(max(high)) if high else None,
                   "untreated_5k": _acc(by["untreated|5000"], "hmm_tuned")},
        "rows": rows,
        "note": ("best-known accuracy at f_c >= 1 kHz, tuned HMM; this is the "
                 "number the breakthrough rule is measured against"),
    }


# ===========================================================================
# Q2.1 -- LOCK-IN / AC-BIAS DETECTION
# ===========================================================================
def q21_scan(params, ctx):
    """Analytic scan first: f_mod x mult_frac x c_mem x nulling. No simulation,
    so it costs nothing and it tells the simulated runs where to look. The
    quantity is effective SNR, which is exact under the mapping."""
    base = Channel7(**spec_at(params.get("f_c", 5.0e3)))
    rows = []
    for cm in (50e-12, 20e-12, 5e-12, 2e-12, 0.5e-12):
        for nd in (0.0, 20.0, 26.0, 40.0, 60.0):
            for m in (0.0, 0.25, 0.5, 0.8, 1.0):
                li = LockIn(**_li(c_mem=cm, ff_null_db=nd, mult_frac=m))
                best, grid = best_f_mod(base, li)
                ce, dg = lockin_equivalent(base, replace(li, f_mod=best["f_mod"]))
                rows.append({"c_mem_pF": cm * 1e12, "null_db": nd,
                             "mult_frac": m, "f_mod": best["f_mod"],
                             "snr_dc": dg["snr_dc"], "snr_li": dg["snr_lockin"],
                             "gain": dg["snr_gain"], "f_c_eff": ce.f_c,
                             "feasible": best["feasible"],
                             "flags": best["flags"]})
    gains = [r["gain"] for r in rows if r["feasible"]]
    best = max((r for r in rows if r["feasible"]), key=lambda r: r["gain"],
               default=None)
    m1 = [r["gain"] for r in rows if r["mult_frac"] == 1.0 and r["feasible"]]
    return {
        "metric": float(max(gains)) if gains else float("nan"),
        "control": 1.0,
        "detail": {"best": best,
                   "max_gain_at_mult_frac_1": float(max(m1)) if m1 else None,
                   "n_feasible": len(gains), "n_total": len(rows)},
        "rows": rows,
        "note": ("analytic ceiling on the lock-in SNR gain. The mult_frac=1 "
                 "column is the paired control: it must never exceed 1.0"),
    }


def _q21_sim_jobs(reads, fcs, mods, mults, n, li_kw=None, v=None,
                  decs=("hmm_tuned",)):
    jobs = []
    for fc in fcs:
        cfg = spec_at(fc)
        if v is not None:
            cfg = spec_at(fc, v_bases=float(v),
                          f_sample=float(max(16.0 * v, 500.0)))
        for fm in mods:
            for m in mults:
                jobs.append(dict(
                    tag=f"fc{fc:g}|fm{fm:g}|m{m:g}|v{cfg['v_bases']:g}",
                    cfg=cfg, lockin=_li(f_mod=float(fm), mult_frac=float(m),
                                        **(li_kw or {})),
                    f_mod=float(fm), mult_frac=float(m),
                    n_reads=n, seed=SEED + int(fc) + int(fm) % 9973
                    + int(m * 1000), decoders=list(decs)))
    return jobs


def q21_sim(params, ctx):
    """THE GATE EXPERIMENT: simulated accuracy at f_c = 5 kHz under lock-in."""
    reads = ctx["reads"]
    n = int(params.get("n_reads", 12))
    fc = float(params.get("f_c", 5.0e3))
    mods = params.get("f_mods", [20e3, 40e3, 80e3, 160e3, 320e3, 500e3])
    mults = params.get("mult_fracs", [0.0, 0.25, 0.5, 0.8, 1.0])
    jobs = _q21_sim_jobs(reads, [fc], mods, mults, n)
    # paired DC control at the same point, same reads, same seeds
    jobs.append(dict(tag=f"DC|fc{fc:g}", cfg=spec_at(fc), n_reads=n,
                     seed=SEED + int(fc), decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="q21_sim")
    dc = [r for r in rows if r["tag"].startswith("DC|")]
    li = [r for r in rows if not r["tag"].startswith("DC|")]
    ctrl = _mean_acc(dc)
    best = max(li, key=lambda r: _acc(r), default=None)
    m1 = [r for r in li if abs(r["mult_frac"] - 1.0) < 1e-9] if li else []
    # by mult_frac, the headline decomposition
    by_m = {}
    for m in mults:
        sub = [r for r in li if abs(r["mult_frac"] - m) < 1e-9]
        if sub:
            b = max(sub, key=lambda r: _acc(r))
            by_m[f"{m:g}"] = {"best_acc": _acc(b), "f_mod": b["f_mod"],
                              "snr": b["snr_raw"]}
    return {
        "metric": _acc(best) if best else float("nan"),
        "control": ctrl,
        "detail": {"best": {k: best[k] for k in
                            ("tag", "f_mod", "mult_frac", "snr_raw", "f_c")
                            if k in best} if best else None,
                   "best_acc": _acc(best) if best else None,
                   "dc_acc_same_point": ctrl,
                   "by_mult_frac": by_m,
                   "mult1_best_acc": max([_acc(r) for r in m1], default=None)},
        "rows": rows,
        "note": ("accuracy at f_c = 5 kHz with an AC bias. `control` is the "
                 "SAME channel with a DC bias. mult_frac = 1 rows are the "
                 "paired physics control"),
    }


def q21_brake(params, ctx):
    """Does lock-in RESTORE THE VALUE OF BRAKING? Under 1/f, in-band noise is
    ~logarithmic in bandwidth, so slowing down buys almost nothing -- session
    6's central negative. If lock-in leaves a WHITE floor, halving the
    bandwidth buys sqrt(2) without limit, and braking becomes worth paying for
    again. That is a sharper and more falsifiable claim than 'accuracy becomes
    independent of f_c', so it is tested explicitly."""
    reads = ctx["reads"]
    n = int(params.get("n_reads", 10))
    fc = float(params.get("f_c", 5.0e3))
    vs = params.get("v_bases", [3000.0, 1000.0, 300.0, 100.0, 30.0])
    mults = params.get("mult_fracs", [0.0, 0.5, 0.8, 1.0])
    jobs = []
    for v in vs:
        cfg = spec_at(fc, v_bases=float(v), f_sample=float(max(16.0 * v, 500.0)))
        jobs.append(dict(tag=f"DC|v{v:g}", cfg=cfg, n_reads=n,
                         seed=SEED + int(v), decoders=["hmm_tuned"]))
        for m in mults:
            base = Channel7(**cfg)
            b, _ = best_f_mod(base, LockIn(**_li(mult_frac=m)))
            jobs.append(dict(
                tag=f"LI|v{v:g}|m{m:g}", cfg=cfg,
                lockin=_li(f_mod=b["f_mod"], mult_frac=m), n_reads=n,
                seed=SEED + int(v) + int(m * 1000), decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="q21_brake")
    dc = {r["tag"]: _acc(r) for r in rows if r["tag"].startswith("DC|")}
    li = {r["tag"]: _acc(r) for r in rows if r["tag"].startswith("LI|")}
    dc_span = (max(dc.values()) - min(dc.values())) if dc else float("nan")
    best_li = max(li.values()) if li else float("nan")
    li0 = {k: v for k, v in li.items() if k.endswith("|m0")}
    li0_span = (max(li0.values()) - min(li0.values())) if li0 else float("nan")
    return {
        "metric": float(best_li),
        "control": float(max(dc.values())) if dc else float("nan"),
        "detail": {"dc_by_v": dc, "li_by_tag": li,
                   "dc_accuracy_span_over_v": dc_span,
                   "lockin_m0_accuracy_span_over_v": li0_span,
                   "claim": ("braking is worth more under lock-in iff "
                             "lockin_m0_accuracy_span_over_v > "
                             "dc_accuracy_span_over_v")},
        "rows": rows,
        "note": "lock-in x braking. Tests whether AC bias restores the value of "
                "slowing the molecule down",
    }


def q21_fcdep(params, ctx):
    """Is accuracy under lock-in actually INDEPENDENT of f_c, as predicted?

    ANTI-SELF-DECEPTION: a flat curve is the predicted signature AND the
    signature of having deleted 1/f from the simulation. The two are told apart
    by the mult_frac = 1 arm, which must stay f_c-DEPENDENT. Both arms are run
    here, on the same reads, and the report states both."""
    reads = ctx["reads"]
    n = int(params.get("n_reads", 10))
    fcs = params.get("f_cs", FC_LADDER + [30.0e3])
    jobs = []
    for fc in fcs:
        cfg = spec_at(fc)
        jobs.append(dict(tag=f"DC|{fc:g}", cfg=cfg, n_reads=n,
                         seed=SEED + int(fc), decoders=["hmm_tuned"]))
        for m in (0.0, 1.0):
            b, _ = best_f_mod(Channel7(**cfg), LockIn(**_li(mult_frac=m)))
            jobs.append(dict(tag=f"LI|{fc:g}|m{m:g}", cfg=cfg,
                             lockin=_li(f_mod=b["f_mod"], mult_frac=m),
                             n_reads=n, seed=SEED + int(fc) + int(m * 31),
                             decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="q21_fcdep")

    def span(sel):
        v = [_acc(r) for r in rows if sel(r["tag"])]
        v = [x for x in v if np.isfinite(x)]
        return float(max(v) - min(v)) if v else float("nan")

    dc_span = span(lambda t: t.startswith("DC|"))
    m0_span = span(lambda t: t.endswith("|m0"))
    m1_span = span(lambda t: t.endswith("|m1"))
    return {
        "metric": float(m0_span),
        "control": float(dc_span),
        "detail": {"dc_span_over_fc": dc_span,
                   "lockin_mult0_span_over_fc": m0_span,
                   "lockin_mult1_span_over_fc": m1_span,
                   "SANITY": ("mult1 span must remain comparable to DC span; "
                              "if BOTH mult0 and mult1 go flat, 1/f has been "
                              "removed from the simulation and the result is "
                              "a bug, not a breakthrough"),
                   "bug_signature": bool(np.isfinite(m1_span)
                                         and m1_span < 0.3 * dc_span)},
        "rows": rows,
        "note": "f_c dependence under lock-in; lower metric = flatter = better",
        "lower_is_better": True,
    }


# ===========================================================================
# Q2.2 -- DIFFERENTIAL / COMMON-MODE REJECTION
# ===========================================================================
def q22_rho(params, ctx):
    reads = ctx["reads"]
    n = int(params.get("n_reads", 12))
    fc = float(params.get("f_c", 5.0e3))
    rhos = params.get("rhos", [0.0, 0.5, 0.8, 0.9, 0.95, 0.99])
    jobs = [dict(tag=f"single|{fc:g}", cfg=spec_at(fc), n_reads=n,
                 seed=SEED + int(fc), decoders=["hmm_tuned"])]
    for rho in rhos:
        jobs.append(dict(tag=f"diff|{rho:g}", cfg=spec_at(fc), diff_rho=rho,
                         n_reads=n, seed=SEED + int(rho * 1000),
                         decoders=["hmm_tuned"]))
        jobs.append(dict(tag=f"diffsig|{rho:g}", cfg=spec_at(fc), diff_rho=rho,
                         diff_ref_signal=True, n_reads=n,
                         seed=SEED + int(rho * 1000) + 5,
                         decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="q22")
    single = _mean_acc([r for r in rows if r["tag"].startswith("single")])
    by_rho = {r["tag"].split("|")[1]: _acc(r)
              for r in rows if r["tag"].startswith("diff|")}
    by_rho_sig = {r["tag"].split("|")[1]: _acc(r)
                  for r in rows if r["tag"].startswith("diffsig|")}
    at90 = by_rho.get("0.9", float("nan"))
    return {
        "metric": float(at90),
        "control": float(single),
        "detail": {"single_channel": single, "by_rho": by_rho,
                   "by_rho_reference_also_has_DNA": by_rho_sig,
                   "rho0_must_lose": by_rho.get("0", None),
                   "cost": ("a second front end (+$150 ASSUMED) and a second "
                            "pore on the same membrane: fabrication yield "
                            "enters squared")},
        "rows": rows,
        "note": "differential rejection of common-mode 1/f at f_c = 5 kHz",
    }


# ===========================================================================
# Q2.3 -- DC-FREE LINE CODING
# ===========================================================================
def _barcode_job(args):
    (cfgkw, codes, block, n_trials, seed, w, levelfn, rho, do_match) = args
    cfg = Channel7(**cfgkw)
    lv = level_table(w, levelfn, rho)
    rng = np.random.default_rng(seed)
    codes = np.asarray(codes, dtype=np.int8)
    M = codes.shape[0]
    err_edit = err_match = 0
    for t in range(n_trials):
        i = int(rng.integers(0, M))
        r = simulate_and_prepare7(codes[i], cfg, rng, lv)
        call, _ = soft_calls(r, cfg, lv)
        j, _ = call_by_edit(call, codes)
        err_edit += int(j != i)
        if do_match:
            xn = np.asarray(r["xn"], np.float64) - float(r["shift_cal"])
            k, _ = call_by_match(xn, float(r["spb_dec"]), codes, w, lv, block)
            err_match += int(k != i)
    return {"n": n_trials, "err_edit": err_edit, "err_match": err_match}


def q23_barcodes(params, ctx):
    fc = float(params.get("f_c", 5.0e3))
    M = int(params.get("n_codes", 64))
    L = int(params.get("length", 120))
    n_trials = int(params.get("n_trials", 40))
    n_workers = int(params.get("n_workers", 20))
    blocks = params.get("blocks", [4, 8, 16, 32])
    cfgkw = spec_at(fc)
    w, levelfn, rho = 4, "full4", 0.55
    lv = level_table(w, levelfn, rho)
    rng = np.random.default_rng(SEED)
    rows = []
    args = []
    meta = []
    for block in blocks:
        for dc_free in (True, False):
            codes, st = build_code(M, L, w, lv, block, rng, dc_free=dc_free)
            for k in range(n_workers):
                args.append((cfgkw, codes, block, n_trials,
                             SEED + 101 * k + block * 7 + int(dc_free) * 3,
                             w, levelfn, rho, True))
                meta.append((block, dc_free))
            rows.append({"block": block, "dc_free": dc_free, **st})
    with Pool(min(n_workers, 22)) as p:
        res = p.map(_barcode_job, args, chunksize=1)
    agg = {}
    for (block, dc_free), r in zip(meta, res):
        key = (block, dc_free)
        a = agg.setdefault(key, {"n": 0, "err_edit": 0, "err_match": 0})
        for k in ("n", "err_edit", "err_match"):
            a[k] += r[k]
    out_rows = []
    for (block, dc_free), a in sorted(agg.items()):
        for dec in ("edit", "match"):
            k, n = a[f"err_{dec}"], a["n"]
            lo, hi = wilson(k, n)
            out_rows.append({"block": block, "dc_free": dc_free,
                             "decoder": dec, "n_trials": n, "errors": k,
                             "err_rate": k / max(n, 1),
                             "ci95_lo": lo, "ci95_hi": hi})
    dcf = [r for r in out_rows if r["dc_free"]]
    ctl = [r for r in out_rows if not r["dc_free"]]
    best_dcf = min(dcf, key=lambda r: r["err_rate"], default=None)
    best_ctl = min(ctl, key=lambda r: r["err_rate"], default=None)
    return {
        # the gate is on ERROR RATE, so the metric is the 95% UPPER bound --
        # claiming "< 1e-3" from 0/800 trials would be claiming more than the
        # data supports, and the upper bound is what the data supports.
        "metric": float(best_dcf["ci95_hi"]) if best_dcf else float("nan"),
        # control is the unconstrained code's upper bound too, so the two arms
        # are compared on the same footing rather than bound-against-estimate
        "control": float(best_ctl["ci95_hi"]) if best_ctl else float("nan"),
        "detail": {"best_dc_free": best_dcf, "best_unconstrained": best_ctl,
                   "code_stats": rows, "n_codes": M, "length": L,
                   "gate_is_on_the_95pct_upper_bound": True},
        "rows": out_rows,
        "note": (f"{M} barcodes of {L} bases at f_c = {fc:g} Hz; DC-free line "
                 f"code vs unconstrained control"),
        "lower_is_better": True,
    }


# ===========================================================================
# Q2.4 -- BASELINE-TRACKING DECODER
# ===========================================================================
def q24_baseline(params, ctx):
    reads = ctx["reads"]
    n = int(params.get("n_reads", 12))
    fcs = params.get("f_cs", [1.0e3, 3.0e3, 5.0e3, 10.0e3])
    grids = params.get("grids", [dict(n_bins=5, span=1.0),
                                 dict(n_bins=9, span=1.5),
                                 dict(n_bins=15, span=2.5)])
    scales = params.get("drift_scales", [0.5, 1.0, 2.0])
    jobs = []
    for fc in fcs:
        jobs.append(dict(tag=f"tuned|{fc:g}", cfg=spec_at(fc), n_reads=n,
                         seed=SEED + int(fc), decoders=["hmm_tuned"]))
        for g in grids:
            for s in scales:
                jobs.append(dict(
                    tag=f"base|{fc:g}|b{g['n_bins']}|s{g['span']}|d{s}",
                    cfg=spec_at(fc), n_reads=n, seed=SEED + int(fc),
                    decoders=["baseline"],
                    baseline_kw=dict(g, drift_scale=s)))
    rows = run_jobs(jobs, reads, label="q24")
    tuned = {r["tag"].split("|")[1]: _acc(r, "hmm_tuned")
             for r in rows if r["tag"].startswith("tuned|")}
    deltas = {}
    for r in rows:
        if not r["tag"].startswith("base|"):
            continue
        fc = r["tag"].split("|")[1]
        deltas[r["tag"]] = _acc(r, "baseline") - tuned.get(fc, np.nan)
    best_tag = max(deltas, key=lambda k: deltas[k]) if deltas else None
    # the gate is on the WORST f_c >= 1 kHz for the best single setting, so a
    # decoder cannot pass by winning at one operating point and losing elsewhere
    best_setting = "|".join(best_tag.split("|")[2:]) if best_tag else None
    per_fc = {}
    if best_setting:
        for fc in fcs:
            t = f"base|{fc:g}|{best_setting}"
            if t in deltas:
                per_fc[f"{fc:g}"] = deltas[t]
    return {
        "metric": float(min(per_fc.values())) if per_fc else float("nan"),
        "control": 0.0,
        "detail": {"tuned_by_fc": tuned, "best_setting": best_setting,
                   "best_single_delta": float(deltas[best_tag])
                   if best_tag else None,
                   "delta_by_fc_at_best_setting": per_fc,
                   "all_deltas": deltas},
        "rows": rows,
        "note": ("baseline-tracking joint Viterbi minus tuned HMM, same reads. "
                 "Metric is the WORST f_c >= 1 kHz at the best single setting"),
    }


# ===========================================================================
# Q2.5 -- THE COMBINATION
# ===========================================================================
def _reread_job9(args):
    tag, cfgkw, lockin, diff_rho, bases, n_max, seed, Ns = args
    job = {"cfg": cfgkw, "lockin": lockin, "diff_rho": diff_rho}
    cfg, diag = build_channel(job)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    rng = np.random.default_rng(seed)
    bases = np.asarray(bases, dtype=np.int8)
    calls, posts = [], []
    for _ in range(n_max):
        r = simulate_and_prepare7(bases, cfg, rng, lv)
        c, P = soft_calls(r, cfg, lv)
        calls.append(c); posts.append(P)
    out = {"tag": tag, "single": float(error_profile(bases, calls[0])["acc"]),
           "snr_eff": diag["snr_effective"], "f_c_eff": diag["f_c_effective"]}
    for N in Ns:
        if N > n_max:
            continue
        out[f"N{N}"] = float(error_profile(
            bases, soft_consensus(calls[:N], posts[:N]))["acc"])
    return out


def q25_combo(params, ctx):
    reads = ctx["reads"][:int(params.get("n_mol", 6))]
    fc = float(params.get("f_c", 5.0e3))
    Ns = params.get("Ns", [1, 5, 20])
    n_max = max(Ns)
    mults = params.get("mult_fracs", [0.0, 0.5, 0.8])
    arms = [("none", None, None)]
    for m in mults:
        b, _ = best_f_mod(Channel7(**spec_at(fc)), LockIn(**_li(mult_frac=m)))
        arms.append((f"LI(m={m:g})", _li(f_mod=b["f_mod"], mult_frac=m), None))
        arms.append((f"LI(m={m:g})+diff0.9",
                     _li(f_mod=b["f_mod"], mult_frac=m), 0.9))
    arms.append(("diff0.9", None, 0.9))
    args = []
    for name, li, rho in arms:
        for i, b in enumerate(reads):
            args.append((name, spec_at(fc), li, rho, b, n_max,
                         SEED + 7919 * i + stable_hash(name, 9999), list(Ns)))
    with Pool(min(20, len(args))) as p:
        rows = p.map(_reread_job9, args, chunksize=1)
    tbl = {}
    for name, _, _ in arms:
        m = [r for r in rows if r["tag"] == name]
        if not m:
            continue
        tbl[name] = {f"N={N}": float(np.mean([r[f"N{N}"] for r in m]))
                     for N in Ns}
        tbl[name]["snr_eff"] = float(np.mean([r["snr_eff"] for r in m]))
    best = max(tbl.items(), key=lambda kv: kv[1].get(f"N={max(Ns)}", 0.0),
               default=(None, {}))
    return {
        "metric": float(best[1].get(f"N={max(Ns)}", np.nan)),
        "control": float(tbl.get("none", {}).get(f"N={max(Ns)}", np.nan)),
        "detail": {"table": tbl, "best_arm": best[0], "Ns": Ns},
        "rows": rows,
        "note": "lock-in x differential x re-reads at f_c = 5 kHz",
    }


# ===========================================================================
# Q3 -- HARDEN THE SPEC
# ===========================================================================
SENS_PARAMS = ["f_c", "spread_frac", "i_open", "i_white", "v_bases",
               "f_sample", "dwell_cv", "drift_sigma", "gain_sigma",
               "offset_sigma", "p_stay", "p_skip", "p_back", "rho", "alpha"]


def q31_oat(params, ctx):
    """One-at-a-time +/-50%, ranked by ELASTICITY d(log acc)/d(log param)."""
    reads = ctx["reads"]
    n = int(params.get("n_reads", 12))
    jobs = [dict(tag="base", cfg=dict(SPEC), n_reads=n, seed=SEED,
                 decoders=["hmm_tuned"])]
    for p in SENS_PARAMS:
        v0 = Channel7(**SPEC).__getattribute__(p)
        if not isinstance(v0, (int, float)) or v0 == 0:
            continue
        for f, lab in ((0.5, "lo"), (1.5, "hi")):
            cfg = dict(SPEC); cfg[p] = type(v0)(v0 * f)
            jobs.append(dict(tag=f"{p}|{lab}", cfg=cfg, n_reads=n,
                             seed=SEED, decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="q31_oat")
    base = _mean_acc([r for r in rows if r["tag"] == "base"])
    el = {}
    for p in SENS_PARAMS:
        lo = [r for r in rows if r["tag"] == f"{p}|lo"]
        hi = [r for r in rows if r["tag"] == f"{p}|hi"]
        if not lo or not hi:
            continue
        a_lo, a_hi = _acc(lo[0]), _acc(hi[0])
        # central difference in logs; guard against zero accuracy
        el[p] = {"acc_lo": a_lo, "acc_hi": a_hi, "base": base,
                 "delta_lo": a_lo - base, "delta_hi": a_hi - base,
                 "elasticity": float((np.log(max(a_hi, 1e-6))
                                      - np.log(max(a_lo, 1e-6)))
                                     / (np.log(1.5) - np.log(0.5))),
                 "max_abs_delta": float(max(abs(a_lo - base),
                                            abs(a_hi - base)))}
    rank = sorted(el, key=lambda p: -el[p]["max_abs_delta"])
    return {
        "metric": float(el[rank[0]]["max_abs_delta"]) if rank else float("nan"),
        "control": 0.0,
        "detail": {"base_acc": base, "elasticity": el, "ranking": rank},
        "rows": rows,
        "note": "spec fragility: which parameter moves 0.966 the most at +/-50%",
    }


def q32_v(params, ctx):
    """Settle session 7's v ~ 1000 against session 8's v ~ 4000 on a fine grid.

    They were measured at different dwell CV, so BOTH are swept here: the
    disagreement is only resolvable if CV is held fixed within each curve."""
    reads = ctx["reads"]
    n = int(params.get("n_reads", 14))
    vs = params.get("vs", list(np.logspace(np.log10(100), np.log10(2e4), 14)))
    cvs = params.get("cvs", [0.5, 0.75, 1.0, 1.5])
    jobs = []
    for cv in cvs:
        for v in vs:
            cfg = dict(SPEC); cfg["v_bases"] = float(v); cfg["dwell_cv"] = cv
            cfg["f_sample"] = float(max(16.0 * v, 500.0))
            jobs.append(dict(tag=f"cv{cv:g}|v{v:.0f}", cfg=cfg, n_reads=n,
                             seed=SEED + int(v), decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="q32")
    by_cv = {}
    for cv in cvs:
        sub = [r for r in rows if r["tag"].startswith(f"cv{cv:g}|")]
        if not sub:
            continue
        b = max(sub, key=lambda r: _acc(r))
        by_cv[f"{cv:g}"] = {"v_opt": b["cfg"]["v_bases"] if "cfg" in b
                            else float(b["tag"].split("|v")[1]),
                            "acc": _acc(b)}
    return {
        "metric": float(max((v["acc"] for v in by_cv.values()), default=np.nan)),
        "control": 0.0,
        "detail": {"optimum_by_dwell_cv": by_cv,
                   "session7_claim": 1000.0, "session8_claim": 4000.0},
        "rows": rows,
        "note": "v optimum on a fine log grid, at fixed dwell CV per curve",
    }


def q33_motion(params, ctx):
    """RO2 re-run on the session-8 channel: is an enzyme (a ratchet) worth more
    than a regularised brake? The no-enzyme claim rests on this."""
    reads = ctx["reads"]
    n = int(params.get("n_reads", 14))
    jobs = []
    for motion in ("braked", "ratchet", "free", "fixed"):
        for cv in (0.3, 0.6, 0.75, 1.0, 1.5):
            cfg = dict(SPEC); cfg["motion"] = motion
            cfg["dwell_cv"] = cv; cfg["ratchet_cv"] = cv
            jobs.append(dict(tag=f"{motion}|{cv:g}", cfg=cfg, n_reads=n,
                             seed=SEED + int(cv * 100),
                             decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="q33")
    by = {}
    for motion in ("braked", "ratchet", "free", "fixed"):
        sub = [r for r in rows if r["tag"].startswith(f"{motion}|")]
        if sub:
            b = max(sub, key=lambda r: _acc(r))
            by[motion] = {"best_acc": _acc(b), "at_cv": b["tag"].split("|")[1]}
    return {
        "metric": float(by.get("ratchet", {}).get("best_acc", np.nan)),
        "control": float(by.get("braked", {}).get("best_acc", np.nan)),
        "detail": {"by_motion": by,
                   "claim_under_test": ("an enzyme ratchet is not needed if a "
                                        "regularised brake matches it")},
        "rows": rows,
        "note": "RO2 on the session-8 channel: enzyme ratchet vs braked motor",
        "lower_is_better": True,
    }


# --- Q3.4: the assumption ledger, sampled -----------------------------------
# Every entry is (low, high, distribution, provenance). These ranges ARE the
# claim being tested; they are ASSUMED and they are the single biggest lever on
# P(spec works), which is why they are written out in full and reported.
LEDGER = {
    "f_c":          (30.0, 3000.0, "loguniform", "ASSUMED: treated low-cap SiN "
                     "is reported anywhere from tens of Hz to a few kHz"),
    "spread_frac":  (0.015, 0.050, "uniform", "ASSUMED: 22-75 pA on a 1500 pA "
                     "open pore"),
    "i_open":       (800.0, 2500.0, "uniform", "ASSUMED: solid-state pore at "
                     "0.4-1 M KCl, 100-200 mV"),
    "i_white":      (0.040, 0.150, "loguniform", "ASSUMED: discrete-JFET or "
                     "integrated TIA front end"),
    "dwell_cv":     (0.4, 1.4, "uniform", "ASSUMED: passive brake, Part C says "
                     "the cliff is at CV 1.0"),
    "drift_sigma":  (0.0, 0.15, "uniform", "ASSUMED: session 6's range"),
    "gain_sigma":   (0.02, 0.12, "uniform", "ASSUMED"),
    "offset_sigma": (0.02, 0.12, "uniform", "ASSUMED"),
    "alpha":        (0.8, 1.3, "uniform", "ASSUMED: measured 1/f exponents"),
    "rho":          (0.30, 0.80, "uniform", "ASSUMED: level-table "
                     "non-additivity"),
    "p_stay":       (0.05, 0.20, "uniform", "ASSUMED"),
    "p_skip":       (0.01, 0.06, "uniform", "ASSUMED"),
    "p_back":       (0.003, 0.03, "uniform", "ASSUMED"),
}


def sample_ledger(rng, n):
    out = []
    for _ in range(n):
        d = dict(SPEC)
        for k, (lo, hi, dist, _p) in LEDGER.items():
            if dist == "loguniform":
                d[k] = float(np.exp(rng.uniform(np.log(lo), np.log(hi))))
            else:
                d[k] = float(rng.uniform(lo, hi))
        out.append(d)
    return out


def q34_mc(params, ctx):
    """P(spec works) as a NUMBER, by sampling the whole assumption ledger.

    No surrogate, no interpolation: every draw is a real simulate-and-decode.
    The draw count is whatever fits the budget and is reported alongside a
    binomial confidence interval, because a probability quoted without its
    sample size is not a measurement."""
    reads = ctx["reads"]
    n_draws = int(params.get("n_draws", 400))
    n_reads = int(params.get("n_reads", 6))
    thresholds = params.get("thresholds", [0.80, 0.90, 0.95, 0.966])
    rng = np.random.default_rng(SEED + 4242)
    cfgs = sample_ledger(rng, n_draws)
    jobs = [dict(tag=f"mc{i}", cfg=c, n_reads=n_reads, seed=SEED + 13 * i,
                 decoders=["hmm_tuned"], draw=i) for i, c in enumerate(cfgs)]
    rows = run_jobs(jobs, reads, label="q34")
    accs = np.array([_acc(r) for r in rows], dtype=float)
    accs = accs[np.isfinite(accs)]
    probs = {}
    for t in thresholds:
        k = int((accs >= t).sum())
        lo, hi = wilson(k, accs.shape[0])
        probs[f"{t:g}"] = {"P": float(k / max(accs.shape[0], 1)),
                           "k": k, "n": int(accs.shape[0]),
                           "ci95": [lo, hi]}
    # variance attribution: rank-correlate each sampled parameter with accuracy
    attrib = {}
    for k in LEDGER:
        x = np.array([r["cfg"][k] if "cfg" in r else np.nan for r in rows])
        if not np.isfinite(x).all() or x.std() == 0:
            continue
        xr = np.argsort(np.argsort(x)).astype(float)
        ar = np.argsort(np.argsort(np.array([_acc(r) for r in rows]))
                        ).astype(float)
        attrib[k] = float(np.corrcoef(xr, ar)[0, 1])
    order = sorted(attrib, key=lambda k: -abs(attrib[k]))
    return {
        "metric": float(probs.get("0.9", {}).get("P", np.nan)),
        "control": 0.0,
        "detail": {"n_draws": int(accs.shape[0]), "n_reads_per_draw": n_reads,
                   "P_spec_works": probs,
                   "accuracy_quantiles": {
                       q: float(np.quantile(accs, q / 100.0))
                       for q in (5, 10, 25, 50, 75, 90, 95)},
                   "mean_acc": float(accs.mean()),
                   "spearman_with_accuracy": attrib,
                   "variance_dominated_by": order[:5],
                   "ledger": {k: {"low": v[0], "high": v[1], "dist": v[2],
                                  "provenance": v[3]}
                              for k, v in LEDGER.items()}},
        "rows": rows,
        "note": ("P(accuracy >= threshold) over the full assumption ledger, "
                 "direct Monte Carlo, no surrogate"),
    }


# ===========================================================================
# Q1 -- A5 EXTENSION: price the corner (analytic, no simulation)
# ===========================================================================
def q1_pricing(params, ctx):
    """Q1 was already ACTIONED in session 8 as `src/reg/s8_a5.py`; the prompt
    lists it as un-actioned. Rather than duplicate it, this reruns its route
    table and EXTENDS it with the two things session 8 could not price: the
    lock-in front end as a route in its own right, and the exchange rate
    recomputed against tonight's measured gradients."""
    from src.reg.s8_a5 import ROUTES, GARAGE_STACK
    GAMMA = 0.5
    FC0, SNR0 = 5000.0, 1.28
    new_routes = dict(ROUTES)
    # routes session 8 did not have, priced here for the first time. ASSUMED.
    new_routes["AC bias / lock-in front end"] = dict(
        fc_factor=1.0, snr_factor=1.0, usd=95.0, garage=True,
        how="DDS carrier from the MCU, a trimmed bridge capacitor to null "
            "feedthrough, and synchronous detection in firmware. Does not "
            "lower f_c at all -- it changes which part of the 1/f matters, "
            "so its value is measured in Q2.1 and not asserted here",
        risk="buys nothing against multiplicative (conductance) flicker, "
             "which is the dominant share")
    new_routes["reference channel / differential"] = dict(
        fc_factor=1.0, snr_factor=1.0, usd=185.0, garage=False,
        how="second pore + second TIA on one membrane, subtracted",
        risk="two pores on one membrane squares the fabrication yield")
    rows = []
    for k, v in new_routes.items():
        rows.append({"route": k, "fc_factor": v["fc_factor"],
                     "snr_factor": v["snr_factor"], "usd": v["usd"],
                     "garage": v["garage"],
                     "usd_per_decade_fc": (v["usd"] / np.log10(v["fc_factor"])
                                           if v["fc_factor"] > 1.0
                                           else float("inf")),
                     "how": v["how"], "risk": v["risk"]})
    prod, snr, usd, steps = 1.0, SNR0, 0.0, []
    for name in GARAGE_STACK:
        r = new_routes[name]
        prod *= r["fc_factor"]; snr *= r["snr_factor"]; usd += r["usd"]
        steps.append({"step": name, "f_c_naive": FC0 / prod,
                      "f_c_derated": FC0 / prod ** GAMMA, "snr": snr,
                      "cum_usd": usd})
    fc_end = FC0 / prod ** GAMMA
    # cheapest subset reaching each corner target, by exhaustive search over
    # the garage-feasible routes (2^k is small)
    import itertools
    feas = [k for k, v in new_routes.items()
            if v["garage"] and v["fc_factor"] > 1.0]
    cheapest = {}
    for target in (300.0, 100.0):
        best = None
        for k in range(1, len(feas) + 1):
            for combo in itertools.combinations(feas, k):
                p = 1.0
                for c in combo:
                    p *= new_routes[c]["fc_factor"]
                if FC0 / p ** GAMMA <= target:
                    cost = sum(new_routes[c]["usd"] for c in combo)
                    if best is None or cost < best["usd"]:
                        best = {"routes": list(combo), "usd": cost,
                                "f_c_derated": FC0 / p ** GAMMA}
            if best:
                break
        cheapest[f"{target:g}"] = best or "UNREACHABLE with garage routes"
    return {
        "metric": float(fc_end),
        "control": FC0,
        "detail": {"routes": rows, "garage_stack": steps,
                   "fc_end_derated": fc_end, "snr_end": snr, "usd_end": usd,
                   "cheapest_into_target": cheapest,
                   "derating_gamma": GAMMA,
                   "note_on_provenance": (
                       "route f_c multipliers and dollar figures are ASSUMED "
                       "and carried over from session 8's s8_a5.py unchanged; "
                       "only the two new rows and the exhaustive cheapest-"
                       "subset search are new tonight")},
        "rows": rows,
        "note": "A5 re-run and extended with the two front-end routes",
        "lower_is_better": True,
    }


def q1_exchange(params, ctx):
    """$/decade of corner vs $/doubling of SNR, from TONIGHT's measured grid."""
    reads = ctx["reads"]
    n = int(params.get("n_reads", 10))
    fcs = params.get("f_cs", [30.0, 100.0, 300.0, 1e3, 3e3, 1e4])
    snrs = params.get("snrs", [2.0, 4.0, 8.0, 16.0])
    USD_DECADE_FC = float(params.get("usd_per_decade_fc", 120.0))
    USD_DOUBLE_SNR = float(params.get("usd_per_doubling_snr", 150.0))
    jobs = []
    for fc in fcs:
        for s in snrs:
            c = Channel7(**spec_at(fc))
            c = with_snr(c, s, 200)
            cfg = {f: getattr(c, f) for f in Channel7.__dataclass_fields__}
            jobs.append(dict(tag=f"{fc:g}|{s:g}", cfg=cfg, n_reads=n,
                             seed=SEED + int(fc) + int(s * 7),
                             decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="q1x")
    G = {}
    for r in rows:
        a, b = r["tag"].split("|")
        G[(float(a), float(b))] = _acc(r)
    M = np.array([[G.get((f, s), np.nan) for s in snrs] for f in fcs])
    gfc = -np.gradient(M, np.log10(fcs), axis=0)
    gsn = np.gradient(M, np.log2(snrs), axis=1)
    out = []
    for i, f in enumerate(fcs):
        for j, s in enumerate(snrs):
            a = 100.0 * gfc[i, j] / USD_DECADE_FC
            b = 100.0 * gsn[i, j] / USD_DOUBLE_SNR
            out.append({"f_c": f, "snr": s, "acc": M[i, j],
                        "acc_per_100usd_corner": float(a),
                        "acc_per_100usd_snr": float(b),
                        "marginal_100_goes_to":
                            ("corner" if a > b else "SNR")
                            if max(a, b) > 0.002 else "neither (saturated)"})
    best = max(out, key=lambda r: max(r["acc_per_100usd_corner"],
                                      r["acc_per_100usd_snr"]))
    return {
        "metric": float(max(best["acc_per_100usd_corner"],
                            best["acc_per_100usd_snr"])),
        "control": 0.0,
        "detail": {"best_marginal_100usd": best,
                   "prices_assumed": {"usd_per_decade_fc": USD_DECADE_FC,
                                      "usd_per_doubling_snr": USD_DOUBLE_SNR},
                   "grid": out},
        "rows": rows,
        "note": "where a marginal $100 goes, on tonight's measured gradients",
    }


# ===========================================================================
# Q4 -- OPPORTUNISTIC
# ===========================================================================
def q41_dwell_info(params, ctx):
    """Is dwell time an INDEPENDENT information channel at the spec point?

    If the dwell of a k-mer depends on its identity (sequence-dependent
    friction), the durations carry information the level trace does not. The
    simulator draws dwell from a k-mer-INDEPENDENT distribution, so the honest
    answer in-model is a bound, not a measurement: this computes how much
    mutual information a hypothetical k-mer-dependent dwell WOULD carry at the
    measured dwell CV, and reports it as a bound with that caveat stated."""
    cvs = params.get("cvs", [0.3, 0.5, 0.75, 1.0, 1.5])
    spread = params.get("dwell_spread_frac", [0.05, 0.1, 0.2, 0.4])
    out = []
    for cv in cvs:
        for sp in spread:
            # Gamma dwell, shape k = 1/cv^2. Two k-mers whose mean dwells
            # differ by fraction `sp` are distinguishable at rate given by the
            # symmetric KL between the two Gammas, per dwell.
            k = 1.0 / max(cv ** 2, 1e-9)
            # KL(Gamma(k, t1) || Gamma(k, t2)) = k[log(t2/t1) + t1/t2 - 1]
            t1, t2 = 1.0, 1.0 + sp
            kl = k * (np.log(t2 / t1) + t1 / t2 - 1.0)
            kl += k * (np.log(t1 / t2) + t2 / t1 - 1.0)
            bits = kl / (2.0 * np.log(2.0))
            out.append({"dwell_cv": cv, "level_spread_frac": sp,
                        "bits_per_dwell_bound": float(bits)})
    best = max(out, key=lambda r: r["bits_per_dwell_bound"])
    return {
        "metric": float(best["bits_per_dwell_bound"]),
        "control": 0.0,
        "detail": {"best": best, "grid": out,
                   "IN_MODEL_CAVEAT": (
                       "the simulator's dwell is k-mer INDEPENDENT by "
                       "construction, so this is a BOUND on what a "
                       "sequence-dependent dwell could be worth, not a "
                       "measurement that it is worth it. Marked MISSING for "
                       "the purposes of the spec")},
        "note": "dwell-time information bound; not a measurement",
        "missing": True,
    }


def q45_min_bom(params, ctx):
    """Cheapest configuration reaching 0.90 rather than 0.966."""
    reads = ctx["reads"]
    n = int(params.get("n_reads", 12))
    jobs = []
    grid = []
    for fc in (100.0, 300.0, 1.0e3):
        for sf in (0.020, 0.030, 0.040):
            for iw in (0.060, 0.100):
                for v in (300.0, 1000.0):
                    cfg = spec_at(fc, spread_frac=sf, i_white=iw,
                                  v_bases=v, f_sample=max(16.0 * v, 500.0))
                    tag = f"{fc:g}|{sf:g}|{iw:g}|{v:g}"
                    grid.append((tag, fc, sf, iw, v))
                    jobs.append(dict(tag=tag, cfg=cfg, n_reads=n,
                                     seed=SEED + int(fc) + int(sf * 1e4),
                                     decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="q45")
    # ASSUMED prices for each axis, consistent with A5
    def price(fc, sf, iw, v):
        usd = 235.0                          # chassis, ADC, MCU, flow cell
        usd += {100.0: 180.0, 300.0: 120.0, 1000.0: 60.0}[fc]
        usd += {0.020: 0.0, 0.030: 40.0, 0.040: 110.0}[sf]
        usd += {0.100: 0.0, 0.060: 150.0}[iw]
        usd += 0.0 if v == 1000.0 else 25.0
        return usd
    ok = []
    for (tag, fc, sf, iw, v) in grid:
        r = next((x for x in rows if x["tag"] == tag), None)
        if r is None:
            continue
        ok.append({"tag": tag, "acc": _acc(r), "usd": price(fc, sf, iw, v),
                   "f_c": fc, "spread_frac": sf, "i_white": iw, "v": v})
    passing = [r for r in ok if r["acc"] >= 0.90]
    cheapest = min(passing, key=lambda r: r["usd"]) if passing else None
    return {
        "metric": float(cheapest["usd"]) if cheapest else float("nan"),
        "control": 565.0,
        "detail": {"cheapest_at_0.90": cheapest, "n_passing": len(passing),
                   "all": sorted(ok, key=lambda r: r["usd"])[:20],
                   "prices_ASSUMED": True},
        "rows": rows,
        "note": "minimum viable BOM for 0.90 instead of 0.966",
        "lower_is_better": True,
    }


# ---------------------------------------------------------------------------
REGISTRY = {
    "q0_baseline": q0_baseline,
    "q1_pricing": q1_pricing,
    "q1_exchange": q1_exchange,
    "q21_scan": q21_scan,
    "q21_sim": q21_sim,
    "q21_brake": q21_brake,
    "q21_fcdep": q21_fcdep,
    "q22_rho": q22_rho,
    "q23_barcodes": q23_barcodes,
    "q24_baseline": q24_baseline,
    "q25_combo": q25_combo,
    "q31_oat": q31_oat,
    "q32_v": q32_v,
    "q33_motion": q33_motion,
    "q34_mc": q34_mc,
    "q41_dwell_info": q41_dwell_info,
    "q45_min_bom": q45_min_bom,
}


# ===========================================================================
# Q4.3 / Q4.4 -- added because Q1-Q3 are cheaper than the budget allows
# ===========================================================================
def _homopolymer_reads(n, run_lens, rng, pad=12):
    """Reads built as [random pad][run of one base, length L][random pad]...

    The truth is known exactly, so the called run length can be compared
    against it directly. This is the standard homopolymer probe and it is the
    error mode a level-based decoder is worst at: inside a run the k-mer does
    not change, so the ONLY evidence for the run's length is its duration --
    which is exactly what 1/f baseline wander corrupts.
    """
    reads, truth = [], []
    for _ in range(n):
        seq, runs = [], []
        for L in run_lens:
            seq.extend(rng.integers(0, 4, size=pad).tolist())
            b = int(rng.integers(0, 4))
            runs.append((len(seq), L, b))
            seq.extend([b] * L)
        seq.extend(rng.integers(0, 4, size=pad).tolist())
        reads.append(np.array(seq, dtype=np.int8))
        truth.append(runs)
    return reads, truth


def q43_homopolymer(params, ctx):
    """Homopolymer ceiling, DC vs lock-in. Only meaningful if Q2.1 showed the
    lock-in path can do anything at all, so both arms are reported side by side
    and the DC arm is the control."""
    n = int(params.get("n_reads", 12))
    fc = float(params.get("f_c", 5.0e3))
    run_lens = params.get("run_lens", [1, 2, 3, 4, 5, 6, 8, 10])
    rng = np.random.default_rng(SEED + 606)
    reads, truth = _homopolymer_reads(n, run_lens, rng)
    arms = [("DC", None)]
    for m in params.get("mult_fracs", [0.0, 0.8]):
        b, _ = best_f_mod(Channel7(**spec_at(fc)), LockIn(**_li(mult_frac=m)))
        arms.append((f"LI(m={m:g})", _li(f_mod=b["f_mod"], mult_frac=m)))
    jobs = []
    for name, li in arms:
        jobs.append(dict(tag=name, cfg=spec_at(fc), lockin=li, reads=reads,
                         n_reads=len(reads), seed=SEED + stable_hash(name, 9999),
                         decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, ctx["reads"], label="q43")
    by = {r["tag"]: _acc(r) for r in rows}
    dc = by.get("DC", float("nan"))
    best = max((v for k, v in by.items() if k != "DC"), default=float("nan"))
    return {
        "metric": float(best), "control": float(dc),
        "detail": {"accuracy_by_arm": by,
                   "run_lengths_probed": run_lens,
                   "CAVEAT": ("this scores whole-read accuracy on reads built "
                              "from homopolymer runs, not per-run-length "
                              "recall; a per-length breakdown needs an aligner "
                              "that reports run boundaries and is NOT claimed "
                              "here")},
        "rows": rows,
        "note": "homopolymer-rich reads, DC vs AC front end",
    }


def q44_prior(params, ctx):
    """Does a sequence prior help now that the operating point has moved?

    Session 6 measured this as outlet RO3 at its own operating point. The
    operating point has since moved twice (Part D' decoder, Part C rate), so
    the answer may have moved with it. Order-(w-1) Markov prior estimated from
    the SAME real genomes the reads are drawn from -- which is optimistic, and
    is stated as such.
    """
    from src.reg.common import load_genomes
    from src.reg.decoders import markov_prior
    reads = ctx["reads"]
    n = int(params.get("n_reads", 16))
    fcs = params.get("f_cs", [100.0, 1.0e3, 5.0e3])
    _, seqs = load_genomes()
    prior = markov_prior(seqs, 3)
    jobs = []
    for fc in fcs:
        for up in (False, True):
            jobs.append(dict(tag=f"{fc:g}|{'prior' if up else 'uniform'}",
                             cfg=spec_at(fc), n_reads=n, seed=SEED + int(fc),
                             decoders=["hmm_tuned"], use_prior=up))
    rows = run_jobs(jobs, reads, label="q44", prior=prior)
    deltas = {}
    for fc in fcs:
        a = [_acc(r) for r in rows if r["tag"] == f"{fc:g}|prior"]
        b = [_acc(r) for r in rows if r["tag"] == f"{fc:g}|uniform"]
        if a and b:
            deltas[f"{fc:g}"] = float(a[0] - b[0])
    return {
        "metric": float(max(deltas.values())) if deltas else float("nan"),
        "control": 0.0,
        "detail": {"delta_by_fc": deltas,
                   "OPTIMISTIC": ("the prior is estimated from the same "
                                  "genomes the reads are drawn from, so this "
                                  "is an upper bound on what a prior buys")},
        "rows": rows,
        "note": "order-3 Markov sequence prior vs uniform, at three corners",
    }


REGISTRY["q43_homopolymer"] = q43_homopolymer
REGISTRY["q44_prior"] = q44_prior
