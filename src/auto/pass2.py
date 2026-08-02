"""PASS 2 -- built after the pass-1 queue drained in 0.53 h of a 7.5 h budget.

Every entry here carries a NEW pre-registered gate, written in `queue2_def.py`
before it ran. No pass-1 gate was restated more leniently: the two entries that
repeat a pass-1 experiment (barcodes, baseline decoder) keep their ORIGINAL
gates unchanged and only widen the search.

One correction pass 2 makes to pass 1: pass 1 asked for up to 32 reads per
point but the molecule pool was 24, so `_READS[:n_reads]` silently returned 24.
Nothing was fabricated -- the rows report the 24 actually used -- but the error
bars were larger than the queue implied. Pass 2 raises the pool to 128 and
re-measures the headline numbers rather than carrying them over.
"""
from __future__ import annotations

from multiprocessing import Pool

import numpy as np

from src.reg.channel7 import Channel7
from src.reg.common import stable_hash
from src.auto.common import SEED, wilson
from src.auto.lockin import LockIn, best_f_mod
from src.auto.pool import run_jobs
from src.auto.experiments import (REGISTRY, _acc, _li, _mean_acc,
                                  _reread_job9, sample_ledger, spec_at)


def p2_critical_mult(params, ctx):
    """THE DELIVERABLE FOR THE BENCH.

    Pass 1 established that the entire lock-in result is a function of one
    unmeasured number: `mult_frac`, the share of the pore's 1/f power that is
    conductance noise rather than additive current noise. This maps accuracy
    over (mult_frac x f_c) finely and extracts, for each corner frequency, the
    CRITICAL mult_frac at which the AC front end stops being worth building --
    defined as the point where its advantage over a DC bias falls below 0.05.

    That single number is what a bias-dependence measurement should be compared
    against: fit S_I(f) proportional to V^n in the flicker band, convert to
    mult_frac, and read off whether the front end pays.
    """
    reads = ctx["reads"]
    n = int(params.get("n_reads", 96))
    fcs = params.get("f_cs", [1.0e3, 3.0e3, 5.0e3, 10.0e3, 30.0e3])
    mults = params.get("mult_fracs",
                       [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    margin = float(params.get("margin", 0.05))
    jobs = []
    for fc in fcs:
        jobs.append(dict(tag=f"DC|{fc:g}", cfg=spec_at(fc), n_reads=n,
                         seed=SEED + int(fc), decoders=["hmm_tuned"]))
        for m in mults:
            b, _ = best_f_mod(Channel7(**spec_at(fc)),
                              LockIn(**_li(mult_frac=m)))
            jobs.append(dict(tag=f"LI|{fc:g}|{m:g}", cfg=spec_at(fc),
                             lockin=_li(f_mod=b["f_mod"], mult_frac=m),
                             mult_frac=m, n_reads=n,
                             seed=SEED + int(fc) + int(m * 1000),
                             decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="p2crit")
    dc = {r["tag"].split("|")[1]: _acc(r)
          for r in rows if r["tag"].startswith("DC|")}
    grid, crit = {}, {}
    for fc in fcs:
        key = f"{fc:g}"
        curve = {}
        for m in mults:
            v = [_acc(r) for r in rows if r["tag"] == f"LI|{key}|{m:g}"]
            if v:
                curve[f"{m:g}"] = v[0]
        grid[key] = {"dc": dc.get(key), "lockin": curve}
        base = dc.get(key)
        c = None
        if base is not None and curve:
            ms = sorted(float(k) for k in curve)
            adv = [curve[f"{m:g}"] - base - margin for m in ms]
            for i in range(1, len(ms)):
                if adv[i - 1] >= 0 > adv[i]:
                    t = adv[i - 1] / (adv[i - 1] - adv[i])
                    c = ms[i - 1] + t * (ms[i] - ms[i - 1])
                    break
            if c is None:
                c = ms[-1] if adv[-1] >= 0 else (ms[0] if adv[0] < 0 else None)
        crit[key] = c
    vals = [v for v in crit.values() if v is not None]
    return {
        "metric": float(np.mean(vals)) if vals else float("nan"),
        "control": 0.0,
        "detail": {"critical_mult_frac_by_fc": crit, "margin_used": margin,
                   "grid": grid, "dc_by_fc": dc,
                   "interpretation": (
                       "if a bench measurement finds the pore's flicker is "
                       "MORE conductance-like than the critical value at its "
                       "corner frequency, the AC front end is not worth "
                       "building; if LESS, it is the single largest available "
                       "win")},
        "rows": rows,
        "note": "critical mult_frac: the bench number the branch reduces to",
    }


FRONTEND_OAT = {
    "c_mem": [0.5e-12, 2.0e-12, 10.0e-12, 50.0e-12],
    "ff_null_db": [0.0, 13.0, 26.0, 40.0],
    "phase_jitter": [1.0e-5, 1.0e-4, 1.0e-3, 1.0e-2],
    "am_noise": [1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3],
    "e_n": [1.0e-9, 3.0e-9, 10.0e-9, 30.0e-9],
    "c_in": [10.0e-12, 30.0e-12, 100.0e-12, 300.0e-12],
    "r_series": [5.0e3, 20.0e3, 100.0e3, 500.0e3],
    "v_pk": [0.05, 0.1, 0.2, 0.4],
    "i_max_tia": [1.0e-7, 1.0e-6, 1.0e-5],
}


def p2_frontend_oat(params, ctx):
    """The robustness sweep pass 1 did NOT do.

    The breakthrough protocol's step 3 swept the CHANNEL parameters at +/-50%.
    It never touched the FRONT END, and the front end is where the assumptions
    are: membrane capacitance, bridge nulling depth, carrier phase jitter,
    amplifier voltage noise. Every one was fixed at a garage-plausible value
    and never varied, so the pass-1 result is only as good as that block. Each
    is varied here over its plausible decade, one at a time.
    """
    reads = ctx["reads"]
    n = int(params.get("n_reads", 64))
    fc = float(params.get("f_c", 5.0e3))
    mults = params.get("mult_fracs", [0.0, 0.25])
    jobs = []
    for m in mults:
        b, _ = best_f_mod(Channel7(**spec_at(fc)), LockIn(**_li(mult_frac=m)))
        jobs.append(dict(tag=f"nominal|{m:g}", cfg=spec_at(fc),
                         lockin=_li(f_mod=b["f_mod"], mult_frac=m), n_reads=n,
                         seed=SEED + int(m * 100), decoders=["hmm_tuned"]))
        for key, vals in FRONTEND_OAT.items():
            for v in vals:
                kw = {key: v, "mult_frac": m}
                bb, _ = best_f_mod(Channel7(**spec_at(fc)), LockIn(**_li(**kw)))
                jobs.append(dict(
                    tag=f"{key}|{v:g}|{m:g}", cfg=spec_at(fc),
                    lockin=_li(f_mod=bb["f_mod"], **kw), n_reads=n,
                    seed=SEED + stable_hash(key, 9999) + int(m * 100),
                    decoders=["hmm_tuned"]))
    jobs.append(dict(tag="DC", cfg=spec_at(fc), n_reads=n, seed=SEED,
                     decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="p2fe")
    dc = _mean_acc([r for r in rows if r["tag"] == "DC"])
    out = {}
    worst = 1.0
    for m in mults:
        nom = _mean_acc([r for r in rows if r["tag"] == f"nominal|{m:g}"])
        per = {}
        for key, vals in FRONTEND_OAT.items():
            per[key] = {f"{v:g}": next(
                (_acc(r) for r in rows if r["tag"] == f"{key}|{v:g}|{m:g}"),
                None) for v in vals}
            got = [x for x in per[key].values() if x is not None]
            if got and m == 0.0:
                worst = min(worst, min(got))
        out[f"{m:g}"] = {"nominal": nom, "by_parameter": per}
    return {
        "metric": float(worst), "control": float(dc),
        "detail": {"dc_baseline": dc, "arms": out,
                   "metric_meaning": ("the WORST accuracy reached anywhere in "
                                      "the front-end sweep at mult_frac = 0; "
                                      "the advantage has to survive its own "
                                      "assumptions to be worth reporting")},
        "rows": rows,
        "note": "front-end assumption robustness -- the sweep pass 1 skipped",
    }


def p2_mc_ac(params, ctx):
    """P(spec works) again, with the AC front end and `mult_frac` INSIDE the
    ledger.

    Pass 1's Q3.4 answered "does the session-8 DC spec work". The question pass
    1 created is "does it work IF YOU BUILD THE AC FRONT END, given that you do
    not know mult_frac" -- which is the decision a builder actually faces.

    mult_frac is sampled uniform on [0, 1]. That is a deliberate statement of
    ignorance rather than a physical claim, and it is OPTIMISTIC: Hooge flicker
    scales with I^2 and argues for the high end. The conditional curve
    P(works | mult_frac) is reported alongside so the marginal can be
    recomputed against any other prior.
    """
    reads = ctx["reads"]
    n_draws = int(params.get("n_draws", 3000))
    n_reads = int(params.get("n_reads", 8))
    thresholds = params.get("thresholds", [0.70, 0.80, 0.90, 0.95, 0.966])
    rng = np.random.default_rng(SEED + 909)
    cfgs = sample_ledger(rng, n_draws)
    mults = rng.uniform(0.0, 1.0, n_draws)
    jobs = []
    for i, c in enumerate(cfgs):
        b, _ = best_f_mod(Channel7(**c),
                          LockIn(**_li(mult_frac=float(mults[i]))))
        jobs.append(dict(tag=f"ac{i}", cfg=c,
                         lockin=_li(f_mod=b["f_mod"],
                                    mult_frac=float(mults[i])),
                         mult_frac=float(mults[i]), n_reads=n_reads,
                         seed=SEED + 17 * i, decoders=["hmm_tuned"], draw=i))
    rows = run_jobs(jobs, reads, label="p2mc")
    accs = np.array([_acc(r) for r in rows], dtype=float)
    ms = np.array([r.get("mult_frac", np.nan) for r in rows], dtype=float)
    ok = np.isfinite(accs) & np.isfinite(ms)
    accs, ms = accs[ok], ms[ok]
    probs = {}
    for t in thresholds:
        k = int((accs >= t).sum())
        lo, hi = wilson(k, accs.shape[0])
        probs[f"{t:g}"] = {"P": float(k / max(accs.shape[0], 1)), "k": k,
                           "n": int(accs.shape[0]), "ci95": [lo, hi]}
    cond = {}
    edges = np.linspace(0, 1, 11)
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (ms >= a) & (ms < b + (1e-9 if b >= 1.0 else 0))
        if sel.sum() >= 10:
            k = int((accs[sel] >= 0.90).sum())
            lo, hi = wilson(k, int(sel.sum()))
            cond[f"{a:.1f}-{b:.1f}"] = {"P_acc_ge_0.90": float(k / sel.sum()),
                                        "n": int(sel.sum()), "ci95": [lo, hi]}
    return {
        "metric": float(probs.get("0.9", {}).get("P", np.nan)),
        "control": 0.0,
        "detail": {"n_draws": int(accs.shape[0]),
                   "P_spec_works_with_AC_frontend": probs,
                   "P_conditional_on_mult_frac": cond,
                   "mult_frac_prior": ("uniform[0,1] -- a statement of "
                                       "ignorance, not a physical claim, and "
                                       "optimistic given that Hooge flicker "
                                       "argues for the high end"),
                   "accuracy_quantiles": {
                       q: float(np.quantile(accs, q / 100.0))
                       for q in (5, 25, 50, 75, 95)}},
        "rows": rows,
        "note": ("P(spec works) if you build the AC front end, marginalising "
                 "over the one number nobody has measured"),
    }


def p2_rereads_deep(params, ctx):
    """Re-reads to N = 50 under each front end.

    Pass 1 capped at N = 20 because session 8's B5 found N ~ 20 optimal under a
    DC bias. If the AC front end changes the ERROR PROFILE (fewer
    timing-driven indels, because the baseline no longer wanders), the optimal
    N moves with it, so the cap has to be re-tested rather than inherited.
    """
    reads = ctx["reads"][:int(params.get("n_mol", 16))]
    fc = float(params.get("f_c", 5.0e3))
    Ns = params.get("Ns", [1, 3, 5, 10, 20, 35, 50])
    n_max = max(Ns)
    arms = [("DC", None, None)]
    for m in params.get("mult_fracs", [0.0, 0.25, 0.5]):
        b, _ = best_f_mod(Channel7(**spec_at(fc)), LockIn(**_li(mult_frac=m)))
        arms.append((f"LI(m={m:g})", _li(f_mod=b["f_mod"], mult_frac=m), None))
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
        if m:
            tbl[name] = {f"N={N}": float(np.mean([r[f"N{N}"] for r in m]))
                         for N in Ns}
    best_arm, best_val, best_N = None, -1.0, None
    for k, v in tbl.items():
        for N in Ns:
            if v[f"N={N}"] > best_val:
                best_arm, best_val, best_N = k, v[f"N={N}"], N
    opt_N = {k: max(Ns, key=lambda N: v[f"N={N}"]) for k, v in tbl.items()}
    return {
        "metric": float(best_val),
        "control": float(max(tbl.get("DC", {}).values())
                         if tbl.get("DC") else np.nan),
        "detail": {"table": tbl, "optimal_N_by_arm": opt_N,
                   "best": {"arm": best_arm, "N": best_N, "acc": best_val},
                   "session8_B5_optimum_N": 20},
        "rows": rows,
        "note": "re-read depth to N = 50 under each front end",
    }


def p2_v_lockin(params, ctx):
    """The v/CV joint optimum, re-measured under the AC front end.

    Q3.2 settled it under a DC bias at v ~ 767 b/s. If lock-in restores the
    value of braking (Q2.1c says it does) then the optimum must move, and the
    throughput cost of the new optimum is a design number the spec needs.
    """
    reads = ctx["reads"]
    n = int(params.get("n_reads", 48))
    fc = float(params.get("f_c", 5.0e3))
    vs = params.get("vs", list(np.logspace(1, 4, 10)))
    cvs = params.get("cvs", [0.5, 0.75, 1.0])
    mults = params.get("mult_fracs", [0.0, 0.5])
    jobs = []
    for cv in cvs:
        for v in vs:
            cfg = spec_at(fc, v_bases=float(v), dwell_cv=cv,
                          f_sample=float(max(16.0 * v, 500.0)))
            jobs.append(dict(tag=f"DC|{cv:g}|{v:.0f}", cfg=cfg, n_reads=n,
                             seed=SEED + int(v), decoders=["hmm_tuned"]))
            for m in mults:
                b, _ = best_f_mod(Channel7(**cfg), LockIn(**_li(mult_frac=m)))
                jobs.append(dict(
                    tag=f"LI{m:g}|{cv:g}|{v:.0f}", cfg=cfg,
                    lockin=_li(f_mod=b["f_mod"], mult_frac=m), n_reads=n,
                    seed=SEED + int(v) + int(m * 1000),
                    decoders=["hmm_tuned"]))
    rows = run_jobs(jobs, reads, label="p2v")
    opt = {}
    for pref in ["DC"] + [f"LI{m:g}" for m in mults]:
        for cv in cvs:
            sub = [r for r in rows if r["tag"].startswith(f"{pref}|{cv:g}|")]
            if sub:
                b = max(sub, key=lambda r: _acc(r))
                opt[f"{pref}|cv{cv:g}"] = {
                    "v_opt": float(b["tag"].split("|")[2]), "acc": _acc(b)}
    best = max(opt.items(), key=lambda kv: kv[1]["acc"], default=(None, {}))
    return {
        "metric": float(best[1].get("acc", np.nan)),
        "control": float(max((v["acc"] for k, v in opt.items()
                              if k.startswith("DC")), default=np.nan)),
        "detail": {"optimum_by_arm": opt, "best": {best[0]: best[1]},
                   "session7_claim": 1000.0, "session8_claim": 4000.0,
                   "pass1_Q3_2_answer": 767.0},
        "rows": rows,
        "note": "v/CV optimum under DC vs AC front end",
    }


REGISTRY.update({
    "p2_critical_mult": p2_critical_mult,
    "p2_frontend_oat": p2_frontend_oat,
    "p2_mc_ac": p2_mc_ac,
    "p2_rereads_deep": p2_rereads_deep,
    "p2_v_lockin": p2_v_lockin,
})
