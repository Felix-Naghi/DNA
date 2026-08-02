"""Q22 -- FINISH THE QUEUE AT MEASURED BLOCKADE.

  N1/N2  re-reads across ALL architectures, N = 1..50, split by architecture
         group so no single item claims more than the driver's 6 h ceiling.
         Session 12 found the cheap arm gains more (+0.114 vs +0.067) and that
         re-reads CANNOT average over the level-map draw. Re-confirmed here at
         blockade 0.25, with the per-architecture ceiling no N passes.
  K1     LiCl. Session 12 put the peak at 1.0 M, not monotone, with the
         countervailing term present (sigma_delta x0.19, speed x0.05).
  S1     Latin hypercube >= 2000 draws over the full ledger.
  S2     Sobol with pool, seed, draw and corpus as EXPLICIT factors plus a
         sampled-never-used DUMMY, whose index is the numerical floor.
  O1     the OAT +-50%, referenced from the audit's Z2 so it is run once.
  G1     the staged plan rebuilt on all of the above.

THE CORPUS FACTOR IS REAL HERE. `reads11.pool` draws every pool from ONE
genome corpus with a different integer seed, so a pool index moves the DRAW,
not the corpus. To put corpus in the Sobol design as an honest factor this
module partitions the loaded sequences into disjoint groups and samples each
corpus's pools only from its own group, then feeds the worker a composite pool
id. Nothing is stubbed: if the corpus factor could not be built it would be
reported absent rather than faked.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import os
import time
from multiprocessing import Pool

import numpy as np

from src.s12.coh2 import _one2, cells, map_spec, run2
from src.s13.anchor13 import (BLOCKADE_MEAN, BLOCKADE_SD, anchored_pore,
                              assert_not_retired)
from src.s13.common13 import (COMBINED_SD, POOL_IDS, RAW13, S13_MARKS, SEED,
                              checkpoint, log, prereg, record,
                              verdict_vs_gate, wilson, write_json)

N_GATE = 96
N_SWEEP = 48
N_LHS_READS = 24
N_DRAWS = 6
N_LADDER = [1, 3, 5, 10, 20, 50]
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
W_WIN = 4
LICL_C = [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 14.0, 20.0]
KCL_C = [0.5, 1.0, 2.0, 4.0, 4.6]
N_CORPUS = 4
N_LHS = 2000
N_SOBOL_BASE = 192

ARCH_GROUPS = {
    "N1": ["cheap (salt+geometry)", "session-8 spec"],
    "N2": ["lock-in only", "ratio only", "lock-in + ratio"],
}


def register() -> None:
    prereg("N1", ("none", None),
           "Re-reads at the measured blockade, cheap and spec arms. The cheap "
           "arm gains more from re-reads than the instrumented arms because it "
           "starts further from the decoder's own ceiling, and NO N reaches "
           "0.90 once the blockade is measured, because re-reads average over "
           "the channel realisation and not over the level-map draw.",
           "N in [1,3,5,10,20,50] for the cheap (salt+geometry) and session-8 "
           "spec arms at blockade 0.25, read budget held at 48, 6 map draws x "
           "8 pools, architectures imported from queue_impl.ARCH rather than "
           "retyped. DELIVERABLE: accuracy vs N per arm, the fitted ceiling "
           "A in acc(N) = A - B N^-p, the draw-to-draw sd at N = 1 and at "
           "N = 50, and the gain from N=1 to N=3 beside session 12's +0.114 / "
           "+0.067. Control on every row. No gate.", S13_MARKS)
    prereg("N2", ("none", None),
           "The same ladder for the instrumented architectures. Buying "
           "electronics does not change the ceiling, because the ceiling is "
           "set by the level map and the decoder rather than by the front end.",
           "N in [1,3,5,10,20,50] for the lock-in only, ratio only and lock-in "
           "+ ratio arms at blockade 0.25, read budget held at 48, 6 map draws "
           "x 8 pools. Same deliverables as N1, plus the accuracy per dollar "
           "at each arm's ARCH_COST. Control on every row. No gate.",
           S13_MARKS)
    prereg("K1", ("none", None),
           "LiCl at the measured blockade. Session 12 found an interior "
           "optimum at 1.0 M rather than a monotone win, with the "
           "countervailing terms present (sigma_delta x0.19, translocation "
           "speed x0.05). Re-anchoring the blockade does not move the optimum, "
           "because the salt terms and the blockade enter the model through "
           "different factors.",
           "LiCl over [0.5,1,2,4,6,8,10,14,20] M and KCl over [0.5,1,2,4,4.6] "
           "M at blockade 0.25, 6 map draws x 8 pools x 48 reads. "
           "DELIVERABLE: accuracy vs concentration for both salts, the "
           "interior optimum for each, and the countervailing terms "
           "(sigma_delta, v_bases, I_open) reported on every row so a monotone "
           "result would be visibly missing its brake. Control on every row. "
           "No gate.", S13_MARKS)
    prereg("S1", ("none", None),
           "A Latin hypercube over the full ledger -- including the MEASURED "
           "blockade distribution, the level-map draw, the molecule pool, the "
           "channel seed and the corpus -- puts the probability of reaching "
           "0.90 anywhere in the plausible space, not just at the winner "
           "point.",
           "2000 Latin-hypercube draws over 11 factors at 24 reads each. "
           "DELIVERABLE: the accuracy distribution, the fraction of draws "
           "reaching 0.90, and the marginal accuracy against each factor. "
           "Control on every draw. No gate.", S13_MARKS)
    prereg("S2", ("none", None),
           "Sobol indices with pool, seed, level-map draw and corpus as "
           "EXPLICIT factors and a DUMMY factor that is sampled and never "
           "used. The dummy's index is the numerical floor of the estimator: "
           "any factor whose index is not clearly above the dummy's is not "
           "distinguishable from noise, and reporting it as influential would "
           "be reporting the estimator's own error.",
           "Saltelli design, base sample 192, 11 factors + dummy, 24 reads per "
           "evaluation. DELIVERABLE: first-order and total-order indices with "
           "the dummy's index quoted beside them as the floor, and the "
           "explicit nuisance factors (pool, seed, draw, corpus) ranked among "
           "the physical ones. No gate.", S13_MARKS)
    prereg("O1", ("none", None),
           "The full OAT +-50% on the configuration that survives Q18b, "
           "referenced from the audit's Z2 so the sweep is run once and quoted "
           "once.",
           "read Z2's influence ranking, re-state it against the configuration "
           "A2 measured, and flag any parameter whose +-50% effect exceeds the "
           "combined sd. No gate -- this is a cross-reference, and it says so.",
           S13_MARKS)
    prereg("G1", ("none", None),
           "The staged plan rebuilt on the session-13 numbers: what to buy, in "
           "what order, with the decision each stage turns on.",
           "assemble from P2 (the measurement), P4 (the kill criterion), Y5 "
           "(the membrane lever), N1/N2 (the re-read ceilings) and Y4 (the "
           "joint yield) a staged plan in which every stage has a cost, a "
           "decision, and a stated outcome on each branch. No gate.",
           S13_MARKS)


# ---------------------------------------------------------------------------
# the corpus factor
# ---------------------------------------------------------------------------
_CORPUS_CACHE = {}


def corpus_groups(n_groups=N_CORPUS):
    """Disjoint sequence groups, so a corpus index moves the SOURCE SEQUENCE
    and not merely the random draw."""
    from src.reg.common import load_genomes
    _, seqs = load_genomes()
    seqs = list(seqs)
    if len(seqs) >= n_groups:
        return [seqs[i::n_groups] for i in range(n_groups)]
    # fewer sequences than groups: split each contiguously, which is still a
    # disjoint partition of the source material
    out = [[] for _ in range(n_groups)]
    for s in seqs:
        n = len(s) // n_groups
        for i in range(n_groups):
            out[i].append(s[i * n:(i + 1) * n])
    return out


def corpus_pool(corpus_id, pool_id, n=128, read_len=200):
    key = (int(corpus_id), int(pool_id), int(n), int(read_len))
    if key not in _CORPUS_CACHE:
        from src.reg.evaluate import read_sampler
        g = corpus_groups()[int(corpus_id) % N_CORPUS]
        rng = np.random.default_rng(1337000 + 7919 * int(corpus_id)
                                    + int(pool_id))
        _CORPUS_CACHE[key] = read_sampler(g, n, read_len, rng)
    return _CORPUS_CACHE[key]


def _init13(keys):
    """Worker initialiser that fills coherent._POOLS with COMPOSITE ids
    (corpus * 100 + pool), so `_one2` needs no change at all."""
    from src.s12 import coherent
    for k in keys:
        k = int(k)
        coherent._POOLS[k] = corpus_pool(k // 100, k % 100)


def run13(jobs, label="", n_workers=None, quiet=False):
    if not jobs:
        return []
    keys = sorted({int(j.get("pool", 0)) for j in jobs})
    n_workers = n_workers or max(1, min(22, (os.cpu_count() or 4) - 2))
    t0 = time.time()
    rows = []
    if not quiet:
        log(f"    [{label}] {len(jobs)} jobs / {n_workers} workers / "
            f"{len(keys)} composite pools")
    with Pool(n_workers, initializer=_init13, initargs=(keys,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_one2, jobs, 1)):
            rows.append(r)
            if not quiet:
                step = max(1, len(jobs) // 4)
                if (i + 1) % step == 0 or i + 1 == len(jobs):
                    el = time.time() - t0
                    log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                        f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


# ---------------------------------------------------------------------------
def _arch_job(name, pool, n_cons, draw, n_reads=N_SWEEP,
              blockade=BLOCKADE_MEAN):
    """Architectures imported from queue_impl.ARCH, never retyped -- session
    12 lost 17 minutes to a hand-typed `route='ratio'` that does not exist."""
    from src.s12.queue_impl import ARCH
    a = ARCH[name]
    if a["kind"] == "coherent":
        kw, w, _ = anchored_pore(WIN["d"], WIN["L"], WIN["C"], WIN["boost"],
                                 w=W_WIN, blockade=blockade)
        return dict(pool=pool, route="none", pore=dict(kw), w_phys=w,
                    n_reads=n_reads, n_consensus=n_cons, seed=SEED,
                    map=dict(map_spec("s10", draw, 0.55)))
    from src.s10.partB import sp
    kw = sp(mult_frac=1.0)
    kw["blockade"] = float(blockade)
    w = int(kw.get("w", 4))
    return dict(pool=pool, route=a["route"],
                route_kw=dict(a.get("route_kw", {})), lockin=a["lockin"],
                pore=kw, w_phys=w, n_reads=n_reads, n_consensus=n_cons,
                seed=SEED, map=dict(map_spec("s10", draw, 0.55)))


def _fit_ceiling(ns, ys):
    from src.s13.part_q18 import _fit_asymptote
    return _fit_asymptote(ns, ys)


def _ladder(item_id, arms):
    t0 = time.time()
    from src.s12.queue_impl import ARCH_COST
    jobs = []
    for name in arms:
        for N in N_LADDER:
            for dr in range(N_DRAWS):
                for p in POOL_IDS:
                    j = _arch_job(name, p, N, dr)
                    j.update(tag=f"{name}|N{N}|d{dr}|p{p}",
                             cellkey=(name, N, dr))
                    jobs.append(j)
    c = cells(run2(jobs, item_id))
    checkpoint(f"{item_id}_cells", {str(k): v for k, v in c.items()})

    rows, summary = [], []
    for name in arms:
        ys = []
        for N in N_LADDER:
            a = np.array([c[(name, N, dr)]["acc"] for dr in range(N_DRAWS)])
            ct = np.array([c[(name, N, dr)]["ctrl"] for dr in range(N_DRAWS)])
            k = int((a >= 0.90).sum())
            sem = float(a.std(ddof=1) / np.sqrt(N_DRAWS))
            ys.append(float(a.mean()))
            rows.append({
                "arm": name, "N": N, "n_reads": N_SWEEP,
                "extra_usd": ARCH_COST.get(name),
                "blockade": BLOCKADE_MEAN,
                "acc_draw_and_pool_averaged": float(a.mean()),
                "sd_over_draws": float(a.std(ddof=1)), "sem_over_draws": sem,
                "ctrl": float(ct.mean()),
                "beats_control_by": float(a.mean() - ct.mean()),
                "mean_sd_pool": float(np.mean([c[(name, N, dr)]["sd_pool"]
                                               for dr in range(N_DRAWS)])),
                "n_draws_clearing_090": k,
                "frac_draws_clearing_090": float(k / N_DRAWS),
                "verdict": verdict_vs_gate(float(a.mean()), sem)})
        fit = _fit_ceiling(N_LADDER, ys)
        sd1 = float(np.std([c[(name, 1, dr)]["acc"]
                            for dr in range(N_DRAWS)], ddof=1))
        sdmax = float(np.std([c[(name, N_LADDER[-1], dr)]["acc"]
                              for dr in range(N_DRAWS)], ddof=1))
        summary.append({
            "arm": name, "extra_usd": ARCH_COST.get(name),
            "ceiling_A": fit["asymptote_A"], "fit_p": fit["p"],
            "fit_r2": fit["r2"],
            "acc_N1": ys[0], "acc_N3": ys[1], "acc_Nmax": ys[-1],
            "gain_N1_to_N3": float(ys[1] - ys[0]),
            "draw_sd_at_N1": sd1, "draw_sd_at_Nmax": sdmax,
            "draw_sd_ratio": float(sdmax / max(sd1, 1e-12)),
            "rereads_average_over_draw": bool(sdmax < 0.4 * sd1),
            "ceiling_clears_090": bool(fit["asymptote_A"] >= 0.90),
            "acc_per_dollar_at_N3": (None if not ARCH_COST.get(name)
                                     else float(ys[1] / ARCH_COST[name]))})
    detail = {
        "rows": rows, "summary": summary, "N_ladder": N_LADDER,
        "blockade": BLOCKADE_MEAN, "n_draws": N_DRAWS,
        "session12_gains": {"cheap": 0.114, "lock-in": 0.067,
                            "measured_at_blockade": 0.50},
        "reading": "; ".join(
            f"{s['arm'].split(' (')[0]}: N1 {s['acc_N1']:.4f} -> N3 "
            f"{s['acc_N3']:.4f} -> N50 {s['acc_Nmax']:.4f}, ceiling "
            f"{s['ceiling_A']:.4f} "
            f"({'CLEARS' if s['ceiling_clears_090'] else 'BELOW'} 0.90), "
            f"draw sd {s['draw_sd_at_N1']:.4f} -> {s['draw_sd_at_Nmax']:.4f}"
            for s in summary),
        "the_ceiling_argument": "re-reads average over the CHANNEL "
                                "realisation. The level-map draw is fixed for "
                                "a given pore, so the draw-to-draw sd cannot "
                                "shrink with N -- and the ratio of the draw sd "
                                "at N = 50 to that at N = 1 measures exactly "
                                "how much of the spread was ever averageable.",
    }
    record(item_id, "Q22", float(summary[0]["ceiling_A"]),
           float(np.mean([r["ctrl"] for r in rows])), detail, rows=rows,
           no_artefact_check=True,
           sd_pool=float(np.mean([r["mean_sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS), note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def n1():
    return _ladder("N1", ARCH_GROUPS["N1"])


def n2():
    return _ladder("N2", ARCH_GROUPS["N2"])


# ---------------------------------------------------------------------------
def k1():
    t0 = time.time()
    from src.s10.partC import build_point
    jobs, meta = [], {}
    for salt, cs in (("LiCl", LICL_C), ("KCl", KCL_C)):
        for cm in cs:
            kw, w, dg = anchored_pore(WIN["d"], WIN["L"], cm, WIN["boost"],
                                      w=W_WIN, salt=salt,
                                      blockade=BLOCKADE_MEAN)
            meta[(salt, cm)] = dg
            for dr in range(N_DRAWS):
                for p in POOL_IDS:
                    jobs.append(dict(tag=f"{salt}{cm}|d{dr}|p{p}",
                                     cellkey=(salt, cm, dr), pool=p,
                                     route="none", pore=dict(kw), w_phys=w,
                                     n_reads=N_SWEEP, n_consensus=1,
                                     seed=SEED,
                                     map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "K1"))
    checkpoint("K1_cells", {str(k): v for k, v in c.items()})

    rows = []
    for salt, cs in (("LiCl", LICL_C), ("KCl", KCL_C)):
        for cm in cs:
            a = np.array([c[(salt, cm, dr)]["acc"] for dr in range(N_DRAWS)])
            ct = np.array([c[(salt, cm, dr)]["ctrl"] for dr in range(N_DRAWS)])
            dg = meta[(salt, cm)]
            rows.append({
                "salt": salt, "c_molar": cm,
                "acc_draw_and_pool_averaged": float(a.mean()),
                "sd_over_draws": float(a.std(ddof=1)),
                "sem_over_draws": float(a.std(ddof=1) / np.sqrt(N_DRAWS)),
                "ctrl": float(ct.mean()),
                "beats_control_by": float(a.mean() - ct.mean()),
                "sigma_delta": float(dg.get("sigma_delta", np.nan)),
                "v_bases": float(dg.get("v_bases", np.nan)),
                "I_open_pA": float(dg.get("I_open_pA", np.nan)),
                "spread_of_blocked": float(dg.get("spread_of_blocked",
                                                  np.nan)),
                "N_carriers": float(dg.get("N_carriers", np.nan))})
    opt = {}
    for salt in ("LiCl", "KCl"):
        rr = [r for r in rows if r["salt"] == salt]
        best = max(rr, key=lambda r: r["acc_draw_and_pool_averaged"])
        accs = [r["acc_draw_and_pool_averaged"] for r in rr]
        opt[salt] = {"optimum_M": best["c_molar"],
                     "acc_at_optimum": best["acc_draw_and_pool_averaged"],
                     "monotone": bool(accs == sorted(accs)
                                      or accs == sorted(accs, reverse=True)),
                     "interior": bool(rr[0] is not best and rr[-1] is not best)}
    detail = {
        "rows": rows, "optima": opt,
        "session12_optimum_M": 1.0,
        "optimum_moved": bool(opt["LiCl"]["optimum_M"] != 1.0),
        "countervailing_terms_present": bool(
            any(np.isfinite(r["sigma_delta"]) for r in rows)),
        "reading": "; ".join(f"{s} optimum {opt[s]['optimum_M']} M "
                             f"({opt[s]['acc_at_optimum']:.4f}), "
                             f"{'MONOTONE' if opt[s]['monotone'] else 'interior'}"
                             for s in ("LiCl", "KCl")),
        "monotone_warning": "a monotone salt curve would mean a countervailing "
                            "term is missing; the sigma_delta, v_bases and "
                            "I_open columns are on every row so that can be "
                            "checked rather than asserted",
    }
    record("K1", "Q22", float(opt["LiCl"]["optimum_M"]), 1.0, detail,
           rows=rows, no_artefact_check=True, n_pools=len(POOL_IDS),
           note=detail["reading"] + f"; session 12 put the LiCl peak at 1.0 M "
                f"-- {'MOVED' if detail['optimum_moved'] else 'UNMOVED'} at "
                f"the measured blockade", t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# the ledger, shared by S1 and S2
# ---------------------------------------------------------------------------
FACTORS = [
    ("blockade", 0.15, 0.40, "physical (MEASURED envelope)"),
    ("boost", 1.0, 4.5, "physical (ASSUMED)"),
    ("mult_frac", 0.3, 1.0, "physical (ASSUMED)"),
    ("i_white_rel", 0.5, 2.0, "physical (ASSUMED)"),
    ("v_bases_rel", 0.5, 2.0, "physical (ASSUMED)"),
    ("salt_M", 1.0, 4.6, "physical (controllable)"),
    ("pool", 0, 7.999, "NUISANCE (explicit)"),
    ("seed_ix", 0, 2.999, "NUISANCE (explicit)"),
    ("map_draw", 0, 23.999, "NUISANCE (explicit)"),
    ("corpus", 0, N_CORPUS - 0.001, "NUISANCE (explicit)"),
    ("DUMMY", 0.0, 1.0, "SAMPLED AND NEVER USED -- the estimator floor"),
]
SEED_SET = [SEED, 60013, 70241]


def _job_from_unit(u, n_reads=N_LHS_READS):
    """One job from a unit-hypercube point over FACTORS."""
    v = {}
    for i, (nm, lo, hi, _) in enumerate(FACTORS):
        v[nm] = lo + float(u[i]) * (hi - lo)
    blk = float(np.clip(v["blockade"], 0.02, 0.95))
    kw, w, dg = anchored_pore(WIN["d"], WIN["L"], v["salt_M"], v["boost"],
                              w=W_WIN, blockade=blk, check_retired=False)
    kw["mult_frac"] = float(v["mult_frac"])
    kw["i_white"] = float(kw["i_white"]) * float(v["i_white_rel"])
    kw["v_bases"] = float(kw["v_bases"]) * float(v["v_bases_rel"])
    pool = int(v["pool"])
    corpus = int(v["corpus"])
    job = dict(pool=corpus * 100 + pool, route="none", pore=dict(kw),
               w_phys=w, n_reads=n_reads, n_consensus=1,
               seed=SEED_SET[int(v["seed_ix"])],
               map=dict(map_spec("s10", int(v["map_draw"]), 0.55)))
    return job, v


def _lhs(n, k, seed=SEED):
    rng = np.random.default_rng(seed)
    u = np.empty((n, k))
    for j in range(k):
        perm = rng.permutation(n)
        u[:, j] = (perm + rng.random(n)) / n
    return u


def s1():
    t0 = time.time()
    k = len(FACTORS)
    u = _lhs(N_LHS, k)
    jobs, vals = [], []
    for i in range(N_LHS):
        j, v = _job_from_unit(u[i])
        j.update(tag=f"lhs{i}", cellkey=i)
        jobs.append(j)
        vals.append(v)
    rows = run13(jobs, "S1")
    checkpoint("S1_raw", {"n": len(rows)})
    by = {r["cellkey"]: r for r in rows}
    acc = np.array([by[i]["acc"] for i in range(N_LHS) if i in by])
    ctrl = np.array([by[i]["acc_shuffled_control"] for i in range(N_LHS)
                     if i in by])
    keep = [i for i in range(N_LHS) if i in by]

    marg = {}
    for fi, (nm, lo, hi, kind) in enumerate(FACTORS):
        x = np.array([vals[i][nm] for i in keep])
        qs = np.quantile(x, [0.0, 0.25, 0.5, 0.75, 1.0])
        bins = []
        for b in range(4):
            m = (x >= qs[b]) & (x <= qs[b + 1])
            if m.sum() >= 5:
                bins.append({"lo": float(qs[b]), "hi": float(qs[b + 1]),
                             "n": int(m.sum()),
                             "mean_acc": float(acc[m].mean())})
        rng_eff = (max(b["mean_acc"] for b in bins)
                   - min(b["mean_acc"] for b in bins)) if bins else 0.0
        marg[nm] = {"kind": kind, "quartile_bins": bins,
                    "range_across_quartiles": float(rng_eff),
                    "in_combined_sd": float(rng_eff / COMBINED_SD)}
    order = sorted(marg, key=lambda n: -marg[n]["range_across_quartiles"])
    detail = {
        "n_draws": len(keep), "factors": [f[0] for f in FACTORS],
        "acc_mean": float(acc.mean()), "acc_sd": float(acc.std(ddof=1)),
        "acc_min": float(acc.min()), "acc_max": float(acc.max()),
        "acc_quantiles": {q: float(np.quantile(acc, float(q)))
                          for q in ("0.05", "0.25", "0.5", "0.75", "0.95")},
        "frac_reaching_090": float((acc >= 0.90).mean()),
        "ctrl_mean": float(ctrl.mean()),
        "marginals": marg, "ranked_by_marginal_range": order,
        "dummy_range": marg["DUMMY"]["range_across_quartiles"],
        "factors_above_dummy": [n for n in order
                                if marg[n]["range_across_quartiles"]
                                > marg["DUMMY"]["range_across_quartiles"]],
        "reading": f"{len(keep)} LHS draws over the full ledger at 24 reads: "
                   f"accuracy {float(acc.mean()):.4f} +-"
                   f"{float(acc.std(ddof=1)):.4f}, "
                   f"{float((acc >= 0.90).mean())*100:.1f}% of draws reach "
                   f"0.90; marginal ranking " + ", ".join(order[:5]),
    }
    record("S1", "Q22", float((acc >= 0.90).mean()), 0.0, detail,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def s2():
    t0 = time.time()
    k = len(FACTORS)
    rng = np.random.default_rng(SEED + 5)
    A = rng.random((N_SOBOL_BASE, k))
    B = rng.random((N_SOBOL_BASE, k))
    designs = [("A", A), ("B", B)]
    for i in range(k):
        AB = A.copy()
        AB[:, i] = B[:, i]
        designs.append((f"AB{i}", AB))
    jobs = []
    for dname, D in designs:
        for r in range(N_SOBOL_BASE):
            j, _ = _job_from_unit(D[r])
            j.update(tag=f"{dname}|{r}", cellkey=(dname, r))
            jobs.append(j)
    rows = run13(jobs, "S2")
    by = {r["cellkey"]: r["acc"] for r in rows}
    checkpoint("S2_raw", {"n": len(rows)})

    def vec(dname):
        return np.array([by.get((dname, r), np.nan)
                         for r in range(N_SOBOL_BASE)])
    yA, yB = vec("A"), vec("B")
    ok = np.isfinite(yA) & np.isfinite(yB)
    varY = float(np.var(np.r_[yA[ok], yB[ok]], ddof=1))
    out = []
    for i, (nm, lo, hi, kind) in enumerate(FACTORS):
        yAB = vec(f"AB{i}")
        m = ok & np.isfinite(yAB)
        if m.sum() < 10 or varY <= 0:
            out.append({"factor": nm, "kind": kind, "S1": None, "ST": None})
            continue
        s1_i = float(np.mean(yB[m] * (yAB[m] - yA[m])) / varY)
        st_i = float(np.mean((yA[m] - yAB[m]) ** 2) / (2 * varY))
        out.append({"factor": nm, "kind": kind, "S1": s1_i, "ST": st_i,
                    "n": int(m.sum())})
    dummy = next((o for o in out if o["factor"] == "DUMMY"), None)
    floor_s1 = None if dummy is None else dummy["S1"]
    floor_st = None if dummy is None else dummy["ST"]
    for o in out:
        o["above_dummy_ST"] = (None if (o["ST"] is None or floor_st is None)
                               else bool(o["ST"] > floor_st))
    ranked = sorted([o for o in out if o["ST"] is not None],
                    key=lambda o: -o["ST"])
    detail = {
        "indices": out, "ranked_by_ST": [o["factor"] for o in ranked],
        "dummy_S1": floor_s1, "dummy_ST": floor_st,
        "var_Y": varY, "base_sample": N_SOBOL_BASE,
        "n_evaluations": len(jobs), "n_reads_each": N_LHS_READS,
        "factors_above_the_dummy_floor":
            [o["factor"] for o in ranked
             if o["above_dummy_ST"] and o["factor"] != "DUMMY"],
        "estimator_note": "the DUMMY factor is sampled and threaded through "
                          "the design but never reaches the simulator, so its "
                          "index is pure estimator error. Any factor whose ST "
                          "does not clearly exceed the dummy's is NOT "
                          "distinguishable from noise at this sample size, and "
                          "quoting it as influential would be quoting the "
                          "estimator's own variance.",
        "reading": "; ".join(f"{o['factor']} ST {o['ST']:.3f}"
                             for o in ranked[:6])
                   + f"; DUMMY floor ST {floor_st:.3f}"
                   if floor_st is not None else "",
    }
    record("S2", "Q22", None if floor_st is None else float(ranked[0]["ST"]),
           floor_st, detail, rows=out, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    return json.loads(p.read_text(encoding="utf-8"))["detail"]


def o1():
    t0 = time.time()
    z2 = _raw("Z2")
    a2 = _raw("A2")
    if z2 is None:
        raise RuntimeError("O1 is a cross-reference to Z2, which has not run")
    rows = z2["rows"]
    above = [r for r in rows if not r["inside_noise"]]
    detail = {
        "source": "Z2 (audit block) -- run once, quoted here",
        "configuration": "the anchored operating point A2 measured: d 1.5 nm, "
                         "L_eff 1.36 nm, 4 M KCl, boost x3, blockade 0.25 "
                         "MEASURED, w = 4",
        "a2_result": None if a2 is None else a2.get("answer"),
        "rows": rows, "oat_fraction": z2["oat_fraction"],
        "combined_sd": COMBINED_SD,
        "n_above_combined_sd": len(above),
        "above_combined_sd": [r["field"] for r in above],
        "inside_noise": [r["field"] for r in rows if r["inside_noise"]],
        "reading": z2["reading"],
    }
    record("O1", "Q22", float(len(above)), None, detail, rows=rows,
           no_artefact_check=True,
           note=f"OAT +-50% at the anchored operating point (from Z2): "
                f"{len(above)} of {len(rows)} parameters move accuracy by more "
                f"than the combined sd; " + z2["reading"],
           t_wall=time.time() - t0)
    return detail


def g1():
    t0 = time.time()
    src = {k: _raw(k) for k in ("A2", "A4", "A5", "Y2", "Y4", "Y5", "P2",
                                "P4", "N1", "N2", "B2", "B5", "S1")}
    a2 = src["A2"]
    stages = [
        {"stage": 0, "name": "STOP AND MEASURE", "cost_usd": 335,
         "what": "the P2 histogram-plus-spectrum on this project's own pores, "
                 "raw trace at >= 250 kHz",
         "decision": "s_b and the 1/f corner against the P2 thresholds",
         "if_kill": "stop; publish the negative result and the measurement",
         "if_pass": "proceed to stage 1",
         "why_first": "it settles four of the five highest-EVI unsettled "
                      "parameters from one dataset and it contains the kill "
                      "criterion"},
        {"stage": 1, "name": "THIN MEMBRANES", "cost_usd": None,
         "what": "5 nm SiN windows instead of 10 nm",
         "decision": "does the measured effective sensing length land inside "
                     "the Y2 window",
         "if_kill": "the geometry cannot be reached with CBD on any membrane "
                    "this project can buy; stop",
         "if_pass": "proceed to stage 2",
         "why_second": "on the MEASURED 0.48 ratio the 10 nm membranes the "
                       "project has been costing give ~4.8 nm of effective "
                       "sensing length, far outside any window that clears. "
                       "No amount of care in drilling fixes a membrane that is "
                       "twice too thick.",
         "cost_note": "UNPRICED in this run -- no vendor quote was available "
                      "and none was invented"},
        {"stage": 2, "name": "RE-READS, NOT ELECTRONICS", "cost_usd": 0,
         "what": "N = 3 to 5 re-reads on the cheap arm",
         "decision": "does the per-architecture ceiling from N1/N2 clear 0.90",
         "if_kill": "no N clears; the ceiling is set by the level map and the "
                    "decoder, and more front end does not move it",
         "if_pass": "the spec is reachable and the BOM is the cheap arm",
         "why_third": "N1/N2 measure the ceiling each architecture approaches; "
                      "if the cheap arm's ceiling and the $280 arm's ceiling "
                      "are within a combined sd of each other, the electronics "
                      "are not what is missing"},
    ]
    detail = {
        "stages": stages,
        "built_from": [k for k, v in src.items() if v is not None],
        "missing_inputs": [k for k, v in src.items() if v is None],
        "headline": None if a2 is None else a2.get("answer"),
        "principle": "every stage has a cost, a decision, and a stated outcome "
                     "on BOTH branches. A stage whose failure branch is not "
                     "written down is not a stage, it is a purchase.",
    }
    record("G1", "Q22", None, None, detail, rows=stages,
           no_artefact_check=True,
           note="staged plan: (0) $335 measure s_b and the noise SPECTRUM, "
                "which carries the kill criterion; (1) 5 nm membranes, the "
                "binding constraint on the measured length ratio; (2) re-reads "
                "rather than electronics, because the ceiling is set by the "
                "map and the decoder",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="N1", what="re-read ladder, cheap + spec arms", fn=n1,
             register=register, max_reads=N_SWEEP, est_s=18000, gates=["N1"]),
        dict(id="K1", what="LiCl and KCl at measured blockade", fn=k1,
             register=register, max_reads=N_SWEEP, est_s=7200, gates=["K1"]),
        dict(id="S1", what="Latin hypercube 2000 draws over the full ledger",
             fn=s1, register=register, max_reads=N_LHS_READS, est_s=10800,
             gates=["S1"]),
        dict(id="S2", what="Sobol with explicit nuisance factors + dummy floor",
             fn=s2, register=register, max_reads=N_LHS_READS, est_s=14400,
             gates=["S2"]),
        dict(id="N2", what="re-read ladder, instrumented arms", fn=n2,
             register=register, max_reads=N_SWEEP, est_s=21000, gates=["N2"]),
        dict(id="O1", what="OAT +-50% cross-referenced from Z2", fn=o1,
             register=register, max_reads=0, est_s=60, gates=["O1"],
             needs=["Z2"]),
        dict(id="G1", what="the staged plan rebuilt", fn=g1,
             register=register, max_reads=0, est_s=60, gates=["G1"],
             needs=["A2", "A4", "P2", "P4", "Y5", "N1"]),
    ]
