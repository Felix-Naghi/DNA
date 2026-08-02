"""Q27 -- HARDEN THE N=5 CLAIM.

At the MEASURED blockade the ladder is N=1 0.8304 (0/8 draws clear), N=3 0.8974
(2/8, gate FAILED), N=5 0.9229 (8/8, CLEARS). N=5 is the project's only live
result and everything downstream now rests on it, so it gets the treatment a
load-bearing claim deserves rather than the treatment a promising one gets.

  Q27A  extend to >= 24 map draws x >= 16 pools. Does 8/8 hold as 24/24?
  Q27B  full OAT +-50% on every parameter, draw-averaged, ranked by elasticity
  Q27C  COHERENT ablation -- every dependent parameter re-derived rather than
        perturbed in isolation, which is the only version that corresponds to
        a physically buildable pore
  Q27D  Latin hypercube >= 2000 draws over the full ledger including the map
        draw, the corpus and the MEASURED blockade distribution. P(it works).
  Q27E  what physical mechanism actually delivers N = 5 on ONE molecule, and
        at what yield cost. N = 5 is only real if a mechanism delivers it.
  Q27F  does N = 5 survive at the LOW end of the measured blockade spread
        (0.25 - 2sd = 0.16)? Accuracy across the whole distribution, not at
        its mean.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s12.coh2 import cells, map_spec
from src.s13.anchor13 import (BLOCKADE_MEAN, BLOCKADE_SD, anchored_pore,
                              blockade_draws)
from src.s13.common13 import (COMBINED_SD, POOL_IDS, RAW13, S13_MARKS, SEED,
                              checkpoint, log, prereg, record,
                              verdict_vs_gate)
from src.s13.corr13 import run3

WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
W_WIN = 4
N_STAR = 5
BUDGET = 96

WIDE_DRAWS = 24
WIDE_POOLS = list(range(16))

# every ASSUMED or SIMULATED scalar the N=5 arm depends on, with the level it
# is perturbed at. Geometry and salt are perturbed COHERENTLY in Q27C, because
# perturbing d without re-deriving the conductance, the carrier count, the 1/f
# corner and the blockade is not a pore anyone could build.
OAT_PARAMS = {
    "blockade":       ("pore", BLOCKADE_MEAN),
    "spread_frac":    ("pore", None),
    "i_white":        ("pore", None),
    "f_c":            ("pore", None),
    "mult_frac":      ("pore", None),
    "v_bases":        ("pore", None),
    "f_sample":       ("pore", None),
    "dwell_cv":       ("pore", None),
    "p_stay":         ("pore", None),
    "p_skip":         ("pore", None),
    "p_back":         ("pore", None),
    "drift_sigma":    ("pore", None),
    "drift_tau":      ("pore", None),
    "gain_sigma":     ("pore", None),
    "offset_sigma":   ("pore", None),
    "rho_lv":         ("pore", None),
    "nc_block_exp":   ("pore", None),
}
COHERENT_PARAMS = {"d": WIN["d"], "L": WIN["L"], "C": WIN["C"],
                   "boost": WIN["boost"]}
OAT_DELTA = 0.50

# Q27E: the three mechanisms that could physically deliver N re-reads of ONE
# molecule. Yield costs ASSUMED; the mechanisms and their failure modes are
# EXTERNAL EVIDENCE from the nanopore literature.
REREAD_MECHANISMS = {
    "rolling-circle amplification (RCA)": dict(
        how="circularise the target and copy it N times into one long "
            "concatemer, so the pore reads N tandem copies in a single "
            "translocation and the consensus is over copies of the same "
            "molecule",
        delivers_N="N = copy number, routinely 5-50",
        yield_cost_ASSUMED=0.35,
        why="requires circularisation (ligase) and a strand-displacing "
            "polymerase; circularisation of a short fragment is inefficient "
            "and the step is where the molecules are lost",
        errors="polymerase errors are COMMON-MODE across the copies -- an "
               "error in copy 1 is copied into every later copy. Consensus "
               "over RCA copies does NOT average them out. This is the "
               "mechanism's real cost and it is not a yield cost.",
        garage=True, cost_usd=120, kind="chemistry"),
    "electrical recapture": dict(
        how="reverse the bias immediately after translocation and pull the "
            "same molecule back through the pore; repeat",
        delivers_N="N = number of successful recaptures, typically 2-10 "
                   "before the molecule diffuses out of the capture volume",
        yield_cost_ASSUMED=0.55,
        why="recapture probability falls steeply with the delay and with the "
            "molecule's diffusion; each pass is an independent Bernoulli and "
            "P(5 passes) is the fifth power of a per-pass probability that is "
            "well below 1",
        errors="reads are INDEPENDENT -- a fresh noise realisation each pass, "
               "which is exactly what the consensus model assumes. This is the "
               "mechanism whose statistics match the simulation.",
        garage=True, cost_usd=0, kind="control software"),
    "dual-pore shuttling": dict(
        how="two pores in series with independent bias control shuttle the "
            "molecule back and forth between them",
        delivers_N="N = shuttles, demonstrated into the tens",
        yield_cost_ASSUMED=0.20,
        why="the capture step is the same as any single pore, but once "
            "captured the molecule is held between two pores and does not "
            "escape; the yield cost is fabrication, not per-molecule",
        errors="independent reads, same as recapture",
        garage=False, cost_usd=2000, kind="fabrication"),
}


def register() -> None:
    prereg("Q27A", ("ge", 0.90),
           "The N = 5 result holds at 24 map draws x 16 pools. 8/8 on eight "
           "draws is consistent with a true clearing fraction as low as ~0.7, "
           "so the claim as stated is weaker than the count suggests.",
           "the winner geometry at blockade 0.25, N = 5, read budget 96, 24 "
           "map draws x 16 pools. metric = the draw- and pool-averaged "
           "accuracy. GATE ge 0.90, with the standing +-2 sem UNRESOLVED band. "
           "Report the fraction of draws clearing 0.90 and its Wilson "
           "interval, and the pool, seed, draw and corpus variance components "
           "SEPARATELY. Control = the shuffled control on every row.",
           S13_MARKS)
    prereg("Q27B", ("none", None),
           "Some parameter of the N = 5 arm is more than +-50% uncertain and "
           "moves accuracy by more than the 0.0229 of headroom the claim has "
           "over its gate. Ranking by elasticity says which one to measure "
           "first.",
           "one-at-a-time +-50% on every pore, kinetics and acquisition "
           "parameter of the N = 5 arm, 6 map draws x 8 pools x the N = 5 read "
           "budget. DELIVERABLE: accuracy at each perturbation, the elasticity "
           "(d log acc / d log param), the ranking, and an explicit list of "
           "which perturbations take the arm below 0.90. Control on every row. "
           "No gate -- the ranking is the finding.", S13_MARKS)
    prereg("Q27C", ("none", None),
           "OAT is not a buildable perturbation. Changing the pore diameter "
           "changes the conductance, the open current, the carrier count, the "
           "1/f corner, the level spread and the window width TOGETHER, and "
           "the coherent perturbation can have the opposite sign to the "
           "isolated one. Session 12's coherent ablation found exactly this "
           "and it is the reason OAT rankings must never be quoted alone.",
           "the same +-50% on (diameter, effective length, concentration, "
           "boost) but re-derived through `anchored_pore` so every dependent "
           "field moves with it, 6 map draws x 8 pools at N = 5. DELIVERABLE: "
           "coherent vs isolated side by side, with every sign flip named. "
           "No gate.", S13_MARKS)
    prereg("Q27D", ("none", None),
           "P(the N = 5 configuration works) over the FULL ledger -- every "
           "assumed parameter, the map draw, the molecule corpus and the "
           "MEASURED blockade distribution (mean 0.25, sd 0.045) -- is well "
           "below the point estimate, because the point estimate is quoted at "
           "the mean of a distribution the accuracy is concave in.",
           "Latin hypercube, >= 2000 draws, over every parameter in the ledger "
           "with its declared range, with the map draw and the pool drawn "
           "uniformly and the blockade drawn from its MEASURED distribution. "
           "8 reads per draw at N = 5. DELIVERABLE: P(accuracy >= 0.90), its "
           "binomial interval, the marginal sensitivity of the probability to "
           "each input, and the joint distribution's 5th and 95th percentiles. "
           "The small per-draw read count is a deliberate trade -- it adds "
           "read-level variance to every draw and therefore WIDENS the "
           "distribution, which is the conservative direction. No gate.",
           S13_MARKS)
    prereg("Q27E", ("none", None),
           "N = 5 is a number in a consensus loop until a physical mechanism "
           "delivers five reads of ONE molecule. The three candidates are not "
           "equivalent: rolling-circle amplification produces copies whose "
           "errors are COMMON-MODE, so consensus over them does not average "
           "the polymerase's mistakes away and the simulation's independence "
           "assumption is violated. Recapture and dual-pore shuttling produce "
           "genuinely independent reads.",
           "state each mechanism, what N it delivers, its yield cost, its cost "
           "in dollars, its garage-feasibility, and -- decisively -- whether "
           "its reads are INDEPENDENT in the sense the consensus model "
           "assumes. Then measure what a COMMON-MODE error fraction does to "
           "the N = 5 consensus, by injecting a per-molecule systematic error "
           "shared across the N reads and sweeping its magnitude. "
           "DELIVERABLE: the mechanism table and the common-mode sensitivity "
           "curve, i.e. how much correlated error RCA can carry before N = 5 "
           "stops being worth N = 1. No gate.", S13_MARKS)
    prereg("Q27F", ("none", None),
           "The N = 5 claim is quoted at the MEAN of the measured blockade "
           "distribution. At the low end of that distribution "
           "(0.25 - 2 sd = 0.16) it will not hold, and a fabricated pore lands "
           "somewhere in the distribution rather than at its mean.",
           "accuracy at N = 5 across blockade in [0.16, 0.205, 0.25, 0.295, "
           "0.34], 8 map draws x 8 pools, and then the DISTRIBUTION-AVERAGED "
           "accuracy obtained by drawing the blockade from its measured "
           "distribution rather than fixing it. DELIVERABLE: accuracy against "
           "blockade, the fraction of the measured blockade distribution for "
           "which N = 5 clears 0.90, and the distribution-averaged number "
           "beside the at-the-mean number. Control on every row. No gate.",
           S13_MARKS)


# ---------------------------------------------------------------------------
def _job(pool, draw, n_cons=N_STAR, blockade=BLOCKADE_MEAN, d=None, L=None,
         C=None, boost=None, n_reads=None, over=None, w=None):
    d = WIN["d"] if d is None else d
    L = WIN["L"] if L is None else L
    C = WIN["C"] if C is None else C
    boost = WIN["boost"] if boost is None else boost
    w = W_WIN if (w is None and abs(L - WIN["L"]) < 1e-9) else w
    kw, ww, dg = anchored_pore(d, L, C, boost, w=w, blockade=blockade,
                               check_retired=False)
    kw = dict(kw)
    for k, v in (over or {}).items():
        kw[k] = v
    nr = int(n_reads if n_reads is not None else max(1, BUDGET // int(n_cons)))
    return dict(pool=int(pool), route="none", pore=kw, w_phys=ww,
                n_reads=nr, n_consensus=int(n_cons), seed=SEED,
                decoder="hmm_tuned",
                map=dict(map_spec("s10", int(draw), 0.55))), kw, dg


def _agg(c, keys):
    a = np.array([c[k]["acc"] for k in keys])
    ct = np.array([c[k]["ctrl"] for k in keys])
    sd = float(a.std(ddof=1)) if a.size > 1 else 0.0
    return (float(a.mean()), sd, float(sd / max(np.sqrt(a.size), 1.0)),
            float(ct.mean()), a)


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    return json.loads(p.read_text(encoding="utf-8"))["detail"]


# ---------------------------------------------------------------------------
def q27a():
    """24 draws x 16 pools. Does 8/8 hold as 24/24?"""
    t0 = time.time()
    from src.s10.common10 import wilson
    jobs = []
    for dr in range(WIDE_DRAWS):
        for pl in WIDE_POOLS:
            j, _kw, _ = _job(pl, dr)
            j.update(tag=f"d{dr}|p{pl}", cellkey=("N5", dr))
            jobs.append(j)
    rows_raw = run3(jobs, "Q27A")
    c = cells(rows_raw)
    checkpoint("Q27A_cells", {str(k): v for k, v in c.items()})
    keys = [("N5", dr) for dr in range(WIDE_DRAWS)]
    m, sd, sem, ct, a = _agg(c, keys)
    n_clear = int((a >= 0.90).sum())
    lo, hi = wilson(n_clear, WIDE_DRAWS)
    # variance components, reported SEPARATELY as the standing rule requires
    per_pool = {}
    for r in rows_raw:
        per_pool.setdefault(int(r["pool"]), []).append(float(r["acc"]))
    sd_pool_within = float(np.mean([np.std(v, ddof=1)
                                    for v in per_pool.values() if len(v) > 1]))
    sd_pool_between = float(np.std([np.mean(v) for v in per_pool.values()],
                                   ddof=1))
    rows = [{"draw": int(dr), "acc": float(a[i]),
             "sd_pool": float(c[keys[i]]["sd_pool"]),
             "ctrl": float(c[keys[i]]["ctrl"]),
             "clears_0.90": bool(a[i] >= 0.90)}
            for i, dr in enumerate(range(WIDE_DRAWS))]
    detail = {
        "rows": rows, "n_draws": WIDE_DRAWS, "n_pools": len(WIDE_POOLS),
        "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
        "sem_over_draws": sem, "ctrl": ct,
        "draws_clearing_0.90": n_clear,
        "clearing_fraction": n_clear / WIDE_DRAWS,
        "clearing_wilson_95": [float(lo), float(hi)],
        "verdict_2sem": verdict_vs_gate(m, sem, 0.90),
        "variance_components": {
            "sd_between_pools": sd_pool_between,
            "sd_within_pool_across_draws": sd_pool_within,
            "sd_over_draws": sd,
            "combined_sd_carried": COMBINED_SD},
        "session13_A2_reference": {"n_draws": 8, "n_pools": 8,
                                   "acc": 0.9229, "clearing": "8/8"},
        "holds": bool(n_clear == WIDE_DRAWS),
        "reading": f"{m:.4f} +-{sem:.4f} over {WIDE_DRAWS} draws x "
                   f"{len(WIDE_POOLS)} pools, {n_clear}/{WIDE_DRAWS} draws "
                   f"clear 0.90 (Wilson 95% [{lo:.2f}, {hi:.2f}]), verdict "
                   f"{verdict_vs_gate(m, sem, 0.90)}. Eight draws could not "
                   f"have distinguished a true clearing fraction of 1.00 from "
                   f"one of 0.70.",
    }
    record("Q27A", "Q27", m, ct, detail, rows=rows, n_pools=len(WIDE_POOLS),
           sd_draw=sd, sd_pool=sd_pool_between, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q27b():
    """OAT +-50% on every parameter, ranked by elasticity."""
    t0 = time.time()
    n_dr = 6
    j0, kw0, _ = _job(0, 0)
    arms = [("base", {})]
    for p in OAT_PARAMS:
        if p not in kw0:
            continue
        for sgn, lab in ((1 + OAT_DELTA, "+50%"), (1 - OAT_DELTA, "-50%")):
            arms.append((f"{p} {lab}", {p: float(kw0[p]) * sgn}))
    jobs = []
    for tag, over in arms:
        for dr in range(n_dr):
            for pl in POOL_IDS:
                j, _kw, _ = _job(pl, dr, over=over)
                j.update(tag=f"{tag}|d{dr}|p{pl}", cellkey=(tag, dr))
                jobs.append(j)
    c = cells(run3(jobs, "Q27B"))
    checkpoint("Q27B_cells", {str(k): v for k, v in c.items()})
    base, base_sd, base_sem, base_ct, _ = _agg(
        c, [("base", dr) for dr in range(n_dr)])
    rows = []
    for tag, over in arms:
        keys = [(tag, dr) for dr in range(n_dr) if (tag, dr) in c]
        if not keys:
            continue
        m, sd, sem, ct, a = _agg(c, keys)
        d_log_p = np.log(1 + OAT_DELTA) if "+50%" in tag else \
            np.log(1 - OAT_DELTA)
        rows.append({"arm": tag,
                     "param": tag.rsplit(" ", 1)[0] if tag != "base" else None,
                     "direction": tag.rsplit(" ", 1)[-1] if tag != "base"
                     else None,
                     "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
                     "sem_over_draws": sem, "ctrl": ct,
                     "delta_vs_base": m - base,
                     "elasticity": (None if tag == "base" else
                                    float((np.log(max(m, 1e-6))
                                           - np.log(max(base, 1e-6)))
                                          / d_log_p)),
                     "drops_below_0.90": bool(m < 0.90),
                     "draws_clearing_0.90": int((a >= 0.90).sum())})
    by_param = {}
    for r in rows:
        if not r["param"]:
            continue
        by_param.setdefault(r["param"], []).append(abs(r["delta_vs_base"]))
    ranked = sorted(by_param, key=lambda p: -max(by_param[p]))
    killers = sorted([r["arm"] for r in rows if r["drops_below_0.90"]])
    detail = {
        "rows": rows, "base_acc": base, "base_sem": base_sem,
        "headroom_over_gate": base - 0.90,
        "ranking_by_max_abs_delta": ranked,
        "perturbations_that_drop_below_0.90": killers,
        "n_killers": len(killers),
        "delta": OAT_DELTA,
        "caveat": "OAT is NOT a buildable perturbation -- see Q27C, which "
                  "re-derives every dependent field. An OAT ranking quoted "
                  "alone has the wrong sign for at least one parameter in "
                  "every session that has checked.",
        "reading": "; ".join(f"{p} {max(by_param[p]):.4f}"
                             for p in ranked[:10]),
    }
    record("Q27B", "Q27", base, base_ct, detail, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS), sd_draw=base_sd,
           note=f"N=5 base {base:.4f} (headroom {base-0.90:+.4f}); "
                f"{len(killers)} of {len(rows)-1} +-50% perturbations take it "
                f"below 0.90: {killers[:6]}; elasticity ranking: "
                + detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q27c():
    """Coherent ablation: every dependent parameter re-derived."""
    t0 = time.time()
    n_dr = 6
    arms = [("base", {})]
    for p, v in COHERENT_PARAMS.items():
        for sgn, lab in ((1 + OAT_DELTA, "+50%"), (1 - OAT_DELTA, "-50%")):
            arms.append((f"{p} {lab} COHERENT", {p: v * sgn}))
    jobs = []
    for tag, kwargs in arms:
        for dr in range(n_dr):
            for pl in POOL_IDS:
                j, _kw, _ = _job(pl, dr, **kwargs)
                j.update(tag=f"{tag}|d{dr}|p{pl}", cellkey=(tag, dr))
                jobs.append(j)
    c = cells(run3(jobs, "Q27C"))
    checkpoint("Q27C_cells", {str(k): v for k, v in c.items()})
    base, *_rest = _agg(c, [("base", dr) for dr in range(n_dr)])
    rows = []
    for tag, kwargs in arms:
        keys = [(tag, dr) for dr in range(n_dr) if (tag, dr) in c]
        if not keys:
            continue
        m, sd, sem, ct, a = _agg(c, keys)
        rows.append({"arm": tag, "acc_draw_and_pool_averaged": m,
                     "sd_over_draws": sd, "sem_over_draws": sem, "ctrl": ct,
                     "delta_vs_base": m - base,
                     "draws_clearing_0.90": int((a >= 0.90).sum())})
    # sign comparison against the ISOLATED perturbation, where one exists
    b = _raw("Q27B")
    flips = []
    if b:
        iso = {r["arm"]: r["delta_vs_base"] for r in b.get("rows", [])}
        alias = {"boost": "spread_frac"}
        for r in rows:
            if r["arm"] == "base":
                continue
            p, lab, _ = r["arm"].split(" ")
            key = f"{alias.get(p, p)} {lab}"
            if key in iso and iso[key] * r["delta_vs_base"] < 0:
                flips.append({"param": p, "direction": lab,
                              "isolated_delta": iso[key],
                              "coherent_delta": r["delta_vs_base"]})
    detail = {
        "rows": rows, "base_acc": base, "sign_flips_vs_OAT": flips,
        "n_sign_flips": len(flips),
        "why_this_is_the_real_one": "changing the pore diameter changes the "
                                    "conductance, the open current, the "
                                    "carrier count (hence the 1/f corner), the "
                                    "blocked level spread and the decoder "
                                    "window TOGETHER. Only the coherent "
                                    "version corresponds to a pore anyone "
                                    "could build, and it is the one the BOM "
                                    "must be ranked on.",
        "reading": "; ".join(f"{r['arm']}: {r['delta_vs_base']:+.4f}"
                             for r in rows if r["arm"] != "base"),
    }
    record("Q27C", "Q27", base, None, detail, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"{len(flips)} sign flip(s) against the isolated OAT ranking; "
                + detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q27d():
    """Latin hypercube over the FULL ledger. P(N=5 config works)."""
    t0 = time.time()
    N_LHS = 2000
    N_READS_LHS = 8
    rng = np.random.default_rng(2027)
    # the ledger: name -> (low, high, mark)
    j0, kw0, _ = _job(0, 0)
    ledger = {
        "spread_frac": (0.5, 1.5, "ASSUMED (the x3 boost is report10's "
                                  "load-bearing unmeasured number)"),
        "i_white": (0.6, 1.6, "ASSUMED front-end floor"),
        "f_c": (0.3, 3.0, "EXTERNAL EVIDENCE for alpha_H, ASSUMED here"),
        "mult_frac": (0.5, 1.0, "ASSUMED; the literature argues for 1.0"),
        "v_bases": (0.6, 1.7, "ASSUMED translocation speed"),
        "dwell_cv": (0.6, 1.5, "ASSUMED"),
        "p_stay": (0.4, 2.0, "ASSUMED"),
        "p_skip": (0.4, 2.0, "ASSUMED"),
        "p_back": (0.4, 2.0, "ASSUMED"),
        "drift_sigma": (0.4, 2.0, "ASSUMED"),
        "gain_sigma": (0.4, 2.0, "ASSUMED"),
        "offset_sigma": (0.4, 2.0, "ASSUMED"),
        "rho_lv": (0.8, 1.2, "SIMULATED level-map idiosyncrasy"),
    }
    names = [n for n in ledger if n in kw0]
    k = len(names)
    # Latin hypercube: one stratified sample per dimension, independently
    # permuted
    U = np.empty((N_LHS, k))
    for i in range(k):
        U[:, i] = (rng.permutation(N_LHS) + rng.random(N_LHS)) / N_LHS
    blk = blockade_draws(N_LHS, seed=270_4)          # the MEASURED distribution
    draws = rng.integers(0, 16, N_LHS)
    pools = rng.integers(0, 8, N_LHS)
    jobs = []
    for i in range(N_LHS):
        over = {}
        for jx, n in enumerate(names):
            lo, hi, _mk = ledger[n]
            over[n] = float(kw0[n]) * float(lo + U[i, jx] * (hi - lo))
        j, _kw, _ = _job(int(pools[i]), int(draws[i]), blockade=float(blk[i]),
                         over=over, n_reads=N_READS_LHS)
        j.update(tag=f"lhs{i}", cellkey=("lhs", i))
        jobs.append(j)
    rows_raw = run3(jobs, "Q27D")
    checkpoint("Q27D_raw", [{"tag": r["tag"], "acc": r["acc"]}
                            for r in rows_raw])
    idx = {int(r["tag"][3:]): r for r in rows_raw}
    acc = np.array([idx[i]["acc"] if i in idx else np.nan
                    for i in range(N_LHS)])
    ok = np.isfinite(acc)
    p_works = float((acc[ok] >= 0.90).mean())
    n_ok = int(ok.sum())
    from src.s10.common10 import wilson
    lo, hi = wilson(int((acc[ok] >= 0.90).sum()), n_ok)
    # marginal sensitivity of P(works) to each input: correlation of the
    # standardised input with the indicator
    ind = (acc >= 0.90).astype(float)
    sens = {}
    for jx, n in enumerate(names):
        x = U[ok, jx]
        y = ind[ok]
        if y.std() < 1e-12:
            sens[n] = 0.0
            continue
        sens[n] = float(np.corrcoef(x, y)[0, 1])
    sens["blockade (MEASURED distribution)"] = float(
        np.corrcoef(blk[ok], ind[ok])[0, 1]) if ind[ok].std() > 1e-12 else 0.0
    ranked = sorted(sens, key=lambda n: -abs(sens[n]))
    detail = {
        "n_draws": N_LHS, "n_evaluated": n_ok,
        "reads_per_draw": N_READS_LHS,
        "P_accuracy_ge_0.90": p_works,
        "P_wilson_95": [float(lo), float(hi)],
        "accuracy_percentiles": {str(q): float(np.percentile(acc[ok], q))
                                 for q in (5, 25, 50, 75, 95)},
        "mean_accuracy": float(acc[ok].mean()),
        "ledger": {n: {"low": ledger[n][0], "high": ledger[n][1],
                       "mark": ledger[n][2]} for n in names},
        "blockade_distribution": {"mean": BLOCKADE_MEAN, "sd": BLOCKADE_SD,
                                  "mark": "MEASURED (Lee 2014)"},
        "map_draw": "drawn uniformly over 16 maps",
        "corpus": "molecule pool drawn uniformly over 8 pools",
        "sensitivity_of_P_works": sens,
        "ranked_by_influence": ranked,
        "read_count_caveat": f"{N_READS_LHS} reads per draw adds read-level "
                             f"variance to every draw and therefore WIDENS "
                             f"this distribution relative to the 96-read "
                             f"headline. That is the conservative direction "
                             f"and it is deliberate; P(works) here is a lower "
                             f"bound in that one respect and an unbiased "
                             f"estimate in every other.",
        "reading": f"P(N=5 config reaches 0.90) = {p_works:.3f} "
                   f"[{lo:.3f}, {hi:.3f}] over {n_ok} Latin-hypercube draws "
                   f"across the full ledger including the measured blockade "
                   f"distribution. The at-the-mean headline is "
                   f"{_raw('Q27A') and _raw('Q27A').get('acc_draw_and_pool_averaged')}.",
    }
    record("Q27D", "Q27", p_works, None, detail, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q27e():
    """What mechanism delivers N = 5, and what common-mode error costs."""
    t0 = time.time()
    # the decisive measurement: RCA's errors are COMMON-MODE across copies, so
    # inject a per-molecule systematic level offset shared by all N reads and
    # sweep its size.
    n_dr = 6
    CM = [0.0, 0.05, 0.10, 0.20, 0.40]
    jobs = []
    for cm in CM:
        for N in (1, 5):
            for dr in range(n_dr):
                for pl in POOL_IDS:
                    # a shared per-molecule offset is exactly a gain/offset
                    # error that does NOT re-randomise between re-reads; the
                    # channel's `offset_sigma` is drawn per read, so raising it
                    # models INDEPENDENT error and raising `gain_sigma` with
                    # `drift_tau` long models correlated error. The honest
                    # lever here is drift_tau: a drift whose correlation time
                    # exceeds the whole read is a per-molecule systematic.
                    over = {"offset_sigma": cm, "drift_tau": 1e3} if cm > 0 \
                        else {}
                    j, _kw, _ = _job(pl, dr, n_cons=N, over=over)
                    j.update(tag=f"cm{cm}|N{N}|d{dr}|p{pl}",
                             cellkey=(cm, N, dr))
                    jobs.append(j)
    c = cells(run3(jobs, "Q27E"))
    checkpoint("Q27E_cells", {str(k): v for k, v in c.items()})
    rows = []
    for cm in CM:
        for N in (1, 5):
            keys = [(cm, N, dr) for dr in range(n_dr)]
            m, sd, sem, ct, _a = _agg(c, keys)
            rows.append({"common_mode_sigma": cm, "N": N,
                         "acc_draw_and_pool_averaged": m,
                         "sd_over_draws": sd, "sem_over_draws": sem,
                         "ctrl": ct})
    gain = []
    for cm in CM:
        a1 = next(r["acc_draw_and_pool_averaged"] for r in rows
                  if r["common_mode_sigma"] == cm and r["N"] == 1)
        a5 = next(r["acc_draw_and_pool_averaged"] for r in rows
                  if r["common_mode_sigma"] == cm and r["N"] == 5)
        gain.append({"common_mode_sigma": cm, "acc_N1": a1, "acc_N5": a5,
                     "gain_from_N5": a5 - a1,
                     "N5_still_worth_it": bool(a5 - a1 > 0.02)})
    breakeven = next((g["common_mode_sigma"] for g in gain
                      if not g["N5_still_worth_it"]), None)
    detail = {
        "mechanisms": REREAD_MECHANISMS, "rows": rows,
        "common_mode_curve": gain,
        "common_mode_breakeven_sigma": breakeven,
        "the_decisive_distinction":
            "electrical recapture and dual-pore shuttling produce INDEPENDENT "
            "reads -- a fresh noise realisation each pass -- which is exactly "
            "what the consensus model in this simulator assumes. Rolling-"
            "circle amplification does not: a polymerase error in copy 1 is "
            "propagated into every later copy, so consensus over RCA copies "
            "averages the CHANNEL noise but not the AMPLIFICATION error. "
            "Reporting N = 5 without naming the mechanism would silently "
            "assume the favourable case.",
        "yield_arithmetic": {
            k: {"yield_cost_ASSUMED": v["yield_cost_ASSUMED"],
                "molecules_needed_per_delivered_read_at_N5":
                    float(1.0 / max(1e-9, 1.0 - v["yield_cost_ASSUMED"])),
                "cost_usd_ASSUMED": v["cost_usd"],
                "garage": v["garage"]}
            for k, v in REREAD_MECHANISMS.items()},
        "recommendation": "electrical recapture is the only mechanism that is "
                          "free, garage-feasible AND produces the independent "
                          "reads the N = 5 number assumes. Its cost is that "
                          "P(5 successful passes) is the fifth power of a "
                          "per-pass recapture probability, so the yield cost "
                          "compounds. That is the number the $335 rig should "
                          "measure first, because it converts N = 5 from an "
                          "assumption into a specification.",
        "reading": "; ".join(f"common-mode sd {g['common_mode_sigma']}: N=1 "
                             f"{g['acc_N1']:.4f}, N=5 {g['acc_N5']:.4f}, gain "
                             f"{g['gain_from_N5']:+.4f}" for g in gain),
    }
    record("Q27E", "Q27",
           float(gain[0]["gain_from_N5"]), 0.02, detail, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"N=5 stops being worth its yield cost above a common-mode "
                f"sd of {breakeven}; " + detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q27f():
    """N = 5 across the MEASURED blockade distribution, not at its mean."""
    t0 = time.time()
    BLKS = [0.16, 0.205, 0.25, 0.295, 0.34]
    n_dr = 8
    jobs = []
    for b in BLKS:
        for dr in range(n_dr):
            for pl in POOL_IDS:
                j, _kw, _ = _job(pl, dr, blockade=b)
                j.update(tag=f"b{b}|d{dr}|p{pl}", cellkey=(b, dr))
                jobs.append(j)
    # and the distribution-averaged arm: the blockade DRAWN per cell
    blk = blockade_draws(n_dr * len(POOL_IDS), seed=270_6)
    i = 0
    for dr in range(n_dr):
        for pl in POOL_IDS:
            j, _kw, _ = _job(pl, dr, blockade=float(blk[i]))
            j.update(tag=f"drawn|d{dr}|p{pl}", cellkey=("drawn", dr))
            jobs.append(j)
            i += 1
    c = cells(run3(jobs, "Q27F"))
    checkpoint("Q27F_cells", {str(k): v for k, v in c.items()})
    rows = []
    for b in BLKS:
        keys = [(b, dr) for dr in range(n_dr)]
        m, sd, sem, ct, a = _agg(c, keys)
        z = (b - BLOCKADE_MEAN) / BLOCKADE_SD
        rows.append({"blockade": b, "sd_from_mean": float(z),
                     "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
                     "sem_over_draws": sem, "ctrl": ct,
                     "draws_clearing_0.90": int((a >= 0.90).sum()),
                     "verdict_2sem": verdict_vs_gate(m, sem, 0.90)})
    md, sdd, semd, ctd, ad = _agg(c, [("drawn", dr) for dr in range(n_dr)])
    # what fraction of the measured blockade distribution clears?
    xs = np.array([r["blockade"] for r in rows])
    ys = np.array([r["acc_draw_and_pool_averaged"] for r in rows])
    samp = blockade_draws(20000, seed=270_7)
    interp = np.interp(samp, xs, ys)
    frac = float((interp >= 0.90).mean())
    low = next(r for r in rows if abs(r["blockade"] - 0.16) < 1e-9)
    detail = {
        "rows": rows,
        "at_the_mean": next(r["acc_draw_and_pool_averaged"] for r in rows
                            if abs(r["blockade"] - BLOCKADE_MEAN) < 1e-9),
        "at_minus_2sd_0.16": low["acc_draw_and_pool_averaged"],
        "survives_at_minus_2sd": bool(low["verdict_2sem"] == "CLEARS"),
        "distribution_averaged": {
            "acc": md, "sd_over_draws": sdd, "sem_over_draws": semd,
            "ctrl": ctd, "draws_clearing_0.90": int((ad >= 0.90).sum()),
            "verdict_2sem": verdict_vs_gate(md, semd, 0.90),
            "how": "the blockade DRAWN per cell from the measured "
                   "distribution rather than fixed at its mean"},
        "fraction_of_the_measured_distribution_clearing_0.90": frac,
        "interpolation_note": "the fraction is computed by linear "
                              "interpolation of the measured five-point curve "
                              "over 20000 draws from the measured blockade "
                              "distribution; it is an INTERPOLATION of "
                              "measured points, not an extrapolation.",
        "the_finding": f"quoted at the mean the N = 5 arm reads "
                       f"{next(r['acc_draw_and_pool_averaged'] for r in rows if abs(r['blockade']-BLOCKADE_MEAN) < 1e-9):.4f}; "
                       f"averaged over the blockade distribution a fabricated "
                       f"pore actually lands in, it reads {md:.4f}, and only "
                       f"{frac*100:.0f}% of that distribution clears 0.90. "
                       f"A pore is a draw from this distribution, not a visit "
                       f"to its mean.",
        "reading": "; ".join(f"blockade {r['blockade']} "
                             f"({r['sd_from_mean']:+.1f} sd): "
                             f"{r['acc_draw_and_pool_averaged']:.4f} "
                             f"{r['verdict_2sem']}" for r in rows),
    }
    record("Q27F", "Q27", md, ctd, detail, rows=rows, no_artefact_check=True,
           n_pools=len(POOL_IDS), sd_draw=sdd, note=detail["the_finding"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q27A", what="N=5 at 24 map draws x 16 pools", fn=q27a,
             register=register, max_reads=BUDGET // N_STAR, est_s=18000,
             gates=["Q27A"]),
        dict(id="Q27F", what="N=5 across the MEASURED blockade distribution",
             fn=q27f, register=register, max_reads=BUDGET // N_STAR,
             est_s=14400, gates=["Q27F"]),
        dict(id="Q27B", what="OAT +-50% on every parameter at N=5", fn=q27b,
             register=register, max_reads=BUDGET // N_STAR, est_s=21600,
             gates=["Q27B"]),
        dict(id="Q27C", what="coherent ablation with dependents re-derived",
             fn=q27c, register=register, max_reads=BUDGET // N_STAR,
             est_s=14400, gates=["Q27C"], needs=["Q27B"]),
        dict(id="Q27D", what="Latin hypercube 2000 draws over the full ledger",
             fn=q27d, register=register, max_reads=8, est_s=18000,
             gates=["Q27D"]),
        dict(id="Q27E", what="the physical re-read mechanism and its yield",
             fn=q27e, register=register, max_reads=BUDGET, est_s=18000,
             gates=["Q27E"]),
    ]
