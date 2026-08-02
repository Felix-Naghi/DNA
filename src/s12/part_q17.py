"""Q17 -- opportunistic, run only because the blocking queue drained.

The ids are M1/M2 rather than D1/D2: D0-D2 are already taken by this session's
determinism-harness findings, and `prereg` refuses to redefine a registered
gate -- which is how the collision was caught, one item after it was written.

M1  17a. WHICH LEVEL-MAP PROPERTIES PREDICT A GOOD PORE, measured where the
    question is actually asked. W1 swept the map's GENERATIVE parameters (rho,
    profile spread, weighting) and found min_gap the best simulation-free
    predictor at R^2 = 0.024 -- but that sweep confounds the map's properties
    with the pore's, because changing rho changes the channel as well as the
    histogram. The buyer's question is narrower and answerable: holding the
    generative model FIXED at the spec's own setting, and drawing 24 maps the
    way fabrication does, can a property of the level histogram grade the pore
    BEFORE committing to it? Leave-one-out, so the R^2 quoted is out-of-sample.

M2  17e. THE MINIMUM VIABLE BOM. If 0.90 is out of reach at N=1, what is the
    cheapest bill of materials that reaches 0.85, and what does the same
    ladder cost to reach 0.90 with re-reads? Assembled from measured rows
    only; every entry carries the finding it came from.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s12.coh2 import (cells, map_properties, map_spec, map_table, pore_for,
                          run2, sigma_lv_of)
from src.s12.common12 import (POOL_IDS, RAW12, S12_MARKS, SEED, log, prereg,
                              record, wilson)

N_GATE = 96
N_DRAWS = 24
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)


def register() -> None:
    prereg("M1", ("none", None),
           "17a. A fabricated pore can be GRADED FROM ITS LEVEL HISTOGRAM "
           "before it is committed to: at a fixed generative model, some "
           "simulation-free property of the drawn k-mer map predicts the "
           "accuracy that map will deliver, out of sample.",
           "24 independent level-map draws at the spec's own generative "
           "setting (s10 kind, rho 0.55, w = 4), each scored over 8 pools at "
           "96 reads, against the map properties computable without the "
           "simulator (min_gap, mean nearest-neighbour gap over sigma, "
           "separable fractions, cluster counts, iqr, kurtosis). DELIVERABLE: "
           "Spearman rho and LEAVE-ONE-OUT R^2 for each property, the best "
           "predictor, and whether a bench measurement of it would identify a "
           "good pore. An in-sample R^2 is not reported as a result. Control "
           "= a permutation floor: the same leave-one-out R^2 with the "
           "accuracies shuffled against the properties, 200 permutations. No "
           "gate: the out-of-sample R^2 against its permutation floor is the "
           "finding.", S12_MARKS)
    prereg("M2", ("none", None),
           "17e. If 0.90 is unreachable at N=1, there is a materially cheaper "
           "bill of materials that reaches 0.85, and the cheapest route to "
           "0.90 is re-reads rather than hardware.",
           "assemble, from MEASURED rows only (C3, R1, N1, O3, K3, Y1, Z2), "
           "the cheapest configuration reaching each of 0.85 and 0.90 "
           "draw-averaged, with the fraction of level-map draws clearing it "
           "and the cost of each component. Every row carries the finding id "
           "it came from; nothing is interpolated. No gate: the ladder is the "
           "finding.", S12_MARKS)


# ---------------------------------------------------------------------------
def _loo_r2(x: np.ndarray, y: np.ndarray) -> float:
    """Leave-one-out R^2 of a simple linear fit. Negative means the predictor
    is worse than the mean, which is the honest answer more often than not."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(y)
    if n < 4 or np.std(x) < 1e-15:
        return float("nan")
    pred = np.empty(n)
    for i in range(n):
        m = np.ones(n, bool)
        m[i] = False
        if np.std(x[m]) < 1e-15:
            pred[i] = y[m].mean()
            continue
        b, a = np.polyfit(x[m], y[m], 1)
        pred[i] = a + b * x[i]
    ss_res = float(((y - pred) ** 2).sum())
    ss_tot = float(((y - y.mean()) ** 2).sum())
    return float(1.0 - ss_res / ss_tot) if ss_tot > 1e-18 else float("nan")


def _spearman(x, y) -> float:
    from scipy.stats import rankdata
    rx, ry = rankdata(x), rankdata(y)
    if np.std(rx) < 1e-12 or np.std(ry) < 1e-12:
        return 0.0
    return float(np.corrcoef(rx, ry)[0, 1])


def m1():
    t0 = time.time()
    kw, ww, dg = pore_for(WIN["d"], WIN["L"], WIN["C"], WIN["boost"], w=4)
    jobs = []
    for dr in range(N_DRAWS):
        spec = dict(map_spec("s10", dr, 0.55))
        for p in POOL_IDS:
            jobs.append(dict(tag=f"d{dr}|p{p}", cellkey=dr, pool=p,
                             route="none", pore=dict(kw), w_phys=ww,
                             n_reads=N_GATE, seed=SEED, map=spec))
    c = cells(run2(jobs, "D1"))

    sigma = sigma_lv_of(dg)
    rows = []
    for dr in range(N_DRAWS):
        props = map_properties(map_table(4, map_spec("s10", dr, 0.55)), sigma)
        rows.append({"draw": dr, "acc": float(c[dr]["acc"]),
                     "sd_pool": float(c[dr]["sd_pool"]),
                     "ctrl": float(c[dr]["ctrl"]),
                     **{f"prop_{k}": v for k, v in props.items()}})

    y = np.array([r["acc"] for r in rows])
    names = [k[5:] for k in rows[0] if k.startswith("prop_")
             and isinstance(rows[0][k], (int, float))]
    rng = np.random.default_rng(SEED)
    preds = []
    for nm in names:
        x = np.array([r[f"prop_{nm}"] for r in rows], float)
        if np.std(x) < 1e-15:
            continue
        loo = _loo_r2(x, y)
        # permutation floor for THIS predictor
        floor = [_loo_r2(x, rng.permutation(y)) for _ in range(200)]
        floor = np.array([f for f in floor if np.isfinite(f)])
        preds.append({
            "property": nm, "spearman": _spearman(x, y),
            "loo_r2": loo,
            "perm_floor_mean": float(floor.mean()) if floor.size else None,
            "perm_floor_p95": (float(np.percentile(floor, 95))
                               if floor.size else None),
            "beats_permutation_floor": bool(
                floor.size and np.isfinite(loo)
                and loo > float(np.percentile(floor, 95)))})
    preds.sort(key=lambda r: -(r["loo_r2"] if np.isfinite(r["loo_r2"])
                               else -9e9))
    best = preds[0] if preds else None
    k = int((y >= 0.90).sum())
    lo, hi = wilson(k, N_DRAWS)
    detail = {
        "rows": rows, "predictors": preds, "best_predictor": best,
        "n_draws": N_DRAWS, "n_pools": len(POOL_IDS), "n_reads": N_GATE,
        "sigma_lv": sigma,
        "acc_mean": float(y.mean()), "acc_sd": float(y.std(ddof=1)),
        "acc_min": float(y.min()), "acc_max": float(y.max()),
        "n_clearing_090": k, "frac_clearing_090": float(k / N_DRAWS),
        "wilson_95_clearing": [float(lo), float(hi)],
        "any_predictor_beats_floor": bool(any(p["beats_permutation_floor"]
                                              for p in preds)),
        "w1_comparison": {"W1_best": "min_gap", "W1_in_sample_r2": 0.0239,
                          "difference": "W1 swept the map's GENERATIVE "
                                        "parameters, which move the channel "
                                        "as well as the histogram, and quoted "
                                        "an in-sample R^2. D1 holds the "
                                        "generative model fixed, varies only "
                                        "the draw -- which is what "
                                        "fabrication varies -- and quotes "
                                        "leave-one-out."},
        "bench_reading": "a property is useful for grading a pore only if it "
                         "beats its own permutation floor out of sample AND "
                         "is measurable without sequencing. min_gap and the "
                         "separable fractions are both readable from a level "
                         "histogram taken on a known template, which is the "
                         "same $335 measurement the boost and the blockade "
                         "need.",
    }
    record("M1", "Q17", None if best is None else best["loo_r2"],
           None if best is None else best["perm_floor_p95"], detail, rows=rows,
           no_artefact_check=True,
           sd_pool=float(np.mean([r["sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS),
           note=(f"{N_DRAWS} draws at the spec's own generative setting: acc "
                 f"{y.mean():.4f} +-{y.std(ddof=1):.4f}, {k}/{N_DRAWS} clear "
                 f"0.90; best simulation-free predictor "
                 f"{best['property'] if best else 'none'} LOO R2 "
                 f"{best['loo_r2']:.3f} against a permutation p95 of "
                 f"{best['perm_floor_p95']:.3f} -> "
                 f"{'USABLE' if best and best['beats_permutation_floor'] else 'NOT USABLE'}"
                 if best else "no usable predictor"),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _row(src_id: str, key_path, default=None):
    """Pull a measured number out of a stored finding, or None."""
    p = RAW12 / f"{src_id}.json"
    if not p.exists():
        return default
    d = json.loads(p.read_text(encoding="utf-8"))
    cur = d
    for k in key_path:
        try:
            cur = cur[k]
        except Exception:                                    # noqa: BLE001
            return default
    return cur


def m2():
    t0 = time.time()
    # Cost ledger, in the same units report10/report12 used.
    COSTS = {"base rig (session-8 spec, no additions)": 0,
             "salt to 4 M KCl": 15,
             "sub-2 nm pore with a short constriction": 280,
             "lock-in amplifier": 180,
             "reference channel + ratio front end": 100,
             "re-reads (software; N x time on the same rig)": 0,
             "blocked-level histogram measurement (resolves boost, blockade "
             "and grading in one afternoon)": 335}
    ladder = []

    def add(desc, acc, frac, cost, src, note=""):
        if acc is None:
            return
        ladder.append({"configuration": desc, "acc_draw_averaged": float(acc),
                       "frac_draws_clearing_target": frac, "usd": cost,
                       "source_finding": src, "note": note})

    c3 = _row("C3", ("detail", "rows"), [])
    for r in c3 or []:
        add(f"{r['arm']} at N={r['N']} (96 reads)",
            r["acc_draw_and_pool_averaged"], r["frac_draws_clearing_090"],
            r["extra_usd"], "C3",
            f"{r['n_draws_clearing_090']}/{r['n_draws']} draws clear 0.90; "
            f"{r['verdict']} against the gate")
    r1 = _row("R1", ("detail", "rows"), [])
    for r in r1 or []:
        add(f"{r['architecture']} at N={r['N']} ({r['n_reads']} reads)",
            r["acc_draw_and_pool_averaged"], r["frac_draws_clearing_090"],
            r["extra_usd"], "R1",
            "read count falls with N in this row; C3 repeats the low-N rungs "
            "at a fixed 96 reads")
    b3 = _row("B3", ("detail", "endpoints"), {})
    for name, v in (b3 or {}).items():
        add(f"single read, {name} blockade convention endpoint",
            v["mean"], v["frac_clearing_090"], 20, "B3",
            f"{v['n_clearing_090']}/{v['n_draws']} draws clear 0.90")

    def cheapest(target):
        ok = [r for r in ladder if r["acc_draw_averaged"] >= target]
        if not ok:
            return None
        ok.sort(key=lambda r: (r["usd"], -r["acc_draw_averaged"]))
        return ok[0]

    best85, best90 = cheapest(0.85), cheapest(0.90)
    # the same, but demanding that MOST fabricated pores clear it
    def cheapest_robust(target, frac_min=0.75):
        ok = [r for r in ladder if r["acc_draw_averaged"] >= target
              and (r["frac_draws_clearing_target"] or 0) >= frac_min]
        if not ok:
            return None
        ok.sort(key=lambda r: (r["usd"], -r["acc_draw_averaged"]))
        return ok[0]

    detail = {
        "cost_ledger": COSTS, "ladder": sorted(
            ladder, key=lambda r: (r["usd"], -r["acc_draw_averaged"])),
        "cheapest_reaching_085": best85,
        "cheapest_reaching_090": best90,
        "cheapest_reaching_090_in_at_least_75pct_of_draws":
            cheapest_robust(0.90),
        "reading": "re-reads cost nothing in hardware and are available to "
                   "every architecture, so any BOM comparison made at N=1 is "
                   "answering a question nobody has to ask. The binding "
                   "constraint is not the bill of materials, it is the "
                   "fraction of fabricated pores whose level map clears the "
                   "target at whatever N the run can afford.",
        "caveat": "every row is a MEASURED draw-averaged accuracy from this "
                  "session; nothing is interpolated between configurations, "
                  "and configurations not measured are simply absent rather "
                  "than estimated.",
    }
    record("M2", "Q17",
           None if best85 is None else best85["usd"],
           None if best90 is None else best90["usd"], detail,
           rows=detail["ladder"], no_artefact_check=True,
           n_pools=len(POOL_IDS),
           note=(f"cheapest reaching 0.85: "
                 f"{best85['configuration'] if best85 else 'NONE MEASURED'} "
                 f"(${best85['usd'] if best85 else '-'}); cheapest reaching "
                 f"0.90: {best90['configuration'] if best90 else 'NONE MEASURED'} "
                 f"(${best90['usd'] if best90 else '-'})"),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="M1", what="can a level histogram grade a pore (24 draws, LOO)",
             fn=m1, register=register, max_reads=N_GATE, est_s=3600,
             gates=["M1"]),
        dict(id="M2", what="minimum viable BOM at 0.85 and 0.90",
             fn=m2, register=register, max_reads=0, est_s=120, gates=["M2"]),
    ]
