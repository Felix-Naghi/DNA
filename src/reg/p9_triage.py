"""PART 9 -- triage, cost model, and the cheapest buildable configuration.

9a score the outlets on effect size / robustness / physical cost / novelty /
   decisiveness.
9b attach an explicit cost model to each axis of the joint manifold. The cost
   assumptions are estimates and are stated openly.
9c find the cheapest point on the manifold achieving 90% and 95% base accuracy.
9d if no point is cheap, say so, and report the cheapest point that exists
   plus what dominates its cost.

Also computes the empirical ENTROPY RATE of the 543 genomes, which is what
decides whether a sequence prior (RO3) can buy anything at all.
"""
from __future__ import annotations

import numpy as np

from .common import load_ckpt, load_genomes, log, save_ckpt

# ---- cost model (USD). These are estimates, stated openly. ----
COST = {
    "pore_and_cell": 150.0,        # solid-state pore + flow cell + electrodes
    "adc_30k": 25.0,               # ADS1256-class, 30 kSPS  (you own this)
    "adc_100k": 60.0,
    "adc_250k": 120.0,
    "adc_1M": 400.0,
    "frontend_snr3": 60.0,         # basic TIA
    "frontend_snr5": 120.0,
    "frontend_snr10": 300.0,       # low-noise TIA, shielding, careful layout
    "frontend_snr20": 900.0,       # approaching commercial patch-clamp grade
    "brake_passive": 20.0,         # LiCl + glycerol + low voltage (consumables)
    "brake_active": 90.0,          # MCU + DAC closed loop (RO5)
    "enzyme_per_run": 60.0,        # helicase/polymerase + cold chain, per run
    "reread_circular": 40.0,       # rolling-circle template prep, per library
}
SNR_COST = {2.0: 40.0, 3.0: 60.0, 5.0: 120.0, 10.0: 300.0, 20.0: 900.0}
ADC_COST = {30e3: 25.0, 100e3: 60.0, 250e3: 120.0, 1e6: 400.0}


def brake_cost(slowdown):
    """Passive braking to ~100x is cheap chemistry; beyond that you need either
    active control (RO5) or an enzyme, both of which cost real money."""
    if slowdown <= 100:
        return COST["brake_passive"]
    if slowdown <= 1000:
        return COST["brake_passive"] + COST["brake_active"]
    return COST["brake_passive"] + COST["brake_active"] + COST["enzyme_per_run"]


def config_cost(slowdown, snr, f_sample, n_reads):
    c = COST["pore_and_cell"]
    c += ADC_COST.get(f_sample, 400.0)
    c += SNR_COST.get(snr, 900.0)
    c += brake_cost(slowdown)
    if n_reads > 1:
        c += COST["reread_circular"]
    return c


def entropy_rate(seqs, orders=(0, 1, 2, 3, 4, 5, 6)):
    """Empirical conditional entropy H(next | previous k) in bits/base.

    This is the ceiling on what ANY sequence prior can contribute: a prior can
    only supply (2 - H) bits per base, so if H is close to 2 the channel still
    has to carry essentially everything.
    """
    out = {}
    for k in orders:
        n_ctx = 4 ** k
        counts = np.zeros((n_ctx, 4), dtype=np.float64)
        for s in seqs:
            c = np.asarray(s, dtype=np.int64)
            if c.shape[0] <= k + 1:
                continue
            if k == 0:
                np.add.at(counts, (np.zeros(c.shape[0], dtype=np.int64), c), 1)
                continue
            ctx = np.zeros(c.shape[0] - k, dtype=np.int64)
            for j in range(k):
                ctx = ctx * 4 + c[j:c.shape[0] - k + j]
            np.add.at(counts, (ctx, c[k:]), 1)
        tot = counts.sum(axis=1, keepdims=True)
        p = np.divide(counts, np.maximum(tot, 1))
        with np.errstate(divide="ignore", invalid="ignore"):
            h = -np.where(p > 0, p * np.log2(p), 0.0).sum(axis=1)
        wt = tot[:, 0] / max(tot.sum(), 1)
        out[k] = float((h * wt).sum())
    return out


def triage(outlets):
    """Score each outlet. Scores are 0-3 and are assigned from the measured
    results plus the physical cost of the mechanism; the rationale is printed
    so the reader can disagree with a specific number."""
    spec = {
      "RO1": dict(cost=0, novelty=2, decisive=3),
      "RO2": dict(cost=3, novelty=3, decisive=3),
      "RO3": dict(cost=3, novelty=2, decisive=2),
      "RO4": dict(cost=3, novelty=2, decisive=1),
      "RO5": dict(cost=2, novelty=2, decisive=2),
      "RO6": dict(cost=2, novelty=1, decisive=2),
      "RO7": dict(cost=1, novelty=2, decisive=1),
      "RO8": dict(cost=1, novelty=2, decisive=2),
      "RO9": dict(cost=3, novelty=1, decisive=1),
      "RO10": dict(cost=3, novelty=1, decisive=2),
    }
    rows = []
    for k, o in outlets.items():
        s = spec.get(k, dict(cost=1, novelty=1, decisive=1))
        gv = o.get("gate_value")
        passed = bool(o.get("passed"))
        # effect size 0-3 from the measured margin against the gate
        eff = 3 if passed else 1
        if k == "RO2":
            eff = 3 if o.get("max_abs_diff_vs_cv_matched", 1) < 0.05 else 1
        if k == "RO3":
            eff = 1 if abs(o.get("mean_gain", 0)) < 0.02 else 2
        if k == "RO9":
            eff = 2 if o.get("gate_value", 0) > 0.03 else 1
        rob = 2 if passed else 1
        if k == "RO3":
            rob = 1
        if k == "RO5":
            rob = 1      # analytic duty-cycle bound, not a physics simulation
        total = eff + rob + s["cost"] + s["novelty"] + s["decisive"]
        rows.append({"outlet": k, "name": o["prereg"]["name"], "passed": passed,
                     "gate_value": gv, "effect": eff, "robust": rob,
                     "cheapness": s["cost"], "novelty": s["novelty"],
                     "decisive": s["decisive"], "total": total})
    rows.sort(key=lambda r: -r["total"])
    return rows


def cheapest_point(p3_rows, p6, targets=(0.90, 0.95)):
    """Cheapest configuration on the measured manifold reaching each target."""
    out = {}
    cands = []
    for r in p3_rows:
        if r.get("tag") != "main":
            continue
        cands.append({"v_bases": r["v_bases"], "snr": r["snr"],
                      "f_sample": r["f_sample"], "acc": r["acc"], "N": 1,
                      "slowdown": 1e6 / r["v_bases"]})
    # add the re-read points measured in Part 6
    if p6:
        for k, a in p6.get("table", {}).items():
            label, snrs, ns = k.split("|")
            v = {"100x brake (v=1e4)": 1e4, "1,000x brake (v=1e3)": 1e3,
                 "10,000x brake (v=1e2)": 1e2}.get(label)
            if v is None:
                continue
            cands.append({"v_bases": v, "snr": float(snrs[3:]),
                          "f_sample": 30e3, "acc": a, "N": int(ns[1:]),
                          "slowdown": 1e6 / v})
    for t in targets:
        ok = [c for c in cands if c["acc"] >= t]
        for c in ok:
            c["cost"] = config_cost(c["slowdown"], c["snr"], c["f_sample"], c["N"])
        out[f"{t}"] = min(ok, key=lambda c: c["cost"]) if ok else None
    # and the best achievable anywhere
    best = max(cands, key=lambda c: c["acc"])
    best["cost"] = config_cost(best["slowdown"], best["snr"], best["f_sample"],
                               best["N"])
    out["best_achievable"] = best
    return out


def run():
    log("=" * 78)
    log("PART 9 -- triage, cost model, cheapest buildable configuration")
    log("=" * 78)
    outlets = load_ckpt("p8_outlets") or {}
    p3 = load_ckpt("p3_fast") or {}
    p6 = load_ckpt("p6_rereads") or {}
    _, seqs = load_genomes()

    log("\n[9-extra] empirical entropy rate of the 543 genomes (bits/base)")
    log("  this bounds what ANY sequence prior (RO3) can contribute")
    H = entropy_rate(seqs)
    for k, h in H.items():
        log(f"    order {k}: H = {h:.4f} bits/base   -> a prior can supply at "
            f"most {2.0-h:.4f} bits/base")

    log("\n[9a] triage")
    rows = triage(outlets) if outlets else []
    if rows:
        log(f"  {'outlet':6s} {'name':34s} {'pass':>5s} {'eff':>4s} {'rob':>4s} "
            f"{'cheap':>6s} {'novel':>6s} {'decis':>6s} {'TOTAL':>6s}")
        for r in rows:
            log(f"  {r['outlet']:6s} {r['name'][:34]:34s} "
                f"{'Y' if r['passed'] else 'n':>5s} {r['effect']:4d} "
                f"{r['robust']:4d} {r['cheapness']:6d} {r['novelty']:6d} "
                f"{r['decisive']:6d} {r['total']:6d}")

    log("\n[9b/9c] cheapest configuration reaching each target")
    cheap = cheapest_point(p3.get("rows", []), p6)
    for t in ("0.9", "0.95"):
        c = cheap.get(t)
        if c:
            log(f"  target {float(t):.0%}: v={c['v_bases']:g} b/s "
                f"({c['slowdown']:.0f}x), SNR {c['snr']:g}, "
                f"{c['f_sample']/1e3:g} kSPS, N={c['N']} -> ${c['cost']:.0f}")
        else:
            log(f"  target {float(t):.0%}: NO POINT ON THE MEASURED MANIFOLD "
                f"REACHES IT")
    b = cheap["best_achievable"]
    log(f"  best achievable anywhere measured: acc={b['acc']:.3f} at "
        f"v={b['v_bases']:g} ({b['slowdown']:.0f}x), SNR {b['snr']:g}, "
        f"{b['f_sample']/1e3:g} kSPS, N={b['N']}  -> ${b['cost']:.0f}")

    out = {"entropy_rate": H, "triage": rows, "cheapest": cheap, "cost_model": COST,
           "snr_cost": SNR_COST, "adc_cost": ADC_COST}
    save_ckpt("p9_triage", out)
    return out


if __name__ == "__main__":
    run()
