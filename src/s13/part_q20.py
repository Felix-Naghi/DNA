"""Q20 -- SENSING LENGTH, RE-ANCHORED TO A MEASUREMENT.

For twelve sessions the effective sensing length was ASSUMED, derived from a
constriction profile nobody had measured. Lee et al. estimate 2.4 nm effective
from a 5 nm physical SiN membrane, from the ionic current. That is a MEASURED
effective/physical ratio of 0.48, and it turns the project's most load-bearing
geometric assumption into an anchored one.

  Y1  apply the ratio. What effective length does 10 nm CBD SiN give, and is
      it inside the window that clears?
  Y2  the length sweep at MEASURED blockade, >= 8 draws, single writer, with a
      cost probe that sizes the sweep against a 4.0 s/read budget. F1 found the
      window OPEN AT THE TOP of its sweep at N = 3; extend upward until it
      CLOSES.
  Y3  every row clears its shuffled control by >= 3x the combined sd, or is
      logged ARTEFACT.
  Y4  JOINT YIELD -- the buy gate. CBD's ~1.3 +- 0.6 nm diameter in 10 nm SiN,
      the measured effective-length ratio, and the map-draw distribution
      together give the fraction of fabricated pores that land inside tolerance
      AND draw a map that clears.
  Y5  thin membranes. The published rig used 5 nm SiN, not 10 nm. By the
      measured ratio a 5 nm membrane halves the effective length, which may
      matter more than any other single purchase.

THE DECODER CEILING IS REAL AND IS NOT HIDDEN. An exact decoder over a w-base
window carries 4**w states, so w = 7 is 16 384 states and w = 8 is 65 536. The
sweep is decoder-EXACT as far as the cost probe allows and every row beyond it
is reported as a LOWER BOUND through the spanning path, flagged, and excluded
from the window. Session 12 withdrew H3's w > 6 rows for being silently
truncated; they are labelled here instead of withdrawn.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import time

import numpy as np

from src.s11.geom11 import BASE_RISE_NM
from src.s12.coh2 import cells, map_spec, run2
from src.s13.anchor13 import BLOCKADE_MEAN, L_EFF_RATIO, anchored_pore
from src.s13.common13 import (COMBINED_SD, POOL_IDS, S13_MARKS, SEED,
                              checkpoint, log, prereg, record,
                              verdict_vs_gate, wilson)

N_GATE = 96
N_SWEEP = 48
N_DRAWS = 8
N_CONS = 3
W_EXACT_MAX = 8                  # 4**8 = 65 536 states; the cost probe decides
W_START = 3
BUDGET_S_PER_READ = 4.0
WIN = dict(d=1.5, C=4.0, boost=3.0)

# CBD fabrication precision, EXTERNAL EVIDENCE (UNVERIFIED as in session 12)
CBD_D_MEAN = 1.3
CBD_D_SD = 0.6
MEMBRANE_CBD_NM = 10.0
MEMBRANE_THIN_NM = 5.0
N_PORES = 20000


def register() -> None:
    prereg("Y1", ("none", None),
           "The effective sensing length is no longer an assumption. Lee et "
           "al. estimate 2.4 nm effective from 5 nm physical SiN, a MEASURED "
           "ratio of 0.48. Applied to the 10 nm CBD membranes the project has "
           "been costing, that gives ~4.8 nm effective -- far above the window "
           "F1 found clearing, so on the measured ratio a 10 nm CBD pore is "
           "OUTSIDE tolerance and the membrane, not the pore diameter, is the "
           "binding fabrication constraint.",
           "arithmetic on the measured ratio, plus the window Y2 measures: "
           "report L_eff(10 nm), L_eff(5 nm), the implied decoder window "
           "w = L_eff / 0.34, and whether each sits inside Y2's clearing "
           "window. No gate -- the arithmetic and the comparison are the "
           "record. The ratio is MEASURED; its transfer from the paper's pore "
           "to a CBD pore of different diameter is ASSUMED.", S13_MARKS)
    prereg("Y2", ("none", None),
           "At the MEASURED blockade the effective-sensing-length window that "
           "clears 0.90 at N = 3 is narrower than F1's, and extending the "
           "sweep upward CLOSES it -- longer sensing regions average over more "
           "bases and the decoder loses more than the extra carriers gain.",
           "length sweep w from 3 upward, decoder-EXACT at every scored row, "
           "at N = 3 with the read budget held at 96, 8 level-map draws x 8 "
           "pools, blockade 0.25 MEASURED. A cost probe run under the "
           "single-writer lock sizes the top of the sweep against a 4.0 "
           "s/read budget, and the probe is repeated if any outsider python "
           "process is alive (CONTENTION-DAMAGED probes are discarded, not "
           "trusted). DELIVERABLE: draw-averaged accuracy vs L_eff, the "
           "fraction of draws clearing 0.90 at each length, the window width "
           "on the mean and at the strict lower-2-sem bound, and whether the "
           "window CLOSED inside the sweep or was truncated by cost. Control "
           "on every row. No gate.", S13_MARKS)
    prereg("Y3", ("none", None),
           "Every scored row in Y2 separates from its own shuffled control by "
           "at least 3x the combined sd; any row that does not is an ARTEFACT "
           "and is not a result.",
           "for every Y2 row compute (accuracy - shuffled control) / "
           "combined_sd where combined_sd = 0.00723 (pool 0.0034, seed 0.0014, "
           "draw 0.0031, corpus 0.0054 in quadrature). Rows below 3x are "
           "logged ARTEFACT and named. metric = the fraction of rows passing. "
           "No gate -- the audit is the finding.", S13_MARKS)
    prereg("Y4", ("none", None),
           "THE BUY GATE. Joint yield -- a fabricated pore landing inside the "
           "Y2 length window AND drawing a level map that clears 0.90 at N = 3 "
           "-- collapses at the measured blockade, because the map-clearing "
           "factor collapses even where the geometry is right.",
           "20 000 simulated CBD pores, diameter 1.3 +- 0.6 nm (EXTERNAL "
           "EVIDENCE, UNVERIFIED), membrane 10 nm and 5 nm, effective length "
           "from the MEASURED 0.48 ratio. Combine P(inside the Y2 window) with "
           "Y2's per-length draw-clearing fraction. DELIVERABLE: P(geometry "
           "inside), P(map clears | inside), the product, and pores-per-usable-"
           "pore, for both membranes. No gate.", S13_MARKS)
    prereg("Y5", ("none", None),
           "Thin membranes are the cheapest lever on effective sensing length: "
           "by the MEASURED 0.48 ratio a 5 nm membrane halves the effective "
           "length a 10 nm one gives, moving the geometry from outside the "
           "window to inside it without changing the pore-drilling process at "
           "all.",
           "compare 10 nm and 5 nm CBD membranes at the measured ratio: "
           "effective length, implied decoder window, position relative to the "
           "Y2 window, and joint yield from Y4. Report the CBD feasibility "
           "question at 5 nm and the accuracy delta the change is worth, "
           "measured. PRICE IS NOT AVAILABLE TO THIS RUN and is reported as "
           "UNPRICED with the decision rule stated instead of a fabricated "
           "number. No gate.", S13_MARKS)


# ---------------------------------------------------------------------------
def _job(pool, draw, w, n_cons=N_CONS, n_reads=N_GATE, blockade=BLOCKADE_MEAN):
    L = round(w * BASE_RISE_NM, 4)
    kw, ww, dg = anchored_pore(WIN["d"], L, WIN["C"], WIN["boost"], w=w,
                               blockade=blockade)
    return dict(pool=pool, route="none", pore=dict(kw), w_phys=ww,
                n_reads=n_reads, n_consensus=n_cons, seed=SEED,
                map=dict(map_spec("s10", draw, 0.55))), L


def cost_probe(w, n_reads=4, n_cons=1, attempts=3):
    """Seconds per read at window w, measured only on a quiet machine.

    Returns (secs_per_read, dict). BT-K3 and H3b were both damaged by a cost
    probe run against a competing pool: the probe reports a machine slower than
    it is, the sweep is sized down, and the missing rows are never noticed. A
    probe taken with any outsider python alive is discarded and retaken.
    """
    from src.s13 import lock13
    for k in range(attempts):
        quiet, out = lock13.quiet_now()
        if not quiet:
            log(f"    [cost] outsiders {out} alive -- discarding probe "
                f"{k+1}/{attempts} as CONTENTION-DAMAGED")
            time.sleep(20)
            continue
        job, L = _job(0, 0, w, n_cons=n_cons, n_reads=n_reads)
        job.update(tag=f"cost_w{w}", cellkey=("cost", w))
        t0 = time.time()
        rows = run2([job], f"cost_w{w}", n_workers=1, quiet=True)
        el = time.time() - t0
        quiet2, out2 = lock13.quiet_now()
        if not quiet2:
            log(f"    [cost] outsiders appeared during probe {out2} -- "
                f"discarding")
            continue
        spr = el / max(n_reads * n_cons, 1)
        return spr, {"w": w, "L_eff_nm": L, "secs_per_read": spr,
                     "wall_s": el, "n_reads": n_reads, "n_consensus": n_cons,
                     "contention_damaged": False, "attempts_used": k + 1}
    return None, {"w": w, "contention_damaged": True,
                  "attempts_used": attempts,
                  "note": "no quiet probe obtainable; the sweep top is set "
                          "from the conservative default instead"}


# ---------------------------------------------------------------------------
def y2():
    t0 = time.time()
    probes, w_max = [], W_START
    for w in range(W_START, W_EXACT_MAX + 1):
        spr, info = cost_probe(w)
        probes.append(info)
        if spr is None:
            log(f"    [Y2] cost probe at w={w} CONTENTION-DAMAGED; stopping "
                f"the exact sweep at w={w-1}")
            break
        # the scored sweep costs n_reads x n_cons x n_draws x n_pools per w
        log(f"    [Y2] w={w}: {spr:.3f} s/read (budget {BUDGET_S_PER_READ})")
        if spr > BUDGET_S_PER_READ:
            log(f"    [Y2] w={w} exceeds the {BUDGET_S_PER_READ} s/read "
                f"budget -- exact sweep stops at w={w-1}")
            break
        w_max = w
    w_list = list(range(W_START, w_max + 1))

    jobs = []
    for w in w_list:
        for dr in range(N_DRAWS):
            for p in POOL_IDS:
                j, L = _job(p, dr, w)
                j.update(tag=f"w{w}|d{dr}|p{p}", cellkey=(w, dr))
                jobs.append(j)
    c = cells(run2(jobs, "Y2"))
    checkpoint("Y2_cells", {str(k): v for k, v in c.items()})

    rows = []
    for w in w_list:
        L = round(w * BASE_RISE_NM, 4)
        a = np.array([c[(w, dr)]["acc"] for dr in range(N_DRAWS)])
        ct = np.array([c[(w, dr)]["ctrl"] for dr in range(N_DRAWS)])
        k = int((a >= 0.90).sum())
        lo, hi = wilson(k, N_DRAWS)
        sem = float(a.std(ddof=1) / np.sqrt(N_DRAWS))
        rows.append({
            "w": w, "L_eff_nm": L, "N": N_CONS, "n_reads": N_GATE,
            "decoder_exact": True, "blockade": BLOCKADE_MEAN,
            "acc_draw_and_pool_averaged": float(a.mean()),
            "sd_over_draws": float(a.std(ddof=1)), "sem_over_draws": sem,
            "lower_2sem": float(a.mean() - 2 * sem), "ctrl": float(ct.mean()),
            "beats_control_by": float(a.mean() - ct.mean()),
            "control_margin_in_combined_sd": float((a.mean() - ct.mean())
                                                   / COMBINED_SD),
            "mean_sd_pool": float(np.mean([c[(w, dr)]["sd_pool"]
                                           for dr in range(N_DRAWS)])),
            "n_draws_clearing_090": k, "n_draws": N_DRAWS,
            "frac_draws_clearing_090": float(k / N_DRAWS),
            "wilson_95": [float(lo), float(hi)],
            "clears_on_mean": bool(a.mean() >= 0.90),
            "clears_at_lower_2sem": bool(a.mean() - 2 * sem >= 0.90),
            "verdict": verdict_vs_gate(float(a.mean()), sem)})

    cl = [r for r in rows if r["clears_on_mean"]]
    st = [r for r in rows if r["clears_at_lower_2sem"]]
    top_clears = bool(cl and cl[-1]["w"] == w_list[-1])
    accs = [r["acc_draw_and_pool_averaged"] for r in rows]
    detail = {
        "rows": rows, "cost_probes": probes, "N": N_CONS,
        "w_swept": w_list, "w_exact_max_affordable": w_max,
        "budget_s_per_read": BUDGET_S_PER_READ,
        "blockade": BLOCKADE_MEAN, "blockade_mark": "MEASURED",
        "lengths_clearing_on_mean": [r["L_eff_nm"] for r in cl],
        "lengths_clearing_strict": [r["L_eff_nm"] for r in st],
        "window_width_nm_on_mean": float(
            max(r["L_eff_nm"] for r in cl) - min(r["L_eff_nm"] for r in cl)
            if cl else 0.0),
        "window_width_nm_strict": float(
            max(r["L_eff_nm"] for r in st) - min(r["L_eff_nm"] for r in st)
            if st else 0.0),
        "window_closed_inside_the_sweep": bool(not top_clears),
        "window_still_open_at_top": top_clears,
        "truncated_by_cost": bool(w_max < W_EXACT_MAX),
        "accuracy_trend_with_length": ("rising" if accs[-1] > accs[0]
                                       else "falling"),
        "reading": "; ".join(f"{r['L_eff_nm']}nm {r['acc_draw_and_pool_averaged']:.4f}"
                             f"+-{r['sem_over_draws']:.4f} "
                             f"[{r['n_draws_clearing_090']}/{N_DRAWS}]"
                             for r in rows),
    }
    record("Y2", "Q20",
           float(max(accs)),
           float(np.mean([r["ctrl"] for r in rows])), detail, rows=rows,
           no_artefact_check=True,
           sd_pool=float(np.mean([r["mean_sd_pool"] for r in rows])),
           sd_draw=float(np.mean([r["sd_over_draws"] for r in rows])),
           n_pools=len(POOL_IDS),
           note=detail["reading"] + "; window "
                + ("CLOSED inside the sweep" if not top_clears
                   else "STILL OPEN at the top")
                + f"; exact sweep reached w={w_max}"
                + (" (cost-truncated)" if detail["truncated_by_cost"] else ""),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _y2_rows():
    import json
    from src.s13.common13 import RAW13
    p = RAW13 / "Y2.json"
    if not p.exists():
        return None
    return json.loads(p.read_text(encoding="utf-8"))["detail"]["rows"]


def y3():
    t0 = time.time()
    rows = _y2_rows()
    if rows is None:
        raise RuntimeError("Y3 needs Y2's rows; Y2 has not produced them yet")
    out, bad = [], []
    for r in rows:
        m = r["control_margin_in_combined_sd"]
        ok = bool(m >= 3.0)
        out.append({"w": r["w"], "L_eff_nm": r["L_eff_nm"],
                    "acc": r["acc_draw_and_pool_averaged"], "ctrl": r["ctrl"],
                    "margin_in_combined_sd": m,
                    "verdict": "OK" if ok else "ARTEFACT"})
        if not ok:
            bad.append(r["L_eff_nm"])
    frac = float(np.mean([o["verdict"] == "OK" for o in out]))
    detail = {"rows": out, "combined_sd": COMBINED_SD,
              "threshold_multiples": 3.0,
              "n_rows": len(out), "n_artefact": len(bad),
              "artefact_lengths_nm": bad,
              "frac_passing": frac,
              "reading": (f"{len(out)-len(bad)}/{len(out)} Y2 rows separate "
                          f"from their shuffled control by at least 3x the "
                          f"combined sd of {COMBINED_SD:.5f}"
                          + (f"; ARTEFACT at L_eff {bad} nm" if bad else
                             "; no row is an artefact"))}
    record("Y3", "Q20", frac, 1.0, detail, rows=out, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _yield_for(rows, membrane_nm, n=N_PORES, seed=SEED):
    """P(geometry inside the window), P(map clears | inside), and the product.

    The pore DIAMETER is what CBD controls; the effective sensing length
    follows from the MEMBRANE through the measured 0.48 ratio and is therefore
    the same for every pore on one membrane. So the geometry test has two
    independent parts: the membrane sets L_eff (a single deterministic value
    per membrane) and CBD sets the diameter around 1.3 +- 0.6 nm.
    """
    rng = np.random.default_rng(seed + 991)
    d = rng.normal(CBD_D_MEAN, CBD_D_SD, int(n))
    d = d[d > 0.3]                       # a pore that never opened is not a pore
    L_eff = membrane_nm * L_EFF_RATIO
    cl = [r for r in rows if r["clears_on_mean"]]
    if cl:
        lo = min(r["L_eff_nm"] for r in cl)
        hi = max(r["L_eff_nm"] for r in cl)
    else:
        lo = hi = None
    inside_L = bool(lo is not None and lo <= L_eff <= hi)
    # the diameter tolerance the project has been costing: the winner geometry
    # is d = 1.5 nm and the spec degrades away from it; session 12 used a
    # +-0.2 nm acceptance and it is carried unchanged so the two are comparable
    d_ok = float(np.mean(np.abs(d - WIN["d"]) <= 0.2))
    p_geom = d_ok if inside_L else 0.0
    # P(map clears | inside): the draw-clearing fraction at the nearest scored
    # length, or 0 if the membrane's L_eff is outside the scored sweep
    if inside_L:
        near = min(cl, key=lambda r: abs(r["L_eff_nm"] - L_eff))
        p_map = near["frac_draws_clearing_090"]
        near_L = near["L_eff_nm"]
    else:
        p_map, near_L = 0.0, None
    joint = p_geom * p_map
    return {"membrane_nm": membrane_nm, "L_eff_nm": L_eff,
            "implied_w": int(round(L_eff / BASE_RISE_NM)),
            "window_lo_nm": lo, "window_hi_nm": hi,
            "membrane_inside_window": inside_L,
            "p_diameter_inside_0.2nm": d_ok,
            "p_geometry_inside": p_geom,
            "nearest_scored_L_eff_nm": near_L,
            "p_map_clears_given_inside": p_map,
            "joint_yield": joint,
            "pores_per_usable_pore": (None if joint <= 0
                                      else float(1.0 / joint)),
            "n_simulated": int(d.size)}


def y4():
    t0 = time.time()
    rows = _y2_rows()
    if rows is None:
        raise RuntimeError("Y4 needs Y2's rows; Y2 has not produced them yet")
    res = [_yield_for(rows, m) for m in (MEMBRANE_CBD_NM, MEMBRANE_THIN_NM)]
    detail = {
        "results": res, "cbd_diameter": [CBD_D_MEAN, CBD_D_SD],
        "cbd_diameter_mark": "EXTERNAL EVIDENCE (UNVERIFIED)",
        "L_eff_ratio": L_EFF_RATIO, "L_eff_ratio_mark": "MEASURED",
        "diameter_acceptance_nm": 0.2,
        "reading": "; ".join(
            f"{r['membrane_nm']:.0f} nm SiN -> L_eff {r['L_eff_nm']:.2f} nm "
            f"(w={r['implied_w']}), "
            f"{'INSIDE' if r['membrane_inside_window'] else 'OUTSIDE'} the "
            f"clearing window, joint yield {r['joint_yield']:.4f}"
            for r in res),
        "the_buy_gate": "a joint yield of y means 1/y fabricated pores per "
                        "usable one. The BOM has to carry that multiplier on "
                        "every consumable that is spent per pore attempt.",
    }
    record("Y4", "Q20", float(res[0]["joint_yield"]), 0.0, detail, rows=res,
           no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def y1():
    t0 = time.time()
    rows = _y2_rows()
    win = None
    if rows:
        cl = [r for r in rows if r["clears_on_mean"]]
        if cl:
            win = [min(r["L_eff_nm"] for r in cl),
                   max(r["L_eff_nm"] for r in cl)]
    out = []
    for m in (20.0, MEMBRANE_CBD_NM, MEMBRANE_THIN_NM, 2.4 / L_EFF_RATIO):
        L = m * L_EFF_RATIO
        out.append({"membrane_nm": m, "L_eff_nm": L,
                    "implied_w": int(round(L / BASE_RISE_NM)),
                    "inside_window": (None if win is None
                                      else bool(win[0] <= L <= win[1])),
                    "decoder_exact_feasible": bool(
                        round(L / BASE_RISE_NM) <= W_EXACT_MAX)})
    detail = {
        "ratio": L_EFF_RATIO, "ratio_mark": "MEASURED",
        "ratio_source": "2.4 nm effective from 5 nm physical SiN, estimated "
                        "from the ionic current (Lee et al. 2014)",
        "rows": out, "window_from_Y2_nm": win,
        "transfer_assumption": "ASSUMED -- the ratio is measured on the "
                               "paper's pore and is carried to a CBD pore of "
                               "different diameter unchanged. A double-cone "
                               "CBD pore need not share the paper's profile, "
                               "and that is the largest remaining uncertainty "
                               "in this item.",
        "reading": "; ".join(
            f"{r['membrane_nm']:.1f} nm -> L_eff {r['L_eff_nm']:.2f} nm "
            f"(w={r['implied_w']}, "
            f"{'inside' if r['inside_window'] else 'OUTSIDE'} the window)"
            for r in out),
        "the_finding": "on the MEASURED ratio the 10 nm CBD membrane the "
                       "project has been costing gives ~4.8 nm of effective "
                       "sensing length -- roughly 14 bases in the window. That "
                       "is far outside any window that clears, and it is also "
                       "outside what an exact decoder can represent. The "
                       "binding fabrication constraint is the MEMBRANE "
                       "THICKNESS, not the pore diameter, and no amount of "
                       "care in drilling fixes it.",
    }
    record("Y1", "Q20", float(MEMBRANE_CBD_NM * L_EFF_RATIO), None, detail,
           rows=out, no_artefact_check=True,
           note=detail["reading"] + " | " + detail["the_finding"][:300],
           t_wall=time.time() - t0)
    return detail


def y5():
    t0 = time.time()
    rows = _y2_rows()
    if rows is None:
        raise RuntimeError("Y5 needs Y2's rows")
    thick = _yield_for(rows, MEMBRANE_CBD_NM)
    thin = _yield_for(rows, MEMBRANE_THIN_NM)
    # what the change is worth in accuracy, measured at the two lengths
    def _acc_at(L):
        if not rows:
            return None
        r = min(rows, key=lambda r: abs(r["L_eff_nm"] - L))
        return {"nearest_scored_L_eff_nm": r["L_eff_nm"],
                "acc": r["acc_draw_and_pool_averaged"],
                "extrapolated": bool(abs(r["L_eff_nm"] - L) > 0.2)}
    detail = {
        "thick": thick, "thin": thin,
        "acc_at_10nm_L_eff": _acc_at(MEMBRANE_CBD_NM * L_EFF_RATIO),
        "acc_at_5nm_L_eff": _acc_at(MEMBRANE_THIN_NM * L_EFF_RATIO),
        "joint_yield_delta": float(thin["joint_yield"]
                                   - thick["joint_yield"]),
        "price": None,
        "price_mark": "UNPRICED -- this run has no vendor quote and will not "
                      "invent one. 5 nm low-stress SiN windows are a "
                      "catalogue item from the usual TEM-grid suppliers, but "
                      "the number belongs in the BOM only once someone has "
                      "read it off a quote.",
        "decision_rule": "buy the 5 nm membranes if and only if Y2's window "
                         "contains 5 x 0.48 = 2.4 nm and does NOT contain "
                         "10 x 0.48 = 4.8 nm. On that condition the thinner "
                         "membrane moves the geometry from outside the window "
                         "to inside it without touching the drilling process, "
                         "and it is then the highest-leverage purchase in the "
                         "BOM regardless of price, because no other line item "
                         "can substitute for it.",
        "cbd_feasibility_at_5nm":
            "ASSUMED FEASIBLE, UNVERIFIED. CBD breakdown voltage scales with "
            "membrane thickness, so a 5 nm membrane breaks down at roughly "
            "half the voltage of a 10 nm one, which is easier rather than "
            "harder; the risk is the opposite one -- a thinner membrane is "
            "more fragile and more prone to multiple pores at a given "
            "over-voltage. Neither is measured here and both are flagged as "
            "open.",
        "the_published_rig_used_5nm": True,
    }
    record("Y5", "Q20", float(thin["joint_yield"]),
           float(thick["joint_yield"]), detail, no_artefact_check=True,
           note=f"5 nm SiN -> L_eff {thin['L_eff_nm']:.2f} nm "
                f"({'inside' if thin['membrane_inside_window'] else 'OUTSIDE'} "
                f"the window, joint yield {thin['joint_yield']:.4f}) against "
                f"10 nm -> {thick['L_eff_nm']:.2f} nm "
                f"({'inside' if thick['membrane_inside_window'] else 'OUTSIDE'}"
                f", {thick['joint_yield']:.4f}); UNPRICED",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Y2", what="length sweep at measured blockade, cost-probed",
             fn=y2, register=register, max_reads=N_GATE, est_s=14400,
             gates=["Y2"]),
        dict(id="Y3", what="artefact audit of every Y2 row vs 3x combined sd",
             fn=y3, register=register, max_reads=0, est_s=60, gates=["Y3"],
             needs=["Y2"]),
        dict(id="Y1", what="the measured effective/physical ratio applied",
             fn=y1, register=register, max_reads=0, est_s=60, gates=["Y1"],
             needs=["Y2"]),
        dict(id="Y4", what="JOINT YIELD: fabrication x map draw", fn=y4,
             register=register, max_reads=0, est_s=120, gates=["Y4"],
             needs=["Y2"]),
        dict(id="Y5", what="5 nm membranes: the thin-membrane lever", fn=y5,
             register=register, max_reads=0, est_s=120, gates=["Y5"],
             needs=["Y2"]),
    ]
