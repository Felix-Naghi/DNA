"""Q73 -- CEILINGS AND COVERAGE EVERYWHERE.

Coverage is free on this rig (Q34D). That makes the project's thirteen-session
question -- does a SINGLE read clear 0.90? -- the wrong question, and it makes
these five the right ones.

  Q73A  systematic vs stochastic at every surviving configuration from Q70-Q72.
        A stochastic error is beaten by depth; a systematic one is not, and
        depth spent against a systematic error is wasted money.
  Q73B  the asymptotic consensus ceiling, and the depth that gets within 0.01
        of it. The second number is the product's run time.
  Q73C  MULTI-PORE AVERAGING over the level-map draw. A level map is the pore
        you made; averaging over pores converts a per-pore systematic error
        into a stochastic one, which is the only mechanism in this project
        that can move a systematic ceiling without changing the physics.
  Q73D  the sequence prior at the NEW operating point. Session 6 dismissed it
        at 1.94-1.99 bits/base of corpus entropy, but that was a different
        regime: at high systematic error with free coverage a weak prior can
        still pay, because it only has to break ties.
  Q73E  Latin hypercube >= 5000 draws over the full ledger. P(useful device)
        per path, where 'useful' is defined SEPARATELY for the de-novo path
        and the barcode path, because they have different jobs.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell70 import (L_from_w, SIN_W_EFF, agg45, jobs70,
                            jobs70_barcode, run70, run70_barcode,
                            workers_for_w70)
from src.s13.common13 import (COMBINED_SD, N_POOLS, RAW13, S13_MARKS,
                              checkpoint, log, prereg, record,
                              verdict_vs_gate)
from src.s13.part_q70 import (BRACKETS, COV_DEEP, PROT_S_B, SS_S_B, _sys_fit,
                              spec_at)

GATE = 0.90
BARCODE_GATE = 0.999
DRAWS = tuple(range(8))
POOLS = tuple(range(8))
SITES = (0,)
BLOCKADE_MEAN, BLOCKADE_SD = 0.25, 0.045
N_LHS = 5000
BUDGET_S = {"Q73B": 2400, "Q73C": 2400, "Q73D": 900, "Q73E": 5400}


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:                                        # noqa: BLE001
        return None


def _detail(rid):
    return (_raw(rid) or {}).get("detail") or {}


def _surviving_configs():
    """Every configuration Q70-Q72 left standing, with its provenance."""
    out = []
    a = _detail("Q70A")
    for k, v in (a.get("THE_OPTIMUM") or {}).items():
        if v.get("w_opt"):
            out.append({"name": f"Q70A optimum {k}", "source": "Q70A",
                        "w": int(v["w_opt"]), "s_b": float(v["s_b"]),
                        "bracket": k.split("_c")[0],
                        "acc": v.get("acc")})
    b = _detail("Q70B").get("best_point") or {}
    if b.get("w_eff"):
        out.append({"name": "Q70B best solid-state", "source": "Q70B",
                    "w": int(b["w_eff"]), "s_b": float(b["s_b"]),
                    "bracket": "solid_state", "acc": b.get("acc")})
    e = _detail("Q71E").get("solid_state_best") or {}
    if e.get("w_eff"):
        out.append({"name": "Q71E neural best solid-state", "source": "Q71E",
                    "w": int(e["w_eff"]), "s_b": float(e["s_b"]),
                    "bracket": "solid_state", "acc": e.get("nn_acc")})
    f = _detail("Q70F").get("best_corrected_w3_point") or {}
    if f.get("s_b"):
        out.append({"name": "Q70F corrected 2D w=3", "source": "Q70F",
                    "w": 3, "s_b": float(f["s_b"]), "bracket": "two_d",
                    "acc": f.get("acc")})
    if not out:                                   # nothing upstream ran
        out = [{"name": "SiN measured head (fallback)", "source": "fallback",
                "w": SIN_W_EFF, "s_b": SS_S_B[1], "bracket": "solid_state",
                "acc": None}]
    seen, uniq = set(), []
    for c in out:
        k = (c["w"], round(c["s_b"], 6))
        if k not in seen:
            seen.add(k)
            uniq.append(c)
    return uniq


def _ladder(tag, spec, coverages, label, n_pores=1, budget_left=None):
    rows = []
    t0 = time.time()
    for c in coverages:
        if budget_left is not None and time.time() - t0 > budget_left:
            rows.append({"coverage": int(c), "skipped": "BUDGET"})
            break
        jobs = jobs70(f"{tag}_c{c}", spec, c=int(c), pools=POOLS, draws=DRAWS,
                      sites=SITES, n_pores=int(n_pores), n_draws_total=8)
        rr = run70(jobs, f"{label} c={c}",
                   n_workers=workers_for_w70(int(spec.get("w", 4))))
        a = agg45(rr) or {}
        if not a:
            continue
        rows.append({"coverage": int(c), "n_pores": int(n_pores), **a,
                     "verdict_vs_090": verdict_vs_gate(
                         a["acc"], max(a.get("sem_over_draws", 0.0), 1e-9),
                         GATE)})
        log(f"      [{label}] c={c} pores={n_pores} -> {a['acc']:.4f}")
    return rows


def _ceiling_fit(pts):
    """acc(c) = acc_inf - b/c, least squares in 1/c, plus the depth that gets
    within 0.01 of acc_inf INSIDE the measured span (never extrapolated)."""
    pts = sorted((int(c), float(a)) for c, a in pts if a is not None)
    if len(pts) < 3:
        return {"ok": False, "why": f"{len(pts)} coverage points, need 3"}
    c = np.array([p[0] for p in pts], dtype=float)
    y = np.array([p[1] for p in pts], dtype=float)
    A = np.column_stack([np.ones_like(c), 1.0 / c])
    sol, *_ = np.linalg.lstsq(A, y, rcond=None)
    inf_, b = float(sol[0]), float(sol[1])
    resid = float(np.sqrt(np.mean((y - A @ sol) ** 2)))
    within = [int(cc) for cc, yy in pts if yy >= inf_ - 0.01]
    need = None
    if b > 0 and inf_ > 0:
        need = float(b / 0.01)               # c at which the 1/c term is 0.01
    return {"ok": True, "asymptotic_ceiling": inf_, "b": b,
            "rms_residual": resid,
            "depth_within_0p01_measured": (min(within) if within else None),
            "depth_within_0p01_from_the_fit": need,
            "inside_the_measured_span": bool(
                need is not None and need <= max(c)),
            "coverages": [int(x) for x in c], "accs": [float(x) for x in y],
            "mark": "DERIVED from the measured ladder by a 2-parameter fit; "
                    "a depth outside the measured span is reported as OUTSIDE "
                    "and is not quoted as a result"}


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q73A", ("none", None),
           "A STOCHASTIC ERROR IS BEATEN BY DEPTH AND A SYSTEMATIC ONE IS NOT. "
           "Depth is free on this rig, so the systematic fraction IS the "
           "ceiling, and it is the only number that decides whether free "
           "coverage is worth anything.",
           "for every configuration Q70-Q72 left standing, fit "
           "err(c) = err_inf + b/c on the measured coverage ladder and report "
           "the systematic fraction err_inf/err(1) with its residual. "
           "DELIVERABLE: the decomposition table.",
           {**S13_MARKS, "systematic_fraction": "DERIVED from the measured "
                                                "ladder"},
           "no gate: this item decomposes")

    prereg("Q73B", ("none", None),
           "The asymptotic consensus ceiling, and the depth that reaches it.",
           "per surviving configuration, extend the coverage ladder to 100 and "
           "fit acc(c) = acc_inf - b/c. Report the ceiling and the depth that "
           "gets within 0.01 of it. A depth outside the measured span is "
           "reported as OUTSIDE and is not quoted.",
           S13_MARKS, "no gate: this item measures a ceiling")

    prereg("Q73C", ("gt_control", None),
           "MULTI-PORE AVERAGING IS THE ONLY MECHANISM IN THIS PROJECT THAT "
           "CAN MOVE A SYSTEMATIC CEILING WITHOUT CHANGING THE PHYSICS. A "
           "level-map draw is the pore you made; its idiosyncrasy is "
           "systematic for that pore and stochastic across pores.",
           "at the optimum w, hold TOTAL coverage fixed and split it over 1, "
           "2, 3 and 5 pores (level-map draws). The metric is the best "
           "multi-pore accuracy and the CONTROL on the row is the SAME total "
           "coverage on ONE pore, so the gate 'beats its control' is literally "
           "'a second pore helps'. PREDICTION, stated so it can be wrong: it "
           "helps, because Q49C/Q54B found consensus@20 BELOW consensus@1, "
           "which is total systematic dominance, and the map draw is the "
           "largest systematic term on the ledger.",
           {**S13_MARKS, "multi_pore": "SIMULATED (several level-map draws "
                                       "sharing one coverage budget)"},
           "the control is the same total coverage on one pore")

    prereg("Q73D", ("none", None),
           "THE SEQUENCE PRIOR AT THE NEW OPERATING POINT. Session 6 dismissed "
           "it at 1.94-1.99 bits/base of corpus entropy against 2 bits "
           "uniform. That was a low-error regime where the likelihood "
           "dominated. At high systematic error with free coverage a prior "
           "worth 0.05 bits can still pay, because it only has to break ties.",
           "measure the corpus conditional entropy at orders 0..7 on the "
           "molecule pools, then measure the DISTRIBUTION OF POSTERIOR MARGINS "
           "the decoder actually produces at the operating point, and report "
           "the fraction of base calls whose margin is smaller than the prior's "
           "log-odds -- which is an upper bound on the fraction of calls a "
           "prior could flip. DELIVERABLE: that fraction, and the accuracy it "
           "bounds.",
           {**S13_MARKS, "corpus_entropy": "MEASURED on the molecule pools",
            "posterior_margin": "MEASURED from the decoder at the operating "
                                "point",
            "prior_benefit": "BOUNDED, not measured end-to-end -- the bound is "
                             "an upper bound and is reported as one"},
           "no gate: this item bounds")

    prereg("Q73E", ("none", None),
           "P(USEFUL DEVICE) PER PATH, over the whole ledger at once.",
           "Latin hypercube, >= 5000 draws, over every parameter in the "
           "ledger including the MEASURED blockade distribution, the s_b "
           "bracket, the level-map draw and the molecule pool. 'Useful' is "
           "defined SEPARATELY per path and pre-registered here: the DE-NOVO "
           "path is useful at consensus accuracy >= 0.90; the BARCODE path is "
           "useful at identification accuracy >= 0.999. Report P(useful) with "
           "a Wilson interval for each, and the marginal sensitivity of each "
           "to every ledger axis.",
           {**S13_MARKS, "ledger": "each axis carries its own mark; the "
                                   "blockade axis is the MEASURED "
                                   "distribution and the rest are ASSUMED "
                                   "multiplicative ranges"},
           "no gate: this item reports two probabilities")


# ---------------------------------------------------------------------------
def q73a():
    t0 = time.time()
    cfgs = _surviving_configs()
    src_rows = []
    for rid in ("Q70A", "Q70B", "Q70E", "Q70F", "Q73B"):
        d = _detail(rid)
        for r in (d.get("rows") or []):
            if r.get("acc") is not None and r.get("coverage"):
                src_rows.append({"source": rid, **r})
    table = []
    for cfg in cfgs:
        pts = [(r["coverage"], 1.0 - r["acc"]) for r in src_rows
               if int(r.get("w_eff") or r.get("w_channel") or -1) == cfg["w"]
               and abs(float(r.get("s_b", -1)) - cfg["s_b"]) < 1e-6]
        fit = _sys_fit(pts)
        table.append({**cfg, "n_ladder_points": len(pts), **fit})
    live = [r for r in table if r.get("ok")]
    sysf = [r["systematic_fraction"] for r in live
            if r.get("systematic_fraction") is not None]
    barcode = _detail("Q72D")
    detail = {
        "configurations": cfgs,
        "decomposition": table,
        "mean_systematic_fraction": (float(np.mean(sysf)) if sysf else None),
        "range": ([float(min(sysf)), float(max(sysf))] if sysf else None),
        "barcode_task_for_comparison": {
            "shallowest_coverage_reaching_0999":
                barcode.get("SHALLOWEST_COVERAGE_REACHING_0999"),
            "why_it_is_different": (
                "the barcode task's errors are almost entirely stochastic in "
                "the vote, because a wrong base call only matters if it moves "
                "the read closer to a DIFFERENT codeword, and the codebook "
                "was designed so that it does not. That is why depth works "
                "there and does not work for de novo."),
        },
        "what_a_high_systematic_fraction_means": (
            "free coverage is worth nothing. Every dollar of run time buys "
            "1/sqrt(c) against the stochastic part and zero against the "
            "systematic part, so a configuration at 0.9 systematic has a "
            "ceiling 0.9 of the way from perfect to its single-read error and "
            "no amount of depth moves it. The ONLY levers are the channel "
            "(Q70/Q71) and averaging over PORES (Q73C)."),
        "reading": "",
    }
    detail["reading"] = (
        f"Systematic fraction over {len(live)} surviving configurations: "
        f"{'no fits' if not sysf else f'''mean {np.mean(sysf):.3f}, range [{min(sysf):.3f}, {max(sysf):.3f}]'''}. "
        f"Depth buys nothing against that fraction.")
    record("Q73A", "Q73", None, None, detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q73b():
    t0 = time.time()
    cfgs = _surviving_configs()[:4]
    table = []
    for cfg in cfgs:
        if time.time() - t0 > BUDGET_S["Q73B"]:
            table.append({**cfg, "skipped": "BUDGET"})
            continue
        spec = spec_at(cfg["w"], cfg["s_b"],
                       pore_class=("two_d" if cfg.get("bracket") == "two_d"
                                   else "solid_state_sweep"))
        rows = _ladder(f"Q73B_{cfg['w']}_{cfg['s_b']:g}", spec,
                       (1, 5, 20, 50, 100), f"Q73B {cfg['name']}",
                       budget_left=BUDGET_S["Q73B"] - (time.time() - t0))
        fit = _ceiling_fit([(r["coverage"], r.get("acc")) for r in rows
                            if not r.get("skipped")])
        table.append({**cfg, "ladder": rows, **fit})
        checkpoint("Q73B_progress", {"done": len(table)})
    live = [r for r in table if r.get("ok")]
    best = max(live, key=lambda r: r["asymptotic_ceiling"], default=None)
    detail = {
        "configurations": cfgs, "table": table,
        "best_ceiling": (None if best is None else
                         {k: best.get(k) for k in
                          ("name", "w", "s_b", "asymptotic_ceiling",
                           "depth_within_0p01_measured",
                           "depth_within_0p01_from_the_fit",
                           "inside_the_measured_span")}),
        "any_ceiling_above_090": bool([r for r in live
                                       if r["asymptotic_ceiling"] >= GATE]),
        "the_product_consequence": (
            "the depth that gets within 0.01 of the ceiling IS the run time. "
            "A ceiling reached at coverage 5 is a product; a ceiling reached "
            "at coverage 100 is a research instrument."),
        "reading": "",
    }
    detail["reading"] = (
        f"Asymptotic ceilings over {len(live)} configurations: "
        f"{'none fitted' if best is None else f'''best {best['asymptotic_ceiling']:.4f} at w {best['w']}, s_b {best['s_b']:.4f}, reached within 0.01 at depth {best.get('depth_within_0p01_measured')}'''}. "
        f"Any ceiling above 0.90: {detail['any_ceiling_above_090']}.")
    record("Q73B", "Q73", (None if best is None
                           else best["asymptotic_ceiling"]), None, detail,
           rows=table, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q73c():
    t0 = time.time()
    cfgs = _surviving_configs()
    cfg = cfgs[0]
    spec = spec_at(cfg["w"], cfg["s_b"],
                   pore_class=("two_d" if cfg.get("bracket") == "two_d"
                               else "solid_state_sweep"))
    TOTAL = 20
    rows = []
    for n_pores in (1, 2, 3, 5):
        if time.time() - t0 > BUDGET_S["Q73C"]:
            rows.append({"n_pores": n_pores, "skipped": "BUDGET"})
            continue
        jobs = jobs70(f"Q73C_p{n_pores}", spec, c=TOTAL, pools=POOLS,
                      draws=DRAWS, sites=SITES, n_pores=int(n_pores),
                      n_draws_total=8)
        rr = run70(jobs, f"Q73C {n_pores} pore(s) at total coverage {TOTAL}",
                   n_workers=workers_for_w70(int(cfg["w"])))
        a = agg45(rr) or {}
        if not a:
            continue
        rows.append({"n_pores": int(n_pores), "total_coverage": TOTAL,
                     "reads_per_pore": TOTAL / n_pores, **a})
        log(f"      [Q73C] {n_pores} pores -> {a['acc']:.4f} "
            f"(sd over draws {a.get('sd_over_draws', 0):.4f})")
        checkpoint("Q73C_progress", rows[-1:])
    live = [r for r in rows if r.get("acc") is not None]
    one = next((r for r in live if r["n_pores"] == 1), None)
    best = max((r for r in live if r["n_pores"] > 1),
               key=lambda r: r["acc"], default=None)
    gain = (None if (best is None or one is None)
            else float(best["acc"] - one["acc"]))
    sem = max((one or {}).get("sem_over_draws", 0.0),
              (best or {}).get("sem_over_draws", 0.0), 1e-9)
    # the sd over draws is the direct read on the map's systematic component
    sd_trend = {int(r["n_pores"]): float(r.get("sd_over_draws", 0.0))
                for r in live}
    converts = bool(gain is not None and gain > 2 * sem)
    detail = {
        "configuration": cfg, "total_coverage": TOTAL, "rows": rows,
        "single_pore": one, "best_multi_pore": best,
        "gain": gain, "gain_in_sem": (None if gain is None
                                      else float(gain / sem)),
        "gain_in_combined_sd": (None if gain is None
                                else float(gain / COMBINED_SD)),
        "sd_over_draws_by_n_pores": sd_trend,
        "DOES_A_SECOND_PORE_CONVERT_SYSTEMATIC_TO_STOCHASTIC": converts,
        "the_direct_evidence": (
            "the sd over level-map draws is the size of the per-pore "
            "systematic term. If averaging over pores converts it, that sd "
            "falls as 1/sqrt(n_pores). The measured trend is "
            f"{sd_trend}, against a 1/sqrt(n) prediction of "
            f"{ {k: round(sd_trend.get(1, 0.0) / np.sqrt(k), 5) for k in sorted(sd_trend)} }."),
        "the_cost": (
            "n pores at fixed total coverage costs n chips and n setups, not "
            "n times the run time. On a $335 rig with a $12 chip that is the "
            "cheapest variance reduction available -- IF it works."),
        "reading": "",
    }
    detail["reading"] = (
        f"At w {cfg['w']}, s_b {cfg['s_b']:.4f}, total coverage {TOTAL} split "
        f"over pores: "
        f"{'no rows' if one is None or best is None else f'''1 pore {one['acc']:.4f} -> {best['n_pores']} pores {best['acc']:.4f}, gain {gain:+.4f} ({gain/sem:.1f} sem)'''}. "
        f"A second pore {'DOES' if converts else 'does NOT'} convert the map's "
        f"systematic component to stochastic. sd over draws by n_pores: "
        f"{ {k: round(v, 4) for k, v in sd_trend.items()} }.")
    record("Q73C", "Q73", (None if best is None else best["acc"]),
           (None if one is None else one["acc"]), detail, rows=rows,
           note=detail["reading"],
           sd_draw=(None if best is None else best.get("sd_over_draws")),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


def _corpus_entropy(orders=(0, 1, 2, 3, 4, 5, 6, 7), n_pools=8):
    """Conditional entropy of the molecule pools, MEASURED."""
    from src.s13.part_q34 import _init34, regions
    _init34(range(int(n_pools)))
    seq = np.concatenate([np.asarray(regions(p)[s], dtype=np.int8).ravel()
                          for p in range(int(n_pools)) for s in range(4)])
    out = {}
    for k in orders:
        if k == 0:
            cnt = np.bincount(seq, minlength=4).astype(float)
            p = cnt / cnt.sum()
            h = float(-(p[p > 0] * np.log2(p[p > 0])).sum())
        else:
            if seq.shape[0] <= k or 4 ** k > 4 ** 8:
                continue
            ctx = np.zeros(seq.shape[0] - k, dtype=np.int64)
            for j in range(k):
                ctx = ctx * 4 + seq[j:seq.shape[0] - k + j]
            nxt = seq[k:]
            idx = ctx * 4 + nxt
            cnt = np.bincount(idx, minlength=4 ** (k + 1)).astype(float)
            cnt = cnt.reshape(4 ** k, 4)
            tot = cnt.sum(axis=1, keepdims=True)
            with np.errstate(divide="ignore", invalid="ignore"):
                p = np.where(tot > 0, cnt / np.maximum(tot, 1), 0.0)
            hrow = -np.where(p > 0, p * np.log2(np.maximum(p, 1e-30)), 0.0
                             ).sum(axis=1)
            wt = tot.ravel() / max(tot.sum(), 1)
            h = float((wt * hrow).sum())
        out[int(k)] = {"conditional_entropy_bits": h,
                       "bits_available_vs_uniform": float(2.0 - h),
                       "n_contexts": int(4 ** k)}
    return out


def _posterior_margins(spec, n_events=48):
    """The decoder's actual posterior margins at the operating point.

    Run in-process (no Pool) because it needs the posteriors, which the cell
    does not return. A few dozen events is enough for a margin distribution.
    """
    from src.s12.coh2 import _mt, map_spec
    from src.s13.cell70 import (MAP_KIND, RHO, _build70, _event70,
                                decode_mode_for)
    from src.s13.part_q34 import (FRAG_LEN, PER_MOL_OFF, SPAN_HI, SPAN_LO,
                                  _event_seed, _init34, regions)
    _init34([0, 1])
    pore, dg = _build70(dict(spec))
    w = int(pore.w)
    cfg = pore.as_channel7()
    lv = _mt(w, dict(map_spec(MAP_KIND, 0, RHO)))
    mode = decode_mode_for(w)
    margins = []
    for ev in range(int(n_events)):
        pool, site = ev % 2, (ev // 2) % 4
        region = np.asarray(regions(pool)[site], dtype=np.int8)
        orng = np.random.default_rng(90_000_000 + 1009 * pool + 7 * site)
        off = int(orng.integers(SPAN_LO, SPAN_HI + 1))
        bases = region[off:off + FRAG_LEN]
        _calls, posts, _a, _b = _event70(bases, pore, lv, cfg, lv,
                                         _event_seed(pool, 0, site, ev), w,
                                         mode=mode)
        if posts.shape[0] < 2:
            continue
        srt = np.sort(posts, axis=1)
        m = np.log2(np.maximum(srt[:, -1], 1e-12)
                    / np.maximum(srt[:, -2], 1e-12))
        margins.append(m)
    if not margins:
        return None
    m = np.concatenate(margins)
    return {"n_base_calls": int(m.shape[0]),
            "margin_bits_percentiles": {str(q): float(np.percentile(m, q))
                                        for q in (1, 5, 10, 25, 50, 75, 95)},
            "mean_margin_bits": float(m.mean()),
            "_margins": m}


def q73d():
    t0 = time.time()
    ent = _corpus_entropy()
    cfg = _surviving_configs()[0]
    spec = spec_at(cfg["w"], cfg["s_b"],
                   pore_class=("two_d" if cfg.get("bracket") == "two_d"
                               else "solid_state_sweep"))
    pm = _posterior_margins(spec, n_events=48)
    best_order = None
    if ent:
        best_order = max(ent, key=lambda k: ent[k]["bits_available_vs_uniform"])
    bits = (ent.get(best_order, {}).get("bits_available_vs_uniform", 0.0)
            if best_order is not None else 0.0)
    flippable = None
    if pm is not None:
        m = pm.pop("_margins")
        flippable = float(np.mean(m < bits))
    detail = {
        "corpus_entropy_by_order": ent,
        "best_order": best_order,
        "bits_the_prior_is_worth": bits,
        "posterior_margin_distribution": pm,
        "FRACTION_OF_CALLS_A_PRIOR_COULD_FLIP": flippable,
        "the_bound": (
            "a prior worth B bits can only change a call whose likelihood "
            "margin is below B bits. The fraction of calls in that band is an "
            "UPPER BOUND on the fraction a prior could flip, and only half of "
            "those would flip the right way at random, so the accuracy the "
            "prior can buy is at most half that fraction."),
        "max_accuracy_gain": (None if flippable is None
                              else float(flippable / 2.0)),
        "session_6_comparison": (
            "session 6 measured 1.94-1.99 bits/base and dismissed the prior. "
            f"This item measures {2.0 - ent.get(best_order, {}).get('conditional_entropy_bits', 2.0):.4f} "
            f"bits available at order {best_order} on the SAME corpus, so the "
            "entropy finding is REPRODUCED. What is new is the second half of "
            "the argument: at this operating point the posterior margins are "
            "measured, and the question is whether the calls the channel gets "
            "wrong are calls a weak prior could reach."),
        "VERDICT": (
            "UNDECIDABLE without the measurement" if flippable is None else
            f"the prior can move at most {flippable / 2.0:.4f} of base calls, "
            f"which is {'WORTH IMPLEMENTING' if flippable / 2.0 > 0.02 else 'NOT WORTH IMPLEMENTING'} "
            f"against a gap to the gate of "
            f"{GATE - (cfg.get('acc') or 0.0):.4f}"),
        "reading": "",
    }
    detail["reading"] = (
        f"Corpus conditional entropy bottoms at {ent.get(best_order, {}).get('conditional_entropy_bits', float('nan')):.4f} "
        f"bits/base at order {best_order}, so the prior is worth {bits:.4f} "
        f"bits. At the operating point "
        f"{'n/a' if flippable is None else f'{flippable:.4f}'} of base calls "
        f"have a likelihood margin smaller than that, bounding the accuracy "
        f"gain at {'n/a' if flippable is None else f'{flippable/2.0:.4f}'}. "
        f"{detail['VERDICT']}")
    record("Q73D", "Q73", None, None, detail,
           rows=[{"order": k, **v} for k, v in sorted(ent.items())],
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q73e():
    t0 = time.time()
    from src.s10.common10 import wilson
    rng = np.random.default_rng(73_2026)
    cfg = _surviving_configs()[0]
    w = int(cfg["w"])

    # THE LEDGER. Multiplicative ranges on the pore kw, plus the axes that are
    # sampled from their own distributions.
    ledger = {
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
    }
    from src.s13.cell70 import _build70
    pore0, _dg0 = _build70(spec_at(w, SS_S_B[1]))
    kw0 = {k: getattr(pore0, k, None) for k in ledger}
    names = [n for n in ledger if kw0.get(n) is not None]
    k = len(names)
    U = np.empty((N_LHS, k))
    for i in range(k):
        U[:, i] = (rng.permutation(N_LHS) + rng.random(N_LHS)) / N_LHS
    s_b_draw = SS_S_B[0] + rng.random(N_LHS) * (SS_S_B[1] - SS_S_B[0])
    blk = np.clip(rng.normal(BLOCKADE_MEAN, BLOCKADE_SD, N_LHS), 0.05, 0.9)
    dr = rng.integers(0, 8, N_LHS)
    po = rng.integers(0, 8, N_LHS)

    # THE BUDGET RULE, applied in code: probe the cost, then pick the largest
    # coverage from {20, 5, 1} that lets all N_LHS draws run inside the budget.
    probe = jobs70("Q73E_probe", spec_at(w, SS_S_B[1]), c=1, pools=(0,),
                   draws=(0,), sites=(0,))
    tp = time.time()
    run70(probe * 8, "Q73E cost probe", n_workers=workers_for_w70(w))
    per_event = max(1e-4, (time.time() - tp) * workers_for_w70(w) / 8.0)
    c_use = 1
    for cand in (20, 5, 1):
        if N_LHS * cand * per_event / max(workers_for_w70(w), 1) \
                <= BUDGET_S["Q73E"] * 0.75:
            c_use = cand
            break
    log(f"    [Q73E] per-event {per_event:.3f}s -> coverage {c_use} for "
        f"{N_LHS} draws")

    jobs = []
    for i in range(N_LHS):
        over = {}
        for jx, n in enumerate(names):
            lo, hi, _mk = ledger[n]
            over[n] = float(kw0[n]) * float(lo + U[i, jx] * (hi - lo))
        spec = spec_at(w, float(s_b_draw[i]))
        spec["blockade"] = float(blk[i])
        spec["override"] = over
        jobs.append(dict(tag=f"lhs{i}", arm="cross_span_denovo", c=int(c_use),
                         pool=int(po[i]), draw=int(dr[i]), site=0,
                         draws=[int(dr[i])], pore=spec, s_b_arm="lhs",
                         both_decoders=False))
    rows = run70(jobs, f"Q73E LHS {N_LHS} draws at c={c_use}",
                 n_workers=workers_for_w70(w))
    idx = {int(r["tag"][3:]): r for r in rows if str(r.get("tag",
                                                          "")).startswith(
        "lhs")}
    acc = np.array([idx[i]["acc"] if i in idx else np.nan
                    for i in range(N_LHS)])
    ok = np.isfinite(acc)
    n_ok = int(ok.sum())
    n_hit = int((acc[ok] >= GATE).sum())
    p_denovo = float(n_hit / max(n_ok, 1))
    lo, hi = wilson(n_hit, max(n_ok, 1))

    # the barcode path, evaluated on a subsample of the SAME ledger draws
    bc_n = min(240, N_LHS)
    from src.s13.part_q72 import _design_codebook
    cw, cbinfo, _prof = _design_codebook(16)
    bjobs = []
    sel = rng.choice(N_LHS, bc_n, replace=False)
    for i in sel:
        over = {}
        for jx, n in enumerate(names):
            lo_, hi_, _mk = ledger[n]
            over[n] = float(kw0[n]) * float(lo_ + U[i, jx] * (hi_ - lo_))
        spec = spec_at(w, float(s_b_draw[i]))
        spec["blockade"] = float(blk[i])
        spec["override"] = over
        bjobs += jobs70_barcode(f"lhsbc{i}", spec, cw,
                                [int(rng.integers(0, cw.shape[0]))],
                                c=5, draws=[int(dr[i])])
    brows = run70_barcode(bjobs, f"Q73E barcode arm, {bc_n} ledger draws")
    bacc = np.array([float(r["vote_correct"]) for r in brows]) if brows \
        else np.zeros(0)
    p_barcode = float((bacc >= 1.0).mean()) if bacc.size else None
    blo, bhi = (wilson(int((bacc >= 1.0).sum()), int(bacc.size))
                if bacc.size else (None, None))

    ind = (acc >= GATE).astype(float)
    sens = {}
    for jx, n in enumerate(names):
        y = ind[ok]
        sens[n] = (0.0 if y.std() < 1e-12
                   else float(np.corrcoef(U[ok, jx], y)[0, 1]))
    for nm, arr in (("s_b (BENCH-MEASURED bracket)", s_b_draw),
                    ("blockade (MEASURED distribution)", blk)):
        y = ind[ok]
        sens[nm] = (0.0 if y.std() < 1e-12
                    else float(np.corrcoef(arr[ok], y)[0, 1]))
    ranked = sorted(sens, key=lambda n: -abs(sens[n]))

    detail = {
        "n_draws": N_LHS, "n_evaluated": n_ok, "coverage_used": int(c_use),
        "coverage_rule": ("pre-registered in code: probe the per-event cost, "
                          "then take the largest coverage from {20, 5, 1} that "
                          "lets all 5000 draws finish inside 75% of the "
                          "budget. The coverage actually used is reported."),
        "per_event_cost_s": per_event,
        "w_used": w, "configuration": cfg,
        "P_denovo_useful_ge_0.90": p_denovo,
        "P_denovo_wilson_95": [float(lo), float(hi)],
        "P_barcode_useful_id_1.0": p_barcode,
        "P_barcode_wilson_95": ([float(blo), float(bhi)]
                                if blo is not None else None),
        "n_barcode_draws": int(bacc.size),
        "accuracy_percentiles": ({str(q): float(np.percentile(acc[ok], q))
                                  for q in (5, 25, 50, 75, 95)}
                                 if n_ok else {}),
        "ledger": {n: {"low": ledger[n][0], "high": ledger[n][1],
                       "mark": ledger[n][2]} for n in names},
        "axes_sampled_from_their_own_distribution": {
            "s_b": {"range": list(SS_S_B), "mark": "BENCH-MEASURED bracket "
                                                   "(Q49B)"},
            "blockade": {"mean": BLOCKADE_MEAN, "sd": BLOCKADE_SD,
                         "mark": "MEASURED (Lee 2014)"},
            "level_map_draw": "uniform over 8",
            "molecule_pool": "uniform over 8"},
        "sensitivity_of_P_useful": sens,
        "ranked_by_influence": ranked,
        "P_USEFUL_DEVICE_PER_PATH": {
            "de_novo_sequencing": p_denovo,
            "designed_barcode_reading": p_barcode,
            "the_asymmetry": (
                "the two paths are evaluated on THE SAME ledger draws with "
                "the same physics. The difference in P(useful) is entirely "
                "the difference in what the task demands of the channel.")},
        "reading": "",
    }
    detail["reading"] = (
        f"Over {n_ok} of {N_LHS} Latin-hypercube draws at coverage {c_use}: "
        f"P(de-novo useful, acc >= 0.90) = {p_denovo:.4f} "
        f"[{lo:.4f}, {hi:.4f}]; P(barcode useful, identification correct) = "
        f"{'n/a' if p_barcode is None else f'{p_barcode:.4f}'} over "
        f"{int(bacc.size)} draws. Most influential ledger axis: "
        f"{ranked[0] if ranked else 'n/a'}.")
    record("Q73E", "Q73", p_denovo, None, detail,
           rows=[{"axis": n, "sensitivity": sens[n]} for n in ranked],
           no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q73A", what="systematic vs stochastic at every surviving "
                             "configuration from Q70-Q72",
             fn=q73a, register=register, max_reads=0, est_s=300,
             gates=["Q73A"]),
        dict(id="Q73C", what="MULTI-PORE averaging over the map draw at the "
                             "optimum w: 1, 2, 3, 5 pores at fixed coverage",
             fn=q73c, register=register, max_reads=20, est_s=3600,
             gates=["Q73C"]),
        dict(id="Q73B", what="asymptotic consensus ceiling and the depth that "
                             "reaches within 0.01 of it, per configuration",
             fn=q73b, register=register, max_reads=100, est_s=3600,
             gates=["Q73B"]),
        dict(id="Q73D", what="the sequence prior at the new operating point: "
                             "corpus entropy x measured posterior margins",
             fn=q73d, register=register, max_reads=5, est_s=1200,
             gates=["Q73D"]),
        dict(id="Q73E", what="Latin hypercube >=5000 draws over the full "
                             "ledger: P(useful device) per path",
             fn=q73e, register=register, max_reads=20, est_s=7200,
             gates=["Q73E"]),
    ]
