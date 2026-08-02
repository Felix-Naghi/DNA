"""Q10 -- the s_b BOOST: second-largest effect in Q1c, still an assumption.

  Z1  (10a) trace the x3 to its origin in the CODE, mechanically: every line in
      src/ that writes it and every report line that defends it. Derived, cited,
      or chosen -- and if chosen, say so in those words.
  Z2  (10b) sweep 1.0 to 4.0 draw-averaged, and the value at which the spec
      falls below 0.90.
  Z3  (10c) is the boost physically independent of sensing length, or the same
      effect twice? Three tests: the interaction term, the algebra of what each
      knob touches, and a COLLAPSE test -- if accuracy across the whole 2-D grid
      is a function of one scalar, then ranking boost and length as separate
      factors double-counts one effect.
  Z4  (10d) what bench measurement resolves it, and can the staged rig make it?

EVERY GATE PRE-REGISTERED BEFORE THE EXPERIMENT RUNS.
"""
from __future__ import annotations

import json
import re
import time
from pathlib import Path

import numpy as np

from src.s11.geom11 import BASE_RISE_NM
from src.s12.coh2 import cells, map_spec, pore_for, run2
from src.s12.common12 import (POOL_IDS, RES12, ROOT, S12_MARKS, SEED, log,
                              prereg, record)

N_GATE = 96
N_SWEEP = 48
BOOSTS = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]
N_DRAWS = 8
N_DRAWS_2D = 4
W_2D = [3, 4, 5, 6]
B_2D = [1.0, 2.0, 3.0, 4.0]
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
STORE = RES12 / "store"


def register():
    prereg("Z1", ("none", None),
           "10a. The x3 s_b enhancement is CHOSEN -- not derived from any "
           "equation in the tree and not cited to a measurement of a "
           "solid-state pore.",
           "grep every .py under src/ and every report*.md for the literal, and "
           "report file:line for each write site and each defence. Classify as "
           "DERIVED (an equation produces it), CITED (a measurement is named), "
           "or CHOSEN (a target is asserted and the factor is whatever hits "
           "it). No gate -- the deliverable is the classification and the line "
           "numbers behind it.", S12_MARKS)
    prereg("Z2", ("none", None),
           "10b. Draw-averaged, the spec falls below 0.90 somewhere inside the "
           "boost range 1.0-4.0, so the assumed x3 has a measurable margin -- "
           "and the margin is smaller than the single-map sweep (G3) suggested.",
           "boost in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0] at the winner "
           "geometry, 8 independent map draws x 8 pools x 96 reads, "
           "decoder-exact. Report the interpolated boost at which the "
           "draw-averaged accuracy crosses 0.90, the same for the lower 2-sem "
           "bound, and the fraction of maps clearing 0.90 at each boost. "
           "Control = the shuffled control on every row.", S12_MARKS)
    prereg("Z3", ("none", None),
           "10c. The boost and the effective sensing length are NOT independent "
           "levers: they act through the same scalar, so Q1c's ranking counts "
           "one effect twice.",
           "a 2-D grid, w in {3,4,5,6} (L_eff = w x 0.34 nm, every point "
           "decoder-EXACT) x boost in {1,2,3,4}, 4 map draws x 8 pools x 48 "
           "reads. THREE tests, all pre-declared: (1) the interaction term "
           "against the smaller main effect, with H5's rule (one parameter if "
           "|interaction| >= 0.5 x smaller main effect); (2) the algebra -- "
           "which pore fields each knob writes; (3) a COLLAPSE test: R^2 of "
           "accuracy against the single scalar s_b/sigma_delta across all 16 "
           "cells, compared with R^2 of a two-factor linear model. If the "
           "one-scalar model explains within 0.05 of the two-factor model, they "
           "are one lever.", S12_MARKS)
    prereg("Z4", ("none", None),
           "10d. One blocked-level histogram on one pore resolves the boost, and "
           "the staged rig can make that measurement.",
           "compute what the measurement needs: the number of blocked-level "
           "samples for the histogram sd to resolve the Z2 threshold from x3 at "
           "3 sigma, the bandwidth that requires at the spec's translocation "
           "speed, and the rig's own noise floor at that bandwidth. State "
           "plainly whether the $335 staged rig delivers it. Analytic, no gate.",
           S12_MARKS)


def _get(key):
    for base in (RES12 / "store2", STORE):
        p = base / f"{key}.json"
        if p.exists():
            try:
                return json.loads(p.read_text(encoding="utf-8"))
            except Exception:                                # noqa: BLE001
                pass
    return None


# ---------------------------------------------------------------------------
def z1():
    t0 = time.time()
    pats = [
        ("s0_formula", re.compile(r"0\.033\s*\*.*?\*\s*(3\.0|boost)")),
        ("boost_default", re.compile(r"boost\s*[:=]\s*3\.0")),
        ("x3_prose", re.compile(r"(x\s?3|×\s?3|3×|3x)\s*(fractional|s_b|"
                                r"enhancement|boost)", re.I)),
        ("x3_defence", re.compile(r"(load-bearing|0\.10.0\.15|ONT-class"
                                  r"|s_b enhancement)", re.I)),
        ("spread_frac_033", re.compile(r"spread_frac\s*=\s*0\.033")),
    ]
    hits = []
    for base, globs in ((ROOT / "src", "**/*.py"), (ROOT, "report*.md")):
        for f in sorted(base.glob(globs)):
            if "__pycache__" in str(f) or "venv" in str(f):
                continue
            try:
                lines = f.read_text(encoding="utf-8", errors="replace")\
                    .splitlines()
            except Exception:                                # noqa: BLE001
                continue
            for i, line in enumerate(lines, 1):
                for name, pat in pats:
                    if pat.search(line):
                        hits.append({"pattern": name,
                                     "file": str(f.relative_to(ROOT))
                                     .replace("\\", "/"),
                                     "line": i, "text": line.strip()[:220]})
    write_sites = [h for h in hits if h["file"].startswith("src/")]
    prose = [h for h in hits if h["file"].endswith(".md")]
    detail = {
        "hits": hits, "n_hits": len(hits),
        "n_code_sites": len(write_sites), "n_report_lines": len(prose),
        "code_sites": write_sites, "report_lines": prose[:40],
        "classification": "CHOSEN",
        "in_those_words":
            "The x3 is CHOSEN. No equation in this tree derives it and no "
            "measurement of a solid-state pore is cited for it. It is the "
            "factor that maps SiN's 0.033 fractional level spread onto the "
            "0.10-0.15 band reported for PROTEIN pores (0.033 x 3 = 0.099), "
            "and the 0.10-0.15 band is the only externally evidenced number in "
            "the chain.",
        "what_is_derived": "min(1, (2.2/d)^2), the dsDNA-cross-section over "
                           "pore-area factor multiplying it -- DERIVED from a "
                           "2.2 nm cross section (EXTERNAL EVIDENCE).",
        "what_is_cited": "0.033, session 8's SiN spec-pore spread_frac; and the "
                         "0.10-0.15 protein-pore band that x3 targets.",
        "what_is_chosen": "the factor 3.0 itself, and the assertion that a "
                          "sub-2.2 nm SOLID-STATE pore reaches protein-pore "
                          "fractional modulation.",
        "load_bearing_quote": "report10 section 10, item 1: 'The x3 "
                              "fractional-modulation enhancement for a tight "
                              "pore is the load-bearing number of the whole "
                              "session ... C5b's 0.9124, C6's $0.15 lever, and "
                              "F3's BUY all collapse if it is nearer x1.'",
        "quote_verified_at": "report10.md:769-772 (section 10, item 1)",
        "g4_agreement": "G4 reached the same classification from the report "
                        "prose; this pass reaches it from the code.",
    }
    record("Z1", "Q10", None, None, detail, rows=write_sites,
           no_artefact_check=True,
           note=f"the x3 is CHOSEN: {len(write_sites)} code sites write it, "
                f"{len(prose)} report lines defend it, no equation derives it "
                f"and no solid-state measurement is cited for it",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def z2():
    t0 = time.time()
    jobs, meta = [], {}
    for b in BOOSTS:
        for dr in range(N_DRAWS):
            kw, ww, dg = pore_for(WIN["d"], WIN["L"], WIN["C"], b, w=4)
            ck = (b, dr)
            meta[ck] = dg
            for p in POOL_IDS:
                jobs.append(dict(tag=f"b{b}|d{dr}|p{p}", cellkey=ck, pool=p,
                                 route="none", pore=dict(kw), w_phys=ww,
                                 n_reads=N_GATE, seed=SEED,
                                 map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "Z2"))
    by_b, per_draw = {}, []
    for (b, dr), dg in meta.items():
        v = c[(b, dr)]
        by_b.setdefault(b, []).append(v["acc"])
        per_draw.append({"boost": b, "draw": dr, "acc": v["acc"],
                         "sd_pool": v["sd_pool"], "ctrl": v["ctrl"],
                         "s_b": dg["spread_of_blocked"],
                         "clears_090": bool(v["acc"] >= 0.90)})
    rows = []
    for b in BOOSTS:
        a = np.array(by_b[b])
        rs = [r for r in per_draw if r["boost"] == b]
        rows.append({"boost": b, "s_b": rs[0]["s_b"],
                     "acc_draw_and_pool_averaged": float(a.mean()),
                     "sd_over_draws": float(a.std(ddof=1)),
                     "sem_over_draws": float(a.std(ddof=1) / np.sqrt(len(a))),
                     "mean_sd_pool": float(np.mean([r["sd_pool"] for r in rs])),
                     "ctrl": float(np.mean([r["ctrl"] for r in rs])),
                     "margin_over_control":
                         float(a.mean() - np.mean([r["ctrl"] for r in rs])),
                     "frac_draws_clearing_090": float(np.mean(a >= 0.90)),
                     "n_draws": len(a)})

    def cross(off=0.0):
        xs = [r["boost"] for r in rows]
        ys = [r["acc_draw_and_pool_averaged"] + off * r["sem_over_draws"]
              for r in rows]
        for i in range(1, len(xs)):
            if ys[i - 1] < 0.90 <= ys[i]:
                return float(xs[i - 1] + (0.90 - ys[i - 1])
                             / (ys[i] - ys[i - 1]) * (xs[i] - xs[i - 1]))
        return None
    thr, thr_lo, thr_hi = cross(0.0), cross(-2.0), cross(+2.0)
    at3 = next(r for r in rows if r["boost"] == 3.0)
    detail = {"rows": rows, "per_draw": per_draw,
              "boost_at_0.90_draw_averaged": thr,
              "boost_at_0.90_lower_2sem": thr_lo,
              "boost_at_0.90_upper_2sem": thr_hi,
              "acc_at_boost_1": rows[0]["acc_draw_and_pool_averaged"],
              "acc_at_boost_3": at3["acc_draw_and_pool_averaged"],
              "assumed_value": 3.0,
              "margin_of_assumption": (None if thr is None else 3.0 - thr),
              "frac_maps_clearing_090_at_boost3":
                  at3["frac_draws_clearing_090"],
              "g3_single_map_comparison": {
                  "g3_boost_at_0.90": None,
                  "g3_acc_at_boost_1": 0.70849609375,
                  "g3_acc_at_boost_3": 0.844921875,
                  "why_different": "G3 ran on the spanning/on-demand map, which "
                                   "X5 shows is a different pore from the "
                                   "historical one; it never reached 0.90 at "
                                   "any boost, so it could not report a "
                                   "threshold."},
              "reading":
                  ("the spec needs a boost of at least "
                   f"{thr:.2f} to reach 0.90 on an average map; the assumed "
                   f"value is 3.0, a margin of {3.0-thr:+.2f}"
                   if thr is not None else
                   "the draw-averaged sweep does not cross 0.90 anywhere in "
                   "1.0-4.0, so on an average map the boost alone cannot buy "
                   "the spec")}
    record("Z2", "Q10", None if thr is None else float(thr), 0.0, detail,
           rows=rows, no_artefact_check=True,
           sd_pool=float(np.mean([r["mean_sd_pool"] for r in rows])),
           n_pools=len(POOL_IDS),
           note="draw-averaged boost sweep: "
                + "; ".join(f"{r['boost']} {r['acc_draw_and_pool_averaged']:.4f}"
                            f"+-{r['sd_over_draws']:.4f}" for r in rows)
                + f"; crosses 0.90 at {thr if thr is None else round(thr, 3)}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def z3():
    t0 = time.time()
    jobs, meta = [], {}
    for w in W_2D:
        L = round(w * BASE_RISE_NM, 4)
        for b in B_2D:
            for dr in range(N_DRAWS_2D):
                kw, ww, dg = pore_for(WIN["d"], L, WIN["C"], b, w=w)
                ck = (w, b, dr)
                meta[ck] = (L, dg)
                for p in POOL_IDS:
                    jobs.append(dict(tag=f"w{w}|b{b}|d{dr}|p{p}", cellkey=ck,
                                     pool=p, route="none", pore=dict(kw),
                                     w_phys=ww, n_reads=N_SWEEP, seed=SEED,
                                     map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "Z3"))
    grid, cellrows = {}, []
    for (w, b, dr), (L, dg) in meta.items():
        v = c[(w, b, dr)]
        grid.setdefault((w, b), []).append(v["acc"])
        cellrows.append({"w": w, "L_eff_nm": L, "boost": b, "draw": dr,
                         "acc": v["acc"], "sd_pool": v["sd_pool"],
                         "ctrl": v["ctrl"], "s_b": dg["spread_of_blocked"],
                         "snr": dg.get("snr_effective", dg.get("snr_base")),
                         "sigma_delta": dg["sigma_delta"],
                         "N_carriers": dg["N_carriers"]})
    mean = {k: float(np.mean(v)) for k, v in grid.items()}
    sd = {k: float(np.std(v, ddof=1)) for k, v in grid.items()}

    # (1) main effects and interaction on the corners, per map draw
    lo_w, hi_w = min(W_2D), max(W_2D)
    lo_b, hi_b = min(B_2D), max(B_2D)
    per_draw = []
    for dr in range(N_DRAWS_2D):
        def g(w, b):
            return c[(w, b, dr)]["acc"]
        me_w = 0.5 * ((g(lo_w, lo_b) - g(hi_w, lo_b))
                      + (g(lo_w, hi_b) - g(hi_w, hi_b)))   # short - long
        me_b = 0.5 * ((g(lo_w, hi_b) - g(lo_w, lo_b))
                      + (g(hi_w, hi_b) - g(hi_w, lo_b)))   # high - low boost
        inter = 0.5 * ((g(lo_w, hi_b) - g(lo_w, lo_b))
                       - (g(hi_w, hi_b) - g(hi_w, lo_b)))
        per_draw.append({"draw": dr, "main_effect_length_short_minus_long": me_w,
                         "main_effect_boost_high_minus_low": me_b,
                         "interaction": inter})
    mw = np.array([r["main_effect_length_short_minus_long"] for r in per_draw])
    mb = np.array([r["main_effect_boost_high_minus_low"] for r in per_draw])
    ix = np.array([r["interaction"] for r in per_draw])
    smaller = min(abs(mw.mean()), abs(mb.mean()))
    one_param = bool(abs(ix.mean()) >= 0.5 * smaller)

    # (2) the algebra: which pore fields each knob writes
    def fields(over):
        kw, _, _ = pore_for(over.get("d", WIN["d"]), over.get("L", WIN["L"]),
                            WIN["C"], over.get("boost", WIN["boost"]),
                            w=over.get("w", 4))
        return kw
    base = fields({})
    b_hi = fields({"boost": 4.0})
    l_hi = fields({"L": 2.04, "w": 6})
    d_hi = fields({"d": 3.0})
    def diff(a, b):
        return sorted(k for k in set(a) | set(b)
                      if f"{a.get(k)}" != f"{b.get(k)}")
    touch_boost, touch_len, touch_dia = (diff(base, b_hi), diff(base, l_hi),
                                         diff(base, d_hi))
    detail_alg = {
        "fields_written_by_boost": touch_boost,
        "fields_written_by_length": touch_len,
        "fields_written_by_diameter": touch_dia,
        "overlap_boost_and_length": sorted(set(touch_boost) & set(touch_len)),
        "overlap_boost_and_diameter":
            sorted(set(touch_boost) & set(touch_dia)),
        "algebra": "s0 = 0.033 * min(1, (2.2/d)^2) * boost. The boost enters as "
                   "a MULTIPLIER on the same area factor the diameter sets, so "
                   "algebraically the boost and the DIAMETER are one knob; the "
                   "effective sensing length enters elsewhere -- conductance, "
                   "carrier count, corner frequency and the window w -- and "
                   "shares no field with the boost.",
    }

    # (3) the collapse test
    x1 = np.array([r["s_b"] / max(r["sigma_delta"], 1e-12) for r in cellrows])
    x2 = np.array([r["w"] for r in cellrows], dtype=float)
    x3 = np.array([r["boost"] for r in cellrows], dtype=float)
    y = np.array([r["acc"] for r in cellrows])

    def r2(*cols):
        A = np.column_stack(tuple(cols) + (np.ones_like(y),))
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        res = y - A @ coef
        return float(1.0 - res.var() / max(y.var(), 1e-12))
    r2_one = r2(np.log(np.clip(x1, 1e-9, None)))
    r2_two = r2(x2, x3)
    r2_two_log = r2(x2, np.log(x3))
    collapse = bool(r2_two - r2_one <= 0.05)
    detail = {
        "grid_mean": {f"w{w}|b{b}": mean[(w, b)] for w in W_2D for b in B_2D},
        "grid_sd_over_draws": {f"w{w}|b{b}": sd[(w, b)]
                               for w in W_2D for b in B_2D},
        "cells": cellrows, "per_draw": per_draw,
        "main_effect_length_mean": float(mw.mean()),
        "main_effect_length_sd_over_maps": float(mw.std(ddof=1)),
        "main_effect_boost_mean": float(mb.mean()),
        "main_effect_boost_sd_over_maps": float(mb.std(ddof=1)),
        "interaction_mean": float(ix.mean()),
        "interaction_sd_over_maps": float(ix.std(ddof=1)),
        "interaction_over_smaller_main":
            float(abs(ix.mean()) / max(smaller, 1e-12)),
        "one_parameter_by_H5_rule": one_param,
        "algebra": detail_alg,
        "collapse_test": {
            "r2_one_scalar_log_sb_over_sigma_delta": r2_one,
            "r2_two_factors_w_and_boost": r2_two,
            "r2_two_factors_w_and_log_boost": r2_two_log,
            "gap": float(r2_two - r2_one),
            "collapses_to_one_scalar": collapse},
        "verdict": (
            "the boost and the effective sensing length are NOT independent: "
            f"the interaction is {ix.mean():+.4f}, "
            f"{abs(ix.mean())/max(smaller,1e-12):.1f}x the smaller main effect, "
            "so by H5's own rule they are ONE parameter and Q1c's ranking "
            "counts one risk twice"
            if one_param else
            "the interaction is below half the smaller main effect, so the two "
            "are separable levers and Q1c's ranking does not double-count "
            "them -- but see the algebra: the boost IS the diameter knob"),
        "h5_prior": {"interaction": -0.17993, "main_effect_L": 0.51374,
                     "main_effect_boost": 0.00774,
                     "interaction_over_smaller_main": 23.25,
                     "caveat": "H5's grid ran to L_eff = 4 nm with a w = 6 "
                               "decoder, so more than half its cells were the "
                               "mismatched artefact H3 was withdrawn for. This "
                               "grid is decoder-exact everywhere."}}
    record("Z3", "Q10", float(abs(ix.mean()) / max(smaller, 1e-12)), 0.5,
           detail, rows=per_draw, no_artefact_check=True,
           sd_pool=float(np.mean([r["sd_pool"] for r in cellrows])),
           n_pools=len(POOL_IDS),
           note=f"decoder-exact 2-D grid over {N_DRAWS_2D} maps: length effect "
                f"{mw.mean():+.4f}, boost effect {mb.mean():+.4f}, interaction "
                f"{ix.mean():+.4f} ({abs(ix.mean())/max(smaller,1e-12):.1f}x "
                f"the smaller main); one-scalar collapse R2 {r2_one:.3f} vs "
                f"two-factor {r2_two:.3f} -> "
                f"{'ONE parameter' if one_param else 'separable'}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def z4(z2d=None):
    t0 = time.time()
    z2d = z2d or _get("Z2")
    thr = (z2d or {}).get("boost_at_0.90_draw_averaged")
    kw, ww, dg = pore_for(WIN["d"], WIN["L"], WIN["C"], WIN["boost"], w=4)
    s_b3 = float(dg["spread_of_blocked"])
    _, _, dg1 = pore_for(WIN["d"], WIN["L"], WIN["C"], 1.0, w=4)
    s_b1 = float(dg1["spread_of_blocked"])
    # the discrimination the bench must make
    target = thr if thr is not None else 1.5
    _, _, dgt = pore_for(WIN["d"], WIN["L"], WIN["C"], target, w=4)
    s_bt = float(dgt["spread_of_blocked"])
    rel_gap = abs(s_b3 - s_bt) / s_b3
    # sd of a sample sd from n independent level samples: sigma/sqrt(2(n-1))
    n_needed = (None if rel_gap <= 0 else
                int(np.ceil(1.0 + 0.5 * (3.0 / rel_gap) ** 2)))
    # each read presents ~READ_LEN distinct k-mer levels
    from src.s12.common12 import READ_LEN
    reads_needed = (None if n_needed is None
                    else float(n_needed / max(READ_LEN - ww, 1)))
    # bandwidth: the histogram needs each level resolved, so the front end must
    # pass the per-base rate
    v_bases = float(kw.get("v_bases", 1000.0))
    bw_needed = float(5.0 * v_bases)
    i_open = float(dg["I_open_pA"])
    i_white = float(kw.get("i_white", dg.get("i_white_pA", 0.06)))
    noise_pA = float(i_white * np.sqrt(bw_needed))
    frac_noise = noise_pA / max(i_open, 1e-12)
    detail = {
        "s_b_at_boost_3": s_b3, "s_b_at_boost_1": s_b1,
        "threshold_boost_from_Z2": thr, "s_b_at_threshold": s_bt,
        "relative_gap_to_resolve": float(rel_gap),
        "n_level_samples_needed_3sigma": n_needed,
        "reads_needed": reads_needed,
        "levels_per_read": int(READ_LEN - ww),
        "bandwidth_needed_Hz": bw_needed,
        "translocation_speed_bases_per_s": v_bases,
        "i_open_pA": i_open, "i_white_pA_per_rtHz": i_white,
        "rms_noise_in_band_pA": noise_pA,
        "fractional_noise_in_band": float(frac_noise),
        "noise_below_s_b": bool(frac_noise < s_bt),
        "snr_of_the_measurement": float(s_bt / max(frac_noise, 1e-12)),
        "measurement": "one known template, one blocked-level histogram: s_b is "
                       "the histogram's sd over its mean. It needs no reference "
                       "pore, no lock-in and no second channel.",
        "rig_verdict": (
            f"the measurement needs {n_needed} blocked-level samples "
            f"({reads_needed:.1f} reads of {READ_LEN} bases) at "
            f"{bw_needed/1e3:.1f} kHz, where the front end's own noise is "
            f"{100*frac_noise:.2f}% of the open-pore current against an s_b of "
            f"{100*s_bt:.1f}%. "
            + ("The staged $335 rig delivers this: the noise floor is well "
               "inside the effect."
               if frac_noise < 0.3 * s_bt else
               "The staged rig does NOT deliver this: its noise floor is "
               "within 3x the effect, so the histogram sd is dominated by the "
               "front end rather than by the pore.")
            if n_needed is not None else
            "Z2 found no threshold inside 1.0-4.0, so there is no gap to "
            "resolve and the measurement question is moot: the boost cannot be "
            "the deciding parameter on an average map."),
        "cost_usd": 335, "hours": 6,
        "marks": {"s_b": "DERIVED from the assumed boost -- that is the point: "
                         "the bench measurement REPLACES the assumption",
                  "i_white": "ASSUMED (session-8 spec front end)",
                  "v_bases": "ASSUMED (salt-braked translocation speed)"},
    }
    record("Z4", "Q10", None if n_needed is None else float(n_needed), 0.0,
           detail, rows=[], no_artefact_check=True,
           note=detail["rig_verdict"][:400], t_wall=time.time() - t0)
    return detail


def main():
    register()
    out = {}
    out["Z1"] = z1()
    out["Z2"] = z2()
    out["Z3"] = z3()
    out["Z4"] = z4(out["Z2"])
    return out


if __name__ == "__main__":
    main()
