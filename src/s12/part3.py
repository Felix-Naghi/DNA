"""PART 3 -- COHERENT ABLATION AND THE REAL COST DRIVER.

The BUY has been framed as "$20 of salt and thin membranes dominates every
stratum". Session 11's ablation does not show that: removing the thin sensing
length cost 0.554, removing high salt 0.474, removing the s_b x3 boost 0.431 --
three roughly equal factors, one of which is an unverified assumption. And
those arms were one-at-a-time around a single winner, so they measure the
factor PLUS every interaction it has with the rest of the winner, and two of
them did not beat their own shuffled controls.

G0  control: does the spanning constriction profile (Part 4b) move the
    session-10 baseline? If it does, nothing below is comparable to C5b.
G1  full factorial over the four factors, every arm a coherent pore, every
    cell averaged over 8 pools at 96 reads. Main effects AND interactions,
    with the effects computed PER POOL so the error bar on an effect is
    paired and the pool component cancels.
G2  the question that decides the BUY story: cheap factor or hard factor.
G3  the s_b boost sweep, 1.0 -> 4.0, and the boost at which the spec falls
    below 0.90.
G4  where the x3 came from.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import itertools
import time

import numpy as np

from src.s11.part1 import win_pore
from src.s12.coherent import cells, coherent_pore, run
from src.s12.common12 import (POOL_IDS, RES12, S12_MARKS, SEED, log, prereg,
                              record, write_json)

N_GATE = 96
D_LEVELS = [1.5, 5.0]
L_LEVELS = [1.4, 2.0, 3.4]          # w = 4, 6, 10 -- 10 is decoder-mismatched
C_LEVELS = [1.0, 4.0]
B_LEVELS = [1.0, 3.0]
L_MATCHED = [1.4, 2.0]
BOOSTS = [1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.5, 4.0]
WIN = dict(d=1.5, L=1.4, C=4.0, boost=3.0)


def register():
    prereg("G0", ("le", 0.02),
           "Part 4b's spanning constriction profile (sd = w/4 bases instead of "
           "a fixed 0.9) and the table-free on-demand level function do not "
           "move the session-10 baseline at w = 4, so every number in Parts 3 "
           "and 4 stays comparable with C5b's 0.9097.",
           "metric = |acc(spanning profile, on-demand levels) - acc(session-10 "
           "path)| for the C5b winner (d=1.5, L_eff=1.4, 4 M, boost 3) at 96 "
           "reads over 8 pools. Gate 0.02. Control = 0.02, the same tolerance, "
           "so the row is scored against something it can beat. If this FAILS, "
           "Parts 3 and 4 are measured on a different pore from session 10 and "
           "must be re-anchored rather than compared.", S12_MARKS)
    prereg("G1", ("none", None),
           "Report10's 'length is close to neutral; concentration is the real "
           "lever' is an artefact of the fixed-width profile, and the four "
           "factors are NOT of roughly equal weight once each arm is a "
           "coherent pore and each effect is measured across the other three "
           "rather than around one winner.",
           "full factorial over d in {1.5, 5.0} nm, L_eff in {1.4, 2.0, 3.4} "
           "nm, C in {1, 4} M, boost in {1, 3}: 24 coherent arms x 8 pools at "
           "96 reads. Main effects and all 2-way interactions computed PER "
           "POOL, then averaged, so the error bar on an effect is paired. "
           "Main effects reported on the decoder-MATCHED L_eff pair {1.4, 2.0} "
           "and the mismatched 3.4 nm level reported separately. Every row "
           "carries physical / tia_ok / beats_control; a row failing any of "
           "them is NOT A RESULT. No gate -- the deliverable is the "
           "decomposition.", S12_MARKS)
    prereg("G2", ("none", None),
           "THE BUY-STORY QUESTION. Is the dominant factor the cheap one "
           "(salt, ~$0.15) or the hard one (a sub-2 nm pore with a short "
           "constriction)?",
           "compare |main effect of C| against |main effect of d| and |main "
           "effect of L_eff|, each with its paired 8-pool sem, and against "
           "the combined geometry effect (d and L_eff moved together). State "
           "which is larger and by how many sem. If geometry dominates, say "
           "plainly that the '$20 fix' framing is wrong. No gate -- the "
           "deliverable is the comparison and the number.", S12_MARKS)
    prereg("G3", ("none", None),
           "The x3 s_b boost is ASSUMED and is report10's stated load-bearing "
           "risk. The spec's dependence on it is a threshold, not a slope.",
           "sweep boost 1.0 -> 4.0 at the winning geometry (d=1.5, L_eff=1.4, "
           "4 M), 96 reads x 8 pools. DELIVERABLE: the interpolated boost at "
           "which pool-averaged accuracy crosses 0.90, with the crossing "
           "bracketed by the +-1 sem_pool envelope. Control = the shuffled "
           "control at each point. No gate -- the deliverable is the "
           "threshold.", S12_MARKS)
    prereg("G4", ("none", None),
           "Provenance of the x3: derived, cited, or chosen.",
           "trace the literal to its first appearance in the code and to the "
           "sentence in the reports that justifies it, and mark it. No gate.",
           S12_MARKS)


# ---------------------------------------------------------------------------
def g0():
    t0 = time.time()
    kw_c, w_phys, dg = coherent_pore(WIN["d"], WIN["L"], WIN["C"],
                                     WIN["boost"])
    kw_s10, _ = win_pore()
    jobs = []
    for pid in POOL_IDS:
        jobs.append(dict(tag=f"span|p{pid}", cellkey="spanning", pool=pid,
                         route="none", pore=dict(kw_c), w_phys=w_phys,
                         spanning=True, n_reads=N_GATE, seed=SEED))
        jobs.append(dict(tag=f"s10|p{pid}", cellkey="session10", pool=pid,
                         route="none", pore=dict(kw_s10), w_phys=4,
                         spanning=False, n_reads=N_GATE, seed=SEED))
    c = cells(run(jobs, "G0"))
    d = abs(c["spanning"]["acc"] - c["session10"]["acc"])
    detail = {"spanning": c["spanning"], "session10": c["session10"],
              "abs_delta": d,
              "delta_in_sem": float(d / max(np.hypot(
                  c["spanning"]["sem_pool"], c["session10"]["sem_pool"]),
                  1e-9)),
              "pore_kwargs_identical": bool(
                  {k: v for k, v in kw_c.items() if k != "w"}
                  == {k: v for k, v in kw_s10.items() if k != "w"}),
              "profile_sd_bases_at_w4": dg["profile_sd_bases"],
              "session10_profile_sd_bases": 0.9,
              "report11_P1f_headline": 0.9097}
    record("G0", "3", d, 0.02, detail, lower_is_better=True,
           no_artefact_check=True, sd_pool=c["spanning"]["sd_pool"],
           n_pools=len(POOL_IDS),
           note=f"spanning profile + on-demand levels {c['spanning']['acc']:.4f}"
                f" +-{c['spanning']['sem_pool']:.4f} vs session-10 path "
                f"{c['session10']['acc']:.4f} +-"
                f"{c['session10']['sem_pool']:.4f}; |delta| {d:.4f}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _factorial_jobs(levels_L):
    jobs, meta = [], {}
    for d, L, C, b in itertools.product(D_LEVELS, levels_L, C_LEVELS,
                                        B_LEVELS):
        kw, w_phys, dg = coherent_pore(d, L, C, b)
        key = (d, L, C, b)
        meta[key] = dg
        for pid in POOL_IDS:
            jobs.append(dict(tag=f"d{d}|L{L}|C{C}|b{b}|p{pid}", cellkey=key,
                             pool=pid, route="none", pore=dict(kw),
                             w_phys=w_phys, spanning=True, n_reads=N_GATE,
                             seed=SEED))
    return jobs, meta


def _per_pool_table(rows):
    """{(d,L,C,b): {pool: acc}}"""
    t = {}
    for x in rows:
        t.setdefault(x["cellkey"], {})[x["pool"]] = x["acc"]
    return t


def _main_effect(tab, axis, lo, hi, levels_L):
    """Per-pool main effect of one factor: mean over all other factor
    combinations of (acc at hi - acc at lo). Returns (mean, sd_over_pools)."""
    idx = {"d": 0, "L": 1, "C": 2, "b": 3}[axis]
    grids = {"d": D_LEVELS, "L": levels_L, "C": C_LEVELS, "b": B_LEVELS}
    others = [k for k in ("d", "L", "C", "b") if k != axis]
    per_pool = []
    for p in POOL_IDS:
        diffs = []
        for combo in itertools.product(*[grids[k] for k in others]):
            key_lo, key_hi = [None] * 4, [None] * 4
            key_lo[idx], key_hi[idx] = lo, hi
            for k, v in zip(others, combo):
                key_lo[{"d": 0, "L": 1, "C": 2, "b": 3}[k]] = v
                key_hi[{"d": 0, "L": 1, "C": 2, "b": 3}[k]] = v
            diffs.append(tab[tuple(key_hi)][p] - tab[tuple(key_lo)][p])
        per_pool.append(float(np.mean(diffs)))
    a = np.array(per_pool)
    return float(a.mean()), float(a.std(ddof=1)), float(
        a.std(ddof=1) / np.sqrt(len(a)))


def _interaction(tab, ax1, ax2, lv, levels_L):
    i1 = {"d": 0, "L": 1, "C": 2, "b": 3}[ax1]
    i2 = {"d": 0, "L": 1, "C": 2, "b": 3}[ax2]
    grids = {"d": D_LEVELS, "L": levels_L, "C": C_LEVELS, "b": B_LEVELS}
    others = [k for k in ("d", "L", "C", "b") if k not in (ax1, ax2)]
    per_pool = []
    for p in POOL_IDS:
        vals = []
        for combo in itertools.product(*[grids[k] for k in others]):
            def key(v1, v2):
                k = [None] * 4
                k[i1], k[i2] = v1, v2
                for kk, vv in zip(others, combo):
                    k[{"d": 0, "L": 1, "C": 2, "b": 3}[kk]] = vv
                return tuple(k)
            a = tab[key(lv[ax1][1], lv[ax2][1])][p]
            b = tab[key(lv[ax1][0], lv[ax2][1])][p]
            c = tab[key(lv[ax1][1], lv[ax2][0])][p]
            d = tab[key(lv[ax1][0], lv[ax2][0])][p]
            vals.append(0.5 * ((a - b) - (c - d)))
        per_pool.append(float(np.mean(vals)))
    a = np.array(per_pool)
    return float(a.mean()), float(a.std(ddof=1) / np.sqrt(len(a)))


def g1():
    t0 = time.time()
    jobs, meta = _factorial_jobs(L_LEVELS)
    rows_raw = run(jobs, "G1")
    c = cells(rows_raw)
    tab = _per_pool_table(rows_raw)
    cellrows = []
    for key, v in sorted(c.items()):
        d, L, C, b = key
        dg = meta[key]
        cellrows.append({
            "d_nm": d, "L_eff_nm": L, "c_molar": C, "boost": b,
            "w_phys": dg["w_phys"], "w_dec": dg["w_dec"],
            "decoder_matched": dg["decoder_matched"],
            "blockade": dg["blockade"], "s_b": dg["spread_of_blocked"],
            "N_carriers": dg["N_carriers"], "I_open_pA": dg["I_open_pA"],
            "f_c_Hz": dg["f_c_Hz"], "sigma_delta": dg["sigma_delta"],
            "acc": v["acc"], "sd_pool": v["sd_pool"],
            "sem_pool": v["sem_pool"], "ctrl": v["ctrl"],
            "physical": v["physical"], "beats_control": v["beats_control"],
            "tia_ok": not dg["tia_saturated"],
            "is_a_result": bool(v["physical"] and v["beats_control"]
                                and not dg["tia_saturated"])})

    lv = {"d": (5.0, 1.5), "L": (2.0, 1.4), "C": (1.0, 4.0), "b": (1.0, 3.0)}
    # each tuple is (the "off" level, the "on" level): effects are reported as
    # "what turning this factor ON buys", so a positive number = worth having.
    eff = {}
    for ax, (lo, hi) in lv.items():
        m, sd, sem = _main_effect(tab, ax, lo, hi, L_MATCHED)
        eff[ax] = {"lo": lo, "hi": hi, "effect": m, "sd_over_pools": sd,
                   "sem_pool": sem, "levels_L_used": L_MATCHED}
    # the same for the long, decoder-mismatched sensing length
    long_L = max(L_LEVELS)
    m, sd, sem = _main_effect(tab, "L", long_L, 1.4, [1.4, long_L])
    eff[f"L_vs_{long_L}nm"] = {"lo": long_L, "hi": 1.4, "effect": m,
                         "sd_over_pools": sd, "sem_pool": sem,
                         "decoder_mismatched": True,
                         "caveat": "the 3.4 nm arm decodes at w=6 against a "
                                   "w=10 signal, so this is a LOWER bound on "
                                   "what a trained basecaller could do"}
    inter = {}
    for a1, a2 in itertools.combinations(("d", "L", "C", "b"), 2):
        m, sem = _interaction(tab, a1, a2, lv, L_MATCHED)
        inter[f"{a1}x{a2}"] = {"interaction": m, "sem_pool": sem}

    detail = {"cells": cellrows, "main_effects": eff, "interactions": inter,
              "n_cells": len(cellrows),
              "n_not_a_result": sum(1 for r in cellrows
                                    if not r["is_a_result"]),
              "levels": {"d": D_LEVELS, "L_eff": L_LEVELS, "C": C_LEVELS,
                         "boost": B_LEVELS},
              "convention": "effects are stated as what turning the factor ON "
                            "buys: d 5.0->1.5 nm, L_eff 2.0->1.4 nm, C 1->4 M, "
                            "boost 1->3"}
    record("G1", "3", None, None, detail, rows=cellrows,
           n_pools=len(POOL_IDS),
           note="; ".join(f"{k} {v['effect']:+.4f}+-{v['sem_pool']:.4f}"
                          for k, v in eff.items()),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def g2(g1d):
    t0 = time.time()
    e = g1d["main_effects"]
    salt = e["C"]
    dia = e["d"]
    leng = e["L"]
    leng_long = next(v for k, v in e.items() if k.startswith("L_vs_"))
    # geometry as one knob: d and L_eff moved together, per pool
    geom_effect = dia["effect"] + leng["effect"]
    geom_sem = float(np.hypot(dia["sem_pool"], leng["sem_pool"]))
    ranking = sorted(
        [("salt 1 -> 4 M ($0.15)", salt["effect"], salt["sem_pool"], "cheap"),
         ("pore diameter 5.0 -> 1.5 nm", dia["effect"], dia["sem_pool"],
          "hard"),
         ("sensing length 2.0 -> 1.4 nm", leng["effect"], leng["sem_pool"],
          "hard"),
         (f"sensing length {leng_long['lo']} -> 1.4 nm", leng_long["effect"],
          leng_long["sem_pool"], "hard"),
         ("s_b boost 1 -> 3 (ASSUMED)", e["b"]["effect"], e["b"]["sem_pool"],
          "assumption")],
        key=lambda z: -z[1])
    top = ranking[0]
    sep = (top[1] - ranking[1][1]) / max(np.hypot(top[2], ranking[1][2]), 1e-9)
    detail = {"ranking": [{"factor": a, "effect": b, "sem_pool": c,
                           "class": d} for a, b, c, d in ranking],
              "dominant": top[0], "dominant_class": top[3],
              "dominant_effect": top[1], "dominant_sem": top[2],
              "separation_from_second_in_sem": float(sep),
              "salt_effect": salt["effect"], "salt_sem": salt["sem_pool"],
              "geometry_effect_d_and_L_together": geom_effect,
              "geometry_sem": geom_sem,
              "geometry_over_salt": float(geom_effect
                                          / max(salt["effect"], 1e-9)),
              "twenty_dollar_framing_holds":
                  bool(salt["effect"] >= geom_effect)}
    record("G2", "3", None, None, detail,
           rows=detail["ranking"], n_pools=len(POOL_IDS),
           note=f"dominant factor: {top[0]} at {top[1]:+.4f}+-{top[2]:.4f} "
                f"({top[3]}), {sep:.1f} sem clear of the second; salt "
                f"{salt['effect']:+.4f}, geometry (d and L_eff together) "
                f"{geom_effect:+.4f}; '$20 fix' framing holds: "
                f"{detail['twenty_dollar_framing_holds']}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def g3():
    t0 = time.time()
    jobs = []
    for b in BOOSTS:
        kw, w_phys, _ = coherent_pore(WIN["d"], WIN["L"], WIN["C"], b)
        for pid in POOL_IDS:
            jobs.append(dict(tag=f"b{b}|p{pid}", cellkey=b, pool=pid,
                             route="none", pore=dict(kw), w_phys=w_phys,
                             spanning=True, n_reads=N_GATE, seed=SEED))
    c = cells(run(jobs, "G3"))
    rows = []
    for b in BOOSTS:
        v = c[b]
        _, _, dg = coherent_pore(WIN["d"], WIN["L"], WIN["C"], b)
        rows.append({"boost": b, "s_b": dg["spread_of_blocked"],
                     "acc": v["acc"], "sd_pool": v["sd_pool"],
                     "sem_pool": v["sem_pool"], "ctrl": v["ctrl"],
                     "beats_control": v["beats_control"]})

    def cross(key, off=0.0):
        prev = None
        for r in rows:
            y = r[key] + off * r["sem_pool"]
            if prev is not None and prev[1] < 0.90 <= y:
                x0, y0 = prev
                return float(x0 + (0.90 - y0) / max(y - y0, 1e-12)
                             * (r["boost"] - x0))
            prev = (r["boost"], y)
        return None

    thr = cross("acc")
    detail = {"rows": rows, "boost_at_0.90": thr,
              "boost_at_0.90_optimistic_plus1sem": cross("acc", +1.0),
              "boost_at_0.90_pessimistic_minus1sem": cross("acc", -1.0),
              "assumed_value_in_report10": 3.0,
              "acc_at_boost_1": rows[0]["acc"],
              "acc_at_boost_3": next(r["acc"] for r in rows
                                     if r["boost"] == 3.0),
              "margin_of_assumption": (None if thr is None else 3.0 - thr)}
    record("G3", "3", thr, 0.0, detail, rows=rows, n_pools=len(POOL_IDS),
           no_artefact_check=True,
           note=f"pool-averaged accuracy crosses 0.90 at boost = "
                f"{thr if thr is None else round(thr, 3)} "
                f"(+-1 sem_pool: {cross('acc', -1.0)} .. "
                f"{cross('acc', +1.0)}); report10 assumes 3.0",
           t_wall=time.time() - t0)
    return detail


def g4():
    t0 = time.time()
    detail = {
        "literal": "s0 = 0.033 * min(1.0, (2.2 / d) ** 2) * 3.0",
        "first_appearance": "src/s10/partC.py:324 (in c4c5, the WITHDRAWN "
                            "experiment), then carried unchanged into "
                            "src/s10/partC2.py:81 (c4b) and :123 (c5b), which "
                            "produced the 0.9124 headline",
        "components": {
            "0.033": "the session-8 spec pore's `spread_frac`, i.e. the k-mer "
                     "level spread of a solid-state SiN pore as a fraction of "
                     "the reference current. EXTERNAL EVIDENCE via session 8's "
                     "D4 spec; carried unchanged since.",
            "min(1, (2.2/d)^2)": "DERIVED -- dsDNA cross-section (2.2 nm, "
                                 "EXTERNAL EVIDENCE) over pore area, capped at "
                                 "1 for a pore the DNA fills.",
            "3.0": "CHOSEN. Not derived from any equation in the tree and not "
                   "cited to a measurement of a solid-state pore. Report10 "
                   "section 10.1 states its purpose: it asserts that a "
                   "sub-2.2 nm solid-state pore reaches ONT-class fractional "
                   "modulation of 0.10-0.15. That 0.10-0.15 band is EXTERNAL "
                   "EVIDENCE for PROTEIN pores; applying it to solid state is "
                   "the extrapolation, and 3.0 is the factor that makes "
                   "0.033 land inside it (0.033 x 3 = 0.099).",
        },
        "mark": "ASSUMED (chosen to hit a target, calibrated not measured)",
        "report10_own_words": "report10 section 10.1: 'The x3 fractional-"
                              "modulation enhancement for a tight pore is the "
                              "load-bearing number of the whole session ... "
                              "C5b's 0.9124, C6's $0.15 lever, and F3's BUY "
                              "all collapse if it is nearer x1.'",
        "what_would_measure_it": "one template, one blocked-level histogram on "
                                 "the actual pore: s_b is its sd over its "
                                 "mean. $295, 6 h -- report10 falsification "
                                 "item 2, unchanged.",
    }
    record("G4", "3", None, None, detail,
           note="the x3 is CHOSEN, not derived or cited: it is the factor that "
                "maps SiN's 0.033 onto the protein-pore 0.10-0.15 band",
           t_wall=time.time() - t0)
    return detail


def main():
    register()
    out = {}
    out["G0"] = g0()
    out["G1"] = g1()
    out["G2"] = g2(out["G1"])
    out["G3"] = g3()
    out["G4"] = g4()
    write_json(RES12 / "part3_summary.json", out)
    log("Part 3 complete")
    return out


if __name__ == "__main__":
    main()
