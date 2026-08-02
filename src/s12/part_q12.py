"""Q12 -- EXPLAIN G0 MECHANICALLY, OR WITHDRAW THE HEADLINE.

WHERE THIS PICKS UP. G0 measured |0.9097 - 0.8449| = 0.0647 between the
session-10 path and the session-12 path and FAILED its own 0.02 gate. X5
pre-registered the LEVEL-MAP DRAW as the cause and measured a draw sd of
0.0031, an order of magnitude too small; W2 held the map fixed at s10 draw 0
and the two paths still differed; W5 names one field -- the blockade clip -- and
tests it. None of that is yet a LEDGER: a gap is only explained when the
intermediate configurations between the two endpoints have been scored and the
per-step deltas sum to the gap.

B1 is that ledger. It diffs the two endpoint configurations FIELD BY FIELD in
code rather than by reading the two files, flips one field at a time, scores
each intermediate over 8 pools at 96 reads on the SAME level-map draw the
historical number lives on, and then walks the cumulative ladder from the
session-12 endpoint to the session-10 endpoint. Two things have to hold for the
gap to count as explained:

  * the cumulative ladder ENDS on the historical 0.9097 (that is the closure
    check -- if it does not, an input differs that the diff did not see), and
  * the one-at-a-time deltas SUM to the gap to within the interaction residual,
    which is reported rather than hidden.

B2 classifies each contributing cause LEGITIMATE / ARTEFACT / DIFFERENT-PORE,
which is the classification that decides whether the project has a result.

B3 re-runs the draw sweep at whichever endpoint B1 says is the defensible one
and reports the corrected draw mean, its sd, and the FRACTION OF DRAWS CLEARING
0.90 -- the fabrication lottery, which is the real buy gate.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s11.part1 import win_pore
from src.s12.coh2 import cells, map_spec, pore_for, run2
from src.s12.common12 import (POOL_IDS, RAW12, S12_MARKS, SEED, log, prereg,
                              record)

N_GATE = 96
N_DRAWS = 12
WIN = dict(d=1.5, L=1.4, C=4.0, boost=3.0)
HEADLINE_OLD = 0.9097
G0_GAP = 0.0647

# Fields that are not pore physics and must not enter the diff as if they were.
_SKIP = {"w"}


# ---------------------------------------------------------------------------
def _log_the_inventory() -> None:
    """Q12a. The COMPLETE list of stochastic and structural inputs that could
    differ between the two paths, written to disk BEFORE any of them is tested,
    so the bisection cannot be accused of having enumerated only what it found.
    """
    from src.s12.common12 import RES12, write_json
    p = RES12 / "q12a_input_inventory.json"
    if p.exists():
        return
    s12, s10, dg12, dg10 = _endpoints()
    diffs = {f["input"]: {"s12": f["s12"], "s10": f["s10"]}
             for f in _diff(s12, s10)}
    write_json(p, {
        "t": time.strftime("%Y-%m-%d %H:%M:%S"),
        "written_before_any_rung_ran": True,
        "candidate_inputs": [
            {"input": "level-map DRAW (eps)", "differs": "no on the ladder "
             "(both rungs draw 0); yes between G0's two arms, where the "
             "session-12 arm used the counter-hash on-demand generator",
             "measured_by": "X5a (sd 0.0031 over 12 draws), W2, B3"},
            {"input": "level-map POSITION WEIGHTING (constriction profile "
             "spread in bases)", "differs": "yes: 0.9 fixed vs w/4 spanning",
             "measured_by": "B1 rung map.spread_bases, H4, H4b"},
            {"input": "blockade convention (clip before or after halving)",
             "differs": "yes: 0.50 vs 0.95", "measured_by": "B1 rung "
             "pore.blockade, W5, W5b, W6"},
            {"input": "s0 / s_b enhancement", "differs": "no (both "
             "0.033 x min(1,(2.2/d)^2) x boost)", "measured_by": "Z1, Z2"},
            {"input": "molecule pool", "differs": "no (8 fixed integer-seeded "
             "pools on both)", "measured_by": "V1 (sd_pool), A2"},
            {"input": "channel seed", "differs": "no (1337 on both)",
             "measured_by": "V1 (sd_seed)"},
            {"input": "read length", "differs": "no (200 bases)",
             "measured_by": "pool construction, fixed"},
            {"input": "read count", "differs": "no (96 on both)",
             "measured_by": "V1 read-count sweep"},
            {"input": "decoder window w / decoder-exactness",
             "differs": "no (w = w_phys = 4 on both; the map path refuses a "
             "mismatched window)", "measured_by": "W0, H3 withdrawal"},
            {"input": "level-table generation CALL SITE",
             "differs": "yes in G0 (levels.level_table vs "
             "geom11.levels_ondemand); no on the ladder, which puts both "
             "endpoints through coh2.map_table",
             "measured_by": "W0 equivalence check, B1 endpoint offset"},
            {"input": "level standardisation / normalisation",
             "differs": "no (both zero-mean unit-variance; the 1e-12 epsilon "
             "difference is 2.5e-12 per level)", "measured_by": "W0"},
            {"input": "i_open, i_white, f_c, spread_frac, v_bases, f_sample, "
             "dwell_cv, motion, nc_block_exp, spread_ref, mult_frac, alpha",
             "differs": "no -- verified field by field in code",
             "measured_by": "B1 field diff"},
            {"input": "route / reference channel", "differs": "no (none)",
             "measured_by": "B1 job construction"},
            {"input": "n_consensus / re-reads", "differs": "no (1 on both)",
             "measured_by": "N1, R1"},
        ],
        "fields_that_actually_differ": diffs,
        "diag_s12": dg12, "diag_s10": dg10})
    log(f"    [Q12a] input inventory written to {p.name}: "
        f"{sorted(diffs)} differ")


def register() -> None:
    _log_the_inventory()
    prereg("B1", ("le", 0.005),
           "G0's 0.0647 is the sum of a SMALL NUMBER OF NAMED INPUT "
           "DIFFERENCES, not an unexplained discrepancy. Transforming the "
           "session-12 configuration into the session-10 configuration one "
           "input at a time closes the gap, and the cumulative ladder lands on "
           "the historical 0.9097.",
           "metric = |accuracy of the FINAL rung of the cumulative ladder "
           "(every differing input set to its session-10 value, s10 level-map "
           "draw 0, 8 pools x 96 reads) - 0.9097|. Gate 0.005: the ladder must "
           "CLOSE on the historical number, otherwise an input differs that "
           "the field diff did not see and the gap is still unexplained. "
           "Control = 0.9097. Also report, for every differing input, the "
           "one-at-a-time delta with its paired 8-pool sem, the cumulative "
           "ladder, and the interaction residual (gap - sum of one-at-a-time "
           "deltas), which is reported rather than absorbed.", S12_MARKS)
    prereg("B2", ("none", None),
           "The gap is dominated by inputs that are ARTEFACTS -- places where "
           "the session-10 path was wrong -- rather than by physics the "
           "session-12 path dropped. If so the 0.9097 headline is withdrawn "
           "and the project's headline becomes the draw-averaged number.",
           "for each cause B1 measures, classify LEGITIMATE (session 10 "
           "modelled something real that session 12 dropped), ARTEFACT "
           "(session 10 was wrong) or DIFFERENT-PORE (both defensible, they "
           "describe different objects), with the evidence for the label and "
           "the delta it carries. Report the fraction of the gap in each "
           "class. No gate: the classification is the finding, and it is made "
           "against written criteria fixed here BEFORE the deltas are known -- "
           "a cause is ARTEFACT only if the session-10 form is outside the "
           "regime where its own formula is defined, or contradicts a cited "
           "measurement; DIFFERENT-PORE if both forms are defensible guesses "
           "at an unmeasured quantity; LEGITIMATE if the session-10 form is "
           "derived or cited and the session-12 form is not.", S12_MARKS)
    prereg("B3", ("none", None),
           "P(spec works) is a FABRICATION LOTTERY over level-map draws, not a "
           "point estimate: at the defensible operating point only a fraction "
           "of level maps clear 0.90, and that fraction -- not the mean -- is "
           "the buy gate.",
           "run the defensible endpoint over 12 independent level-map draws x "
           "8 pools x 96 reads. DELIVERABLE: draw mean, sd over draws, sem, "
           "the fraction of draws whose pool-averaged accuracy clears 0.90 "
           "with a Wilson interval on that fraction, and the percentile at "
           "which 0.9097 sits. Control = the mean shuffled control over the "
           "same runs. No gate: the distribution is the finding.", S12_MARKS)


# ---------------------------------------------------------------------------
def _endpoints():
    """The two configurations G0 compared, as (pore kwargs, map spec) pairs.

    Both are put on the SAME code path -- `coh2._one2`'s explicit-map branch,
    with the decoder window pinned to the physical window -- so that the only
    things that differ between them are the fields this function returns. W0
    already showed that path reproduces `coherent._one` bit-for-bit.
    """
    kw12, w12, dg12 = pore_for(WIN["d"], WIN["L"], WIN["C"], WIN["boost"], w=4)
    kw10, dg10 = win_pore(boost=WIN["boost"])
    kw10 = dict(kw10)
    kw10["w"] = 4
    s12 = {"pore": dict(kw12), "map": dict(map_spec("span", 0, 0.55))}
    s10 = {"pore": dict(kw10), "map": dict(map_spec("s10", 0, 0.55))}
    return s12, s10, dg12, dg10


def _diff(s12: dict, s10: dict) -> list[dict]:
    """Every input that differs between the two endpoints, as flip records."""
    out = []
    keys = sorted(set(s12["pore"]) | set(s10["pore"]))
    for k in keys:
        if k in _SKIP:
            continue
        a, b = s12["pore"].get(k), s10["pore"].get(k)
        same = (a == b) or (isinstance(a, float) and isinstance(b, float)
                            and abs(a - b) < 1e-12)
        if not same:
            out.append({"input": f"pore.{k}", "kind": "pore", "key": k,
                        "s12": a, "s10": b})
    for k in sorted(set(s12["map"]) | set(s10["map"])):
        a, b = s12["map"].get(k), s10["map"].get(k)
        if a != b:
            out.append({"input": f"map.{k}", "kind": "map", "key": k,
                        "s12": a, "s10": b})
    return out


def _apply(cfg: dict, flips, s10: dict) -> dict:
    """`cfg` with the named inputs taken from the session-10 endpoint."""
    out = {"pore": dict(cfg["pore"]), "map": dict(cfg["map"])}
    for f in flips:
        out[f["kind"]][f["key"]] = s10[f["kind"]][f["key"]]
    return out


def _jobs_for(cfg: dict, cellkey, draw: int = None):
    spec = dict(cfg["map"])
    if draw is not None:
        spec["draw"] = int(draw)
    return [dict(tag=f"{cellkey}|p{p}", cellkey=cellkey, pool=p, route="none",
                 pore=dict(cfg["pore"]), w_phys=int(cfg["pore"]["w"]),
                 n_reads=N_GATE, seed=SEED, map=spec)
            for p in POOL_IDS]


# ---------------------------------------------------------------------------
def b1():
    t0 = time.time()
    s12, s10, dg12, dg10 = _endpoints()
    flips = _diff(s12, s10)
    log(f"    [B1] {len(flips)} differing inputs: "
        f"{[f['input'] for f in flips]}")

    jobs = _jobs_for(s12, "END_s12") + _jobs_for(s10, "END_s10")
    for i, f in enumerate(flips):                      # one at a time
        jobs += _jobs_for(_apply(s12, [f], s10), f"OAT{i}")
    c = cells(run2(jobs, "B1-oat"))

    a12 = c["END_s12"]["acc"]
    a10 = c["END_s10"]["acc"]
    oat = []
    for i, f in enumerate(flips):
        cell = c[f"OAT{i}"]
        oat.append({**f, "acc": float(cell["acc"]),
                    "delta_vs_s12_endpoint": float(cell["acc"] - a12),
                    "sem_pool": float(cell["sem_pool"]),
                    "sd_pool": float(cell["sd_pool"]),
                    "ctrl": float(cell["ctrl"]),
                    "sem_of_delta": float(np.hypot(cell["sem_pool"],
                                                   c["END_s12"]["sem_pool"]))})
    oat.sort(key=lambda r: -abs(r["delta_vs_s12_endpoint"]))

    # cumulative ladder, largest single effect first
    order = [next(f for f in flips if f["input"] == r["input"]) for r in oat]
    jobs2, keys = [], []
    for i in range(1, len(order) + 1):
        k = f"CUM{i}"
        keys.append(k)
        jobs2 += _jobs_for(_apply(s12, order[:i], s10), k)
    c2 = cells(run2(jobs2, "B1-cum")) if jobs2 else {}

    ladder, prev = [], a12
    for i, k in enumerate(keys):
        acc = float(c2[k]["acc"])
        ladder.append({"step": i + 1, "input_set_to_s10": order[i]["input"],
                       "acc": acc, "step_delta": float(acc - prev),
                       "cumulative_delta": float(acc - a12),
                       "sem_pool": float(c2[k]["sem_pool"]),
                       "ctrl": float(c2[k]["ctrl"])})
        prev = acc
    final = ladder[-1]["acc"] if ladder else a10
    err = abs(final - HEADLINE_OLD)
    sum_oat = float(sum(r["delta_vs_s12_endpoint"] for r in oat))
    detail = {
        "endpoint_s12_acc": float(a12), "endpoint_s10_acc": float(a10),
        "endpoint_gap": float(a10 - a12),
        "g0_reported_gap": G0_GAP,
        "historical_headline": HEADLINE_OLD,
        "ladder_final_acc": float(final),
        "abs_error_vs_headline": float(err),
        "ladder_closes": bool(err <= 0.005),
        "one_at_a_time": oat,
        "sum_of_one_at_a_time": sum_oat,
        "interaction_residual": float((a10 - a12) - sum_oat),
        "cumulative_ladder": ladder,
        "differing_inputs": [f["input"] for f in flips],
        "inputs_checked_and_identical": [
            "molecule pool (the same 8 fixed integer-seeded pools on both "
            "endpoints)", "channel seed (1337 on both)",
            "read length (200 bases, pool construction)",
            "read count (96 on both)",
            "decoder (hmm_tuned, oracle calibration on both)",
            "decoder window (w = 4 = w_phys on both; the map path refuses a "
            "mismatched window rather than truncating it)",
            "level-map draw (0 on both rungs of the ladder)",
            "route (none on both -- no reference channel)",
            "n_consensus (1 on both)"],
        "diag_s12": dg12, "diag_s10": dg10,
        # The B1 session-12 endpoint reaches its level map through
        # `map_table(span, draw 0)`, i.e. the same eps draw as the s10 table
        # with a different position weighting. G0's spanning arm reached it
        # through `geom11.levels_ondemand`, a counter-hash generator that is a
        # DIFFERENT eps draw of the same model. The offset between the two is
        # reported rather than folded into a rung, because no rung of this
        # ladder can move it.
        "endpoint_s12_vs_g0_spanning_arm": float(a12 - 0.8449),
        "unmodelled_generator_offset_note":
            "difference between this ladder's session-12 endpoint and G0's "
            "0.8449 spanning arm. It is the on-demand generator's eps draw, "
            "measured independently by W2 (coherent pore + s10 map draw 0 = "
            "0.8489 against the on-demand 0.8449, i.e. +0.0040) and by X5a "
            "(sd 0.0031 across draws). It is a DRAW difference, not a "
            "modelling difference, and it is one twentieth of the gap.",
        "why_this_is_the_test": "a gap is explained when the intermediate "
                                "configurations have been SCORED, not when a "
                                "plausible cause has been named. The closure "
                                "check is the ladder landing on 0.9097.",
    }
    record("B1", "Q12", err, HEADLINE_OLD, detail, rows=oat,
           lower_is_better=True, no_artefact_check=True,
           sd_pool=float(c["END_s10"]["sd_pool"]), n_pools=len(POOL_IDS),
           note=f"{len(flips)} differing inputs; s12 endpoint {a12:.4f} -> s10 "
                f"endpoint {a10:.4f} (gap {a10-a12:+.4f}); ladder closes at "
                f"{final:.4f} vs {HEADLINE_OLD} (|err| {err:.4f}); largest "
                f"single input {oat[0]['input'] if oat else 'none'} "
                f"{oat[0]['delta_vs_s12_endpoint']:+.4f}; interaction residual "
                f"{(a10-a12)-sum_oat:+.4f}" if oat else "no differing inputs",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# B2 -- classification against criteria fixed in the pre-registration
# ---------------------------------------------------------------------------
_CRITERIA = {
    "pore.blockade": {
        "label": "DIFFERENT-PORE",
        "why": "both forms are clips of the same undefined quantity. At "
               "d = 1.5 nm the dsDNA cross-section (2.2 nm) does not fit the "
               "pore, so the area ratio (2.2/1.5)^2 = 2.15 exceeds 1 and the "
               "two conventions are two different guesses about what a pore "
               "narrower than its analyte does: session 10 clips AFTER "
               "halving (blockade 0.95, 188 pA left flowing), session 12 "
               "clips BEFORE (blockade 0.50, 1884 pA). NEITHER IS DERIVED and "
               "neither is cited. The spec is being evaluated outside the "
               "regime where either heuristic is defined.",
        "consequence": "the headline is not defensible as a measurement of "
                       "one pore: it is the more favourable of two guesses, "
                       "and the guess is worth more accuracy than every "
                       "variance component in the project combined.",
    },
    "pore.s0": {
        "label": "DIFFERENT-PORE",
        "why": "s_b enhancement; both paths use 0.033 x min(1, (2.2/d)^2) x "
               "boost, and Z1 established the x3 boost is CHOSEN, not derived "
               "or cited. Any difference here is the same assumption read two "
               "ways.",
        "consequence": "priced as an assumption, not as physics.",
    },
    "map.kind": {
        "label": "DIFFERENT-PORE",
        "why": "the s10 table and the spanning on-demand function are two "
               "valid DRAWS of the same generative model (rho = 0.55 "
               "idiosyncratic on a position-weighted additive term). X5a "
               "measured the spread across draws at sd 0.0031. They describe "
               "two different pores, and a fabricated device gets one draw "
               "and lives with it.",
        "consequence": "enters the buy gate as a lottery over fabrication, "
                       "not as an error bar that averaging removes.",
    },
    "map.spread_bases": {
        "label": "ARTEFACT",
        "why": "the constriction profile's width in bases is a GEOMETRIC "
               "consequence of the effective sensing length: sd = w/4 follows "
               "from the length, while a fixed 0.9 bases is a constant that "
               "does not move when the pore does. H4 measured the accuracy "
               "span across L at 1.94x larger with the spanning profile, i.e. "
               "the fixed-width profile suppressed the length dependence that "
               "the whole geometry conclusion rests on.",
        "consequence": "the session-10 form is the wrong one; session 12 "
                       "keeps its own.",
    },
}
_DEFAULT = {
    "label": "UNCLASSIFIED",
    "why": "no criterion was fixed for this input before the deltas were "
           "known, so it is reported unclassified rather than labelled after "
           "the fact.",
    "consequence": "must be classified by hand before the headline is "
                   "restated.",
}


def b2():
    t0 = time.time()
    d1 = json.loads((RAW12 / "B1.json").read_text(encoding="utf-8"))["detail"]
    gap = float(d1["endpoint_gap"])
    rows = []
    for r in d1["one_at_a_time"]:
        crit = _CRITERIA.get(r["input"], _DEFAULT)
        rows.append({"input": r["input"], "s12_value": r["s12"],
                     "s10_value": r["s10"],
                     "delta": float(r["delta_vs_s12_endpoint"]),
                     "sem_of_delta": float(r["sem_of_delta"]),
                     "share_of_gap": (float(r["delta_vs_s12_endpoint"] / gap)
                                      if abs(gap) > 1e-12 else None),
                     "resolved": bool(abs(r["delta_vs_s12_endpoint"])
                                      > 2 * r["sem_of_delta"]),
                     **{k: crit[k] for k in ("label", "why", "consequence")}})
    by = {}
    for r in rows:
        by.setdefault(r["label"], 0.0)
        by[r["label"]] += r["delta"]
    shares = {k: (v / gap if abs(gap) > 1e-12 else None)
              for k, v in by.items()}
    dominant = max(by, key=lambda k: abs(by[k])) if by else "NONE"
    detail = {
        "rows": rows, "gap": gap, "delta_by_class": by,
        "share_by_class": shares, "dominant_class": dominant,
        "criteria_fixed_in_prereg": _CRITERIA,
        "decision_rule": "ARTEFACT-dominated -> withdraw 0.9097 as the "
                         "headline and restate the project headline as the "
                         "draw-averaged number (Q12d). LEGITIMATE-dominated "
                         "-> restore what session 12 dropped and re-run the "
                         "draw sweep with it present (Q12e). DIFFERENT-PORE-"
                         "dominated -> the two numbers describe two different "
                         "objects, neither is a measurement of the other, and "
                         "the headline must be quoted with the assumption "
                         "that produced it attached.",
        "verdict_for_the_headline":
            "WITHDRAW as a single number" if dominant in
            ("ARTEFACT", "DIFFERENT-PORE") else "RESTORE and re-run",
    }
    record("B2", "Q12", None, None, detail, rows=rows, no_artefact_check=True,
           n_pools=len(POOL_IDS),
           note=f"gap {gap:+.4f} splits by class "
                + "; ".join(f"{k} {v:+.4f}" for k, v in by.items())
                + f" -> dominant {dominant}; headline verdict "
                  f"{detail['verdict_for_the_headline']}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def b3():
    """The draw distribution at BOTH endpoints -- the fabrication lottery.

    Run at the session-10 endpoint as well as the session-12 one, because if
    the headline is withdrawn the question that replaces it is 'what fraction
    of fabricated pores clear 0.90 under EITHER convention', and the answer
    has to be quoted for both.
    """
    t0 = time.time()
    s12, s10, _, _ = _endpoints()
    jobs = []
    for dr in range(N_DRAWS):
        # the level-map draw is varied; the map KIND stays with its endpoint,
        # because kind is one of the inputs B1 measures rather than a nuisance
        jobs += _jobs_for(s10, ("s10", dr), draw=dr)
        jobs += _jobs_for(s12, ("s12", dr), draw=dr)
    c = cells(run2(jobs, "B3"))
    out = {}
    for name in ("s10", "s12"):
        a = np.array([c[(name, dr)]["acc"] for dr in range(N_DRAWS)])
        ct = np.array([c[(name, dr)]["ctrl"] for dr in range(N_DRAWS)])
        k = int((a >= 0.90).sum())
        from src.s12.common12 import wilson
        lo, hi = wilson(k, N_DRAWS)
        out[name] = {
            "draws": [float(x) for x in a],
            "mean": float(a.mean()), "sd": float(a.std(ddof=1)),
            "sem": float(a.std(ddof=1) / np.sqrt(N_DRAWS)),
            "min": float(a.min()), "max": float(a.max()),
            "ctrl": float(ct.mean()),
            "n_clearing_090": k, "n_draws": N_DRAWS,
            "frac_clearing_090": float(k / N_DRAWS),
            "wilson_95": [float(lo), float(hi)],
            "percentile_of_0.9097": float(100.0 * (a < HEADLINE_OLD).sum()
                                          / N_DRAWS),
            "mean_sd_pool": float(np.mean([c[(name, dr)]["sd_pool"]
                                           for dr in range(N_DRAWS)])),
        }
    detail = {
        "endpoints": out,
        "reading": "the fraction clearing 0.90 IS the buy gate: a fabricated "
                   "pore draws one level map and keeps it, so a spec whose "
                   "mean clears 0.90 while only a minority of draws do is a "
                   "lottery ticket priced as a device.",
        "n_reads": N_GATE, "n_pools": len(POOL_IDS),
    }
    s = out["s10"]
    record("B3", "Q12", s["frac_clearing_090"], s["ctrl"], detail,
           rows=[{"endpoint": k, **{kk: vv for kk, vv in v.items()
                                    if kk != "draws"}} for k, v in out.items()],
           no_artefact_check=True, sd_pool=s["mean_sd_pool"],
           n_pools=len(POOL_IDS),
           note=f"session-10 endpoint: draw mean {s['mean']:.4f} +-"
                f"{s['sd']:.4f}, {s['n_clearing_090']}/{N_DRAWS} draws clear "
                f"0.90 (Wilson {s['wilson_95'][0]:.2f}-{s['wilson_95'][1]:.2f});"
                f" session-12 endpoint: mean {out['s12']['mean']:.4f} +-"
                f"{out['s12']['sd']:.4f}, "
                f"{out['s12']['n_clearing_090']}/{N_DRAWS} clear",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="B1", what="G0 bisection ladder, one input at a time",
             fn=b1, register=register, max_reads=N_GATE, est_s=4500,
             gates=["B1"]),
        dict(id="B2", what="classify each cause LEGITIMATE/ARTEFACT/DIFFERENT-PORE",
             fn=b2, register=register, max_reads=0, est_s=60, gates=["B2"]),
        dict(id="B3", what="draw distribution at both endpoints (the lottery)",
             fn=b3, register=register, max_reads=N_GATE, est_s=5000,
             gates=["B3"]),
    ]
