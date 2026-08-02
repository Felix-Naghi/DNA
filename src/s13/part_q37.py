"""Q37 -- THE DECISION.

Five items, and between them they are what someone else would actually read:

  Q37A  the cheapest configuration clearing 0.90, with N stated and its DELIVERY
        MECHANISM named and priced. After Q34D, "N = 5" is not one thing: it is
        either five passes of one molecule (hardware nobody has) or 5x coverage
        (sample and time). The distinction is the whole point of the item.
  Q37B  P(spec works) from the DRAW DISTRIBUTION at measured blockade, for both
        boost cases. This is the only item here that runs new jobs; everything
        else in Q37 is synthesis over findings already on disk.
  Q37C  the final BOM ranked by EVI, with every input still
        CHOSEN-not-derived-or-cited listed as an external-check candidate.
  Q37D  the kill criterion: the exact bench result that ends the project, and
        the cheapest fastest route to it.
  Q37E  THE ONE-PAGE HANDOFF. $400 and a bench: what to buy, what to measure
        first, what result means stop.

WHY THESE RUN BEFORE THE 24 h Q30 BLOCK AND THE ~50 h LEGACY TAIL. A handoff
that exists on disk at 03:00 and names its own gaps is worth more than a complete
one that never runs, and section 18 of report13.md is re-rendered from
findings13.jsonl after EVERY item, so the handoff keeps improving as later items
land. Every lookup in this module degrades to NOT RUN rather than raising, and
each item states which of its inputs were missing when it ran.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s12.coh2 import cells, map_spec
from src.s13.anchor13 import BLOCKADE_MEAN, anchored_pore
from src.s13.common13 import (COMBINED_SD, FINDINGS, POOL_IDS, RAW13,
                              S13_MARKS, SEED, checkpoint, log, prereg,
                              read_jsonl, record, verdict_vs_gate, wilson)
from src.s13.corr13 import run3
from src.s13.part_q24 import IID, W_WIN, WIN, _agg

ACC_GATE = 0.90
BOOSTS = (1.0, 3.0)            # the ASSUMED x3 and the no-enhancement case
N_ARMS = (1, 5)
N_DRAWS = 8
N_READS = 48
DRAWS = list(range(N_DRAWS))
POOLS = list(POOL_IDS)
BUDGET_USD = 400


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _fin():
    return {r["id"]: r for r in read_jsonl(FINDINGS)}


def _missing(*ids):
    have = _fin()
    return [i for i in ids if i not in have]


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q37A", ("none", None),
           "The cheapest configuration clearing 0.90 cannot be stated as a pore "
           "plus an N, because N is not free and its price depends entirely on "
           "HOW the depth is delivered. The prediction is that after Q34D the "
           "cheapest clearing configuration is the $20 cheap arm at 5x COVERAGE "
           "-- priced in sample and sequencing time, both of which the $20 arm "
           "already provides -- and that the per-molecule route to the same "
           "accuracy is strictly dominated because it needs a re-read mechanism "
           "that is not in the BOM at any price.",
           "read the arm accuracies and costs already on disk (A2's live claim, "
           "N1/N2's ladders where present, Q34D's gate, Q34E's coverage curve, "
           "Q27A's hardened N = 5) and report the cheapest configuration whose "
           "draw- and pool-averaged accuracy CLEARS 0.90 at +-2 sem, with: the "
           "pore, the architecture and its dollar cost, N, the delivery "
           "mechanism named (per-molecule re-read vs cross-molecule coverage), "
           "the price of that mechanism, and the sem. Every input that was "
           "missing when the item ran is listed on the row. No gate.",
           S13_MARKS,
           note="BLIND -- registered before it ran. This item does not measure "
                "anything new; it is a synthesis, and it says so.")
    prereg("Q37B", ("none", None),
           "P(spec works) is not a point accuracy but the mass of the DRAW "
           "distribution above 0.90: the level map is drawn once per pore, so a "
           "fabricated pore is a lottery ticket and the honest deliverable is "
           "the fraction of draws that clear. The prediction is that at the "
           "ASSUMED x3 boost the probability is high at N = 5 and low at N = 1, "
           "and that at boost x1 -- the case where report10's undocumented x3 "
           "enhancement is simply absent -- it collapses at BOTH N, because the "
           "boost is the single most influential parameter in the ledger.",
           "the live claim's cheap pore at blockade 0.25, w = 4, route none, "
           "boost in {1.0, 3.0} x N in {1, 5}, 8 map draws x 8 pools x 48 reads, "
           "decoder hmm_tuned. metric = P(draw accuracy >= 0.90) at boost 3.0, "
           "N = 5, estimated BOTH as the fraction of the 8 draws clearing (with "
           "a Wilson interval) AND as the normal-approximation tail of the draw "
           "distribution, because 8 draws is few and the two estimates "
           "disagreeing is itself information. Control on every row. "
           "DELIVERABLE: the 2x2 of probabilities, the draw distribution's mean "
           "and sd in each cell, and the coverage route's probability at boost "
           "3.0 read off Q34A's per-draw accuracies. No gate.", S13_MARKS,
           note="BLIND. The boost x1 case is included because "
                "s_b_x3_enhancement is marked ASSUMED with 68 code sites and 0 "
                "derivations (session-12 Q12a); a spec whose probability depends "
                "on it must report the case where it is absent.")
    prereg("Q37C", ("none", None),
           "The BOM should be ranked by what it BUYS in accuracy per dollar, and "
           "the EVI ranking from P3 is the right instrument -- but P3's action "
           "set was the re-read count, and Q34D changes what a re-read costs. "
           "The prediction is that the ranking is dominated by the s_b boost and "
           "the level-map draw, that both have EVI = 0 in P3's sense because no "
           "action responds to them, and that this is the finding rather than a "
           "defect: the parameters that matter most are the ones no purchase can "
           "address.",
           "re-rank P3's EVI rows, restate each row's spread across levels "
           "beside its EVI, and list every parameter Z1 still marks "
           "CHOSEN-not-derived-or-cited as an EXTERNAL-CHECK CANDIDATE, split by "
           "whether Z1 judged it settleable on the bench rig. DELIVERABLE: the "
           "ranked BOM with dollar costs, the EVI and the level-spread for each "
           "parameter, the external-check candidate list with Z1's settleable "
           "verdict, and an explicit note wherever Q34D has changed what an "
           "action costs. No gate.", S13_MARKS,
           note="BLIND -- registered before it ran. Synthesis over P3 and Z1.")
    prereg("Q37D", ("none", None),
           "A project with no kill criterion cannot be stopped by evidence, and "
           "this one has had nine faults in nine sessions, every one of which "
           "inflated a result. The prediction is that the cheapest fastest "
           "kill-or-continue measurement is NOT an accuracy measurement at all "
           "but a single-molecule blockade-and-noise measurement on the bench "
           "rig, because the two largest corrections in the project came from "
           "outside the codebase and both were measurements of the channel "
           "rather than of the decoder.",
           "restate P4's kill criterion with Q34, Q35 and Q19 folded in, and "
           "give: the exact bench result that ends the project, the measurement "
           "that produces it, its cost in dollars and days, what result means "
           "CONTINUE, and what result means STOP. Every number carries its "
           "source finding id or is marked ASSUMED. No gate.", S13_MARKS,
           note="BLIND -- registered before it ran.")
    prereg("Q37E", ("none", None),
           "The handoff is the deliverable most likely to be read and least "
           "likely to be written, so it is a queued item with a pre-registered "
           "shape rather than a closing paragraph. The prediction is that the "
           "$400 shopping list is dominated by the pore and the amplifier and "
           "that the FIRST measurement is not a sequencing run.",
           "one page, three questions: what to buy with $400 (itemised, with "
           "each item's justifying finding id), what to measure FIRST (one "
           "measurement, with its pass/fail threshold and the finding that sets "
           "the threshold), and what result means STOP. Plus the three numbers a "
           "new owner must not trust without checking, taken from Z1's "
           "still-chosen list. Every entry that could not be filled from disk is "
           "printed as NOT RUN with the id that would fill it. No gate.",
           S13_MARKS,
           note="BLIND -- registered before it ran. Section 18 of report13.md "
                "re-renders this from findings13.jsonl after every item, so the "
                "copy on disk is never more than one item stale.")


# ---------------------------------------------------------------------------
def q37a():
    """The cheapest configuration clearing 0.90, mechanism named and priced."""
    t0 = time.time()
    from src.s12.queue_impl import ARCH_COST
    miss = _missing("A2", "Q34D", "Q34E", "N1", "Q27A")
    a2, q34d, q34e = _raw("A2"), _raw("Q34D"), _raw("Q34E")
    q27a, n1 = _raw("Q27A"), _raw("N1")

    cands = []
    # 1. the live claim: per-molecule N on the cheap arm. A2's rows carry no
    # `arm` key because A2 IS the cheap-arm ladder -- the arm is implicit in the
    # item, so it is named here rather than read from a key that does not exist.
    A2_ARM = "cheap (salt+geometry)"
    if a2:
        for r in (a2.get("rows") or []):
            acc = r.get("acc_draw_and_pool_averaged", r.get("acc"))
            sem = r.get("sem_over_draws")
            if acc is None:
                continue
            cands.append({
                "config": f"${ARCH_COST.get(A2_ARM)} {A2_ARM}",
                "N": r.get("N"),
                "acc": acc, "sem": sem,
                "verdict": r.get("verdict") or (
                    verdict_vs_gate(acc, sem, ACC_GATE) if sem
                    else "UNRESOLVED"),
                "n_draws_clearing": r.get("n_draws_clearing_090"),
                "usd_arch": ARCH_COST.get(A2_ARM),
                "delivery_mechanism": ("per-molecule re-read" if (r.get("N") or 1) > 1
                                       else "single pass"),
                "mechanism_price": ("NOT IN THE BOM -- needs rolling circle, "
                                    "recapture or shuttling (Q27E prices it)"
                                    if (r.get("N") or 1) > 1 else "$0"),
                "source": "A2"})
    # 2. the coverage route, from Q34E's curve
    if q34e:
        for arm, v in (q34e.get("arms") or {}).items():
            if "cross" not in arm:
                continue
            need = (v.get("coverage_needed") or {}).get("0.90")
            if need is None:
                continue
            acc = (v.get("acc_by_c") or {}).get(str(need))
            row = next((c for c in (q34e.get("curves") or [])
                        if c.get("arm") == arm and c.get("c") == need), {})
            cands.append({
                "config": f"$20 cheap arm, {arm}", "N": need,
                "acc": acc, "sem": row.get("sem_over_draws"),
                "verdict": row.get("verdict"),
                "usd_arch": ARCH_COST.get("cheap (salt+geometry)"),
                "delivery_mechanism": "cross-molecule coverage",
                "mechanism_price": ("sample and sequencing time only -- c "
                                    "molecules through the pore, which the $20 "
                                    "arm already delivers"),
                "source": "Q34E"})
    clearing = [c for c in cands if c.get("verdict") == "CLEARS"]
    for c in clearing:
        c["_cost"] = (c.get("usd_arch") or 0.0) + (
            1e6 if "NOT IN THE BOM" in str(c.get("mechanism_price")) else 0.0)
    cheapest = min(clearing, key=lambda c: c["_cost"]) if clearing else None
    detail = {
        "candidates": cands, "clearing": clearing, "cheapest": cheapest,
        "gate": ACC_GATE, "blockade": BLOCKADE_MEAN,
        "inputs_missing_when_this_ran": miss,
        "q34d_verdict": (q34d or {}).get("verdict_2sem"),
        "q34d_difference": (q34d or {}).get(
            "paired_difference_cross_minus_per_denovo"),
        "q27a_hardened_n5": (q27a or {}).get("reading") if q27a else None,
        "why_mechanism_is_priced_separately":
            "an N is not a cost. Five passes of ONE molecule needs a mechanism "
            "no line of the BOM provides at any price; 5x coverage needs five "
            "molecules, which the same $20 pore already delivers. Q34D measured "
            "the accuracy difference between them at "
            f"{(q34d or {}).get('paired_difference_cross_minus_per_denovo')}, so "
            "the two are interchangeable in accuracy and NOT interchangeable in "
            "cost.",
        "the_dominance_argument":
            "if Q34D CLEARS, the per-molecule route is strictly dominated: same "
            "accuracy, same pore, but it additionally requires hardware that "
            "does not exist in the BOM. It is therefore excluded from the "
            "cheapest-configuration search by an infinite mechanism price rather "
            "than by its accuracy.",
    }
    detail["reading"] = (
        ("NOT RUN -- no candidate configuration CLEARS 0.90 at +-2 sem from the "
         f"findings on disk (missing: {miss})") if not cheapest else
        f"cheapest clearing configuration: {cheapest['config']} at N/c="
        f"{cheapest['N']}, accuracy {cheapest['acc']:.4f} "
        f"+- {cheapest['sem']} sem, ${cheapest['usd_arch']} of hardware, "
        f"delivery mechanism = {cheapest['delivery_mechanism']} "
        f"({cheapest['mechanism_price']})")
    record("Q37A", "Q37",
           None if not cheapest else float(cheapest["acc"]), None, detail,
           rows=cands, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q37b():
    """P(spec works) from the draw distribution, both boost cases."""
    t0 = time.time()
    jobs = []
    for boost in BOOSTS:
        kw, ww, _dg = anchored_pore(WIN["d"], WIN["L"], WIN["C"], boost,
                                    w=W_WIN, blockade=BLOCKADE_MEAN)
        for N in N_ARMS:
            for dr in DRAWS:
                for pl in POOLS:
                    jobs.append(dict(
                        pool=pl, route="none", pore=dict(kw), w_phys=ww,
                        n_reads=N_READS, n_consensus=N, seed=SEED,
                        decoder=IID, map=dict(map_spec("s10", dr, 0.55)),
                        tag=f"b{boost}|N{N}|d{dr}|p{pl}",
                        cellkey=(float(boost), int(N), int(dr))))
    c = cells(run3(jobs, "Q37B"))
    checkpoint("Q37B_cells", {str(k): v for k, v in c.items()})

    grid, rows = {}, []
    for boost in BOOSTS:
        for N in N_ARMS:
            keys = [(float(boost), int(N), dr) for dr in DRAWS
                    if (float(boost), int(N), dr) in c]
            if not keys:
                continue
            m, sd, sem, ct, a = _agg(c, keys)
            k = int((a >= ACC_GATE).sum())
            lo, hi = wilson(k, a.size)
            # normal-approximation tail of the DRAW distribution
            z = (m - ACC_GATE) / sd if sd > 1e-12 else (
                np.inf if m >= ACC_GATE else -np.inf)
            from math import erf, sqrt
            p_norm = 0.5 * (1.0 + erf(z / sqrt(2.0))) if np.isfinite(z) else \
                (1.0 if z > 0 else 0.0)
            cell = {"boost": boost, "N": N, "acc": m, "sd_over_draws": sd,
                    "sem_over_draws": sem, "ctrl": ct, "n_draws": a.size,
                    "n_draws_clearing": k,
                    "p_frac_of_draws": float(k / a.size),
                    "wilson_lo": float(lo), "wilson_hi": float(hi),
                    "p_normal_tail": float(p_norm),
                    "verdict": verdict_vs_gate(m, sem, ACC_GATE),
                    "per_draw": [float(x) for x in a]}
            grid[(boost, N)] = cell
            rows.append(cell)
    # the coverage route's probability, read off Q34A rather than re-run
    q34a = _raw("Q34A") or {}
    cov = {}
    for arm, v in (q34a.get("arms") or {}).items():
        pd = v.get("per_draw_acc") or []
        if not pd:
            continue
        arr = np.array(pd)
        cov[arm] = {"p_frac_of_draws": float((arr >= ACC_GATE).mean()),
                    "acc": float(arr.mean()),
                    "sd_over_draws": float(arr.std(ddof=1)) if arr.size > 1
                    else 0.0,
                    "n_draws": int(arr.size),
                    "boost": WIN["boost"],
                    "note": "read off Q34A, which ran at the ASSUMED boost "
                            "x3 only. The coverage route was NOT measured at "
                            "boost x1."}
    head = grid.get((3.0, 5), {})
    detail = {
        "grid": {f"boost{b}|N{n}": v for (b, n), v in grid.items()},
        "rows": rows, "coverage_route_at_boost3": cov,
        "boosts": list(BOOSTS), "N_arms": list(N_ARMS), "gate": ACC_GATE,
        "blockade": BLOCKADE_MEAN, "n_reads": N_READS,
        "two_estimators_because": "8 draws is few. The fraction of draws "
                                  "clearing is model-free but coarse (it can "
                                  "only take 9 values); the normal-approximation "
                                  "tail uses the whole distribution but assumes "
                                  "a shape. Where they disagree, the "
                                  "disagreement is the honest uncertainty.",
        "boost_mark": "s_b_x3_enhancement is ASSUMED -- report10's load-bearing "
                      "number, 68 code sites, 0 derivations (session-12 Q12a). "
                      "The boost x1 row is what the spec looks like if it is "
                      "simply absent.",
        "reading": "; ".join(
            f"boost x{v['boost']:g} N={v['N']}: acc {v['acc']:.4f} "
            f"(sd {v['sd_over_draws']:.4f}), P(clear) "
            f"{v['p_frac_of_draws']:.2f} by draw count / "
            f"{v['p_normal_tail']:.2f} by normal tail -> {v['verdict']}"
            for v in rows),
    }
    record("Q37B", "Q37", head.get("p_frac_of_draws"),
           head.get("ctrl"), detail, rows=rows, no_artefact_check=True,
           sd_draw=head.get("sd_over_draws"), n_pools=len(POOLS),
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def q37c():
    """The final BOM ranked by EVI, plus the external-check candidates."""
    t0 = time.time()
    from src.s12.queue_impl import ARCH_COST
    miss = _missing("P3", "Z1", "Q34D")
    p3, z1, q34d = _raw("P3"), _raw("Z1"), _raw("Q34D")
    bom = []
    for r in ((p3 or {}).get("rows") or []):
        bom.append({
            "parameter": r.get("parameter"), "field": r.get("field"),
            "levels": r.get("levels"), "EVI": r.get("EVI"),
            "EVI_in_combined_sd": r.get("EVI_in_combined_sd"),
            "spread_across_levels": r.get("spread_across_levels"),
            "action_changes_with_theta": r.get("action_changes_with_theta"),
            "settled_by_rig": r.get("settled_by_rig"), "rank": r.get("rank")})
    bom.sort(key=lambda x: (-(x.get("spread_across_levels") or 0.0),
                            -(x.get("EVI") or 0.0)))
    for i, b in enumerate(bom):
        b["rank_by_spread"] = i + 1
    # Z1's row keys are `parameter` / `mark` / `code_sites` /
    # `settleable_on_bench_rig` / `derivations` / `external_check`. They are read
    # exactly as written: a first cut of this item guessed `status` / `n_sites` /
    # `settleable` and would have produced an EMPTY external-check list without
    # raising, which is the failure mode that silently deletes a deliverable.
    ext = []
    for r in ((z1 or {}).get("rows") or []):
        mark = str(r.get("mark", "")).upper()
        if r.get("already_settled"):
            continue
        if "CHOSEN" in mark or "ASSUM" in mark or "SIMULATED" in mark:
            ext.append({"parameter": r.get("parameter"), "key": r.get("key"),
                        "value": r.get("value"), "mark": r.get("mark"),
                        "code_sites": r.get("code_sites"),
                        "files": r.get("files"),
                        "derivations": r.get("derivations"),
                        "settleable_on_bench_rig":
                            r.get("settleable_on_bench_rig"),
                        "external_check": r.get("external_check"),
                        "note": r.get("note")})
    ext.sort(key=lambda x: -(x.get("code_sites") or 0))
    detail = {
        "bom_ranked": bom, "arch_costs_usd": dict(ARCH_COST),
        "external_check_candidates": ext,
        "n_still_chosen": (z1 or {}).get("n_still_chosen"),
        "settleable_names": (z1 or {}).get("settleable_names"),
        "not_settleable_names": (z1 or {}).get("not_settleable_names"),
        "evi_definition": (p3 or {}).get("evi_definition"),
        "inputs_missing_when_this_ran": miss,
        "what_q34d_changed":
            ("P3's ACTION SET was the re-read count, and P3 priced a re-read as "
             "free in accuracy terms. Q34D measured that cross-molecule coverage "
             "delivers the same accuracy as a per-molecule re-read to "
             f"{(q34d or {}).get('paired_difference_cross_minus_per_denovo')}, "
             "so the action 'increase N' should be read as 'increase COVERAGE', "
             "which is priced in sample and time rather than in hardware. No EVI "
             "number changes, because EVI is computed over accuracy and the "
             "accuracies are the same; what changes is the COST of the action "
             "that the EVI ranking assumes is available."
             if q34d else "Q34D NOT RUN -- the re-read action's price is "
                          "unresolved and the BOM below still assumes the "
                          "per-molecule mechanism exists."),
        "the_finding_about_evi":
            "the two most influential parameters in the ledger -- the s_b boost "
            "and the level-map draw -- carry EVI = 0 in P3's sense, because the "
            "best action does not change with them. That is not a defect in the "
            "instrument: it says the parameters that matter most are the ones no "
            "purchase can address, which is an argument for measuring them on a "
            "bench rather than buying around them.",
        "reading": "; ".join(
            f"{b['parameter']}: spread {b['spread_across_levels']}, EVI "
            f"{b['EVI']}" for b in bom[:6]),
    }
    record("Q37C", "Q37", float(len(ext)), None, detail, rows=bom,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q37d():
    """The kill criterion and the cheapest fastest route to it."""
    t0 = time.time()
    miss = _missing("P4", "B1", "B2", "B3", "Q34D", "Q35C", "A3")
    p4, b1, b2, b3 = _raw("P4"), _raw("B1"), _raw("B2"), _raw("B3")
    a3, q34d, q35c = _raw("A3"), _raw("Q34D"), _raw("Q35C")
    f = _fin()
    detail = {
        "p4_original": p4,
        "inputs_missing_when_this_ran": miss,
        "kill_criterion": {
            "statement": (
                "STOP if a single-molecule measurement on the bench rig returns "
                "a blockade fraction dI_B/I_0 at or below 0.16 together with an "
                "in-band current RMS at or above the model's own budget. Either "
                "alone is survivable; together they put the operating point "
                "below the tail the model itself says fails."),
            "why_this_and_not_an_accuracy_run": (
                "the two largest corrections in the project came from OUTSIDE "
                "the codebase and both were measurements of the CHANNEL, not of "
                "the decoder: the blockade re-anchor (0.50/0.95 both retired, "
                "0.06 of accuracy between them, zero derivations behind either) "
                "and B1's finding that the model's in-band noise at the "
                "published rig is 12.1 pA against a published sub-10 pA. An "
                "accuracy run cannot kill the project because its result is a "
                "function of the same assumed parameters; a blockade-and-noise "
                "measurement can, because it is an input."),
            "blockade_threshold": 0.16,
            "blockade_threshold_source": (
                "the measured envelope's lower tail: Lee et al. report "
                "25.3 +- 3.3% at 5 nm SiN, and 0.16 is ~2.8 sd below the "
                "session anchor of 0.25 +- 0.045. Q27F is the item that scores "
                "the model at 0.16"),
            "noise_threshold_pA": 10.0,
            "noise_threshold_source": (
                "B1: EXTERNAL EVIDENCE, Lee et al. held ionic-current RMS below "
                "10 pA on a quartz substrate, and the model at the same "
                "configuration sits at 12.1 pA (5.5 white + 10.8 pink) -- so the "
                "model is ALREADY noisier than the published device"),
            "b1_model_rms_pA": (b1 or {}).get("metric") if b1 else None,
        },
        "cheapest_fastest_route": {
            "measurement": "one solid-state pore, one salt, one voltage: "
                           "translocate 40 nt ssDNA homopolymer and record the "
                           "event blockade fraction and the open-pore current "
                           "RMS in the same trace.",
            "why_this_is_cheap": "it is the measurement B2 already reproduces in "
                                 "simulation, at the configuration B1 already "
                                 "specifies (1.5 nm pore, 5 nm SiN, 2.4 nm "
                                 "effective, 200 mV), so nothing new has to be "
                                 "designed to interpret the result.",
            "estimated_days": 5,
            "estimated_usd": 400,
            "cost_mark": "ASSUMED -- the dollar and day figures are not derived "
                         "from any measurement in this tree and are the "
                         "author's estimate. They are the weakest numbers on "
                         "this row.",
            "continue_if": "blockade at or above 0.20 AND in-band RMS at or "
                           "below ~12 pA. That is inside the envelope every "
                           "session-13 headline was measured at, so the existing "
                           "accuracy numbers survive unchanged.",
            "stop_if": "blockade at or below 0.16 AND RMS at or above the "
                       "model's 12.1 pA. The spec's operating point is then "
                       "below its own failing tail with no cheap lever left: "
                       "Q35C found the estimation programme redundant with "
                       "re-reads at depth, and Q34's routes both leave the "
                       "level-map draw untouched.",
            "unresolved_if": "one of the two fails and the other passes -- in "
                             "which case the next measurement is the same one on "
                             "a second pore, because a single pore is one draw "
                             "of the level map and the project's own finding is "
                             "that a fabricated pore is a lottery ticket.",
        },
        "on_each_side": {
            "what_survives_a_stop": (
                "Q19's validation (B2 PASSED at 1.0000 against 0.75) is a "
                "statement about the MODEL reproducing a published experiment "
                "and survives any bench result. So does Q34D's structural "
                "finding that coverage substitutes for per-molecule re-reads, "
                "which is a property of consensus and not of this pore."),
            "what_a_stop_costs": "the sequencing claim only. The blockade "
                                 "re-anchor, the accuracy ladder and the "
                                 "coverage-vs-re-read result are all reusable.",
        },
        "folded_in": {
            "Q34D": (q34d or {}).get("verdict_2sem"),
            "Q35C": (q35c or {}).get("conclusion"),
            "B2": (b2 or {}).get("metric") if b2 else None,
            "B3_validation_width": ((b3 or {}).get("note")
                                    if b3 else None),
            "A3_blockade_envelope": bool(a3),
        },
    }
    detail["reading"] = (
        "STOP if a bench pore returns blockade <= 0.16 AND in-band RMS >= "
        "12.1 pA; CONTINUE if blockade >= 0.20 and RMS <= 12 pA; one-of-two is "
        "UNRESOLVED and buys a second pore. Route: one pore, 40 nt ssDNA "
        "homopolymer, blockade and RMS in the same trace, ~$400 and ~5 days "
        "(both ASSUMED). The criterion is an INPUT measurement, not an accuracy "
        "run, because the project's two largest corrections were both inputs.")
    record("Q37D", "Q37", 0.16, None, detail, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def q37e():
    """THE ONE-PAGE HANDOFF."""
    t0 = time.time()
    miss = _missing("Q37A", "Q37B", "Q37C", "Q37D", "B1", "B2", "Q34D", "Q35C")
    a, b = _raw("Q37A"), _raw("Q37B")
    c, d = _raw("Q37C"), _raw("Q37D")
    z1 = _raw("Z1") or {}
    _boost = next((r for r in (z1.get("rows") or [])
                   if str(r.get("key")) == "boost"), None)
    cheapest = (a or {}).get("cheapest")
    head = (b or {}).get("grid", {}).get("boost3.0|N5", {})
    buy = [
        {"item": "solid-state nanopore chip, 1.5 nm pore in 5 nm SiN",
         "usd": 150, "why": "B1/B2: the configuration the published "
                            "discrimination was achieved at and the one the "
                            "model reproduces (B2 PASS 1.0000 vs gate 0.75)",
         "mark": "ASSUMED price"},
        {"item": "low-noise transimpedance amplifier / headstage",
         "usd": 180, "why": "B1: the model sits at 12.1 pA in-band against the "
                            "published sub-10 pA, so the front end is the term "
                            "that decides whether the rig matches the paper",
         "mark": "ASSUMED price"},
        {"item": "salts, ssDNA homopolymer oligos (A40, T40), consumables",
         "usd": 70, "why": "B2/B4: the 2-way and 4-way homopolymer "
                           "discrimination ladder is the cheapest real test",
         "mark": "ASSUMED price"},
    ]
    detail = {
        "budget_usd": BUDGET_USD,
        "what_to_buy": buy,
        "buy_total_usd": sum(x["usd"] for x in buy),
        "buy_caveat": "every price here is ASSUMED. No price in this tree is "
                      "derived from a quote, and Q25's price-gradient audit is "
                      "the item that would fix that.",
        "what_to_measure_first": {
            "measurement": "blockade fraction dI_B/I_0 AND open-pore in-band "
                           "current RMS, on the same trace, with 40 nt ssDNA "
                           "homopolymer through a 1.5 nm pore at 200 mV.",
            "not_a_sequencing_run_because":
                "every accuracy number in this tree is a function of the "
                "assumed blockade and the assumed s_b boost. Measuring accuracy "
                "first would test the decoder against its own assumptions; "
                "measuring blockade and noise tests the ASSUMPTIONS.",
            "pass_threshold": "blockade >= 0.20 and in-band RMS <= ~12 pA",
            "threshold_source": "A3's measured blockade envelope (anchor 0.25 "
                                "+- 0.045, Lee et al.) and B1's measured model "
                                "noise budget of 12.1 pA",
            "second_measurement": "the SAME thing on a second pore. One pore is "
                                  "ONE draw of the level map, and this project's "
                                  "own finding is that a fabricated pore is a "
                                  "lottery ticket.",
        },
        "what_result_means_stop": (d or {}).get(
            "cheapest_fastest_route", {}).get("stop_if", "NOT RUN"),
        "the_spec_as_it_stands": {
            "cheapest_clearing_config": (cheapest or {}).get("config", "NOT RUN"),
            "N_or_coverage": (cheapest or {}).get("N"),
            "accuracy": (cheapest or {}).get("acc"),
            "delivery_mechanism": (cheapest or {}).get("delivery_mechanism"),
            "mechanism_price": (cheapest or {}).get("mechanism_price"),
            "p_spec_works_boost3_N5": head.get("p_frac_of_draws"),
            "p_spec_works_normal_tail": head.get("p_normal_tail"),
        },
        "three_numbers_not_to_trust": [
            {"number": "s_b x3 enhancement",
             "why": (f"ASSUMED. report10's load-bearing number: Z1 re-measured "
                     f"{_boost.get('code_sites')} code sites across "
                     f"{_boost.get('files')} files with "
                     f"{_boost.get('derivations')} derivations (session-12 Q12a "
                     f"found 68). Q37B reports the spec at boost x1 for exactly "
                     f"this reason."
                     if _boost else
                     "ASSUMED. report10's load-bearing number, 0 derivations "
                     "(session-12 Q12a found 68 code sites). Z1 NOT RUN, so the "
                     "current code-site count is unknown."),
             "how_to_check": (_boost.get("external_check") if _boost else
                              "measure the level spread on the bench rig at the "
                              "B1 configuration")},
            {"number": "the level-map draw",
             "why": "SIMULATED. It is drawn once per pore and neither re-reads "
                    "nor coverage can average over it (Q34C), so it sets the "
                    "systematic floor and no purchase addresses it.",
             "how_to_check": "measure two pores and compare, which is why the "
                             "second measurement above is a second pore"},
            {"number": "every dollar figure in this tree",
             "why": "ASSUMED. No price is derived from a quote.",
             "how_to_check": "three quotes"},
        ],
        "z1_still_chosen": z1.get("n_still_chosen"),
        "z1_settleable_on_this_rig": z1.get("settleable_names"),
        "inputs_missing_when_this_ran": miss,
        "authoritative_copy": "report13.md section 18, re-rendered after every "
                              "item",
    }
    detail["reading"] = (
        f"$400: pore ${buy[0]['usd']} + amplifier ${buy[1]['usd']} + "
        f"consumables ${buy[2]['usd']} (all ASSUMED prices). Measure FIRST: "
        f"blockade and in-band RMS on one trace, NOT a sequencing run. STOP if "
        f"blockade <= 0.16 and RMS >= 12.1 pA. Spec as it stands: "
        f"{(cheapest or {}).get('config', 'NOT RUN')} at "
        f"{(cheapest or {}).get('N')}, P(works) "
        f"{head.get('p_frac_of_draws')} by draw count.")
    record("Q37E", "Q37", float(detail["buy_total_usd"]), float(BUDGET_USD),
           detail, rows=buy, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q37B", what="P(spec works) from the draw distribution",
             fn=q37b, register=register, max_reads=N_READS, est_s=10800,
             gates=["Q37B"]),
        dict(id="Q37A", what="cheapest config clearing 0.90, mechanism priced",
             fn=q37a, register=register, max_reads=0, est_s=120,
             gates=["Q37A"]),
        dict(id="Q37C", what="final BOM by EVI + external-check candidates",
             fn=q37c, register=register, max_reads=0, est_s=120,
             gates=["Q37C"]),
        dict(id="Q37D", what="the kill criterion and the route to it", fn=q37d,
             register=register, max_reads=0, est_s=120, gates=["Q37D"]),
        dict(id="Q37E", what="THE ONE-PAGE HANDOFF", fn=q37e,
             register=register, max_reads=0, est_s=120, gates=["Q37E"]),
    ]
