"""Q31 -- HARDEN THE ONLY LIVE RESULT (N = 5), and audit that hardening.

THE FIRST THING THIS ITEM DID WAS CHECK WHETHER THE WORK ALREADY EXISTED. It
does. Q27, queued earlier in this same session, was written to exactly this
specification:

  brief 31a  >= 24 draws x >= 16 pools, does 8/8 hold as 24/24     -> Q27A
             (WIDE_DRAWS = 24, WIDE_POOLS = range(16))
  brief 31b  coherent OAT +-50% on every parameter, ranked         -> Q27B/Q27C
             (OAT_DELTA = 0.50; Q27C re-derives dependents, which is the
             version that is actually buildable)
  brief 31c  Latin hypercube >= 2000 draws over the full ledger,
             incl. map draw, corpus and the measured blockade
             distribution; P(N = 5 works)                          -> Q27D
             (N_LHS = 2000, blockade mean 0.25 sd 0.045, map drawn over 16
             maps, pool drawn over 8 pools)
  brief 31d  accuracy at 0.25 - 2sd = 0.16, not just at the mean    -> Q27F
             (BLKS includes 0.16 and reports `at_minus_2sd_0.16`)
  brief 31e  name the physical re-read mechanism and its yield cost -> Q27E
             (rolling circle / recapture / shuttling, with the common-mode
             error argument that decides between them)

DUPLICATING THAT WOULD HAVE BEEN THE WRONG CALL. Re-implementing five items
that are already queued would have spent the night's remaining compute
producing a second copy of the same numbers, and a >10 h run has one scarce
resource. What this module adds instead is the thing a duplicate could not
give: an AUDIT that each sub-ask is actually answered, with the number, and an
explicit NOT ANSWERED where it is not.

Q31R is therefore a roll-up. It runs no simulation, it reads results/s13/raw
only, and it degrades to "NOT RUN" per sub-ask rather than to a stale number.
The ONE thing it recomputes is nothing at all -- if Q27F did not run, 31d is
reported as unanswered rather than answered from a different item's grid.
"""
from __future__ import annotations

import time

from src.s13.common13 import S13_MARKS, prereg, record
from src.s13.part_q24 import _raw

# sub-ask -> (item that answers it, what to pull out of that item's detail)
COVERAGE = {
    "31a >=24 draws x >=16 pools; does 8/8 hold as 24/24": "Q27A",
    "31b coherent OAT +-50%, draw-averaged, ranked by elasticity": "Q27B",
    "31b' the same perturbations with dependents re-derived": "Q27C",
    "31c Latin hypercube >=2000 draws; P(N=5 works)": "Q27D",
    "31d accuracy at 0.25-2sd = 0.16, not just at the mean": "Q27F",
    "31e the physical re-read mechanism and its yield cost": "Q27E",
}


def register() -> None:
    prereg("Q31R", ("none", None),
           "The N = 5 arm is the project's only live claim at the measured "
           "blockade, and it currently rests on 8 draws x 8 pools. Hardening it "
           "means four separate things -- more draws and pools, a sensitivity "
           "ranking, a full-ledger probability, and the tail of the MEASURED "
           "blockade distribution -- plus one thing no simulation can supply: "
           "the physical mechanism that actually delivers five reads of one "
           "molecule, and what it costs in yield. Q27 was queued earlier this "
           "session against exactly that specification.",
           "audit, do not duplicate. For each of the brief's five sub-asks, "
           "name the item that answers it, pull the number out of that item's "
           "recorded detail, and mark the sub-ask ANSWERED or NOT ANSWERED. An "
           "unanswered sub-ask is reported as unanswered; it is never filled "
           "from a neighbouring item's grid. DELIVERABLE: the hardened N = 5 "
           "statement with 24/24 (or not), the elasticity ranking, P(N = 5 "
           "works), the accuracy at blockade 0.16, and the named mechanism. "
           "No gate -- every number here is scored by the item that measured "
           "it.", S13_MARKS,
           note="BLIND -- this item asserts nothing of its own and cannot be "
                "tuned; it reports what other pre-registered items measured")


def q31r():
    t0 = time.time()
    rows, missing = [], []
    d_a, d_b, d_c = _raw("Q27A"), _raw("Q27B"), _raw("Q27C")
    d_d, d_e, d_f = _raw("Q27D"), _raw("Q27E"), _raw("Q27F")
    for ask, item in COVERAGE.items():
        d = _raw(item)
        rows.append({"sub_ask": ask, "answered_by": item,
                     "answered": bool(d), "reading":
                         (d or {}).get("reading", "") if d else "NOT RUN"})
        if not d:
            missing.append(ask)

    hardened = None
    if d_a:
        hardened = {
            "acc": d_a.get("acc_draw_and_pool_averaged"),
            "sem": d_a.get("sem_over_draws"),
            "n_draws": d_a.get("n_draws"), "n_pools": d_a.get("n_pools"),
            "draws_clearing": d_a.get("clearing_fraction"),
            "holds_at_full_width": d_a.get("holds"),
            "variance_components": d_a.get("variance_components"),
        }
    elasticity = None
    if d_b:
        elasticity = {"ranking": (d_b.get("ranking_by_max_abs_delta") or [])[:12],
                      "n_killers": d_b.get("n_killers"),
                      "base_acc": d_b.get("base_acc"),
                      "delta": d_b.get("delta"),
                      "caveat": d_b.get("caveat")}
    if d_c:
        elasticity = dict(elasticity or {})
        elasticity["coherent_sign_flips_vs_OAT"] = d_c.get("n_sign_flips")
        elasticity["why_coherent_is_the_real_one"] = d_c.get(
            "why_this_is_the_real_one")
    p_works = None
    if d_d:
        p_works = {"P_N5_works": d_d.get("p_works"),
                   "n_draws": d_d.get("n_draws"),
                   "n_evaluated": d_d.get("n_evaluated"),
                   "reads_per_draw": d_d.get("reads_per_draw"),
                   "percentiles": d_d.get("accuracy_percentiles"),
                   "ranked_by_influence": (d_d.get("ranked_by_influence")
                                           or [])[:8],
                   "blockade_distribution": d_d.get("blockade_distribution"),
                   "read_count_caveat": d_d.get("read_count_caveat")}
    tail = None
    if d_f:
        tail = {"at_the_mean": d_f.get("at_the_mean"),
                "at_minus_2sd_0.16": d_f.get("at_minus_2sd_0.16"),
                "survives_at_minus_2sd": d_f.get("survives_at_minus_2sd"),
                "distribution_averaged": d_f.get("distribution_averaged"),
                "rows": d_f.get("rows")}
    mech = None
    if d_e:
        mech = {"mechanisms": list((d_e.get("mechanisms") or {}).keys()),
                "recommendation": d_e.get("recommendation"),
                "the_decisive_distinction": d_e.get("the_decisive_distinction"),
                "yield_arithmetic": d_e.get("yield_arithmetic"),
                "common_mode_breakeven_sigma":
                    d_e.get("common_mode_breakeven_sigma")}

    n_ans = sum(1 for r in rows if r["answered"])
    verdict_bits = []
    if hardened:
        verdict_bits.append(
            f"N=5 at {hardened['n_draws']} draws x {hardened['n_pools']} pools: "
            f"{hardened['acc']:.4f} +-{hardened['sem']:.4f}, clearing fraction "
            f"{hardened['draws_clearing']}, holds at full width "
            f"{hardened['holds_at_full_width']}")
    if tail:
        verdict_bits.append(
            f"at blockade 0.16 (-2sd) it reads {tail['at_minus_2sd_0.16']:.4f} "
            f"and survives={tail['survives_at_minus_2sd']}")
    if p_works:
        verdict_bits.append(f"P(N=5 works) = {p_works['P_N5_works']}")
    if mech:
        verdict_bits.append(f"mechanism: {mech['recommendation'][:120]}")
    detail = {
        "coverage": rows, "n_answered": n_ans, "n_sub_asks": len(rows),
        "not_answered": missing,
        "hardened_claim": hardened, "elasticity": elasticity,
        "p_works": p_works, "blockade_tail": tail, "mechanism": mech,
        "why_this_is_an_audit_and_not_a_rerun":
            "Q27 was queued earlier in this session against the same "
            "specification (24 draws x 16 pools, OAT +-50%, a 2000-draw Latin "
            "hypercube over the full ledger including the map draw, the corpus "
            "and the measured blockade distribution, the 0.16 tail, and the "
            "three re-read mechanisms). Re-implementing it would have spent the "
            "night's remaining compute on a second copy of the same numbers.",
        "reading": ("; ".join(verdict_bits) if verdict_bits else
                    f"none of the {len(rows)} sub-asks has run yet"),
    }
    record("Q31R", "Q31", float(n_ans), 0.0, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def queue() -> list[dict]:
    return [
        # `needs` names the two items whose absence would make the roll-up
        # meaningless rather than merely partial: the widened claim itself and
        # the tail of the measured blockade distribution. The other three are
        # reported as NOT ANSWERED if they have not run, which is the honest
        # degradation. Deferring on all five would let one blocked item delete
        # the whole section.
        dict(id="Q31R", what="hardened N=5 roll-up over Q27A-Q27F", fn=q31r,
             register=register, max_reads=0, est_s=120, gates=["Q31R"],
             needs=["Q27A", "Q27F"]),
    ]
