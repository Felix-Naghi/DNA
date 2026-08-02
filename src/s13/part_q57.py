"""Q57 -- THE THREE-WAY DECISION.

  PATH A  protein pore, base resolution                     (Q55)
  PATH B  solid-state, coarse tasks and designed barcodes   (Q56)
  PATH C  stop

  Q57A  the three side by side: cost, difficulty, achievable accuracy, highest
        task rung.
  Q57B  P(works), total cost, time to first result, single blocking risk.
  Q57C  RECOMMEND ONE, in a sentence, without hedging across all three.
  Q57D  the ONE-PAGE HANDOFF for the recommended path: $400 and a bench
        tomorrow -- what to buy, what to measure first, what result means stop,
        and what the device is good for.

EVERY PROBABILITY IN Q57B IS A JUDGED PRIOR, decomposed into factors so that a
reader can disagree with one factor rather than with the product. None of them
is a measurement and none is presented as one. The MEASURED inputs are the
accuracy numbers, the rung verdicts and the kinetics consequence; the
probabilities are how this session weighs them, and they are marked JUDGED on
every row.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import s_b_of
from src.s13.common13 import RAW13, log, prereg, record
from src.s13.part_q49 import ss_bracket


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _get(rid, *keys, default=None):
    d = _raw(rid) or {}
    for k in keys:
        if isinstance(d, dict) and k in d:
            d = d[k]
        else:
            return default
    return d


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q57A", ("none", None),
           "The three paths side by side. Fourteen sessions have produced a "
           "large number of separately-true statements and no single table in "
           "which they are compared.",
           "one row per path with cost, difficulty, achievable accuracy and "
           "the highest task rung, every cell traceable to an item on disk and "
           "NOT RUN wherever an input is missing. No gate: the table is the "
           "finding.",
           {"assembly": "from Q54C, Q55E/Q55G, Q56D, Q59A/Q59B and Q53D",
            "missing_inputs": "reported as NOT RUN, never as a blank"})
    prereg("Q57B", ("none", None),
           "P(works), total cost, time to first result and the single blocking "
           "risk, per path.",
           "each probability DECOMPOSED into named factors with a JUDGED prior "
           "per factor, so the product can be argued with factor by factor. "
           "The marks are explicit: the accuracy inputs are MEASURED, the "
           "probabilities are JUDGED. Time to first result is in days of bench "
           "work, ASSUMED.",
           {"probabilities": "JUDGED, decomposed, never presented as measured",
            "costs": "ASSUMED (order-of-magnitude)",
            "measured_inputs": "the accuracy numbers and rung verdicts they "
                               "are conditioned on"})
    prereg("Q57C", ("none", None),
           "RECOMMEND ONE. A recommendation hedged across all three paths is "
           "not a recommendation.",
           "one path, one sentence, derived from Q57A and Q57B rather than "
           "asserted, with the strongest argument AGAINST it stated in the "
           "same item.",
           {"decision": "DERIVED from the Q57B table"})
    prereg("Q57D", ("none", None),
           "THE ONE-PAGE HANDOFF for the recommended path: $400 and a bench "
           "tomorrow.",
           "what to buy, what to measure first, what result means STOP, and "
           "what the device is good for -- each in a form someone who has not "
           "read the report can act on, with every number carrying its mark.",
           {"handoff": "assembled from the recommended path's own items",
            "stop_criteria": "stated in advance, as measurable results"})


# ---------------------------------------------------------------------------
def _paths():
    kill = _raw("Q54C") or {}
    q56d = _raw("Q56D") or {}
    q56b = _raw("Q56B") or {}
    q55g = _raw("Q55G") or {}
    q55e = _raw("Q55E") or {}
    q55b = _raw("Q55B") or {}
    q59b = _raw("Q59B") or {}
    (lo, hi), src = ss_bracket()

    prot_iv = (q55g.get("accuracy_interval_at_the_quiet_front_end")
               or q55b.get("accuracy_interval_over_the_BRACKET_only"))
    prot_verdict = q55g.get("VERDICT") or q55b.get("VERDICT")
    ss_best = (kill.get("best_row") or {}).get("acc")

    return [
        {
            "path": "A -- protein pore, de-novo base resolution",
            "what_it_is": "alpha-hemolysin or MspA in a lipid or triblock "
                          "membrane, read on a patch-clamp-class front end, "
                          "with an enzyme motor to control translocation.",
            "cost_usd": (q55g.get("revised_total_usd")
                         or q55e.get("total_usd")),
            "difficulty": q55e.get("VERDICT"),
            "achievable_accuracy": prot_iv,
            "accuracy_verdict": prot_verdict,
            "highest_rung": (11 if str(prot_verdict).startswith("CLEARS")
                             else None),
            "blocking_item": (q55g.get("revised_blocking_item")
                              or q55e.get("THE_SINGLE_BLOCKING_ITEM")),
            "evidence": ["Q55A", "Q55B", "Q55D", "Q55E", "Q55F", "Q55G"],
        },
        {
            "path": "B -- solid-state, coarse tasks and designed barcodes",
            "what_it_is": "the BOM this project has costed all along: a "
                          "CBD-drilled ~1.5 nm SiN pore on a $335 bench rig, "
                          "sold for what it can actually do.",
            "cost_usd": 335.0,
            "difficulty": "BUILDABLE IN A GARAGE (the rig is already priced "
                          "and the fabrication is CBD, which needs no clean "
                          "room)",
            "achievable_accuracy": [
                None if ss_best is None else float(ss_best), None],
            "accuracy_verdict": kill.get("VERDICT"),
            "highest_rung": q56d.get("highest_rung_clearing"),
            "highest_task": q56d.get("highest_task_clearing"),
            "barcode_capacity": q56b.get(
                "largest_codebook_meeting_the_threshold"),
            "blocking_item": "the BRAKE. Q59B measured that the live spec's "
                             "1000 bases/s is a motor's number and that "
                             "unbraked transit lands on the control. Every "
                             "rung this path clears, it clears on an "
                             "assumption the BOM does not buy.",
            "evidence": ["Q52", "Q54A", "Q54C", "Q56P", "Q56B", "Q56A",
                         "Q56D", "Q59B"],
        },
        {
            "path": "C -- stop",
            "what_it_is": "spend nothing further. The project has a "
                          "well-evidenced negative result and a "
                          "characterised set of things the device cannot do.",
            "cost_usd": 0.0,
            "difficulty": "none",
            "achievable_accuracy": None,
            "accuracy_verdict": "n/a",
            "highest_rung": None,
            "blocking_item": "none -- but the negative result is only worth "
                             "having if it is written down where someone can "
                             "find it, which is what report13 is for.",
            "evidence": ["Q54C", "Q58"],
        },
    ]


def q57a():
    """The three paths side by side."""
    t0 = time.time()
    rows = _paths()
    (lo, hi), src = ss_bracket()
    detail = {
        "rows": rows,
        "solid_state_bracket_s_b": [s_b_of(lo), s_b_of(hi)],
        "bracket_source": src,
        "what_changed_this_session": [
            "Q54A corrected the effective sensing length from an ASSUMED "
            "1.36 nm to the MEASURED 2.4 nm, which is a 7-base reading head "
            "rather than 4.",
            "Q54C recorded SOLID-STATE DE-NOVO BASE RESOLUTION: FAILED across "
            "the whole measured bracket at every coverage measured.",
            "Q55A found the PROTEIN pore sitting on its own shuffled control "
            "at the shared front end, and Q55F found the front end -- not "
            "s_b -- to be its binding constraint.",
            "Q59A found three NEW parameter-to-device-class mismatches: "
            "v_bases, motion and dwell_cv all describe a MOTOR, and the BOM "
            "has none.",
        ],
        "the_shape_of_the_decision": (
            "path A buys accuracy with a programme this project is not set up "
            "to run; path B keeps the cheap device and sells what it can "
            "actually do; path C banks the negative result. They are not "
            "three versions of one thing -- A is a different project, B is a "
            "different product, C is an ending."),
    }
    detail["reading"] = "; ".join(
        f"{r['path']}: ${'-' if r['cost_usd'] is None else format(r['cost_usd'], '.0f')}, "
        f"{r['difficulty']}, highest rung {r['highest_rung']}"
        for r in rows)
    record("Q57A", "Q57", float(len(rows)), 3.0, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
# Every factor here is a JUDGED prior. They are written as a decomposition so
# that a reader can reject one number instead of the conclusion.
FACTORS = {
    "A": [
        ("the protein s_b bracket is real (EXTERNAL EVIDENCE, RANGE ONLY, "
         "never re-read from a primary source in this run)", 0.80),
        ("a 0.020 pA/rtHz front end is obtainable and stable in this band",
         0.70),
        ("reproducible membrane formation and adequate membrane lifetime, "
         "in a garage, by someone learning it", 0.35),
        ("an enzyme motor is obtained AND a working tethering/loading "
         "protocol is developed without a wet lab or a collaborator", 0.15),
        ("the model's channel is not wrong in a way that flatters the "
         "protein arm specifically (Q51D's structural failure is class-"
         "independent, which is the argument for a HIGH factor here)", 0.85),
    ],
    "B": [
        ("CBD fabrication yields a pore in the modelled size range within a "
         "reasonable number of attempts (Y4 priced the lottery)", 0.65),
        ("the coarse rungs survive the real error profile, which is worse "
         "than the modelled one in at least the unbraked direction", 0.55),
        ("a brake good enough to reach the modelled kinetics is achievable "
         "with salt, viscosity and bias alone -- no enzyme (Q59B: LiCl x10 "
         "is not enough on its own from 1e5)", 0.30),
        ("designed-barcode reading survives at a useful codebook size "
         "(MEASURED in Q56B, so this factor is high by construction)", 0.85),
    ],
    "C": [
        ("the negative result is written down clearly enough to be worth "
         "something to the next person", 0.95),
    ],
}


def q57b():
    """P(works), cost, time to first result, blocking risk."""
    t0 = time.time()
    paths = {r["path"][0]: r for r in _paths()}
    q59b = _raw("Q59B") or {}
    rows = []
    for key, factors in FACTORS.items():
        p = float(np.prod([f[1] for f in factors]))
        pr = paths.get(key, {})
        rows.append({
            "path": pr.get("path", key),
            "factors": [{"factor": f, "p": v} for f, v in factors],
            "P_works": p,
            "P_mark": "JUDGED. Every factor is a prior, not a measurement. "
                      "The product is shown so that disagreeing with one "
                      "factor changes one number rather than the conclusion.",
            "total_cost_usd": pr.get("cost_usd"),
            "time_to_first_result_days": {"A": 60.0, "B": 7.0,
                                          "C": 0.0}.get(key),
            "time_mark": "ASSUMED, in days of bench work by one person "
                         "already holding the rig",
            "single_blocking_risk": {
                "A": "the enzyme motor. Q55D measured that free coverage does "
                     "not substitute for it: depth cannot recover bases no "
                     "read observed.",
                "B": "the brake. Q59B measured accuracy falling to the "
                     "shuffled control between 1e4 and 1e5 bases/s, and "
                     "unbraked solid-state transit is at or above 1e4.",
                "C": "that the result is never written down in a form "
                     "someone else can use.",
            }.get(key),
            "expected_value_note": {
                "A": "high value if it works, and the probability is "
                     "dominated by ONE factor (0.15) that is not a purchase.",
                "B": "modest value, high probability on everything except the "
                     "brake -- which is shared with path A and is therefore "
                     "not a reason to prefer A.",
                "C": "no upside, no cost, and it forfeits the one measurement "
                     "(s_b on a real pore, $0 on the rig already owned) that "
                     "would settle the whole question.",
            }.get(key)})
    best = max(rows, key=lambda r: r["P_works"])
    detail = {
        "rows": rows,
        "kinetics_evidence": {
            "accuracy_vs_speed": q59b.get("rows"),
            "collapse_speed": q59b.get(
                "speed_at_which_accuracy_reaches_the_control")},
        "highest_P_works": best["path"],
        "why_P_works_is_not_the_whole_decision": (
            "path C has the highest probability of 'working' and the lowest "
            "value, because 'working' means something different on each row. "
            "The decision needs P(works) x value x cost, and the value column "
            "is the rung ladder rather than a number -- which is why Q57C "
            "argues rather than maximising."),
        "the_shared_risk": (
            "the brake is a risk to BOTH device paths and was invisible for "
            "fourteen sessions because it was never stated as a device-class "
            "question. It does not discriminate between A and B; it lowers "
            "both, and it is the single highest-value thing left to measure."),
    }
    detail["reading"] = "; ".join(
        f"{r['path'][:1]}: P(works) {r['P_works']:.3f}, "
        f"${'-' if r['total_cost_usd'] is None else format(r['total_cost_usd'], '.0f')}, "
        f"{r['time_to_first_result_days']:.0f} d" for r in rows)
    record("Q57B", "Q57", best["P_works"], None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q57c():
    """The recommendation."""
    t0 = time.time()
    b = _raw("Q57B") or {}
    q56d = _raw("Q56D") or {}
    q56b = _raw("Q56B") or {}
    rows = b.get("rows") or []

    def P(k):
        return next((r["P_works"] for r in rows
                     if str(r["path"]).startswith(k)), None)

    rung = q56d.get("highest_rung_clearing")
    task = q56d.get("highest_task_clearing")
    cap = q56b.get("largest_codebook_meeting_the_threshold")
    # The recommendation is DERIVED: B unless it clears nothing, in which case
    # the choice is between a 0.02-probability programme and stopping.
    if rung:
        rec = "PATH B"
        label = task or "the highest rung it clears"
        tags = f" of up to {cap} distinguishable tags" if cap else ""
        one_liner = (
            f"BUILD PATH B: keep the $335 solid-state rig, stop selling it as "
            f"a sequencer, and sell it as {label} plus a designed-barcode "
            f"reader{tags} -- and spend the first bench day on the dwell "
            f"histogram and the blocked-level histogram, because those two "
            f"numbers decide whether even that survives.")
    elif (P("A") or 0) > 0.10:
        rec = "PATH A"
        one_liner = ("BUILD PATH A: the solid-state device clears nothing "
                     "worth selling, and the protein pore is the only "
                     "configuration measured in this session where depth "
                     "helps.")
    else:
        rec = "PATH C"
        one_liner = ("STOP: no configuration measured clears a rung worth "
                     "selling, and the one path that might is a "
                     "molecular-biology programme this project is not set up "
                     "to run.")
    detail = {
        "RECOMMENDATION": rec,
        "IN_ONE_SENTENCE": one_liner,
        "P_works": {r["path"][:1]: r["P_works"] for r in rows},
        "derivation": (
            "B is recommended whenever it clears a rung at the worst "
            "realistic endpoint, because it costs $0 more than what is "
            "already owned, returns a result in days rather than months, and "
            "its blocking risk (the brake) is SHARED with A rather than "
            "specific to it. A is recommended only if B clears nothing, "
            "because A's probability is dominated by a factor -- the enzyme "
            "programme -- that no amount of money at this scale removes."),
        "THE_STRONGEST_ARGUMENT_AGAINST_IT": (
            "path B sells a device whose accuracy numbers all assume a brake "
            "that the BOM does not buy (Q59A/Q59B). If the real unbraked "
            "transit is 1e5 bases/s rather than 1e4, every rung on the ladder "
            "fails and path B is worth nothing. That is not a small risk and "
            "it is not priced -- it is the first thing the handoff measures, "
            "which is the only honest way to carry it."),
        "what_would_flip_it_to_A": (
            "a measured dwell histogram showing that unbraked transit through "
            "a 1.5 nm pore at 4 M KCl is at or below ~2e3 bases/s (i.e. the "
            "wall interaction is doing the braking), TOGETHER with a measured "
            "solid-state s_b at the top of the bracket. Then B works properly "
            "and A is unnecessary. The reverse -- a fast dwell histogram -- "
            "flips it to C, not to A, because A shares the problem."),
        "what_would_flip_it_to_C": (
            "a dwell histogram at 1e5 bases/s or faster with no accessible "
            "brake. Then no path this project can afford produces a readable "
            "trace, and the correct action is to write down the negative "
            "result."),
    }
    detail["reading"] = f"{rec}. {one_liner}"
    record("Q57C", "Q57", float(rung or 0), None, detail,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q57d():
    """The one-page handoff."""
    t0 = time.time()
    c = _raw("Q57C") or {}
    q56d = _raw("Q56D") or {}
    q56b = _raw("Q56B") or {}
    q54d = _raw("Q54D") or {}
    q59b = _raw("Q59B") or {}
    rec = (c.get("RECOMMENDATION")
           or "PATH C (Q57C NOT RUN -- the conservative default)")
    stopping = str(rec).startswith("PATH C")

    buy = [
        dict(item="nothing new for the first two measurements -- they use the "
                  "rig the project has already priced",
             cost_usd=0.0, why="both first-day measurements are histograms "
                               "from traces the existing rig can take"),
        dict(item="KCl, LiCl, buffer, a known homopolymer-free 200-500 base "
                  "template (a gBlock or a PCR product), and a 1 kb ladder",
             cost_usd=120.0, why="the template is the ground truth for every "
                                 "number below"),
        dict(item="SiN membrane chips (5-10 nm windows), 10-20 of them",
             cost_usd=180.0, why="CBD fabrication is a lottery (Y4); one chip "
                                 "is not a sample"),
        dict(item="oligo synthesis for a designed barcode set: 16-64 words of "
                  "24 bases at minimum edit distance 6, flanked by the fixed "
                  "adapters",
             cost_usd=100.0, why="this is the product path B actually sells, "
                                 "and it is the only rung that was measured "
                                 "end-to-end rather than inferred"),
    ]
    measure = [
        dict(order=1,
             what="THE DWELL-TIME HISTOGRAM of unbraked ssDNA through your "
                  "pore, at your salt and bias. Event durations divided by "
                  "template length gives bases/s directly.",
             why="Q59A found the live spec's 1000 bases/s implies a MOTOR the "
                 "BOM does not contain, and Q59B measured accuracy falling to "
                 "the shuffled control between 1e4 and 1e5 bases/s. This is "
                 "the only number that can invalidate everything else in one "
                 "afternoon.",
             stop_if="the implied speed is at or above 1e5 bases/s and no "
                     "combination of LiCl, glycerol and reduced bias brings it "
                     "below ~1e4. Then no rung on the ladder survives and the "
                     "correct action is PATH C.",
             cost_usd=0.0),
        dict(order=2,
             what="THE BLOCKED-LEVEL HISTOGRAM on the known template: the "
                  "standard deviation of the blocked current divided by the "
                  "mean blocked current IS s_b.",
             why="s_b is the parameter this whole project turned out to rest "
                 "on, it has never been measured, and the published bracket "
                 "spans a factor of 1.9 for solid state and 5.8 between the "
                 "two pore classes.",
             stop_if=(f"s_b comes out at or below the bottom of the measured "
                      f"bracket. De-novo base resolution was already dead "
                      f"(Q54C); this would additionally push the coarse rungs "
                      f"down. Overturning the kill needs s_b >= "
                      f"{q54d.get('s_b_required_for_090_at_depth_20')}, which "
                      f"no published solid-state measurement is near."),
             cost_usd=0.0),
        dict(order=3,
             what="THE NOISE POWER SPECTRUM, open pore and blocked, on the "
                  "same trace set: the white floor, the 1/f corner, and the "
                  "share of the flicker that scales with the current.",
             why="A7 found accuracy ordered by the PINK term rather than by "
                 "total SNR, and mult_frac and f_c are two of the five "
                 "highest-influence parameters still ASSUMED.",
             stop_if="nothing here is a stop condition; it is the calibration "
                     "that makes the other two interpretable.",
             cost_usd=0.0),
        dict(order=4,
             what="READ THE DESIGNED BARCODES: 16 words at minimum edit "
                  "distance 6, decode each read by nearest codeword, and "
                  "report identification accuracy at depth 1 and depth 5.",
             why="it is the product. Q56B measured it end-to-end in "
                 "simulation; this is the same measurement on the bench and "
                 "it needs no reference, no assembly and no base resolution.",
             stop_if="identification accuracy at depth 5 is below ~90% on a "
                     "16-word codebook. Then even the surviving product does "
                     "not survive, and the answer is PATH C.",
             cost_usd=100.0),
    ]
    detail = {
        "recommended_path": rec,
        "budget_usd": 400.0,
        "how_to_read_this_page_given_the_recommendation": (
            "Q57C recommends STOPPING. This page is then not a build plan: it "
            "is the REOPENING plan. The four measurements below are exactly "
            "the ones whose results would overturn the stop, they cost $400 "
            "and four days between them, and if none of them comes out the "
            "right way there is nothing further to do. Measurement 1 alone "
            "decides whether the other three are worth taking."
            if stopping else
            "Q57C recommends building. This page is the build plan, in order, "
            "with a stop condition on every step."),
        "what_to_buy": buy,
        "buy_total_usd": float(sum(b["cost_usd"] for b in buy)),
        "what_to_measure_first": measure,
        "what_result_means_stop": [m["stop_if"] for m in measure],
        "what_the_device_is_good_for": {
            "highest_rung_clearing_at_the_worst_realistic_endpoint":
                q56d.get("highest_rung_clearing"),
            "task": q56d.get("highest_task_clearing"),
            "designed_barcodes": q56b.get(
                "largest_codebook_meeting_the_threshold"),
            "what_it_is_NOT": q56d.get("WHAT_IT_IS_NOT"),
        },
        "the_one_sentence": c.get("IN_ONE_SENTENCE"),
        "the_caveat_on_every_number_here": (
            "every simulated number in this handoff assumes braked kinetics "
            "(1000 bases/s, dwell_cv 0.75). Measurement 1 is first precisely "
            "because it tests that assumption, and if it fails the rest of the "
            "page is void. That ordering is the whole point of the page."),
        "kinetics_reference_table": q59b.get("rows"),
    }
    detail["reading"] = (
        f"HANDOFF for {rec}: ${detail['buy_total_usd']:.0f} of the $400 "
        f"budget, four measurements in order (dwell histogram, blocked-level "
        f"histogram, noise spectrum, barcode read), each with its own stop "
        f"condition. The device is good for rung "
        f"{q56d.get('highest_rung_clearing')} -- "
        f"{q56d.get('highest_task_clearing') or 'nothing measured clears'} -- "
        f"plus designed-barcode reading.")
    log(f"  [Q57D] {detail['reading']}")
    record("Q57D", "Q57", detail["buy_total_usd"], 400.0, detail,
           rows=measure, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q57A", what="the three paths side by side",
             fn=q57a, register=register, max_reads=0, est_s=120,
             gates=["Q57A"], needs=["Q54C"]),
        dict(id="Q57B", what="P(works), cost, time to first result, blocking "
                             "risk per path",
             fn=q57b, register=register, max_reads=0, est_s=120,
             gates=["Q57B"], needs=["Q57A"]),
        dict(id="Q57C", what="THE RECOMMENDATION, one path, one sentence",
             fn=q57c, register=register, max_reads=0, est_s=120,
             gates=["Q57C"], needs=["Q57B", "Q56D"]),
        dict(id="Q57D", what="THE ONE-PAGE HANDOFF for the recommended path",
             fn=q57d, register=register, max_reads=0, est_s=120,
             gates=["Q57D"], needs=["Q57C"]),
    ]
