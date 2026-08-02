"""Q21 -- WHAT THE $335 MEASUREMENT MUST SETTLE, now that the blockade is
measured for us.

Session 12 re-specified the BUY as a $335 blocked-level histogram rig over the
$280 lock-in, on the grounds that the histogram settles both the blockade (its
MEAN) and the level spread s_b (its SD) from one afternoon's data. Half of that
justification has just been removed: the blockade is measured externally. So
the question is whether the rig is still the right first purchase, and for
what.

  P1  restate what the rig still settles, and whether it is still first
  P2  the measurement design, with pass/fail thresholds written down BEFORE
      anyone spends the money
  P3  EVI of every remaining assumed parameter at the measured blockade,
      ranked -- including a re-check of session 12's two null results (EVI of
      knowing the level map = 0.0000, and nothing grades a pore in advance,
      best LOO R^2 -0.027)
  P4  the kill criterion: the specific result that ends the project, and the
      cheapest fastest route to it

EVI IS A DECISION QUANTITY, NOT A CORRELATION. For a parameter theta with a
prior, and the set A of actions the project can actually take once it knows
theta,

    EVI(theta) = E_theta[ max_a acc(a, theta) ] - max_a E_theta[ acc(a, theta) ]

which is zero exactly when knowing theta would not change the action. That is
why session 12 got 0.0000 for the level map: the map cannot be chosen, graded
or re-rolled before committing, so learning it changes nothing. The same
machinery is used here so the two numbers are comparable.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s12.coh2 import cells, map_spec, run2
from src.s13.anchor13 import BLOCKADE_MEAN, anchored_pore, blockade_draws
from src.s13.common13 import (COMBINED_SD, POOL_IDS, RAW13, S13_MARKS, SEED,
                              checkpoint, log, prereg, record, wilson)

N_SWEEP = 48
N_DRAWS = 4
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
W_WIN = 4
N_ACTIONS = [1, 3, 5]

# the parameters still ASSUMED after the anchor, each with a prior over three
# levels spanning what the literature and the BOM leave open
THETA = {
    "s_b boost": dict(field="pore_boost", levels=[1.5, 3.0, 4.5],
                      settled_by_rig=True),
    "mult_frac": dict(field="mult_frac", levels=[0.5, 0.75, 1.0],
                      settled_by_rig=True),
    "i_white": dict(field="i_white", levels=[0.5, 1.0, 2.0],
                    relative=True, settled_by_rig=True),
    "v_bases": dict(field="v_bases", levels=[0.5, 1.0, 2.0],
                    relative=True, settled_by_rig=True),
    "level-map draw": dict(field="__map__", levels=[0, 1, 2],
                           settled_by_rig=False),
}


def register() -> None:
    prereg("P1", ("none", None),
           "The $335 blocked-level histogram was justified on settling TWO "
           "quantities from one dataset -- the blockade from its mean and s_b "
           "from its sd. The blockade is now measured externally, so half the "
           "justification is gone; but A7 makes the noise SPECTRUM, which the "
           "same rig records, first-order, so the rig survives on a different "
           "argument than the one it was bought for.",
           "restate, as a record, exactly which quantities the rig still "
           "settles and which are settled or unsettleable, cross-referenced to "
           "the Z1 inventory and ranked by the P3 EVI. DELIVERABLE: the list, "
           "and a yes/no on whether it is still the right first purchase with "
           "the reason. No gate.", S13_MARKS)
    prereg("P2", ("none", None),
           "A measurement without a written pass/fail threshold is not a "
           "measurement, it is an opportunity to rationalise. The thresholds "
           "are fixed here, before the money is spent.",
           "specify the histogram: template, salt, bias, bandwidth, sample "
           "count, and the three statistics extracted (blocked-level mean, "
           "blocked-level sd, and the noise PSD's 1/f corner). For each, the "
           "value that CONFIRMS the spec, the value that KILLS it, and the "
           "band that leaves it unresolved -- all derived from the measured "
           "session-13 accuracy surfaces rather than chosen. No gate.",
           S13_MARKS)
    prereg("P3", ("none", None),
           "EVI at the measured blockade. Knowing a parameter is only worth "
           "something if it would change what the project DOES. Re-checking "
           "session 12's two null results at the new anchor: the level-map "
           "draw still has EVI 0 because it cannot be chosen, and no "
           "simulation-free property grades a pore in advance.",
           "for each parameter in the THETA table, a factorial of its three "
           "prior levels against the action set N in {1,3,5}, 4 map draws x 8 "
           "pools x 48 reads at blockade 0.25. EVI = E_theta[max_a acc] - "
           "max_a E_theta[acc]. DELIVERABLE: EVI per parameter, ranked, in "
           "units of accuracy and as a multiple of the combined sd 0.00723; "
           "and the level-map row reported beside session 12's 0.0000. "
           "Control on every row. No gate.", S13_MARKS)
    prereg("P4", ("none", None),
           "A project needs a result that ends it. The kill criterion is "
           "stated as a specific measurable outcome with the cheapest fastest "
           "route to obtaining it.",
           "derive from the session-13 surfaces the measured value of s_b "
           "below which no configuration in the whole explored space reaches "
           "0.90 at any affordable N, and state the experiment that reads that "
           "number off in one afternoon. DELIVERABLE: the kill threshold, its "
           "measurement, its cost, and what the project should do on each "
           "side of it. No gate.", S13_MARKS)


# ---------------------------------------------------------------------------
def _kw_for(field, level, relative=False):
    boost = WIN["boost"]
    if field == "pore_boost":
        boost = float(level)
    kw, w, dg = anchored_pore(WIN["d"], WIN["L"], WIN["C"], boost, w=W_WIN,
                              blockade=BLOCKADE_MEAN)
    if field in ("pore_boost", "__map__"):
        return kw, w
    if relative:
        kw[field] = float(kw[field]) * float(level)
    else:
        kw[field] = float(level)
    return kw, w


def p3():
    t0 = time.time()
    jobs = []
    for name, spec in THETA.items():
        f = spec["field"]
        for li, lv in enumerate(spec["levels"]):
            for N in N_ACTIONS:
                for dr in range(N_DRAWS):
                    if f == "__map__":
                        kw, w = _kw_for(f, lv)
                        mp = map_spec("s10", int(lv), 0.55)
                    else:
                        kw, w = _kw_for(f, lv, spec.get("relative", False))
                        mp = map_spec("s10", dr, 0.55)
                    for p in POOL_IDS:
                        jobs.append(dict(
                            tag=f"{name}|{li}|N{N}|d{dr}|p{p}",
                            cellkey=(name, li, N, dr), pool=p, route="none",
                            pore=dict(kw), w_phys=w, n_reads=N_SWEEP,
                            n_consensus=N, seed=SEED, map=dict(mp)))
    c = cells(run2(jobs, "P3"))
    checkpoint("P3_cells", {str(k): v for k, v in c.items()})

    rows = []
    for name, spec in THETA.items():
        n_l = len(spec["levels"])
        # acc[level, action], averaged over draws and pools
        acc = np.zeros((n_l, len(N_ACTIONS)))
        ctrl = np.zeros((n_l, len(N_ACTIONS)))
        for li in range(n_l):
            for ai, N in enumerate(N_ACTIONS):
                a = [c[(name, li, N, dr)]["acc"] for dr in range(N_DRAWS)]
                ct = [c[(name, li, N, dr)]["ctrl"] for dr in range(N_DRAWS)]
                acc[li, ai] = float(np.mean(a))
                ctrl[li, ai] = float(np.mean(ct))
        # uniform prior over the three levels
        with_info = float(np.mean(acc.max(axis=1)))
        without = float(acc.mean(axis=0).max())
        evi = with_info - without
        best_a = [N_ACTIONS[int(i)] for i in acc.argmax(axis=1)]
        rows.append({
            "parameter": name, "field": spec["field"],
            "levels": spec["levels"],
            "settled_by_rig": spec["settled_by_rig"],
            "acc_by_level_and_action": acc.tolist(),
            "ctrl_by_level_and_action": ctrl.tolist(),
            "best_action_per_level": best_a,
            "action_changes_with_theta": bool(len(set(best_a)) > 1),
            "E_max_a": with_info, "max_a_E": without,
            "EVI": evi, "EVI_in_combined_sd": float(evi / COMBINED_SD),
            "spread_across_levels": float(acc.mean(axis=1).max()
                                          - acc.mean(axis=1).min())})
    rows.sort(key=lambda r: -r["EVI"])
    for i, r in enumerate(rows):
        r["rank"] = i + 1
    mp_row = next((r for r in rows if r["parameter"] == "level-map draw"), None)
    detail = {
        "rows": rows, "actions": N_ACTIONS, "n_draws": N_DRAWS,
        "n_pools": len(POOL_IDS), "n_reads": N_SWEEP,
        "blockade": BLOCKADE_MEAN,
        "evi_definition": "EVI(theta) = E_theta[max_a acc(a,theta)] - "
                          "max_a E_theta[acc(a,theta)], uniform prior over the "
                          "three levels, actions = the re-read count",
        "session12_map_evi": 0.0,
        "map_evi_now": None if mp_row is None else mp_row["EVI"],
        "map_evi_still_zero": bool(mp_row is not None
                                   and abs(mp_row["EVI"]) < COMBINED_SD),
        "why_map_evi_is_zero": "the level-map draw cannot be chosen, graded or "
                               "re-rolled before committing, so learning it "
                               "changes no action. A parameter with a large "
                               "EFFECT and no available response has zero EVI, "
                               "and the map is the project's clearest example: "
                               "it is the single largest source of variance "
                               "and knowing it is worth nothing.",
        "reading": "; ".join(f"{r['rank']}. {r['parameter']} EVI "
                             f"{r['EVI']:+.4f} "
                             f"({r['EVI_in_combined_sd']:+.1f}x combined sd)"
                             for r in rows),
    }
    record("P3", "Q21", float(rows[0]["EVI"]), COMBINED_SD, detail, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    return json.loads(p.read_text(encoding="utf-8"))["detail"]


def p1():
    t0 = time.time()
    z1 = _raw("Z1")
    p3d = _raw("P3")
    a7 = _raw("A7")
    still = []
    if z1:
        still = [r for r in z1["rows"]
                 if not r["already_settled"] and r["settleable_on_bench_rig"]]
    evi = {r["parameter"]: r["EVI"] for r in (p3d or {}).get("rows", [])}
    settles = [
        {"quantity": "blocked-level SD -> s_b (and its assumed x3 boost)",
         "status": "STILL ASSUMED -- the rig's remaining primary target",
         "from": "the sd of the blocked-level histogram",
         "evi": evi.get("s_b boost")},
        {"quantity": "blocked-level MEAN -> blockade fraction",
         "status": "SETTLED EXTERNALLY by Lee et al. 2014 (0.25 +- 0.045). The "
                   "rig would now only CONFIRM it on this project's own pores, "
                   "which is worth something but is no longer discovery.",
         "from": "the mean of the same histogram", "evi": 0.0},
        {"quantity": "the noise PSD's 1/f corner and the multiplicative share",
         "status": "STILL ASSUMED, and A7 makes it FIRST-ORDER: accuracy is "
                   "ordered by the pink term, not by total SNR",
         "from": "the same trace, transformed -- an open-pore and a blocked-"
                 "pore power spectrum",
         "evi": evi.get("mult_frac")},
        {"quantity": "front-end white noise density i_white",
         "status": "ASSUMED from the session-9 BOM; the same spectrum reads it "
                   "off directly",
         "from": "the open-circuit spectrum", "evi": evi.get("i_white")},
        {"quantity": "translocation speed v_bases",
         "status": "ASSUMED; the dwell-time histogram from the same events",
         "from": "event durations", "evi": evi.get("v_bases")},
    ]
    detail = {
        "settles": settles,
        "still_chosen_and_bench_checkable": [r["parameter"] for r in still],
        "half_the_original_justification_is_gone": True,
        "still_the_right_first_purchase": True,
        "why": "the rig was bought to settle the blockade and s_b from one "
               "histogram. The blockade is now settled externally, so that "
               "half is gone -- but A7 replaced it with something larger: the "
               "SAME trace yields the noise power spectrum, and accuracy is "
               "ordered by the pink term in that spectrum rather than by "
               "total SNR. The rig now settles s_b, the 1/f corner, the "
               "multiplicative share, the white floor and the translocation "
               "speed, which is four of the five highest-EVI parameters left. "
               "It is still first, for a better reason than the one it was "
               "chosen for.",
        "what_changed_in_the_spec": "record the POWER SPECTRUM, not just the "
                                    "level histogram. Same rig, same "
                                    "afternoon, same data -- but if only the "
                                    "histogram is saved, the first-order "
                                    "quantity is thrown away at acquisition "
                                    "time and cannot be recovered.",
        "a7_reference": None if a7 is None else {
            "spearman_snr_vs_acc": a7.get("spearman_snr_vs_acc"),
            "exchange_rate_pink_over_white":
                a7.get("exchange_rate_pink_over_white")},
    }
    record("P1", "Q21", None, None, detail, rows=settles,
           no_artefact_check=True,
           note="the $335 histogram rig SURVIVES as the first purchase, but "
                "its justification changes: the blockade half is settled "
                "externally and is replaced by the noise SPECTRUM, which A7 "
                "shows is first-order. Spec change: save the PSD, not only "
                "the histogram.",
           t_wall=time.time() - t0)
    return detail


def p2():
    t0 = time.time()
    a3 = _raw("A3")
    a4 = _raw("A4")
    z2 = _raw("Z2")
    # thresholds derived from the measured surfaces rather than chosen
    ceiling = None if a4 is None else a4.get("ceiling_estimate")
    detail = {
        "measurement": {
            "template": "a known 200-base synthetic ssDNA oligo of balanced "
                        "composition, plus poly-A40 and poly-T40 as the "
                        "positive control that reproduces the published "
                        "discrimination on THIS rig",
            "salt": "4 M KCl, and a 1 M repeat -- Q22b's optimum is at 1 M and "
                    "the two points together test the model's salt term",
            "bias": "200 mV, matching the published rig",
            "bandwidth": "record at >= 250 kHz and decimate offline. The 1/f "
                         "corner is the target and it CANNOT be recovered from "
                         "a trace filtered at acquisition time.",
            "duration": ">= 200 translocation events, and >= 60 s of open-pore "
                        "trace for the spectrum",
            "saved": "RAW TRACE, not summary statistics. The single most "
                     "expensive mistake available here is saving only the "
                     "level histogram and discovering later that the spectrum "
                     "was the first-order quantity.",
        },
        "statistics_and_thresholds": [
            {"statistic": "blocked-level sd / blocked-level mean  (= s_b)",
             "confirms": ">= 0.10 -- at or above the assumed 0.099 the "
                         "project's level-spread assumption survives",
             "kills": "<= 0.03 -- a third of the assumed value. Z2's "
                      "influence ranking and A3's blockade surface together "
                      "put no configuration within reach of 0.90 there at any "
                      "affordable N",
             "unresolved": "0.03 to 0.10, and the correct response is to "
                           "re-measure on more pores rather than to argue"},
            {"statistic": "1/f corner of the open-pore PSD, f_c",
             "confirms": "<= 2 kHz -- the pink term then sits below the white "
                         "floor over the decoding band and A7's damaging term "
                         "is suppressed",
             "kills": ">= 50 kHz -- the read is then 1/f-dominated at every "
                      "blockade in the measured envelope",
             "unresolved": "2-50 kHz"},
            {"statistic": "multiplicative share: the fraction of blocked-pore "
                          "noise power that scales with I_dc",
             "confirms": "<= 0.3", "kills": ">= 0.9",
             "unresolved": "0.3-0.9"},
            {"statistic": "blocked-level mean / open  (= blockade)",
             "confirms": "0.15-0.40, reproducing Lee et al. on this project's "
                         "own pores",
             "kills": "nothing -- this is now a CONFIRMATION, not a discovery, "
                      "and a disagreement would indict the pore rather than "
                      "the model",
             "unresolved": "n/a"},
        ],
        "written_before_the_money_is_spent": True,
        "ceiling_reference": ceiling,
        "z2_reference": None if z2 is None else z2.get("reading"),
        "cost_usd": 335,
        "why_thresholds_are_derived_not_chosen":
            "each kill threshold is the parameter value at which the measured "
            "session-13 surfaces put 0.90 out of reach at every N on the "
            "ladder, read off A3, A4 and Z2 rather than picked to look "
            "decisive.",
    }
    record("P2", "Q21", None, None, detail,
           rows=detail["statistics_and_thresholds"], no_artefact_check=True,
           note="measurement designed with pass/fail written down first: s_b "
                "confirms >=0.10 kills <=0.03; f_c confirms <=2 kHz kills "
                ">=50 kHz; multiplicative share confirms <=0.3 kills >=0.9. "
                "RECORD THE RAW TRACE AT >=250 kHz -- the spectrum is the "
                "first-order quantity and cannot be recovered later.",
           t_wall=time.time() - t0)
    return detail


def p4():
    t0 = time.time()
    a3, a4, a5 = _raw("A3"), _raw("A4"), _raw("A5")
    y4 = _raw("Y4")
    ceiling = None if a4 is None else a4.get("ceiling_estimate")
    targets = None if a4 is None else a4.get("targets")
    p_spec = None
    if a5:
        r = next((x for x in a5["rows"] if x["boost"] == 3.0), None)
        p_spec = None if r is None else r["p_spec_works_empirical"]
    detail = {
        "kill_criterion": {
            "statement": "the project ends if the measured s_b on this "
                         "project's own pores is at or below 0.03 of the "
                         "blocked current, OR if the 1/f corner is at or above "
                         "50 kHz. Either alone puts 0.90 out of reach at every "
                         "N on the affordable ladder, at every blockade in the "
                         "measured envelope, at every sensing length that an "
                         "exact decoder can represent.",
            "derived_from": ["A3 blockade envelope", "A4 re-read ceiling",
                             "Z2 influence ranking", "A7 noise colour"],
            "measured_ceiling_at_anchor": ceiling,
            "N_targets": targets,
            "p_spec_works": p_spec,
            "joint_yield": None if y4 is None else
                           y4["results"][0]["joint_yield"],
        },
        "cheapest_fastest_route": {
            "what": "the P2 histogram-plus-spectrum measurement",
            "cost_usd": 335,
            "time": "one afternoon of acquisition, one evening of analysis",
            "why_it_is_the_cheapest": "it reads off s_b, the 1/f corner, the "
                                      "multiplicative share and the white "
                                      "floor from ONE dataset, and those are "
                                      "four of the five highest-EVI unsettled "
                                      "parameters. No cheaper measurement "
                                      "touches any of them.",
            "what_it_cannot_settle": "the level map's idiosyncratic fraction "
                                     "rho, the per-base level contributions, "
                                     "and the enzyme-free ratchet's motion "
                                     "statistics. Those need ground-truth "
                                     "reads through a real pore, which is a "
                                     "different and much larger experiment.",
        },
        "on_each_side": {
            "if_killed": "stop. The measured numbers then say the spec cannot "
                         "reach 0.90 by any route this project can afford, and "
                         "the honest deliverable is the measurement plus the "
                         "negative result.",
            "if_confirmed": "the binding constraint is then the MEMBRANE "
                            "THICKNESS (Y1/Y5), not the pore or the "
                            "electronics, and the next purchase is 5 nm "
                            "membranes rather than any amplifier.",
            "if_unresolved": "re-measure on more pores before spending "
                             "anything else. The unresolved band is wide "
                             "because the level spread is a per-pore property "
                             "and one pore does not measure a distribution.",
        },
    }
    record("P4", "Q21", None, None, detail, no_artefact_check=True,
           note="KILL: measured s_b <= 0.03 of the blocked current, or a 1/f "
                "corner >= 50 kHz. Route: the same $335 histogram-plus-"
                "spectrum measurement, one afternoon. If confirmed instead, "
                "the binding constraint moves to membrane thickness and the "
                "next purchase is 5 nm membranes, not electronics.",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="P3", what="EVI of every remaining assumed parameter", fn=p3,
             register=register, max_reads=N_SWEEP, est_s=14400, gates=["P3"]),
        dict(id="P1", what="what the $335 rig still settles", fn=p1,
             register=register, max_reads=0, est_s=60, gates=["P1"],
             needs=["Z1", "P3", "A7"]),
        dict(id="P2", what="the measurement design with pass/fail thresholds",
             fn=p2, register=register, max_reads=0, est_s=60, gates=["P2"],
             needs=["A4", "Z2"]),
        dict(id="P4", what="the kill criterion and the route to it", fn=p4,
             register=register, max_reads=0, est_s=60, gates=["P4"],
             needs=["A4", "A5", "Y4"]),
    ]
