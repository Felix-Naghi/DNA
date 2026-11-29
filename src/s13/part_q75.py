"""Q75 -- THE FRONT END PRICED AS A COMPONENT YOU BUILD, NOT ONE YOU BUY.

THE QUESTION. `i_white` is the front-end white-noise density. It is ASSUMED
(0.060 pA/rtHz, session-9 BOM) and flagged NOT RE-ANCHORABLE from the record in
hand. It is rank 5 of 11 on the OAT +-50% influence ranking at 6.2x the
combined sd. Section 40b established that for the PROTEIN class the amplifier,
not s_b, is the binding constraint: at I_dc ~77 pA a 0.060 pA/rtHz floor over
an 8 kHz band is ~5.4 pA against an 11.6 pA level spread. The project has
priced that front end as a $2500 purchase (BOM line 14) and as a $0 assumption
(BOM line 7, "<= 1 pA/rtHz, ASSUMED already owned"). It has never priced it as
a thing you SOLDER, across the range a careful home build actually reaches.

This item sweeps it, on both pore classes, against the re-read ladder.

WHAT THE ELEVENTH-BRIEF VERSION OF THIS ITEM GOT WRONG, corrected here before
anything ran, because the brief's own standing rule is to establish the premise
from a file first.

  1. The brief asserted "RO10 measured the gradient directly: doubling SNR
     bought +0.206, the largest single gradient measured". THAT NUMBER IS
     RETIRED. Q25B re-derived RO10's price gradients at the MEASURED blockade
     and found the winner at the operating point is corner/10 (+0.1008), with
     snr2x at +0.0458 -- a quarter of the quoted figure and second on the list.
     Q28E is blunter still: "snr() does not order accuracy, so 'doubling SNR'
     was never a well-defined purchase", and at the measured blockade the noise
     is 91% PINK, "where buying level spread raises the multiplicative noise
     along with the signal and buys far less than RO10 measured in a
     white-dominated regime". The +0.206 still in the record belongs to Q39B
     and is an f_c multiplier -- "a requirement, not a measurement".

  2. The brief asserted "the project has only ever modelled 0.060 assumed or
     0.020 at $2500. Nobody has swept the range a careful home build reaches."
     FALSE. Section 40b / Q55F already swept (0.010, 0.020, 0.030, 0.045,
     0.060) at the protein bracket mid at coverage 20, and 0.030 and 0.045 are
     precisely the two points that decide this item's gate. Those rows are on
     disk and this item REPLICATES them rather than pretending they are new.

  3. "Sobol" and "ranks 6.2" are both misreadings of report13 line 226, which
     is a one-at-a-time +-50% influence ranking, not a Sobol decomposition.
     i_white is RANK 5; 6.2 is its max|d acc| expressed in combined sd. Four
     parameters outrank it: v_bases 19.3x, f_sample 10.1x, pore_boost 9.6x,
     spread_frac 9.6x.

So Q75's QUESTION survives and three of its four stated justifications do not.
What is genuinely unmeasured, and what this item therefore exists for:

  * the SOLID-STATE class across i_white at all. Solid-state binds on s_b and
    its noise is Hooge-multiplicative; nobody has asked what the front end buys
    there. The parameter block predicts almost nothing -- see THE FLOOR below.
  * the bad-build case 0.120 and the good-build case 0.015, neither ever run.
  * the 6-of-8 LEVEL-MAP DRAW criterion rather than a point estimate.
  * the re-read ladder as an axis, which section 40b did not carry.

THE FLOOR, established from cell50 before any accuracy was measured, and the
reason this item can return a negative about soldering. `i_white` in the
channel is sqrt(i_thermal^2 + i_white_amp^2), and the pore's own thermal term
does not move when the amplifier does:

  SOLID-STATE (I_dc 2870 pA): amp 0.120 -> i_white 0.1213, noise/level 0.3821,
    74% pink; amp 0.015 -> i_white 0.0232, noise/level 0.3306, 99% pink.
    An 8x better amplifier buys a 13% reduction in noise/level and the pore's
    own thermal noise floors i_white at ~0.023 pA/rtHz. The front end is nearly
    INERT on this class and no amount of soldering changes that.
  PROTEIN (I_dc 77 pA): amp 0.120 -> noise/level 1.5313; amp 0.015 -> 0.1988,
    0% pink, essentially linear in the amplifier. Thermal floor 0.0043
    pA/rtHz, so the sweep is not floored anywhere.

Those are PARAMETER facts, not accuracy facts, and they reproduce section 40b's
noise/level column exactly (0.7671 at 0.060, 0.3864 at 0.030 at the bracket
mid), which is what makes the replication in Q75B a real check on the harness.

BLINDNESS, stated honestly. Establishing premise (2) meant reading section 40b,
which already contains the protein arm's answer at 0.030 and 0.045. That cannot
be unread. So the PROTEIN arm of this item is a REPLICATION and is labelled as
one; the SOLID-STATE arm, the 0.120/0.015 endpoints, the draw criterion and the
re-read axis are the blind half. The gates below were registered before any
accuracy in this item was computed.

N AND COVERAGE ARE ONE AXIS HERE, NOT TWO. The brief asked for "re-reads N in
{1,3,5,10} ... coverage 20". Q34D measured cross-molecule 5x minus per-molecule
N=5 at -0.0017 +- 0.0018 and PASSED its `ge -0.01` gate, which is what took the
re-read mechanism out of the BOM. In this simulator those are the same lever,
so N is run as depth on `per_mol_denovo` (independent reads of ONE molecule,
fresh noise realisation per event, i.e. common-mode sd 0.0 by construction) and
the section-40b-comparable `cross_span_denovo` c=20 rows are carried alongside.
Reporting both as if they were independent axes would double-count depth.

WHAT THIS ITEM CANNOT SETTLE. It holds w, blockade and s_b at their current
anchors and does not touch them. It says nothing about W2 (motion), and nothing
about the 1/f corner, which Q25B measured as the LARGER lever at the operating
point (+0.1008 against +0.0458). A reader who takes a negative here as "the
front end does not matter" has over-read it: what it prices is the AMPLIFIER
WHITE TERM alone.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell50 import (PROTEIN, agg45, assert_solid_state_matches_anchor,
                            class_noise, jobs50, run50)
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)
from src.s13.part_q50 import _bracket, _points

# The sweep. 0.120 is the bad-build case and is included so the item can return
# a negative about soldering as well as a positive.
AMPS = (0.120, 0.090, 0.060, 0.045, 0.030, 0.020, 0.015)

# "the plausible ceiling of a careful home build" -- the gate's own threshold.
HOME_FLOOR = 0.030

# The $2500 BOM line-14 front end, for the secondary output.
BOUGHT_AMP = 0.020

# The re-read ladder, as DEPTH on the per-molecule arm (see the docstring).
NS = (1, 3, 5, 10)

# Section 40b's own configuration, replicated: bracket mid, coverage 20, the
# cross-molecule arm. Only the amps that overlap this item's sweep.
REPLICATE_AMPS = (0.060, 0.045, 0.030, 0.020)
C_REPLICATE = 20

ARM_N = "per_mol_denovo"        # independent re-reads of ONE molecule
ARM_COV = "cross_span_denovo"   # section 40b / Q55F's arm

POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(4))
GATE_ACC = 0.90
DRAWS_REQUIRED = 6              # "at least 6 of 8 level-map draws clearing"


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _class_points(cls):
    lo, hi, src = _bracket(cls)
    return _points(float(lo), float(hi)), (float(lo), float(hi)), src


def _run(tag, spec, arm, depths, label):
    """One (class, s_b, amp) cell line across a depth axis.

    Returns one row per depth, carrying the per-draw accuracies so the 6-of-8
    criterion is evaluated on draws and never on the pooled mean.
    """
    out = []
    for c in depths:
        jobs = jobs50(f"{tag}_c{c}", spec, arm=arm, c=int(c), pools=POOLS,
                      draws=DRAWS, sites=SITES)
        rows = run50(jobs, f"{label} c={c}")
        a = agg45(rows) or {}
        nz = class_noise(spec)
        sem = max(float(a.get("sem_over_draws", 0.0) or 0.0), 1e-9)
        per_draw = [float(x) for x in (a.get("per_draw_acc") or [])]
        n_clear = int(sum(1 for x in per_draw if x >= GATE_ACC))
        out.append({
            "arm": arm,
            "pore_class": str(spec.get("pore_class")),
            "s_b": float(spec.get("s_b")),
            "i_white_amp": float(spec.get("i_white_amp")),
            "depth": int(c),
            # with independent reads and retention 1.0, effective N == nominal
            "nominal_N": int(c),
            "effective_N": float(c),
            "acc": a.get("acc"), "ctrl": a.get("ctrl"),
            "single_read_acc": a.get("single_read_acc"),
            "sem_over_draws": a.get("sem_over_draws"),
            "sd_over_draws": a.get("sd_over_draws"),
            "sd_over_pools": a.get("sd_over_pools"),
            "per_draw_acc": per_draw,
            "n_draws_clearing_090": n_clear,
            "n_draws": int(a.get("n_draws", len(per_draw)) or 0),
            "draw_rule_met": bool(n_clear >= DRAWS_REQUIRED),
            "i_white_channel": nz.get("i_white_pA"),
            "noise_to_level": nz.get("total_rel"),
            "pink_frac_of_variance": nz.get("pink_frac_of_variance"),
            "i_dc_pA": nz.get("i_dc_pA"),
            "sigma_level_pA": nz.get("sigma_level_pA"),
            "level_headroom": nz.get("level_headroom"),
            "physical": nz.get("physical"),
            "verdict_vs_090": verdict_vs_gate(a.get("acc", 0.0), sem,
                                              GATE_ACC),
        })
        checkpoint(f"{tag}_c{c}", {"n": len(rows), "acc": a.get("acc"),
                                   "draws_clearing": n_clear})
        log(f"      [{label}] c={c} -> {a.get('acc', float('nan')):.4f} "
            f"(ctrl {a.get('ctrl', float('nan')):.4f}, "
            f"{n_clear}/{len(per_draw)} draws clear)")
    return out


def _sweep_class(cls, tag):
    """The full i_white x s_b x N sweep for one pore class."""
    pts, bracket, src = _class_points(cls)
    table = []
    for s_b in pts:
        for amp in AMPS:
            spec = dict(pore_class=cls, s_b=float(s_b),
                        i_white_amp=float(amp))
            rows = _run(f"{tag}_sb{s_b:g}_a{amp:g}", spec, ARM_N, NS,
                        f"{tag} {cls} s_b={s_b:g} amp={amp:g}")
            for r in rows:
                r["endpoint"] = ("LOW (worst)" if s_b == min(pts) else
                                 "HIGH (best)" if s_b == max(pts) else "MID")
            table += rows
    return table, pts, bracket, src


def _best(rows, pred=None):
    rs = [r for r in rows
          if r.get("acc") is not None and (pred is None or pred(r))]
    return max(rs, key=lambda r: r["acc"]) if rs else None


def _reading(rows, limit=None):
    rs = rows if limit is None else rows[:limit]
    return "; ".join(
        f"{r['pore_class']} s_b {r['s_b']:.4f} amp {r['i_white_amp']:g} "
        f"N={r['nominal_N']} -> {r['acc']:.4f} (ctrl {r['ctrl']:.4f}, "
        f"{r['n_draws_clearing_090']}/{r['n_draws']} draws)" for r in rs)


# ---------------------------------------------------------------------------
# GATES. Registered before either run item executes. `prereg` refuses to change
# a gate once written, which is what makes the registration binding.
# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q75A", ("none", None),
           "The front end has never been priced as a component this project "
           "BUILDS. i_white is ASSUMED at 0.060 pA/rtHz and flagged NOT "
           "RE-ANCHORABLE; it is rank 5 of 11 on the OAT +-50% influence "
           "ranking at 6.2x the combined sd. On the SOLID-STATE class nobody "
           "has swept it at all, because that class binds on s_b and its "
           "noise is Hooge-multiplicative. The cell50 parameter block says "
           "the front end should be nearly INERT there: an 8x better "
           "amplifier moves noise/level only from 0.3821 to 0.3306 and the "
           "pore's own thermal term floors i_white at ~0.023 pA/rtHz. "
           "RO10's +0.206 is NOT the justification for this item: Q25B "
           "re-derived it at the measured blockade as +0.0458, second to "
           "corner/10's +0.1008, and Q28E voided the SNR ordering outright.",
           "no gate on the run itself; Q75C applies the 0.90 gate. Sweep "
           "i_white over (0.120, 0.090, 0.060, 0.045, 0.030, 0.020, 0.015) "
           "pA/rtHz at the three bench-measured solid-state s_b points "
           "[0.0141, 0.0266] with blockade 0.25 MEASURED, crossed with the "
           "re-read ladder N in (1, 3, 5, 10) on the per-molecule arm -- "
           "independent reads, fresh noise realisation per event, common-mode "
           "sd 0.0 by construction. 8 level-map draws x 8 pools x 4 sites, "
           "shuffled-label control on every row, per-draw accuracies kept so "
           "the 6-of-8 criterion is evaluated on draws. w, blockade and s_b "
           "are NOT re-tuned. PREDICTION: the solid-state arm is flat in "
           "i_white to within about one combined sd across the whole sweep, "
           "because the class is pink-dominated and thermally floored; the "
           "0.120 bad-build case costs little and the 0.015 good-build case "
           "buys little.",
           {"accuracy": S13_MARKS["accuracy"], "decoder": S13_MARKS["decoder"],
            "molecule_pool": S13_MARKS["molecule_pool"],
            "blockade": S13_MARKS["blockade"],
            "s_b_solid_state": "BENCH-MEASURED bracket (Q49B, EXTERNAL "
                               "EVIDENCE) -- held fixed, not re-tuned here",
            "i_white_amp": "ASSUMED, SWEPT -- this item's whole axis. The "
                           "0.060 anchor is ASSUMED (session-9 BOM) and "
                           "flagged NOT RE-ANCHORABLE from the record in hand",
            "i_white_thermal_floor": "DERIVED from the pore's own conductance "
                                     "by partC's formula; it does not move "
                                     "when the amplifier does",
            "re_reads": "SIMULATED, independent (common-mode sd 0.0). Q34D "
                        "measured per-molecule N and cross-molecule coverage "
                        "equal to -0.0017 +- 0.0018, so N here is DEPTH and "
                        "is not a second axis",
            "home_build_cost": "ASSUMED, order-of-magnitude (a ~$150 "
                               "low-noise TIA plus shielding)"})
    prereg("Q75B", ("none", None),
           "The PROTEIN arm, which is a REPLICATION and is labelled as one. "
           "Section 40b / Q55F already swept i_white over (0.010, 0.020, "
           "0.030, 0.045, 0.060) at the protein bracket mid at coverage 20 "
           "and reported 0.9576 / 0.7982 / 0.5649 / 0.4311 / 0.3889. The "
           "eleventh brief's claim that nobody had swept the home-build range "
           "is therefore wrong, and 0.030 and 0.045 -- the two points that "
           "decide Q75C's gate -- are already on disk. Establishing that "
           "premise meant reading those rows, so this arm cannot be blind. It "
           "is run anyway for three reasons: it extends the sweep to the "
           "0.120 bad-build and 0.015 good-build endpoints, it adds the "
           "re-read ladder which section 40b did not carry, and the "
           "overlapping points are a real check on the harness.",
           "no gate on the run itself; Q75C applies the 0.90 gate. Same sweep "
           "as Q75A at the protein bracket [0.0833, 0.1500] with the ASSUMED "
           "protein block unchanged -- blockade 0.55-0.75 (mid), additive "
           "dielectric noise (mult_frac 0.0), 1/f corner 100-1000 Hz (mid). "
           "PLUS a direct replication of section 40b's own configuration: "
           "bracket mid, cross_span_denovo, coverage 20, at the four "
           "overlapping amps (0.060, 0.045, 0.030, 0.020). PREDICTION: the "
           "protein arm is steeply monotone in i_white, roughly linear in "
           "noise/level, and the replication reproduces section 40b's four "
           "numbers to within the combined sd. Agreement validates the "
           "harness; disagreement is a harness fault and is to be reported as "
           "one rather than as a new result.",
           {"accuracy": S13_MARKS["accuracy"], "decoder": S13_MARKS["decoder"],
            "molecule_pool": S13_MARKS["molecule_pool"],
            "i_white_amp": "ASSUMED, SWEPT -- this item's whole axis",
            "s_b_protein": "EXTERNAL EVIDENCE, RANGE ONLY, NEEDS VERIFICATION "
                           "(Q49B protein bracket) -- held fixed",
            "protein_I_open": PROTEIN["I_open_mark"],
            "protein_blockade": PROTEIN["blockade_mark"],
            "protein_f_c": PROTEIN["f_c_mark"],
            "protein_amplifier": PROTEIN["i_white_mark"],
            "replication_target": "section 40b / Q55F amplifier_sweep_at_c20, "
                                  "already on disk -- this arm is NOT blind "
                                  "and is reported as a replication",
            "salt": "the protein arm does NOT inherit the 4 M KCl operating "
                    "point, per Q59A's standing check"})
    prereg("Q75C", ("ge", GATE_ACC),
           "THE GATE, and the decision it carries: whether to solder. If a "
           "home-built front end at the plausible ceiling of a careful build "
           "(i_white >= 0.030 pA/rtHz) can put either pore class at de-novo "
           "base resolution, the $150 TIA is the cheapest lever this project "
           "has and the build is a de-novo route. If it cannot, the front-end "
           "build should be undertaken for its own sake -- it replaces four "
           "ASSUMED rows with measurements, i_white included -- and NOT sold "
           "as a de-novo route.",
           "the metric is the BEST de-novo accuracy over every row with "
           "i_white >= 0.030 pA/rtHz, either pore class, any N <= 10, "
           "RESTRICTED to rows that also clear on at least 6 of 8 level-map "
           "draws; if no row at i_white >= 0.030 meets the 6-of-8 draw rule "
           "the metric is 0.0 and the gate FAILS by construction, with the "
           "best accuracy ignoring the draw rule reported alongside so "
           "nothing is hidden. Gate: >= 0.90. KILL CONDITION, registered: if "
           "no i_white >= 0.030 reaches 0.90 on either class at any N <= 10, "
           "then the $150 TIA is NOT the lever, RO10's retired +0.206 does "
           "not transfer to the de-novo task, and that is to be said plainly "
           "rather than rescued by widening the sweep. The sweep will not be "
           "widened and w, blockade and s_b will not be re-tuned.",
           {"gate": "0.90 de-novo base accuracy, the project's own",
            "draw_rule": "at least 6 of 8 level-map draws clearing 0.90, "
                         "evaluated on per-draw accuracies and never on the "
                         "pooled mean",
            "home_build_ceiling": "i_white >= 0.030 pA/rtHz, ASSUMED as the "
                                  "plausible ceiling of a careful home build",
            "rule": "+-2 sem = UNRESOLVED, the session's standing rule",
            "no_widening": "registered in advance: a failing gate is not to "
                           "be rescued by extending the sweep"})
    prereg("Q75D", ("le", COMBINED_SD),
           "The secondary output, free from the same rows: what BOM line 14 "
           "actually buys. Line 14 is the $2500 0.020 pA/rtHz front end, and "
           "it is the only purchase on either BOM list this project has ever "
           "measured a clear benefit from. If the accuracy difference between "
           "the best home-achievable i_white and 0.020 at matched N is under "
           "one combined sd, line 14 should be STRUCK rather than deferred.",
           "the metric is the LARGEST accuracy gain from buying 0.020 instead "
           "of the best home-achievable i_white (>= 0.030), taken over pore "
           "class, s_b point and N at matched N -- the most favourable case "
           "for buying, so a small metric is a real verdict against the "
           "purchase and not an artefact of averaging. Gate: <= one combined "
           "sd (0.00723) means STRIKE line 14; above it means line 14 stays "
           "DEFERRED behind its existing M1/M3 gates. Reported per class and "
           "per N as well as at the maximum.",
           {"gate": "one combined sd = 0.00723118247591637",
            "line_14": "$2500, 0.020 pA/rtHz, ASSUMED price, currently gated "
                       "on M1 returning n = 2 AND M3 returning s_b >= 0.08",
            "best_home_i_white": "0.030 pA/rtHz, ASSUMED ceiling of a careful "
                                 "home build",
            "note": "this is a decision about a BOM line, not a measurement "
                    "of an instrument; the 0.020 figure is a SPECIFICATION"})


# ---------------------------------------------------------------------------
def q75a():
    """The SOLID-STATE arm: i_white x s_b x N. The blind half of this item."""
    t0 = time.time()
    guard = assert_solid_state_matches_anchor()
    table, pts, bracket, src = _sweep_class("solid_state", "Q75A")

    flat = {}
    for s_b in pts:
        for N in NS:
            rs = [r for r in table
                  if abs(r["s_b"] - s_b) < 1e-9 and r["nominal_N"] == N]
            if not rs:
                continue
            accs = [r["acc"] for r in rs]
            flat[f"s_b={s_b:.5f},N={N}"] = {
                "span_over_the_whole_amp_sweep": float(max(accs)
                                                       - min(accs)),
                "in_combined_sd": float((max(accs) - min(accs))
                                        / COMBINED_SD),
                "at_worst_amp": float(min(accs)), "at_best_amp":
                    float(max(accs))}
    best = _best(table)
    spans = [v["span_over_the_whole_amp_sweep"] for v in flat.values()]
    detail = {
        "pore_class": "solid_state",
        "s_b_bracket": list(bracket), "s_b_points": pts,
        "bracket_source": src,
        "blockade": "0.25 MEASURED (Lee 2014), NOT re-tuned",
        "amps_pA_rtHz": list(AMPS), "N_ladder": list(NS),
        "arm": ARM_N,
        "builder_guard": guard,
        "rows": table,
        "flatness_in_i_white": flat,
        "largest_span_over_the_amp_sweep": (max(spans) if spans else None),
        "largest_span_in_combined_sd": (max(spans) / COMBINED_SD
                                        if spans else None),
        "best_row": best,
        "n_rows_clearing_090": int(sum(1 for r in table
                                       if r["verdict_vs_090"] == "CLEARS")),
        "n_rows_with_draw_rule_met": int(sum(1 for r in table
                                             if r["draw_rule_met"])),
        "n_rows": len(table),
        "WHY_THIS_ARM_IS_THE_BLIND_HALF": (
            "section 40b swept i_white on the PROTEIN class only. The "
            "solid-state class has never been swept on this axis, so nothing "
            "on disk anticipates these rows. The cell50 parameter block "
            "predicts near-inertness (noise/level 0.3821 -> 0.3306 over an 8x "
            "amplifier improvement, pink fraction 0.74 -> 0.99, thermal floor "
            "~0.023 pA/rtHz), but that is a prediction about the NOISE and "
            "not about the accuracy, which is what is measured here."),
        "what_this_arm_cannot_settle": (
            "it holds w, blockade and s_b at their anchors and sweeps the "
            "amplifier white term alone. It says nothing about the 1/f "
            "corner, which Q25B measured as the LARGER lever at this "
            "operating point (corner/10 +0.1008 against snr2x +0.0458), and "
            "nothing about W2 motion."),
    }
    detail["reading"] = _reading(table, limit=24)
    record("Q75A", "Q75", (best or {}).get("acc"), (best or {}).get("ctrl"),
           detail, rows=table, no_artefact_check=True,
           note=(f"SOLID-STATE i_white sweep, {len(table)} rows: best "
                 f"{(best or {}).get('acc', float('nan')):.4f} at amp "
                 f"{(best or {}).get('i_white_amp', float('nan')):g}, "
                 f"s_b {(best or {}).get('s_b', float('nan')):.4f}, N="
                 f"{(best or {}).get('nominal_N', 0)}; largest span over the "
                 f"whole amp sweep "
                 f"{(max(spans) if spans else float('nan')):.4f} "
                 f"({(max(spans)/COMBINED_SD if spans else float('nan')):.1f} "
                 f"combined sd); {detail['n_rows_clearing_090']} of "
                 f"{len(table)} rows clear 0.90"),
           sd_pool=(best or {}).get("sd_over_pools"),
           sd_draw=(best or {}).get("sd_over_draws"), n_pools=len(POOLS),
           t_wall=time.time() - t0)
    return detail


def q75b():
    """The PROTEIN arm, plus a direct replication of section 40b."""
    t0 = time.time()
    table, pts, bracket, src = _sweep_class("protein", "Q75B")
    mid = pts[len(pts) // 2]

    # Section 40b's own configuration, replicated exactly.
    rep = []
    for amp in REPLICATE_AMPS:
        spec = dict(pore_class="protein", s_b=float(mid),
                    i_white_amp=float(amp))
        rows = _run(f"Q75B_rep_a{amp:g}", spec, ARM_COV, (C_REPLICATE,),
                    f"Q75B 40b-replication amp={amp:g}")
        for r in rows:
            r["endpoint"] = "MID"
            r["role"] = "section-40b replication"
        rep += rows

    # Section 40b / Q55F's numbers, read off disk rather than retyped.
    f55 = _raw("Q55F") or {}
    on_disk = {f"{float(r['i_white_amp']):g}": float(r["acc"])
               for r in (f55.get("amplifier_sweep_at_c20") or [])
               if r.get("i_white_amp") is not None
               and r.get("acc") is not None}
    cmp_rows = []
    for r in rep:
        k = f"{r['i_white_amp']:g}"
        was = on_disk.get(k)
        cmp_rows.append({
            "i_white_amp": r["i_white_amp"],
            "section_40b_acc": was,
            "replicated_acc": r["acc"],
            "delta": (None if was is None or r["acc"] is None
                      else float(r["acc"] - was)),
            "delta_in_combined_sd": (None if was is None or r["acc"] is None
                                     else float((r["acc"] - was)
                                                / COMBINED_SD)),
            "within_one_combined_sd": (None if was is None or r["acc"] is None
                                       else bool(abs(r["acc"] - was)
                                                 <= COMBINED_SD))})
    checked = [c for c in cmp_rows if c["within_one_combined_sd"] is not None]
    agree = bool(checked) and all(c["within_one_combined_sd"] for c in checked)
    worst = max((abs(c["delta"]) for c in checked), default=None)

    best = _best(table)
    mono = []
    for s_b in pts:
        for N in NS:
            rs = sorted([r for r in table
                         if abs(r["s_b"] - s_b) < 1e-9
                         and r["nominal_N"] == N],
                        key=lambda r: r["i_white_amp"])
            if len(rs) > 1:
                d = [rs[i + 1]["acc"] - rs[i]["acc"] for i in range(len(rs)-1)]
                mono.append({"s_b": s_b, "N": N,
                             "monotone_decreasing_in_amp":
                                 bool(all(x <= COMBINED_SD for x in d)),
                             "total_drop_worst_to_best_amp":
                                 float(rs[-1]["acc"] - rs[0]["acc"])})
    detail = {
        "pore_class": "protein",
        "s_b_bracket": list(bracket), "s_b_points": pts,
        "bracket_source": src,
        "protein_block_marks": {k: v for k, v in PROTEIN.items()
                                if k.endswith("mark")},
        "amps_pA_rtHz": list(AMPS), "N_ladder": list(NS), "arm": ARM_N,
        "rows": table,
        "replication_rows": rep,
        "replication_arm": ARM_COV,
        "replication_coverage": C_REPLICATE,
        "replication_vs_section_40b": cmp_rows,
        "replication_agrees_within_one_combined_sd": agree,
        "worst_replication_delta": worst,
        "HARNESS_VERDICT": (
            "HARNESS REPRODUCES SECTION 40b" if agree else
            "REPLICATION DISAGREES WITH SECTION 40b -- treat as a HARNESS "
            "FAULT and not as a new result" if checked else
            "section 40b's rows were not readable from Q55F on disk; "
            "replication not scored"),
        "monotonicity_in_i_white": mono,
        "best_row": best,
        "n_rows_clearing_090": int(sum(1 for r in table
                                       if r["verdict_vs_090"] == "CLEARS")),
        "n_rows_with_draw_rule_met": int(sum(1 for r in table
                                             if r["draw_rule_met"])),
        "n_rows": len(table),
        "THIS_ARM_IS_NOT_BLIND": (
            "section 40b already carried (0.010, 0.020, 0.030, 0.045, 0.060) "
            "at the bracket mid at coverage 20, reporting 0.9576 / 0.7982 / "
            "0.5649 / 0.4311 / 0.3889. Those rows had to be read to establish "
            "that the eleventh brief's 'nobody has swept the range' premise "
            "was false, so this arm is a REPLICATION with an extended range "
            "and a re-read axis, not a blind test."),
    }
    detail["reading"] = _reading(table, limit=24)
    record("Q75B", "Q75", (best or {}).get("acc"), (best or {}).get("ctrl"),
           detail, rows=table, no_artefact_check=True,
           note=(f"PROTEIN i_white sweep (REPLICATION + extension), "
                 f"{len(table)} rows: best "
                 f"{(best or {}).get('acc', float('nan')):.4f} at amp "
                 f"{(best or {}).get('i_white_amp', float('nan')):g}, "
                 f"s_b {(best or {}).get('s_b', float('nan')):.4f}, N="
                 f"{(best or {}).get('nominal_N', 0)}. "
                 f"{detail['HARNESS_VERDICT']}"
                 + ("" if worst is None
                    else f" (worst delta {worst:.4f})")),
           sd_pool=(best or {}).get("sd_over_pools"),
           sd_draw=(best or {}).get("sd_over_draws"), n_pools=len(POOLS),
           t_wall=time.time() - t0)
    return detail


def q75c():
    """THE GATE: does a home-built front end enter the 5.3%?"""
    t0 = time.time()
    a = _raw("Q75A") or {}
    b = _raw("Q75B") or {}
    rows = [r for r in ((a.get("rows") or []) + (b.get("rows") or []))
            if r.get("acc") is not None]
    home = [r for r in rows
            if float(r["i_white_amp"]) >= HOME_FLOOR - 1e-12
            and int(r["nominal_N"]) <= 10]
    qualifying = [r for r in home if r.get("draw_rule_met")]

    best_q = _best(qualifying)
    best_any = _best(home)
    metric = float(best_q["acc"]) if best_q else 0.0

    per_class = {}
    for cls in ("solid_state", "protein"):
        hs = [r for r in home if r["pore_class"] == cls]
        bq = _best([r for r in hs if r.get("draw_rule_met")])
        ba = _best(hs)
        per_class[cls] = {
            "n_rows": len(hs),
            "best_acc_meeting_draw_rule": (None if bq is None
                                           else bq["acc"]),
            "best_acc_ignoring_draw_rule": (None if ba is None
                                            else ba["acc"]),
            "best_row_ignoring_draw_rule": ba,
            "n_rows_clearing_090": int(sum(1 for r in hs
                                           if r["verdict_vs_090"]
                                           == "CLEARS")),
            "n_rows_meeting_draw_rule": int(sum(1 for r in hs
                                                if r.get("draw_rule_met"))),
            "max_draws_clearing_seen": max((int(r["n_draws_clearing_090"])
                                            for r in hs), default=0),
            "verdict": ("CLEARS" if bq is not None and bq["acc"] >= GATE_ACC
                        else "FAILS")}

    passed = bool(metric >= GATE_ACC)
    detail = {
        "the_question": (
            "Does any i_white >= 0.030 pA/rtHz -- the plausible ceiling of a "
            "careful home build -- put either pore class at de novo >= 0.90 "
            "with at least 6 of 8 level-map draws clearing, at any N <= 10?"),
        "home_build_ceiling_pA_rtHz": HOME_FLOOR,
        "gate": GATE_ACC, "draws_required": DRAWS_REQUIRED,
        "n_rows_scanned": len(home),
        "n_rows_meeting_draw_rule": len(qualifying),
        "metric_definition": (
            "best accuracy over rows with i_white >= 0.030, either class, "
            "N <= 10, restricted to rows also clearing on >= 6 of 8 draws; "
            "0.0 if that set is empty"),
        "metric": metric,
        "best_row_meeting_draw_rule": best_q,
        "best_row_ignoring_draw_rule": best_any,
        "best_acc_ignoring_draw_rule": (None if best_any is None
                                        else best_any["acc"]),
        "per_class": per_class,
        "VERDICT": ("A HOME-BUILT FRONT END ENTERS THE 5.3%" if passed
                    else "NO HOME-BUILDABLE FRONT END REACHES 0.90"),
        "KILL_CONDITION_FIRED": (not passed),
        "what_the_kill_condition_says": (
            None if passed else
            "The $150 TIA is NOT the lever for de novo base resolution. No "
            "i_white >= 0.030 pA/rtHz reaches 0.90 on either pore class at "
            "any N <= 10. RO10's +0.206 does not transfer to the de-novo "
            "task -- and it was already retired independently of this item: "
            "Q25B re-derived it at the measured blockade as +0.0458, second "
            "to corner/10's +0.1008, and Q28E voided the SNR ordering "
            "outright. The front-end build should be undertaken FOR ITS OWN "
            "SAKE -- it replaces ASSUMED rows with measurements, i_white "
            "itself included, off the open-circuit spectrum in M1 -- and NOT "
            "sold as a de-novo route. The sweep was not widened and w, "
            "blockade and s_b were not re-tuned."),
        "should_I_solder": (
            "YES, as a de-novo route" if passed else
            "YES, but for MEASUREMENT and not for de novo. The build's value "
            "is that it turns four ASSUMED rows into measured ones. M1 "
            "measures i_white directly off the open-circuit spectrum and a "
            "measured anchor beats this simulation."),
        "scope_limit": (
            "this prices the AMPLIFIER WHITE TERM alone, at fixed w, blockade "
            "and s_b. Q25B measured the 1/f corner as the larger lever at "
            "this operating point (+0.1008 against +0.0458); that purchase is "
            "NOT tested here. W2 motion is untouched."),
    }
    detail["reading"] = (
        f"{detail['VERDICT']}. {len(home)} rows scanned at i_white >= "
        f"{HOME_FLOOR:g}; {len(qualifying)} met the {DRAWS_REQUIRED}-of-8 "
        f"draw rule. Best meeting the draw rule: "
        f"{'none' if best_q is None else f'{best_q['acc']:.4f}'}; best "
        f"ignoring it: "
        f"{'none' if best_any is None else f'{best_any['acc']:.4f}'} "
        f"({'-' if best_any is None else best_any['pore_class']} amp "
        f"{'-' if best_any is None else f'{best_any['i_white_amp']:g}'}, "
        f"N={'-' if best_any is None else best_any['nominal_N']}, "
        f"{'-' if best_any is None else best_any['n_draws_clearing_090']}/8 "
        f"draws). solid_state {per_class['solid_state']['verdict']}, "
        f"protein {per_class['protein']['verdict']}.")
    record("Q75C", "Q75", metric, None, detail, rows=qualifying,
           no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


def q75d():
    """What BOM line 14 actually buys, at matched N."""
    t0 = time.time()
    a = _raw("Q75A") or {}
    b = _raw("Q75B") or {}
    rows = [r for r in ((a.get("rows") or []) + (b.get("rows") or []))
            if r.get("acc") is not None]

    def at(cls, s_b, amp, N):
        for r in rows:
            if (r["pore_class"] == cls and abs(r["s_b"] - s_b) < 1e-9
                    and abs(r["i_white_amp"] - amp) < 1e-12
                    and int(r["nominal_N"]) == N):
                return r
        return None

    pairs = []
    for cls in ("solid_state", "protein"):
        s_bs = sorted({r["s_b"] for r in rows if r["pore_class"] == cls})
        for s_b in s_bs:
            for N in NS:
                hb = at(cls, s_b, HOME_FLOOR, N)
                bt = at(cls, s_b, BOUGHT_AMP, N)
                if hb is None or bt is None:
                    continue
                gain = float(bt["acc"] - hb["acc"])
                pairs.append({
                    "pore_class": cls, "s_b": s_b, "nominal_N": N,
                    "effective_N": float(N),
                    "home_amp": HOME_FLOOR, "home_acc": hb["acc"],
                    "bought_amp": BOUGHT_AMP, "bought_acc": bt["acc"],
                    "gain_from_buying": gain,
                    "gain_in_combined_sd": float(gain / COMBINED_SD),
                    "worth_it_at_this_cell": bool(gain > COMBINED_SD),
                    "home_draws_clearing": hb["n_draws_clearing_090"],
                    "bought_draws_clearing": bt["n_draws_clearing_090"],
                    "either_clears_090": bool(
                        hb["verdict_vs_090"] == "CLEARS"
                        or bt["verdict_vs_090"] == "CLEARS")})

    best = max(pairs, key=lambda p: p["gain_from_buying"], default=None)
    metric = float(best["gain_from_buying"]) if best else 0.0
    strike = bool(metric <= COMBINED_SD)
    per_class = {}
    for cls in ("solid_state", "protein"):
        ps = [p for p in pairs if p["pore_class"] == cls]
        bp = max(ps, key=lambda p: p["gain_from_buying"], default=None)
        per_class[cls] = {
            "n_cells": len(ps),
            "max_gain_from_buying": (None if bp is None
                                     else bp["gain_from_buying"]),
            "max_gain_in_combined_sd": (None if bp is None
                                        else bp["gain_in_combined_sd"]),
            "at": bp,
            "any_cell_where_buying_crosses_090": bool(
                any(p["bought_acc"] >= GATE_ACC > p["home_acc"]
                    for p in ps))}
    detail = {
        "the_question": (
            "What does BOM line 14 -- the $2500 0.020 pA/rtHz front end -- "
            "buy over the best home-achievable i_white (0.030), at matched N?"),
        "home_amp_pA_rtHz": HOME_FLOOR, "bought_amp_pA_rtHz": BOUGHT_AMP,
        "one_combined_sd": COMBINED_SD,
        "metric_definition": (
            "the LARGEST accuracy gain from buying 0.020 instead of 0.030, "
            "over pore class, s_b and N at matched N -- the most favourable "
            "case for the purchase"),
        "metric_max_gain": metric,
        "metric_in_combined_sd": float(metric / COMBINED_SD),
        "best_cell": best,
        "per_class": per_class,
        "matched_N_pairs": pairs,
        "LINE_14_VERDICT": ("STRIKE line 14" if strike
                            else "KEEP line 14 DEFERRED"),
        "why": (
            f"the most favourable matched-N gain from buying is "
            f"{metric:.4f} = {metric / COMBINED_SD:.1f} combined sd. "
            + ("That is within one combined sd, so the purchase cannot be "
               "distinguished from the home build and line 14 should be "
               "struck rather than deferred."
               if strike else
               "That is more than one combined sd, so line 14 is a real "
               "purchase and stays DEFERRED behind its existing gates (M1 "
               "returning n = 2 AND M3 returning s_b >= 0.08). Note that a "
               "real gain does NOT imply the purchase reaches the 0.90 gate "
               "-- see Q75C for that, which is the question that decides "
               "whether the device does de novo at all.")),
        "the_honest_caveat": (
            "this compares two SPECIFICATIONS, not two instruments. 0.020 "
            "pA/rtHz is ASSUMED for line 14 and 0.030 is an ASSUMED ceiling "
            "for a careful home build. M1 measures the real one off the "
            "open-circuit spectrum for $0, which is why the BOM's own advice "
            "is to measure before buying either."),
    }
    detail["reading"] = (
        f"{detail['LINE_14_VERDICT']}: the most favourable matched-N gain "
        f"from buying 0.020 over 0.030 is {metric:.4f} "
        f"({metric / COMBINED_SD:.1f} combined sd)"
        + ("" if best is None else
           f", at {best['pore_class']} s_b {best['s_b']:.4f} N="
           f"{best['nominal_N']} ({best['home_acc']:.4f} -> "
           f"{best['bought_acc']:.4f})") + ".")
    record("Q75D", "Q75", metric, None, detail, rows=pairs,
           no_artefact_check=True, note=detail["reading"],
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q75A", what="SOLID-STATE: the i_white sweep x s_b x the "
                             "re-read ladder -- the blind half",
             fn=q75a, register=register, max_reads=max(NS), est_s=16000,
             gates=["Q75A"], needs=["Q49B"]),
        dict(id="Q75B", what="PROTEIN: the same sweep, plus a direct "
                             "replication of section 40b",
             fn=q75b, register=register, max_reads=C_REPLICATE, est_s=19000,
             gates=["Q75B"], needs=["Q49B"]),
        dict(id="Q75C", what="THE GATE: does any home-buildable i_white "
                             "reach 0.90 on either class?",
             fn=q75c, register=register, max_reads=0, est_s=120,
             gates=["Q75C"], needs=["Q75A", "Q75B"]),
        dict(id="Q75D", what="what BOM line 14 buys at matched N -- strike "
                             "or keep deferred",
             fn=q75d, register=register, max_reads=0, est_s=120,
             gates=["Q75D"], needs=["Q75A", "Q75B"]),
    ]
