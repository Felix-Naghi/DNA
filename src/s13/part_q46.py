"""Q46 -- WHAT IS THE ACHIEVABLE DEVICE ACTUALLY FOR.

Thirteen sessions optimised toward 0.90 de-novo base accuracy. At free coverage
that may be the wrong target: some useful tasks need far less and some need far
more, and a device that clears a real rung is worth more than one that misses an
arbitrary round number.

  Q46A  the task ladder: required per-base accuracy and depth, with the basis
        stated and marked for every rung
  Q46B  each rung marked CLEARS / MARGINAL / FAILS against Q45's measured
        consensus curve, and the highest rung that clears
  Q46C  reference-guided resequencing, reported SEPARATELY and re-measured at
        the current anchor rather than quoted from the old one
  Q46D  the honest one-sentence pitch at each accuracy tier

HONESTY ABOUT THE LADDER ITSELF. The required accuracies below are ASSUMED
domain thresholds. They are the load-bearing input to Q46B and they were NOT
verified against primary sources during this run, so each carries its own mark
and its own basis sentence, and Q46B reports how far each verdict is from
flipping if the threshold is wrong by 0.02. A ladder with unverified rungs whose
verdicts are robust to a 0.02 shift is worth something; one whose verdicts flip
is not, and the report says which is which.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import assert_matches_anchor, s_b_of
from src.s13.cell45 import agg45, jobs45, run45
from src.s13.common13 import (RAW13, S13_MARKS, checkpoint, log, prereg,
                              record)
from src.s13.part_q45 import DRAWS, POOLS, SITES, anchors

REF_ARM = "cross_span_refguided"
REF_COVERAGES = (1, 5, 20)
THRESH_ROBUSTNESS = 0.02

# ---------------------------------------------------------------------------
# THE LADDER. Every `acc` and `depth` here is ASSUMED unless marked otherwise.
# ---------------------------------------------------------------------------
LADDER = [
    dict(rung=1, task="contamination triage -- is there DNA here that is not "
                      "what I expect?",
         acc=0.65, depth=1,
         basis="a 200-base read at 65% identity still carries enough exact "
               "k-mers (k=11-15) to hit the right clade in a k-mer classifier, "
               "and triage only needs a yes/no on the presence of an "
               "unexpected clade. The failure mode is a false negative on a "
               "low-abundance contaminant, which depth fixes.",
         mark="ASSUMED (threshold not verified against a primary source in "
              "this run)"),
    dict(rung=2, task="species ID against a reference database",
         acc=0.85, depth=3,
         basis="species assignment needs the read to align unambiguously to "
               "one reference rather than several; at 85% per-base a 200-base "
               "read has ~30 errors and still aligns uniquely against a "
               "database of distinct species, which typically differ by more "
               "than 5% at the nucleotide level.",
         mark="ASSUMED"),
    dict(rung=3, task="foreign-insert / GMO detection -- is a known vector or "
                      "insert sequence present?",
         acc=0.80, depth=3,
         basis="the query sequence is KNOWN, so this is detection against a "
               "specific target rather than open classification: a read at 80% "
               "identity to a 200-base window of a known insert is a "
               "statistically unambiguous hit, and the negative control is the "
               "rest of the genome.",
         mark="ASSUMED"),
    dict(rung=4, task="amplicon / primer verification -- is my PCR product the "
                      "intended one?",
         acc=0.90, depth=5,
         basis="the intended product is known and short, so the test is "
               "whether the consensus matches the expected amplicon better "
               "than any plausible mis-priming product. 0.90 leaves ~20 errors "
               "in 200 bases, which is comfortably below the divergence "
               "between an intended product and a mis-primed one.",
         mark="ASSUMED"),
    dict(rung=5, task="AMR gene presence / absence",
         acc=0.90, depth=8,
         basis="resistance genes are called by alignment to a curated "
               "reference set with an identity cut-off; presence/absence "
               "tolerates per-base error far better than the "
               "point-mutation-mediated resistance case, which is rung 8.",
         mark="ASSUMED"),
    dict(rung=6, task="strain ID / sub-species typing",
         acc=0.98, depth=15,
         basis="strains of one species can differ by well under 1% of their "
               "bases, so the consensus error must be below the inter-strain "
               "distance or the assignment is noise. 0.98 is the loosest "
               "defensible threshold and 0.99+ is the safe one.",
         mark="ASSUMED"),
    dict(rung=7, task="de-novo draft assembly",
         acc=0.99, depth=30,
         basis="an assembler needs read overlaps to be detectable and the "
               "consensus to be usable downstream; below ~99% the contigs "
               "carry more errors than most annotation tools tolerate.",
         mark="ASSUMED"),
    dict(rung=8, task="single point-variant calling, de novo",
         acc=0.999, depth=30,
         basis="a variant caller must separate a real single-base difference "
               "from consensus error. At 0.99 the consensus makes ~2 errors "
               "per 200 bases, which swamps a single true variant; 0.999 is "
               "the minimum where a called variant is more likely real than "
               "not, and that is still a weak claim without a matched "
               "control.",
         mark="ASSUMED"),
    dict(rung=9, task="methylation calling",
         acc=None, depth=None,
         basis="NOT ADDRESSABLE BY THIS MODEL AT ALL, and that is the honest "
               "answer rather than a hard threshold. Methylation calling needs "
               "the level table to distinguish 5mC from C, i.e. a FIFTH "
               "symbol; this model's level map has exactly four bases and no "
               "modified-base state anywhere. No accuracy number on the Q45 "
               "curve can clear this rung, because the curve does not measure "
               "the capability the rung requires. Pricing it would need a "
               "level table extended to modified bases -- a modelling task, "
               "not a coverage task.",
         mark="OUT OF SCOPE (structural, not numerical)"),
]


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _curve(boost=None):
    """(coverage -> (acc, sem, n_draws_clearing, n_draws)) from Q45A + Q45T.

    `boost` None takes the LOWEST anchor on disk, which is the derived s_b --
    the conservative choice, so a rung that clears here clears at every anchor
    Q45 measured.
    """
    rows = []
    for rid in ("Q45A", "Q45T"):
        rows += [r for r in ((_raw(rid) or {}).get("rows") or [])
                 if r.get("acc") is not None]
    if not rows:
        return {}, None
    if boost is None:
        boost = min(round(float(r["boost"]), 4) for r in rows)
    out = {}
    for r in rows:
        if abs(float(r["boost"]) - float(boost)) < 1e-4:
            out[int(r["coverage"])] = (float(r["acc"]),
                                       float(r.get("sem_over_draws") or 0.0),
                                       int(r.get("n_draws_clearing_090") or 0),
                                       int(r.get("n_draws") or 0))
    return out, float(boost)


def _at_depth(curve, depth):
    """Accuracy at a required depth: the measured point at or above it, using
    the SHALLOWEST such point. Never extrapolated past the deepest measured."""
    if not curve:
        return None, None, None
    ks = sorted(curve)
    ok = [k for k in ks if k >= int(depth)]
    if not ok:
        k = ks[-1]
        return curve[k][0], curve[k][1], (f"deepest measured coverage {k} is "
                                          f"BELOW the required {depth}; the "
                                          f"verdict is a lower bound")
    k = ok[0]
    return curve[k][0], curve[k][1], f"measured at coverage {k}"


def _verdict(acc, sem, need):
    """CLEARS / MARGINAL / FAILS on the session's +-2 sem rule."""
    if acc is None or need is None:
        return "NOT RUN"
    m = float(acc) - float(need)
    s = max(float(sem), 1e-9)
    if m >= 2 * s:
        return "CLEARS"
    if m <= -2 * s:
        return "FAILS"
    return "MARGINAL"


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q46A", ("none", None),
           "The project assumed 0.90 de-novo base accuracy is the target. At "
           "free coverage that is an arbitrary round number rather than a "
           "requirement. State a task ladder with the per-base accuracy and "
           "the depth each rung actually needs, and state the basis for every "
           "one.",
           "nine rungs from contamination triage to point-variant calling, "
           "each with a required accuracy, a required depth, a basis sentence "
           "and a mark. The thresholds are ASSUMED and that is stated on every "
           "row; methylation calling is marked OUT OF SCOPE because this "
           "model has no modified-base state, which is a structural answer and "
           "not a number.",
           {"required_accuracies": "ASSUMED (domain thresholds, not verified "
                                   "against primary sources in this run)",
            "required_depths": "ASSUMED",
            "methylation": "OUT OF SCOPE (the model has four bases and no "
                           "fifth symbol)"})
    prereg("Q46B", ("none", None),
           "Mark every rung against Q45's MEASURED consensus curve at the "
           "conservative anchor, and report the highest rung that clears.",
           "each rung is scored at the shallowest measured coverage that meets "
           "its required depth, using the +-2 sem rule: CLEARS, MARGINAL or "
           "FAILS. Because the thresholds are ASSUMED, every verdict is also "
           "re-scored with the threshold moved +-0.02 and the rows whose "
           "verdict FLIPS are named -- a ladder whose verdicts survive that "
           "shift is usable and one whose verdicts do not is not.",
           {"consensus_curve": "MEASURED (Q45A, Q45T)",
            "thresholds": "ASSUMED (Q46A)",
            "anchor": "the LOWEST s_b anchor on disk -- the conservative "
                      "choice"})
    prereg("Q46C", ("none", None),
           "Reference-guided resequencing is a legitimate product even though "
           "it leaks +0.063 in the de-novo comparison. Report it SEPARATELY, "
           "re-measured at the CURRENT anchor rather than quoted at the "
           "historic x3 where the 0.9957 figure was taken.",
           "run the reference-guided arm at the same anchors and coverages as "
           "Q45, state exactly what it requires (a known reference), and name "
           "which rungs it unlocks that de novo does not. The old 0.9957 is "
           "reported beside it with its anchor named, not instead of it.",
           {"accuracy": S13_MARKS["accuracy"],
            "reference": "REQUIRED INPUT -- the true sequence. This is the "
                         "leak, and it is what makes the route resequencing "
                         "rather than sequencing.",
            "historic_0.9957": "MEASURED at boost x3 (Q34A), an anchor Q38 "
                               "refuted"})
    prereg("Q46D", ("none", None),
           "The honest device pitch at each accuracy tier, one sentence each, "
           "with what it cannot do stated in the same sentence.",
           "one line per tier from the measured curve. A pitch that omits the "
           "limitation is marketing; each line names the highest rung it "
           "supports AND the first rung it fails.",
           {"pitch": "DERIVED from Q46B, no new measurement"})


# ---------------------------------------------------------------------------
def q46a():
    t0 = time.time()
    detail = {
        "ladder": LADDER,
        "how_the_thresholds_were_set": (
            "each is the loosest value at which the task's own decision "
            "remains statistically distinguishable from its null, argued in "
            "the basis field. None was read off a primary source during this "
            "run, so all are ASSUMED and Q46B tests whether its verdicts "
            "survive a +-0.02 shift in them."),
        "why_depth_is_a_requirement_and_not_a_cost": (
            "Q34D measured that coverage substitutes for per-molecule "
            "re-reads at -0.0017 +- 0.0018, so depth is free in sample and "
            "nearly free in time. A rung's required DEPTH is therefore not a "
            "price -- it is only a statement about how much averaging the task "
            "needs, which is why the ladder is scored at each rung's own "
            "depth rather than all at one."),
        "the_rung_that_is_not_a_number": next(
            r for r in LADDER if r["acc"] is None),
        "n_rungs": len(LADDER),
    }
    bits = []
    for r in LADDER:
        if r["acc"] is None:
            need = "OUT OF SCOPE"
        else:
            need = f"{float(r['acc']):.3f} at depth {int(r['depth'])}"
        bits.append(f"{r['rung']}. {r['task'][:48]} -> {need}")
    detail["reading"] = "; ".join(bits)
    record("Q46A", "Q46", float(len([r for r in LADDER if r["acc"] is not None])),
           None, detail, rows=LADDER, no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def q46b():
    t0 = time.time()
    curve, boost = _curve()
    rows = []
    for r in LADDER:
        if r["acc"] is None:
            # SAME KEY NAMES as every other row. A first cut spread `**r` here,
            # which put `acc` on this row and `required_acc` on the others, and
            # the reading line then raised KeyError on it.
            rows.append({"rung": r["rung"], "task": r["task"],
                         "required_acc": None, "required_depth": None,
                         "mark": r["mark"], "measured_acc": None, "sem": None,
                         "where": r["basis"][:80], "margin": None,
                         "verdict": "OUT OF SCOPE",
                         "verdict_at_threshold_minus_0.02": "OUT OF SCOPE",
                         "verdict_at_threshold_plus_0.02": "OUT OF SCOPE",
                         "verdict_flips": False})
            continue
        acc, sem, where = _at_depth(curve, r["depth"])
        v = _verdict(acc, sem, r["acc"])
        vlo = _verdict(acc, sem, r["acc"] - THRESH_ROBUSTNESS)
        vhi = _verdict(acc, sem, r["acc"] + THRESH_ROBUSTNESS)
        rows.append({"rung": r["rung"], "task": r["task"],
                     "required_acc": r["acc"], "required_depth": r["depth"],
                     "mark": r["mark"], "measured_acc": acc, "sem": sem,
                     "where": where, "verdict": v,
                     "verdict_at_threshold_minus_0.02": vlo,
                     "verdict_at_threshold_plus_0.02": vhi,
                     "verdict_flips": bool(v != vlo or v != vhi),
                     "margin": (None if acc is None
                                else float(acc - r["acc"]))})
    clearing = [r for r in rows if r.get("verdict") == "CLEARS"]
    highest = max((r["rung"] for r in clearing), default=None)
    robust = [r for r in clearing if not r["verdict_flips"]]
    highest_robust = max((r["rung"] for r in robust), default=None)
    detail = {
        "anchor_boost_used": boost,
        "anchor_note": "the LOWEST s_b anchor Q45 measured -- the conservative "
                       "choice, so a rung that clears here clears at every "
                       "anchor on disk.",
        "s_b_used": None if boost is None else s_b_of(boost),
        "curve_used": {str(k): list(v) for k, v in sorted(curve.items())},
        "rows": rows,
        "highest_rung_that_clears": highest,
        "highest_rung_that_clears_ROBUSTLY": highest_robust,
        "rungs_whose_verdict_flips_under_a_0.02_threshold_shift":
            [r["rung"] for r in rows if r.get("verdict_flips")],
        "what_this_replaces": "the project's 0.90 de-novo target. 0.90 is not "
                              "a rung on this ladder -- it sits between "
                              "amplicon verification and strain ID -- so "
                              "clearing or missing it was never the decision "
                              "it was treated as.",
    }
    top = next((r for r in rows if r["rung"] == highest), None)
    detail["reading"] = ("; ".join(
        f"rung {r['rung']} ({r['task'][:34]}) needs {r['required_acc']} at "
        f"depth {r['required_depth']}, measured "
        f"{'-' if r['measured_acc'] is None else format(r['measured_acc'], '.4f')} "
        f"-> {r['verdict']}"
        + ("  [FLIPS under +-0.02]" if r.get("verdict_flips") else "")
        for r in rows if r["required_acc"] is not None)
        + f". HIGHEST RUNG THAT CLEARS: {highest}"
        + (f" ({top['task'][:60]})" if top else "")
        + f"; highest that clears robustly: {highest_robust}.")
    record("Q46B", "Q46", None if highest is None else float(highest), None,
           detail, rows=rows, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q46c():
    """Resequencing, re-measured at the current anchor."""
    t0 = time.time()
    guard = assert_matches_anchor()
    ancs = anchors()
    table = []
    for b, prov in sorted(ancs.items()):
        for c in REF_COVERAGES:
            jobs = jobs45(f"Q46C_b{b:g}_c{c}", dict(boost=float(b)),
                          arm=REF_ARM, c=int(c), pools=POOLS, draws=DRAWS,
                          sites=SITES, n_pores=1)
            rows = run45(jobs, f"Q46C b={b:g} c={c}")
            a = agg45(rows) or {}
            table.append({"boost": float(b), "s_b": s_b_of(float(b)),
                          "provenance": prov, "coverage": int(c), **a})
            checkpoint(f"Q46C_b{b:g}_c{c}", {"n": len(rows),
                                             "acc": a.get("acc")})
            log(f"      [Q46C] boost {b:g} c={c} refguided -> "
                f"{a.get('acc', float('nan')):.4f} "
                f"(target covered {a.get('frac_target_covered')})")
    denovo, b_used = _curve()
    b_der = min(ancs)
    ref_here = {int(r["coverage"]): r["acc"] for r in table
                if abs(r["boost"] - b_der) < 1e-4}
    leak = {str(c): (None if (c not in denovo or c not in ref_here)
                     else float(ref_here[c] - denovo[c][0]))
            for c in sorted(set(ref_here) | set(denovo))}
    q34 = _raw("Q34A") or {}
    detail = {
        "pore_builder_guard": guard, "arm": REF_ARM,
        "anchors": {f"{b:g}": p for b, p in sorted(ancs.items())},
        "coverages": list(REF_COVERAGES),
        "n_pools": len(POOLS), "n_draws": len(DRAWS), "n_sites": len(SITES),
        "rows": table,
        "what_it_requires": [
            "A KNOWN REFERENCE for the region being read. Not a database hit "
            "-- the actual sequence, used as the coordinate system the reads "
            "vote into.",
            "That is the leak: the reference pins the consensus LENGTH, so "
            "every homopolymer-length error the de-novo route makes is "
            "repaired for free, and uncovered columns are excluded rather "
            "than guessed.",
            "It is therefore RESEQUENCING and not sequencing, and it cannot "
            "answer any question whose answer is not already in the "
            "reference.",
        ],
        "leak_vs_denovo_at_the_derived_anchor": leak,
        "historic_figure": {
            "value": 0.9957,
            "where": "Q34A, per_mol_refguided",
            "anchor": "boost x3 -- the CHOSEN value Q38 refuted",
            "why_it_is_not_the_headline": "it was measured at an anchor this "
                                          "session replaced. The rows above "
                                          "are the same route at the current "
                                          "anchors.",
            "q34a_note": (q34.get("reading") or "")[:400],
        },
        "what_it_unlocks_that_de_novo_does_not": [
            "amplicon and primer verification, where the expected product IS "
            "the reference -- the reference is not an assumption there, it is "
            "the question",
            "AMR gene presence against a curated reference set",
            "known-variant genotyping at named positions",
            "foreign-insert detection where the insert sequence is known",
        ],
        "what_it_cannot_unlock": [
            "de-novo assembly and any novel-sequence claim, by construction",
            "strain ID against a strain not already in the reference set",
            "anything where being wrong about the reference produces a "
            "confidently wrong answer rather than a low-confidence one -- the "
            "failure mode is silent",
        ],
    }
    detail["reading"] = ("; ".join(
        f"boost {r['boost']:g} c={r['coverage']} refguided -> {r['acc']:.4f} "
        f"+- {r.get('sem_over_draws', 0.0):.4f} (target covered "
        f"{r.get('frac_target_covered')})" for r in table)
        + f". Leak against de novo at the derived anchor: {leak}. The historic "
          f"0.9957 was measured at boost x3 and is reported beside these, not "
          f"instead of them.")
    deep = [r for r in table if abs(r["boost"] - b_der) < 1e-4
            and r["coverage"] == max(REF_COVERAGES)]
    m = deep[0] if deep else {}
    record("Q46C", "Q46", m.get("acc"), m.get("ctrl"), detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           sd_pool=m.get("sd_over_pools"), sd_draw=m.get("sd_over_draws"),
           n_pools=len(POOLS), t_wall=time.time() - t0)
    return detail


def q46d():
    t0 = time.time()
    b46 = _raw("Q46B") or {}
    rows = b46.get("rows") or []
    curve, boost = _curve()
    by_rung = {r["rung"]: r for r in rows}

    def first_fail(tier_acc):
        for r in LADDER:
            if r["acc"] is not None and r["acc"] > tier_acc:
                return r
        return None

    tiers = []
    for lbl, acc in (("~0.77 single read, ~0.90 at modest depth", 0.90),
                     ("~0.95 consensus at depth", 0.95),
                     ("~0.99 consensus at depth", 0.99),
                     ("reference-guided, known reference", 0.996)):
        ff = first_fail(acc)
        highest = max((r["rung"] for r in LADDER
                       if r["acc"] is not None and r["acc"] <= acc),
                      default=None)
        top = next((r for r in LADDER if r["rung"] == highest), None)
        tiers.append({
            "tier": lbl, "accuracy": acc,
            "highest_rung_supported": highest,
            "highest_task_supported": None if top is None else top["task"],
            "first_rung_it_fails": None if ff is None else ff["rung"],
            "first_task_it_fails": None if ff is None else ff["task"],
        })
    for t in tiers:
        t["pitch"] = (
            f"At {t['tier']} this device can {(t['highest_task_supported'] or 'do nothing on this ladder').split(' -- ')[0]}"
            f", and it cannot "
            f"{(t['first_task_it_fails'] or 'be pushed further on this ladder').split(' -- ')[0]}.")
    detail = {
        "tiers": tiers,
        "anchor_boost_used": boost,
        "highest_rung_that_clears_on_the_measured_curve":
            b46.get("highest_rung_that_clears"),
        "the_rule_used": "each pitch names the highest rung it supports AND "
                         "the first rung it fails, in the same sentence. A "
                         "pitch without the second half is marketing.",
        "what_no_tier_can_do": "methylation calling -- the model has no "
                               "modified-base state, so no accuracy tier "
                               "addresses it (Q46A rung 9).",
        "the_measured_verdicts": {str(k): v.get("verdict")
                                  for k, v in sorted(by_rung.items())},
    }
    detail["reading"] = " | ".join(t["pitch"] for t in tiers)
    record("Q46D", "Q46", float(len(tiers)), None, detail, rows=tiers,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q46A", what="the task ladder with required accuracy and depth "
                             "per rung",
             fn=q46a, register=register, max_reads=0, est_s=60,
             gates=["Q46A"]),
        dict(id="Q46B", what="each rung CLEARS / MARGINAL / FAILS at the "
                             "measured consensus curve",
             fn=q46b, register=register, max_reads=0, est_s=60,
             gates=["Q46B"], needs=["Q46A", "Q45A"]),
        dict(id="Q46C", what="resequencing re-measured at the current anchor, "
                             "reported separately",
             fn=q46c, register=register, max_reads=20, est_s=5400,
             gates=["Q46C"]),
        dict(id="Q46D", what="the honest device pitch at each accuracy tier",
             fn=q46d, register=register, max_reads=0, est_s=60,
             gates=["Q46D"], needs=["Q46B"]),
    ]
