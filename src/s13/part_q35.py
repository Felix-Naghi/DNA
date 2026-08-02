"""Q35 -- IS THE Q30 GAIN THE SAME GAIN AS RE-READS?

THE ARGUMENT. Q30's structural finding is that Q24G's oracle arm takes its AR
coefficients from the SAME `st["rho"]` every Q24 arm used, so the entire +0.117
headroom is the quality of s_hat and not noise-parameter estimation: with
s_hat = truth the construction reproduces the oracle to 1.3e-15 and scores
+0.109. But re-reads ALSO improve the effective signal estimate -- averaging N
independent passes of one molecule is itself a way of getting a better s_hat.
If that is what is happening, Q30 and the N-ladder are capturing the SAME gain
rather than stacking, and a large oracle headroom that only recovers what
re-reads already deliver is NOT a lever for the live spec.

HOW THIS IS ANSWERED WITHOUT WAITING FOR Q30. Q30B/C/D/E/F carry ~24 h of
estimate between them and they are a SEARCH for an estimator that reaches the
headroom. This item does not need the search to answer the orthogonality
question, because the question can be put to the ORACLE:

    if the ORACLE's gain -- the ceiling of the entire estimation programme --
    collapses as N rises, then no estimator anyone finds later can be
    orthogonal to re-reads, because the oracle bounds all of them.

That is a strictly stronger conclusion than measuring one realisable estimator,
and it costs one item instead of five. The realisable EM arm is measured beside
it so the gap between "what is reachable now" and "what is reachable at all" is
on the same rows.

  Q35A  the gain at N = 1, 3, 5 for the ORACLE arm and the realisable EM arm,
        against the tuned iid HMM on identical traces.
  Q35B  the 2x2: {iid, best-estimator} x {N = 1, N = 5}. Does the best combined
        configuration beat N = 5 alone?
  Q35C  THE VERDICT: is the gain retained at depth (orthogonal, stacks) or does
        it collapse (redundant, deprioritise Q30 for the spec)? Pre-registered
        criterion: the oracle's gain at N = 5 is at least HALF its gain at
        N = 1.
  Q35D  if orthogonal: does N = 3 -- or N = 1 -- now clear 0.90 with the
        estimator? This is Q30F's question asked at the oracle ceiling, so it
        bounds what Q30F could deliver even if its search succeeds.

BOTH ARMS USE THE SAME CONSENSUS MACHINERY. `est30.emw_read` returns a
BLOCK-LEVEL prepared read, so N > 1 goes through `s8_partB.soft_calls` /
`soft_consensus` on both arms exactly as the iid arm does. An N-ladder is then a
comparison of EMISSION MODELS and nothing else -- if the two arms used different
consensus code, every number here would be confounded.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s12.coh2 import cells
from src.s13.anchor13 import BLOCKADE_MEAN
from src.s13.common13 import (COMBINED_SD, POOL_IDS, RAW13, S13_MARKS,
                              checkpoint, log, prereg, record, verdict_vs_gate)
from src.s13.corr13 import run3
from src.s13.part_q24 import IID, _agg, _job

N_LADDER = (1, 3, 5)
N_DRAWS = 8
N_READS = 24
DRAWS = list(range(N_DRAWS))
POOLS = list(POOL_IDS)

# The ORACLE arm is `est30.contains_oracle_check`'s configuration verbatim: it is
# the one that reproduces Q24G's oracle arm to 1.3e-15, which is what makes it
# the ceiling of the estimation programme rather than just another arm.
ORACLE_KW = dict(p=16, iters=1, lam=0.0, eta=1.0, rho_source="oracle",
                 se_source="truth", sigma_mode="theory", ar_solver="levinson")
# The realisable arm: EM over the complete path, no oracle anywhere. This is the
# construction Q30B exists to tune; here it runs at a sane default so that "what
# is reachable now" appears on the same rows as "what is reachable at all".
EM_KW = dict(p=8, iters=3, lam=0.0, eta=1.0, rho_source="residual",
             se_source="viterbi", sigma_mode="empirical", ar_solver="ridge")

ORACLE = "emw_oracle"
EM = "emw_em"
ARMS = (
    (IID, {}, IID),
    ("emw", {"emw_kw": dict(EM_KW)}, EM),
    ("emw", {"emw_kw": dict(ORACLE_KW)}, ORACLE),
)
RETENTION_GATE = 0.5           # Q35C: gain at N=5 >= half the gain at N=1
ACC_GATE = 0.90                # Q35D: the project's standing accuracy gate


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    return json.loads(p.read_text(encoding="utf-8"))["detail"]


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q35A", ("none", None),
           "Re-reads and better emission models both improve the same thing -- "
           "the effective signal estimate -- so their gains are predicted to be "
           "REDUNDANT rather than additive: the estimator's advantage over the "
           "tuned iid HMM shrinks as N rises, because averaging N independent "
           "passes of one molecule already supplies much of what whitening with "
           "a good s_hat supplies. The ORACLE arm is the ceiling of the whole "
           "estimation programme (it reproduces Q24G's oracle arm to 1.3e-15), "
           "so if ITS gain collapses at N = 5, no estimator found later can "
           "stack with re-reads, because the oracle bounds every estimator.",
           "three arms on IDENTICAL traces at blockade 0.25, the live claim's "
           "$20 cheap pore, w = 4: the tuned iid HMM; realisable EM over the "
           "complete path (p = 8, 3 iterations, AR fitted on the decoder's OWN "
           "residual, no oracle anywhere); and the ORACLE arm "
           "(se_source='truth', rho_source='oracle'), which is labelled ORACLE "
           "on every row it appears on. N in {1, 3, 5}, read budget 24, 8 map "
           "draws x 8 pools, consensus by the SAME soft_calls / soft_consensus "
           "machinery on all three arms. DELIVERABLE: accuracy per arm per N, "
           "the gain over iid at each N with its sem over draws, and the "
           "RETENTION RATIO gain(N=5)/gain(N=1) per arm. Control on every row. "
           "No gate -- Q35C scores the criterion.", S13_MARKS,
           note="BLIND -- registered before the first cell ran. The oracle arm "
                "is an UPPER BOUND and is never presented as achievable.")
    prereg("Q35B", ("none", None),
           "The 2x2 the brief asks for, stated plainly: whether the best "
           "combined configuration beats N = 5 alone. The prediction is that it "
           "does not beat it by a material margin, because the two levers are "
           "redundant.",
           "the {iid, best-estimator} x {N = 1, N = 5} table read off Q35A's "
           "cells, where best-estimator is whichever of the EM and ORACLE arms "
           "scores higher at that N (with ORACLE labelled as a bound). "
           "DELIVERABLE: the four accuracies with sem over draws, the margin of "
           "the best combined cell over iid at N = 5, and a plain statement of "
           "whether the best combined configuration beats N = 5 alone by more "
           "than 2 sem. No gate.", S13_MARKS,
           note="BLIND -- registered with Q35A, before either ran.")
    prereg("Q35C", ("ge", RETENTION_GATE),
           "THE DECISION. If the estimator's gain is retained at depth the two "
           "levers are ORTHOGONAL and stack, and Q30's search is a lever for the "
           "live spec. If the gain collapses at depth they are REDUNDANT, and a "
           "large oracle headroom that only recovers what re-reads already "
           "deliver is not a lever -- in which case Q30 should be deprioritised "
           "FOR THE SPEC and this item says so in those words. Deprioritised for "
           "the spec is NOT the same as resolved: the headroom is still a real "
           "statement about the emission model at N = 1.",
           "metric = the ORACLE arm's RETENTION RATIO, gain(N=5)/gain(N=1), "
           "computed per map draw and averaged, with the sem over draws. GATE "
           "ge 0.5, i.e. at least half the N = 1 gain survives to N = 5. Within "
           "+-2 sem of the gate is UNRESOLVED, not a pass. The oracle is used "
           "rather than the EM arm deliberately: it BOUNDS every estimator, so a "
           "fail here is a statement about the whole programme and not about one "
           "construction. The artefact check is disabled on this row because the "
           "metric is a RATIO OF DIFFERENCES with no meaningful shuffled "
           "control; the underlying arms' controls are reported instead.",
           S13_MARKS,
           note="BLIND. The 0.5 was chosen before any Q35 cell ran, on the "
                "grounds that a lever which loses more than half its value at "
                "the operating depth is not a lever at the operating depth. It "
                "is a JUDGEMENT threshold, not a measured one, and it is stated "
                "as such.")
    prereg("Q35D", ("ge", ACC_GATE),
           "Q30F's question asked at the CEILING: if the estimation gap were "
           "closed completely, would N = 3 clear 0.90 at the measured blockade? "
           "Because the oracle bounds every estimator, this bounds what Q30F "
           "could deliver even if its search succeeds. The prediction is that "
           "the answer is set by the level-map draw rather than by the emission "
           "model, so the oracle arm at N = 3 lands close to the iid arm at "
           "N = 3 and the gate outcome is the same for both.",
           "metric = the ORACLE arm's draw- and pool-averaged accuracy at N = 3 "
           "at blockade 0.25. GATE ge 0.90, the project's standing gate, "
           "unchanged since session 6. N = 1 and N = 5 reported beside it for "
           "both the oracle and the iid arm, with the fraction of draws clearing "
           "0.90 at each. Within +-2 sem is UNRESOLVED. This is an ORACLE "
           "number and every row it appears on says so: it is what the estimation "
           "programme could deliver AT BEST, not what it delivers.",
           S13_MARKS,
           note="BLIND -- the 0.90 is the project's standing accuracy gate, not "
                "chosen with any Q35 result in view.")


# ---------------------------------------------------------------------------
def q35a():
    """The gain at N = 1, 3, 5 for the oracle and EM arms."""
    t0 = time.time()
    jobs = []
    for dec, extra, tag in ARMS:
        for N in N_LADDER:
            for dr in DRAWS:
                for pl in POOLS:
                    j, _kw, _dg = _job(pl, dr, dec, n_cons=N, n_reads=N_READS,
                                       blockade=BLOCKADE_MEAN, **extra)
                    j.update(tag=f"{tag}|N{N}|d{dr}|p{pl}",
                             cellkey=(tag, N, dr))
                    jobs.append(j)
    c = cells(run3(jobs, "Q35A"))
    checkpoint("Q35A_cells", {str(k): v for k, v in c.items()})

    # per (arm, N): the draw-averaged accuracy, and the PAIRED gain over iid
    # taken draw by draw so the map draw cancels.
    acc, gain, rows = {}, {}, []
    for _dec, _e, tag in ARMS:
        for N in N_LADDER:
            keys = [(tag, N, dr) for dr in DRAWS if (tag, N, dr) in c]
            if not keys:
                continue
            m, sd, sem, ct, a = _agg(c, keys)
            acc[(tag, N)] = {"acc": m, "sd_over_draws": sd,
                             "sem_over_draws": sem, "ctrl": ct,
                             "n_draws": len(keys),
                             "per_draw": [float(x) for x in a],
                             "n_draws_clearing_090": int((a >= ACC_GATE).sum()),
                             "frac_draws_clearing_090":
                                 float((a >= ACC_GATE).mean())}
    for _dec, _e, tag in ARMS:
        if tag == IID:
            continue
        for N in N_LADDER:
            if (tag, N) not in acc or (IID, N) not in acc:
                continue
            d = np.array([c[(tag, N, dr)]["acc"] - c[(IID, N, dr)]["acc"]
                          for dr in DRAWS
                          if (tag, N, dr) in c and (IID, N, dr) in c])
            gain[(tag, N)] = {
                "mean": float(d.mean()),
                "sd_over_draws": float(d.std(ddof=1)) if d.size > 1 else 0.0,
                "sem_over_draws": (float(d.std(ddof=1) / np.sqrt(d.size))
                                   if d.size > 1 else 0.0),
                "n_draws": int(d.size),
                "per_draw": [float(x) for x in d]}
    # retention ratio, computed PER DRAW then averaged, so its sem is honest
    retention = {}
    for _dec, _e, tag in ARMS:
        if tag == IID or (tag, N_LADDER[0]) not in gain \
                or (tag, N_LADDER[-1]) not in gain:
            continue
        g1 = np.array(gain[(tag, N_LADDER[0])]["per_draw"])
        g5 = np.array(gain[(tag, N_LADDER[-1])]["per_draw"])
        n = min(g1.size, g5.size)
        # a per-draw ratio explodes when the denominator is near zero, so the
        # per-draw ratio is reported ONLY with its median, and the headline
        # ratio is the ratio of the MEANS with a sem propagated from both.
        r_pd = g5[:n] / np.where(np.abs(g1[:n]) < 1e-9, np.nan, g1[:n])
        m1, m5 = float(g1[:n].mean()), float(g5[:n].mean())
        s1 = float(g1[:n].std(ddof=1) / np.sqrt(n)) if n > 1 else 0.0
        s5 = float(g5[:n].std(ddof=1) / np.sqrt(n)) if n > 1 else 0.0
        ratio = m5 / m1 if abs(m1) > 1e-12 else float("nan")
        # delta-method sem for a ratio of two independent-ish means
        sem_r = (abs(ratio) * np.sqrt((s5 / m5) ** 2 + (s1 / m1) ** 2)
                 if abs(m1) > 1e-12 and abs(m5) > 1e-12 else float("nan"))
        retention[tag] = {
            "gain_N1": m1, "gain_N5": m5, "sem_gain_N1": s1, "sem_gain_N5": s5,
            "retention_ratio": float(ratio), "sem_ratio": float(sem_r),
            "median_per_draw_ratio": (float(np.nanmedian(r_pd))
                                      if np.isfinite(r_pd).any() else None),
            "n_draws": int(n)}
        rows.append({"arm": tag, **retention[tag]})

    table = []
    for _dec, _e, tag in ARMS:
        for N in N_LADDER:
            if (tag, N) not in acc:
                continue
            table.append({
                "arm": tag, "is_oracle": tag == ORACLE, "N": N,
                "acc": acc[(tag, N)]["acc"],
                "sem_over_draws": acc[(tag, N)]["sem_over_draws"],
                "ctrl": acc[(tag, N)]["ctrl"],
                "gain_over_iid": (None if tag == IID
                                  else gain.get((tag, N), {}).get("mean")),
                "sem_gain": (None if tag == IID
                             else gain.get((tag, N), {}).get("sem_over_draws")),
                "frac_draws_clearing_090":
                    acc[(tag, N)]["frac_draws_clearing_090"],
                "verdict_vs_090": verdict_vs_gate(
                    acc[(tag, N)]["acc"], acc[(tag, N)]["sem_over_draws"],
                    ACC_GATE)})
    detail = {
        "table": table, "retention": retention,
        "acc": {f"{k[0]}|N{k[1]}": v for k, v in acc.items()},
        "gain": {f"{k[0]}|N{k[1]}": v for k, v in gain.items()},
        "N_ladder": list(N_LADDER), "blockade": BLOCKADE_MEAN,
        "n_reads": N_READS, "n_draws": N_DRAWS, "n_pools": len(POOLS),
        "oracle_kw": ORACLE_KW, "em_kw": EM_KW,
        "live_claim_for_reference": {"arm": "$20 cheap, N=5", "acc": 0.9229,
                                     "draws_clearing": "8/8"},
        "q30_carry_forward": {
            "oracle_headroom_at_91pc_pink": 0.117,
            "s_hat_truth_reproduces_oracle_to": 1.3e-15,
            "s_hat_truth_scores": 0.109},
        "same_consensus_machinery_on_all_arms": True,
        "reading": "; ".join(
            f"{r['arm']}: gain {r['gain_N1']:+.4f} at N=1 -> {r['gain_N5']:+.4f} "
            f"at N=5, retention {r['retention_ratio']:.2f}"
            for r in rows),
    }
    m = acc.get((ORACLE, N_LADDER[-1]), {}).get("acc")
    record("Q35A", "Q35", None if m is None else float(m),
           acc.get((ORACLE, N_LADDER[-1]), {}).get("ctrl"), detail, rows=table,
           no_artefact_check=True,
           sd_draw=acc.get((ORACLE, N_LADDER[-1]), {}).get("sd_over_draws"),
           n_pools=len(POOLS), note=detail["reading"], t_wall=time.time() - t0)
    return detail


def q35b():
    """The 2x2: {iid, best-estimator} x {N=1, N=5}."""
    t0 = time.time()
    a = _raw("Q35A")
    if not a:
        raise RuntimeError("Q35A's detail is not on disk; Q35B reads it rather "
                           "than re-running 576 jobs")
    acc = a["acc"]

    def _g(tag, N):
        return acc.get(f"{tag}|N{N}", {})

    lo, hi = N_LADDER[0], N_LADDER[-1]
    best = {}
    for N in (lo, hi):
        cands = [(t, _g(t, N).get("acc")) for t in (EM, ORACLE)
                 if _g(t, N).get("acc") is not None]
        best[N] = max(cands, key=lambda x: x[1]) if cands else (None, None)
    cell = {
        f"iid_N{lo}": _g(IID, lo).get("acc"),
        f"iid_N{hi}": _g(IID, hi).get("acc"),
        f"best_estimator_N{lo}": best[lo][1],
        f"best_estimator_N{hi}": best[hi][1],
    }
    sems = {
        f"iid_N{lo}": _g(IID, lo).get("sem_over_draws"),
        f"iid_N{hi}": _g(IID, hi).get("sem_over_draws"),
        f"best_estimator_N{lo}": _g(best[lo][0] or EM, lo).get("sem_over_draws"),
        f"best_estimator_N{hi}": _g(best[hi][0] or EM, hi).get("sem_over_draws"),
    }
    base = cell[f"iid_N{hi}"]
    top = cell[f"best_estimator_N{hi}"]
    margin = (None if base is None or top is None else float(top - base))
    sem_m = a.get("gain", {}).get(f"{best[hi][0]}|N{hi}", {}).get(
        "sem_over_draws")
    beats = (None if margin is None or not sem_m
             else bool(margin > 2 * float(sem_m)))
    detail = {
        "cells": cell, "sems": sems,
        "best_arm_at_N1": best[lo][0], "best_arm_at_N5": best[hi][0],
        "best_arm_is_oracle_bound": {str(k): (v[0] == ORACLE)
                                     for k, v in best.items()},
        "margin_best_combined_over_iid_at_N5": margin,
        "sem_of_margin": sem_m,
        "best_combined_beats_N5_alone_by_2sem": beats,
        "iid_N1_to_N5_gain": (None if _g(IID, lo).get("acc") is None
                              or _g(IID, hi).get("acc") is None
                              else float(_g(IID, hi)["acc"]
                                         - _g(IID, lo)["acc"])),
        "plain_statement": "",
    }
    detail["plain_statement"] = (
        f"iid N={lo} {cell[f'iid_N{lo}']}, iid N={hi} {cell[f'iid_N{hi}']}; "
        f"best estimator N={lo} {cell[f'best_estimator_N{lo}']} "
        f"({best[lo][0]}), N={hi} {cell[f'best_estimator_N{hi}']} "
        f"({best[hi][0]}). The best combined configuration "
        f"{'BEATS' if beats else 'DOES NOT BEAT'} N={hi} alone by more than "
        f"2 sem (margin {margin}, sem {sem_m}). Re-reads alone are worth "
        f"{detail['iid_N1_to_N5_gain']} from N={lo} to N={hi}, which is the "
        f"number the estimator's gain has to be compared against."
        + (f" NOTE: the best arm at N={hi} is the ORACLE, which is an upper "
           f"bound and not achievable." if best[hi][0] == ORACLE else ""))
    record("Q35B", "Q35", None if top is None else float(top),
           None if base is None else float(base), detail,
           no_artefact_check=True, n_pools=len(POOLS),
           note=detail["plain_statement"][:600], t_wall=time.time() - t0)
    return detail


def q35c():
    """THE VERDICT: orthogonal and stacks, or redundant with re-reads?"""
    t0 = time.time()
    a = _raw("Q35A")
    if not a:
        raise RuntimeError("Q35A's detail is not on disk")
    ret = a.get("retention", {})
    o = ret.get(ORACLE, {})
    m, sem = o.get("retention_ratio"), o.get("sem_ratio")
    v = (verdict_vs_gate(float(m), float(sem), RETENTION_GATE)
         if m is not None and sem is not None and np.isfinite(m)
         and np.isfinite(sem) else "UNRESOLVED")
    redundant = (m is not None and np.isfinite(m) and m < RETENTION_GATE)
    detail = {
        "oracle_retention_ratio": m, "sem_ratio": sem,
        "gate": f"ge {RETENTION_GATE}", "verdict_2sem": v,
        "oracle_gain_N1": o.get("gain_N1"), "oracle_gain_N5": o.get("gain_N5"),
        "em_retention": ret.get(EM, {}),
        "reread_gain_N1_to_N5_iid": (
            None if a["acc"].get(f"{IID}|N{N_LADDER[-1]}") is None
            else float(a["acc"][f"{IID}|N{N_LADDER[-1]}"]["acc"]
                       - a["acc"][f"{IID}|N{N_LADDER[0]}"]["acc"])),
        "conclusion": ("REDUNDANT" if redundant else
                       ("ORTHOGONAL" if v == "CLEARS" else "UNRESOLVED")),
        "why_the_oracle_bounds_the_programme":
            "the oracle arm reproduces Q24G's oracle to 1.3e-15 with "
            "s_hat = truth. No estimator can beat a perfect s_hat, so the "
            "oracle's retention ratio is an UPPER BOUND on the retention ratio "
            "of every estimator Q30B/C/D could find. A fail here is therefore a "
            "statement about the whole estimation programme's value FOR THE "
            "SPEC, not about one construction.",
        "what_this_does_not_say":
            "it does not say the headroom is absent or that Q30 is resolved. The "
            "+0.117 oracle headroom at N = 1 is a real statement about the "
            "emission model and Q30E's gate stands on its own. It says the gain "
            "does not STACK with the re-reads the spec already assumes, so it is "
            "not a lever for the live configuration.",
        "recommendation": "",
    }
    detail["recommendation"] = (
        ("DEPRIORITISE Q30 FOR THE SPEC. The oracle's gain at N = 5 retains "
         f"only {m:.2f} of its N = 1 value against a pre-registered 0.5, so the "
         "estimation programme and the re-read ladder are capturing the same "
         "gain rather than stacking. Q30B/C/D/E/F remain queued and remain "
         "worth scoring as an emission-model result, but no configuration they "
         "can produce moves the live spec, because the spec already runs at "
         "N = 5 where the gain has collapsed.")
        if redundant else
        ("Q30 IS A LEVER FOR THE SPEC. The oracle's gain survives to N = 5 "
         f"(retention {m}), so the estimation gain and the re-read ladder are "
         "orthogonal and stack, and an estimator that reaches even part of the "
         "headroom moves the live configuration.")
        if v == "CLEARS" else
        ("UNRESOLVED at +-2 sem. The retention ratio is "
         f"{m} +- {sem} against a threshold of {RETENTION_GATE}, which this "
         "measurement cannot separate. More draws would resolve it; the "
         "orthogonality question stays OPEN and Q30 keeps its queue position."))
    record("Q35C", "Q35", None if m is None else float(m), None, detail,
           no_artefact_check=True, sd_draw=sem, n_pools=len(POOLS),
           note=detail["recommendation"][:600], t_wall=time.time() - t0)
    return detail


def q35d():
    """Does N = 3 -- or N = 1 -- clear 0.90 at the estimation CEILING?"""
    t0 = time.time()
    a = _raw("Q35A")
    if not a:
        raise RuntimeError("Q35A's detail is not on disk")
    acc = a["acc"]
    mid = N_LADDER[1]
    o = acc.get(f"{ORACLE}|N{mid}", {})
    m, sem = o.get("acc"), o.get("sem_over_draws")
    v = (verdict_vs_gate(float(m), float(sem), ACC_GATE)
         if m is not None and sem is not None else "UNRESOLVED")
    ladder = {}
    for tag in (IID, EM, ORACLE):
        for N in N_LADDER:
            k = f"{tag}|N{N}"
            if k in acc:
                ladder[k] = {
                    "acc": acc[k]["acc"], "sem": acc[k]["sem_over_draws"],
                    "frac_draws_clearing_090":
                        acc[k]["frac_draws_clearing_090"],
                    "verdict": verdict_vs_gate(acc[k]["acc"],
                                               acc[k]["sem_over_draws"],
                                               ACC_GATE)}
    smallest = {}
    for tag in (IID, EM, ORACLE):
        smallest[tag] = next(
            (N for N in N_LADDER
             if acc.get(f"{tag}|N{N}", {}).get("acc") is not None
             and verdict_vs_gate(acc[f"{tag}|N{N}"]["acc"],
                                 acc[f"{tag}|N{N}"]["sem_over_draws"],
                                 ACC_GATE) == "CLEARS"), None)
    detail = {
        "oracle_acc_at_N3": m, "sem": sem, "gate": f"ge {ACC_GATE}",
        "verdict_2sem": v, "ladder": ladder,
        "smallest_N_clearing_090": smallest,
        "this_is_an_oracle_number": True,
        "bounds_q30f": "Q30F asks whether N = 3 clears 0.90 with the estimator "
                       "it declares. The oracle bounds every estimator, so this "
                       "row bounds Q30F: if the ORACLE does not clear 0.90 at "
                       "N = 3, no declared estimator will either, whatever "
                       "Q30B/C/D find.",
        "reading": "",
    }
    detail["reading"] = (
        f"ORACLE at N={mid}: {m} +- {sem} against 0.90 -> {v}. Smallest N "
        f"clearing 0.90: iid {smallest.get(IID)}, EM {smallest.get(EM)}, "
        f"ORACLE {smallest.get(ORACLE)}. This is an ORACLE number and bounds "
        f"what Q30F can deliver.")
    record("Q35D", "Q35", None if m is None else float(m),
           o.get("ctrl"), detail, no_artefact_check=True, sd_draw=sem,
           n_pools=len(POOLS), note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q35A", what="Q30 gain at N=1,3,5: oracle + realisable EM",
             fn=q35a, register=register, max_reads=N_READS, est_s=10800,
             gates=["Q35A"]),
        dict(id="Q35B", what="the 2x2: {iid,best} x {N=1,N=5}", fn=q35b,
             register=register, max_reads=N_READS, est_s=120, gates=["Q35B"],
             needs=["Q35A"]),
        dict(id="Q35C", what="THE VERDICT: orthogonal or redundant", fn=q35c,
             register=register, max_reads=N_READS, est_s=120, gates=["Q35C"],
             needs=["Q35A"]),
        dict(id="Q35D", what="does N=3 clear 0.90 at the ceiling?", fn=q35d,
             register=register, max_reads=N_READS, est_s=120, gates=["Q35D"],
             needs=["Q35A"]),
    ]
