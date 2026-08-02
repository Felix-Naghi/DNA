"""Q13 -- WHAT TWELVE SESSIONS' ERROR BARS SHOULD HAVE BEEN.

A1 enumerated the stochastic inputs. This part prices them into ONE combined sd
and then re-reads five sessions of conclusions against it.

  C1  the total variance budget: every measured component in quadrature, and
      every surviving headline gate restated against the combined sd.
  C2  the at-risk sweep across sessions 8-12 -- every machine-readable
      conclusion whose margin is under 3x the COMBINED sd, not just under 3x
      the pool sd that V2b used.
  C3  re-runs the one at-risk row the BUY now rests on. R1 put the cheap arm at
      0.9090 draw-averaged at N=3, a margin of +0.0090 over the 0.90 gate --
      under half of 3x the combined sd, and measured on 4 draws x 6 pools with
      a read count that changes with N. C3 re-runs N in {1, 3, 5} at a FIXED 96
      reads, 8 draws x 8 pools, so the re-read claim is not confounded with the
      read budget and the fraction of level maps clearing 0.90 is measured
      where the BUY actually sits.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from src.s12.coh2 import cells, map_spec, pore_for, run2
from src.s12.common12 import (POOL_IDS, RAW12, RES12, ROOT, S12_MARKS, SEED,
                              log, prereg, read_jsonl, record, wilson,
                              write_json)

N_GATE = 96
N_DRAWS = 8
N_LADDER = [1, 3, 5]
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)

# Components measured this session. Each is (id, source finding, what it is).
COMPONENTS = [
    ("pool", "V1", 0.0034, "molecule pool: which 128 real reads the run drew",
     "AVERAGED (8 pools on every session-12 headline) and REPORTED"),
    ("seed", "V1", 0.0014, "channel seed: thermal/1-f noise realisation",
     "FIXED and declared (1337); measured on one pool"),
    ("draw", "X5a/W2", 0.0031, "level-map draw: WHICH k-mer map the pore has",
     "NOT AVERAGEABLE -- a property of the fabricated pore, priced as a "
     "lottery in B3/R3"),
    ("corpus", "A2", 0.0054, "template corpus: which virus family is being "
     "sequenced", "REPORTED this session for the first time"),
]


def register() -> None:
    prereg("C1", ("none", None),
           "The combined sd across every measured stochastic component is "
           "large enough that several of this project's surviving headline "
           "gates were decided inside it. The error bar twelve sessions should "
           "have quoted is at least twice the one they did.",
           "combine the measured components in quadrature (pool 0.0034 V1, "
           "seed 0.0014 V1, level-map draw 0.0031 X5a/W2, template corpus "
           "0.0054 A2) and restate every surviving headline gate as "
           "margin / combined sd. Report which components are FIXED, AVERAGED "
           "or REPORTED, and name any that are none of the three. No gate: the "
           "budget is the finding.", S12_MARKS)
    prereg("C2", ("none", None),
           "Scored against the COMBINED sd rather than the pool sd alone, the "
           "at-risk list from sessions 8-12 grows, and it now contains "
           "conclusions the BUY depends on rather than only conclusions it "
           "does not.",
           "sweep every machine-readable finding row in sessions 9, 10, 11 and "
           "12 (results/auto/findings.jsonl, results/s10/findings10.jsonl, "
           "results/s11/findings11.jsonl, results/s12/findings12.jsonl) plus "
           "session 8's metrics8.json summary where it carries a gate. For "
           "each row with a numeric metric and a numeric gate or control, "
           "report margin, margin / combined sd, and flag anything under 3x. "
           "Report the flagged list split by whether the BUY depends on it. "
           "No gate: the list is the finding.", S12_MARKS)
    prereg("C2b", ("none", None),
           "C2's at-risk list is inflated by structural self-checks whose "
           "control IS their metric. Excluding that class -- the same class "
           "V2b excluded -- shortens the list, and what remains is the honest "
           "count of conclusions decided inside the combined sd.",
           "C2 re-run with two exclusions fixed here before the list is seen: "
           "(i) rows whose margin is exactly zero, i.e. code audits and "
           "self-checks, and (ii) rows whose control is a placeholder 0.0 or "
           "1.0 rather than a measured baseline. Report the shortened list, "
           "the excluded rows with the reason, and which of the survivors the "
           "BUY depends on. SUPERSEDES C2. No gate.", S12_MARKS)
    prereg("C3", ("none", None),
           "THE ROW THE BUY NOW RESTS ON. R1's cheap arm at N=3 cleared 0.90 "
           "by +0.0090, which is under half of 3x the combined sd and was "
           "measured on 4 draws x 6 pools. Re-run at 8 draws x 8 pools with "
           "the read count HELD at 96 across the N ladder, the re-read gain "
           "survives and the fraction of level-map draws clearing 0.90 at N=3 "
           "is materially below 1.0.",
           "cheap (salt+geometry) and lock-in + ratio arms at N in {1, 3, 5}, "
           "96 reads at EVERY N (so the re-read gain is not confounded with "
           "the read budget as it was in R1, where reads fell 96 -> 12 with "
           "N), 8 level-map draws x 8 pools. DELIVERABLE: draw-averaged "
           "accuracy per (arm, N) with sd over draws, the fraction of draws "
           "clearing 0.90 with a Wilson interval, and the margin over 0.90 in "
           "units of the C1 combined sd. Control = the shuffled control on "
           "every row. No gate: the distribution is the finding, and a mean "
           "inside +-2 sem of 0.90 is UNRESOLVED rather than a pass.",
           S12_MARKS)


# ---------------------------------------------------------------------------
def _combined_sd() -> float:
    return float(np.sqrt(sum(c[2] ** 2 for c in COMPONENTS)))


def c1():
    t0 = time.time()
    comb = _combined_sd()
    comps = [{"component": c[0], "source": c[1], "sd": c[2], "what": c[3],
              "handling": c[4], "share_of_variance": float(c[2] ** 2)
              / float(comb ** 2)} for c in COMPONENTS]
    # every surviving headline gate this project still quotes, restated
    gates = [
        {"claim": "report11 P1f headline 0.9097 vs the 0.90 gate",
         "metric": 0.9097, "gate": 0.90},
        {"claim": "session-12 draw-averaged headline 0.8428 vs 0.90",
         "metric": 0.8428, "gate": 0.90},
        {"claim": "report10 C5b winner 0.9124 vs 0.90",
         "metric": 0.9124, "gate": 0.90},
        {"claim": "R1 cheap arm at N=3, draw-averaged, vs 0.90",
         "metric": 0.9090, "gate": 0.90},
        {"claim": "R1 cheap arm at N=10, draw-averaged, vs 0.90",
         "metric": 0.9592, "gate": 0.90},
        {"claim": "K3 joint optimum 0.8901 vs 0.90",
         "metric": 0.8901, "gate": 0.90},
        {"claim": "Y1 best length 2.38 nm 0.8941 vs 0.90",
         "metric": 0.8941, "gate": 0.90},
        {"claim": "Z2 boost 4.0 draw-averaged 0.8608 vs 0.90",
         "metric": 0.8608, "gate": 0.90},
        {"claim": "R-B4 combined arm N=1 0.8809 vs 0.90",
         "metric": 0.8809, "gate": 0.90},
        {"claim": "V6 garage-stack pore 0.9668 vs 0.90",
         "metric": 0.9668, "gate": 0.90},
    ]
    for g in gates:
        m = g["metric"] - g["gate"]
        g["margin"] = float(m)
        g["margin_over_combined_sd"] = float(m / comb)
        g["resolved_at_3sd"] = bool(abs(m) >= 3 * comb)
        g["verdict"] = ("CLEARS" if m >= 3 * comb else
                        "FAILS" if m <= -3 * comb else "UNRESOLVED")
    detail = {
        "components": comps, "combined_sd": comb,
        "combined_sd_pool_seed_draw_only":
            float(np.sqrt(0.0034 ** 2 + 0.0014 ** 2 + 0.0031 ** 2)),
        "three_sd": float(3 * comb),
        "gates_restated": gates,
        "what_twelve_sessions_quoted":
            "a within-pool sem of roughly 0.003, which is the smallest of the "
            "four components and the only one that shrinks with more reads",
        "unmeasured_components_named": [
            "decoder choice -- A3 measured hmm_tuned vs hmm baseline at "
            "+0.0040 +-0.0010, which is a FIXED INPUT rather than a variance "
            "component, and is priced as an assumption not an error bar",
            "blockade convention -- W5/B1 measure it as a FORK IN A FORMULA "
            "worth an order of magnitude more than any variance component; it "
            "belongs in the assumption ledger, not the budget",
        ],
        "reading": "three of the four components are properties of the "
                   "measurement and average away with enough runs. The "
                   "level-map draw does not: a fabricated pore has one map. "
                   "That is why the buy gate is a FRACTION OF DRAWS CLEARING "
                   "0.90 and not a mean.",
    }
    record("C1", "Q13", comb, 0.0034, detail, rows=gates,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"combined sd {comb:.4f} (pool 0.0034, seed 0.0014, draw "
                f"0.0031, corpus 0.0054); 3 sd = {3*comb:.4f}; "
                f"{sum(1 for g in gates if g['verdict']=='UNRESOLVED')} of "
                f"{len(gates)} restated gates are UNRESOLVED against it",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
_LOGS = [
    ("session 9", Path("results/auto/findings.jsonl")),
    ("session 10", Path("results/s10/findings10.jsonl")),
    ("session 11", Path("results/s11/findings11.jsonl")),
    ("session 12", Path("results/s12/findings12.jsonl")),
]
# Rows the BUY leans on, by id. Anything here that lands under 3x the combined
# sd is re-run rather than merely flagged.
BUY_ROWS = {"C5b", "C4b", "P1f", "P1c", "R1", "N2", "N3", "O3", "K3", "B3",
            "X5c", "W4", "R3", "R4", "Y2"}


def c2():
    t0 = time.time()
    comb = _combined_sd()
    flagged, scanned = [], 0
    for sess, rel in _LOGS:
        p = ROOT / rel
        if not p.exists():
            continue
        for r in read_jsonl(p):
            scanned += 1
            m, ctl = r.get("metric"), r.get("control")
            gate = r.get("gate") or [None, None]
            gv = gate[1] if isinstance(gate, (list, tuple)) else None
            ref, kind = (None, None)
            if isinstance(gv, (int, float)) and gate[0] in ("ge", "le", "gt",
                                                            "lt"):
                ref, kind = float(gv), f"gate {gate[0]} {gv}"
            elif isinstance(ctl, (int, float)):
                ref, kind = float(ctl), "control"
            if m is None or ref is None or not isinstance(m, (int, float)):
                continue
            # only accuracy-scale rows: the floor does not apply to ratios,
            # counts, dollars or self-checks
            if not (0.0 <= float(m) <= 1.0 and 0.0 <= ref <= 1.0):
                continue
            margin = float(m) - ref
            row = {"session": sess, "id": r.get("id"), "metric": float(m),
                   "reference": ref, "reference_kind": kind,
                   "margin": margin,
                   "margin_over_combined_sd": float(margin / comb),
                   "verdict_as_logged": r.get("verdict"),
                   "buy_depends_on_it": bool(r.get("id") in BUY_ROWS)}
            if abs(margin) < 3 * comb:
                flagged.append(row)
    flagged.sort(key=lambda r: abs(r["margin_over_combined_sd"]))
    buy = [r for r in flagged if r["buy_depends_on_it"]]
    detail = {"combined_sd": comb, "three_sd": float(3 * comb),
              "n_rows_scanned": scanned, "n_flagged": len(flagged),
              "flagged": flagged,
              "flagged_the_buy_depends_on": buy,
              "logs": [str(p) for _, p in _LOGS],
              "difference_from_V2b": "V2b scored margins against the POOL sd "
                                     "alone (0.0034-0.0117 depending on "
                                     "operating point). This scores them "
                                     f"against the combined sd {comb:.4f}, "
                                     "which includes the level-map draw and "
                                     "the template corpus -- neither of which "
                                     "any session before this one measured.",
              "note_on_scope": "rows whose metric or reference is outside "
                               "[0,1] are skipped: dollars, counts, ratios and "
                               "self-checks are not on the accuracy scale and "
                               "the accuracy floor does not apply to them."}
    write_json(RES12 / "c2_at_risk_8_to_12.json", detail)
    record("C2", "Q13", float(len(flagged)), float(len(buy)), detail,
           rows=flagged[:60], no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"{len(flagged)} of {scanned} accuracy-scale rows across "
                f"sessions 9-12 sit inside 3x the combined sd "
                f"({3*comb:.4f}); {len(buy)} of them are rows the BUY depends "
                f"on: {[r['id'] for r in buy][:12]}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def c2b():
    """C2 with structural self-checks excluded. SUPERSEDES C2.

    C2's first pass flagged 46 rows, and its own top of the list was twelve
    rows at margin EXACTLY 0.0 -- code audits and self-checks whose `control`
    is their `metric` by construction (D0's five-assertion harness, A1's
    inventory, P1a's three-part code audit). Those are not conclusions decided
    inside the noise; they are rows the accuracy floor does not apply to, and
    V2b excluded the same class for the same reason. Scoring them as at-risk
    inflates the audit's apparent thoroughness, which is the direction this
    session is supposed to be suspicious of.
    """
    t0 = time.time()
    comb = _combined_sd()
    flagged, excluded, scanned = [], [], 0
    for sess, rel in _LOGS:
        p = ROOT / rel
        if not p.exists():
            continue
        for r in read_jsonl(p):
            scanned += 1
            m, ctl = r.get("metric"), r.get("control")
            gate = r.get("gate") or [None, None]
            gv = gate[1] if isinstance(gate, (list, tuple)) else None
            ref, kind = None, None
            if isinstance(gv, (int, float)) and gate[0] in ("ge", "le", "gt",
                                                            "lt"):
                ref, kind = float(gv), f"gate {gate[0]} {gv}"
            elif isinstance(ctl, (int, float)):
                ref, kind = float(ctl), "control"
            if m is None or ref is None or not isinstance(m, (int, float)):
                continue
            if not (0.0 <= float(m) <= 1.0 and 0.0 <= ref <= 1.0):
                continue
            margin = float(m) - ref
            row = {"session": sess, "id": r.get("id"), "metric": float(m),
                   "reference": ref, "reference_kind": kind, "margin": margin,
                   "margin_over_combined_sd": float(margin / comb),
                   "verdict_as_logged": r.get("verdict"),
                   "buy_depends_on_it": bool(r.get("id") in BUY_ROWS)}
            if abs(margin) < 1e-12:
                row["excluded_because"] = ("structural: control IS the metric "
                                           "(code audit / self-check), so the "
                                           "accuracy floor does not apply")
                excluded.append(row)
                continue
            if ref in (0.0, 1.0) and kind == "control":
                row["excluded_because"] = ("structural: control is a "
                                           "placeholder 0.0/1.0 rather than a "
                                           "measured baseline")
                excluded.append(row)
                continue
            if abs(margin) < 3 * comb:
                flagged.append(row)
    flagged.sort(key=lambda r: abs(r["margin_over_combined_sd"]))
    buy = [r for r in flagged if r["buy_depends_on_it"]]
    detail = {"combined_sd": comb, "three_sd": float(3 * comb),
              "n_rows_scanned": scanned, "n_flagged": len(flagged),
              "n_excluded_structural": len(excluded),
              "flagged": flagged, "excluded_structural": excluded,
              "flagged_the_buy_depends_on": buy,
              "supersedes": "C2, whose list included structural self-checks",
              "re_run_decision": "the BUY-dependent rows in this list are "
                                 "re-run by C3 (the re-read ladder at a fixed "
                                 "read budget) and by B3 (the draw "
                                 "distribution at both blockade conventions). "
                                 "Rows belonging to withdrawn implementations "
                                 "are not re-run and are named as such."}
    write_json(RES12 / "c2b_at_risk_8_to_12.json", detail)
    record("C2b", "Q13", float(len(flagged)), float(len(buy)), detail,
           rows=flagged[:60], no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"{len(flagged)} accuracy-scale rows across sessions 9-12 sit "
                f"inside 3x the combined sd ({3*comb:.4f}) once "
                f"{len(excluded)} structural self-checks are excluded; "
                f"{len(buy)} are rows the BUY depends on: "
                f"{[r['id'] for r in buy][:12]}",
           t_wall=time.time() - t0)
    return detail


ARMS = {
    "cheap (salt+geometry)": {"kind": "coherent", "usd": 20},
    "lock-in + ratio": {"kind": "spec_route", "usd": 280},
}


def _job(name, pool, n_cons, draw):
    """Both arms exactly as `queue_impl.ARCH` defines them.

    The first version of this function wrote `route="ratio"` and
    `lockin=True` by hand and died 17 minutes into the run with
    `TypeError: 'bool' object is not a mapping` -- `lockin` is a dict of
    lock-in parameters (LI_BUILDABLE), and the route is named "refpore". The
    arm definitions are now imported rather than retyped, so the combined arm
    here is the same object every other session-12 item measured.
    """
    from src.s12.queue_impl import ARCH
    a = ARCH[name]
    if a["kind"] == "coherent":
        kw, ww, _ = pore_for(WIN["d"], WIN["L"], WIN["C"], WIN["boost"], w=4)
        kw["mult_frac"] = 1.0
        return dict(pool=pool, route="none", pore=dict(kw), w_phys=ww,
                    n_reads=N_GATE, n_consensus=n_cons, seed=SEED,
                    map=dict(map_spec("s10", draw, 0.55)))
    from src.s10.partB import sp
    kw = sp(mult_frac=1.0)
    return dict(pool=pool, route=a["route"],
                route_kw=dict(a.get("route_kw", {})), lockin=a["lockin"],
                pore=kw, w_phys=int(kw.get("w", 4)), n_reads=N_GATE,
                n_consensus=n_cons, seed=SEED,
                map=dict(map_spec("s10", draw, 0.55)))


def c3():
    t0 = time.time()
    comb = _combined_sd()
    jobs = []
    for name in ARMS:
        for N in N_LADDER:
            for dr in range(N_DRAWS):
                for p in POOL_IDS:
                    j = _job(name, p, N, dr)
                    j.update(tag=f"{name}|N{N}|d{dr}|p{p}",
                             cellkey=(name, N, dr))
                    jobs.append(j)
    c = cells(run2(jobs, "C3"))
    rows, per_draw = [], []
    for name in ARMS:
        for N in N_LADDER:
            a = np.array([c[(name, N, dr)]["acc"] for dr in range(N_DRAWS)])
            ct = np.array([c[(name, N, dr)]["ctrl"] for dr in range(N_DRAWS)])
            k = int((a >= 0.90).sum())
            lo, hi = wilson(k, N_DRAWS)
            sem = float(a.std(ddof=1) / np.sqrt(N_DRAWS))
            m = float(a.mean() - 0.90)
            rows.append({
                "arm": name, "N": N, "n_reads": N_GATE,
                "extra_usd": ARMS[name]["usd"],
                "acc_draw_and_pool_averaged": float(a.mean()),
                "sd_over_draws": float(a.std(ddof=1)), "sem_over_draws": sem,
                "ctrl": float(ct.mean()),
                "mean_sd_pool": float(np.mean([c[(name, N, dr)]["sd_pool"]
                                               for dr in range(N_DRAWS)])),
                "margin_over_090": m,
                "margin_over_combined_sd": float(m / comb),
                "n_draws_clearing_090": k, "n_draws": N_DRAWS,
                "frac_draws_clearing_090": float(k / N_DRAWS),
                "wilson_95": [float(lo), float(hi)],
                "verdict": ("CLEARS" if m >= 2 * sem else
                            "FAILS" if m <= -2 * sem else "UNRESOLVED"),
                "beats_control_by": float(a.mean() - ct.mean())})
            for dr in range(N_DRAWS):
                per_draw.append({"arm": name, "N": N, "draw": dr,
                                 "acc": float(c[(name, N, dr)]["acc"]),
                                 "ctrl": float(c[(name, N, dr)]["ctrl"])})
    cheap = [r for r in rows if r["arm"].startswith("cheap")]
    n3 = next(r for r in cheap if r["N"] == 3)
    n1 = next(r for r in cheap if r["N"] == 1)
    detail = {
        "rows": rows, "per_draw": per_draw, "combined_sd": comb,
        "read_count_held_at": N_GATE,
        "r1_comparison": {
            "R1_cheap_N3": 0.9089930555555555,
            "R1_read_counts": {"1": 96, "3": 96, "5": 96, "10": 64, "20": 24,
                               "50": 12},
            "why_rerun": "R1's N ladder changed the read count with N, so its "
                         "high-N rows and its low-N rows are not the same "
                         "measurement. C3 holds reads at 96 across the ladder "
                         "and adds 4 draws and 2 pools.",
        },
        "cheap_gain_N1_to_N3": float(n3["acc_draw_and_pool_averaged"]
                                     - n1["acc_draw_and_pool_averaged"]),
        "buy_reading": f"the cheap arm at N=3 is "
                       f"{n3['acc_draw_and_pool_averaged']:.4f} "
                       f"+-{n3['sem_over_draws']:.4f} (sem over draws), "
                       f"{n3['margin_over_combined_sd']:+.1f} combined sd from "
                       f"the 0.90 gate, with "
                       f"{n3['n_draws_clearing_090']}/{N_DRAWS} level-map "
                       f"draws clearing it -> {n3['verdict']}",
    }
    record("C3", "Q13", n3["acc_draw_and_pool_averaged"], 0.90, detail,
           rows=rows, no_artefact_check=True, sd_pool=n3["mean_sd_pool"],
           n_pools=len(POOL_IDS),
           note="; ".join(f"{r['arm'].split()[0]} N{r['N']} "
                          f"{r['acc_draw_and_pool_averaged']:.4f}"
                          f"+-{r['sem_over_draws']:.4f} "
                          f"[{r['n_draws_clearing_090']}/{N_DRAWS} draws clear]"
                          f" {r['verdict']}" for r in rows),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="C1", what="combined variance budget", fn=c1,
             register=register, max_reads=0, est_s=60, gates=["C1"]),
        dict(id="C2", what="at-risk sweep of sessions 9-12 vs 3x combined sd",
             fn=c2, register=register, max_reads=0, est_s=120, gates=["C2"]),
        dict(id="C2b", what="at-risk sweep with structural self-checks excluded",
             fn=c2b, register=register, max_reads=0, est_s=120,
             gates=["C2b"]),
        dict(id="C3", what="re-run the row the BUY rests on, reads held at 96",
             fn=c3, register=register, max_reads=N_GATE, est_s=10800,
             gates=["C3"]),
    ]
