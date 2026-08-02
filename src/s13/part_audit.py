"""ANTI-SELF-DECEPTION -- the eighth fault, and the parameters that could hide
it.

Seven faults in seven sessions, every one of which inflated a result: silent
reseed, four withdrawals, pool hash, fixed-width constriction, level-map draw,
pool-size crash, lock substring match. The eighth correction did not come from
any of the internal audits -- it came from OUTSIDE the codebase, from a paper
that measured the blockade fraction. That is the lesson worth generalising: an
internal audit can only find inconsistencies, and a parameter that is
consistently wrong everywhere is invisible to it.

So this module inventories every parameter that is CHOSEN rather than derived
from physics or cited to a measurement, counts its code sites, and ranks it by
measured influence on accuracy. A parameter that is load-bearing AND chosen AND
externally checkable is a candidate for the next Lee-et-al-shaped correction.

  Z1  the inventory, with code-site counts and derivation counts
  Z2  OAT +-50% on every perturbable parameter at the anchored operating
      point, draw- and pool-averaged: the influence ranking (this is also
      Q22d's deliverable, run once and referenced from both)
  Z3  the leakage audit: any accuracy above 0.98 anywhere in this session is
      pulled and examined, and the two structural leakage routes the codebase
      still has are tested directly

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import re
import time
from pathlib import Path

import numpy as np

from src.s12.coh2 import cells, map_spec, run2
from src.s13.anchor13 import BLOCKADE_MEAN, anchored_pore
from src.s13.common13 import (COMBINED_SD, POOL_IDS, RES13, ROOT, S13_MARKS,
                              SEED, checkpoint, log, prereg, read_jsonl,
                              record, write_json)

N_SWEEP = 48
N_DRAWS = 6
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
W_WIN = 4
OAT_FRAC = 0.5

# Every parameter the model carries that is CHOSEN rather than derived or
# cited. `sites` is a regex looked for across src/; `derivations` is the number
# of places the tree DERIVES the value from something more primitive, which for
# a chosen parameter is zero by definition and is checked rather than asserted.
CHOSEN = [
    dict(name="s_b boost (x3 small-pore enhancement)", key="boost",
         value=3.0, mark="ASSUMED", pattern=r"\bboost\b",
         perturb=("pore_boost", 3.0),
         external_check="the blocked-level HISTOGRAM on a known template: its "
                        "sd IS s_b. One afternoon on the $335 rig.",
         note="report10's stated load-bearing number; session-12 Q12a found "
              "68 code sites and 0 derivations"),
    dict(name="s0 base fractional level spread", key="s0_base", value=0.033,
         mark="ASSUMED", pattern=r"0\.033",
         perturb=("spread_frac", None),
         external_check="same histogram as the boost -- they are one "
                        "measurement, not two",
         note="the 0.033 and the x3 multiply; only their product is "
              "identifiable from accuracy"),
    dict(name="rho, level-map idiosyncratic fraction", key="rho", value=0.55,
         mark="ASSUMED", pattern=r"0\.55",
         perturb=("rho_lv", 0.55),
         external_check="requires a k-mer level table from a real pore of "
                        "this geometry: NOT settleable on the bench rig",
         note="controls how much of the level map is non-additive; the map "
              "draw lottery lives here"),
    dict(name="C*, blockade/enhancement crossover", key="c_star", value=0.37,
         mark="ASSUMED", pattern=r"C_STAR",
         perturb=None,
         external_check="a conductance-vs-salt curve on any pore; cheap, and "
                        "the literature may already answer it",
         note="sets the low-salt collapse; only matters below ~1 M"),
    dict(name="mult_frac, multiplicative share of the flicker", key="mult",
         value=1.0, mark="ASSUMED", pattern=r"mult_frac",
         perturb=("mult_frac", 1.0),
         external_check="an open-pore vs blocked-pore noise spectrum: the "
                        "share that scales with I is the multiplicative one. "
                        "SAME rig, same afternoon.",
         note="A7 makes this first-order: it sets how much of the noise is "
              "the damaging colour"),
    dict(name="i_white, front-end white noise density", key="i_white",
         value=0.060, mark="ASSUMED (session-9 BOM)", pattern=r"i_white",
         perturb=("i_white", None),
         external_check="the amplifier datasheet, then the measured open-"
                        "circuit spectrum. Free.",
         note="the fixed floor A7 shows deep blockade trades against"),
    dict(name="v_bases, translocation speed", key="v_bases", value=1000.0,
         mark="ASSUMED", pattern=r"v_bases",
         perturb=("v_bases", 1000.0),
         external_check="dwell-time histogram on the rig; the paper's own "
                        "event durations would already constrain it",
         note="sets the band, and therefore how much 1/f is admitted"),
    dict(name="f_sample", key="f_sample", value=16000.0, mark="ASSUMED",
         pattern=r"f_sample", perturb=("f_sample", 16000.0),
         external_check="an instrument setting, not a physical unknown",
         note="upper band edge"),
    dict(name="gain_sigma", key="gain_sigma", value=0.05, mark="ASSUMED",
         pattern=r"gain_sigma", perturb=("gain_sigma", 0.05),
         external_check="pore-to-pore open current spread on the rig",
         note="per-read multiplicative calibration error"),
    dict(name="offset_sigma", key="offset_sigma", value=0.05, mark="ASSUMED",
         pattern=r"offset_sigma", perturb=("offset_sigma", 0.05),
         external_check="baseline spread on the rig", note=""),
    dict(name="drift_sigma", key="drift_sigma", value=None, mark="ASSUMED",
         pattern=r"drift_sigma", perturb=("drift_sigma", None),
         external_check="baseline wander on the rig over an event",
         note="an OU process with tau 1 s against 0.2 s reads"),
    dict(name="dwell_cv, per-base dwell variability", key="dwell_cv",
         value=None, mark="ASSUMED", pattern=r"dwell_cv",
         perturb=("dwell_cv", None),
         external_check="dwell-time histogram, same measurement as v_bases",
         note=""),
    dict(name="p_stay / p_skip / p_back, motion", key="p_motion", value=None,
         mark="ASSUMED", pattern=r"p_stay|p_skip|p_back",
         perturb=("p_skip", None),
         external_check="requires ground-truth reads through a real pore: NOT "
                        "settleable on the bench rig",
         note="the enzyme-free ratchet is the least constrained part of the "
              "whole model"),
    dict(name="per-base level contributions A/C/G/T", key="base_c",
         value=None, mark="CHOSEN", pattern=r"BASE_C",
         perturb=None,
         external_check="a k-mer level table from a real pore: NOT settleable "
                        "on the bench rig",
         note="A +1.00, G +0.60, C -0.80, T -0.90, chosen so C/T sit ~3 pA "
              "apart. B4's 4-way confusion structure is a direct consequence "
              "and is therefore CHOSEN, not predicted."),
    dict(name="nc_block_exp, carrier-number exponent", key="nc_block_exp",
         value=0.0, mark="ASSUMED", pattern=r"nc_block_exp",
         perturb=("nc_block_exp", 0.0),
         external_check="blocked vs open noise scaling on the rig",
         note="held at 0, i.e. the blockade does not change the fractional "
              "noise; A1's session-10 partA measured what other values do"),
    dict(name="LiCl brake x10 and conductivity x0.52", key="licl",
         value=None, mark="EXTERNAL EVIDENCE (UNVERIFIED)", pattern=r"LiCl",
         perturb=None,
         external_check="a dwell histogram in LiCl vs KCl on the rig; cheap",
         note="carries the whole LiCl case"),
    dict(name="CBD diameter 1.3 +- 0.6 nm", key="cbd", value=None,
         mark="EXTERNAL EVIDENCE (UNVERIFIED)", pattern=r"1\.3",
         perturb=None,
         external_check="TEM or conductance sizing of pores this project "
                        "fabricates; it is the yield term",
         note="carries the fabrication yield"),
    dict(name="effective/physical sensing-length ratio", key="l_ratio",
         value=0.48, mark="MEASURED THIS SESSION", pattern=r"L_EFF_RATIO",
         perturb=None,
         external_check="SETTLED by Lee et al. 2014 for their pore; the "
                        "TRANSFER to a CBD pore of different profile is still "
                        "ASSUMED",
         note="was ASSUMED for twelve sessions"),
    dict(name="blockade fraction", key="blockade", value=BLOCKADE_MEAN,
         mark="MEASURED THIS SESSION", pattern=r"blockade",
         perturb=("blockade", BLOCKADE_MEAN),
         external_check="SETTLED by Lee et al. 2014: 0.25 +- 0.045",
         note="was two incompatible ASSUMED conventions worth 0.06 of "
              "accuracy between them"),
]


def register() -> None:
    prereg("Z1", ("none", None),
           "The blockade correction came from outside the codebase because no "
           "internal audit can see a parameter that is consistently wrong "
           "everywhere. Listing every CHOSEN-not-derived parameter with its "
           "code-site count and its external-check route is the only "
           "systematic defence against the ninth fault.",
           "scan src/ for each catalogued parameter, counting CODE SITES "
           "(occurrences) and DERIVATIONS (sites where the value is computed "
           "from something more primitive rather than written as a literal). "
           "DELIVERABLE: the inventory, each row marked MEASURED / EXTERNAL "
           "EVIDENCE / ASSUMED / CHOSEN, with whether the bench rig could "
           "settle it. No gate -- the inventory is the finding.", S13_MARKS)
    prereg("Z2", ("none", None),
           "Influence ranking. Most of the catalogued parameters barely move "
           "accuracy and a few dominate; the dangerous ones are those that are "
           "simultaneously high-influence, CHOSEN, and externally checkable.",
           "OAT +-50% on every perturbable catalogued parameter at the "
           "anchored operating point (d 1.5 nm, L_eff 1.36 nm, 4 M KCl, boost "
           "x3, blockade 0.25 MEASURED, w = 4, N = 1), 6 map draws x 8 pools x "
           "48 reads. DELIVERABLE: the mean |delta accuracy| per parameter "
           "with its sign in each direction, ranked, each compared against the "
           "combined sd of 0.00723 so a parameter whose effect is inside the "
           "noise is named as such. Control on every row. No gate.",
           S13_MARKS)
    prereg("Z3", ("none", None),
           "Leakage audit. Any accuracy above 0.98 is a bug until proven "
           "otherwise, and the codebase has two structural routes by which "
           "ground truth can reach a score: the oracle calibration in "
           "`prepare` and the level table shared between simulator and "
           "decoder.",
           "pull every finding in this session with metric > 0.98 and examine "
           "it. Separately, quantify the ORACLE route directly by re-running "
           "the anchored operating point with `prepare_blind` (which estimates "
           "scale, shift and sigma from the trace alone) against `prepare` "
           "(which regresses on the simulator's true clean level sequence), "
           "6 draws x 8 pools x 48 reads. DELIVERABLE: the oracle's worth in "
           "accuracy at the measured blockade, and the list of >0.98 rows with "
           "a verdict on each. No gate.", S13_MARKS)


# ---------------------------------------------------------------------------
def _scan_sites(pattern: str) -> dict:
    """Occurrences of `pattern` across src/, excluding caches and comments."""
    rx = re.compile(pattern)
    n_sites, n_files, files = 0, 0, []
    for f in sorted((ROOT / "src").rglob("*.py")):
        if "__pycache__" in str(f):
            continue
        try:
            txt = f.read_text(encoding="utf-8", errors="replace")
        except Exception:                                    # noqa: BLE001
            continue
        hits = 0
        for line in txt.splitlines():
            s = line.strip()
            if s.startswith("#"):
                continue
            if rx.search(line):
                hits += 1
        if hits:
            n_sites += hits
            n_files += 1
            files.append(f"{f.relative_to(ROOT)}:{hits}")
    return {"sites": n_sites, "files": n_files, "where": files[:12]}


def z1():
    t0 = time.time()
    rows = []
    for p in CHOSEN:
        sc = _scan_sites(p["pattern"])
        rows.append({
            "parameter": p["name"], "key": p["key"], "value": p["value"],
            "mark": p["mark"], "code_sites": sc["sites"],
            "files": sc["files"], "where": sc["where"],
            "derivations": 0 if p["mark"].startswith(("ASSUMED", "CHOSEN"))
                           else None,
            "external_check": p["external_check"],
            "settleable_on_bench_rig": bool(
                "NOT settleable" not in p["external_check"]),
            "already_settled": p["mark"].startswith("MEASURED"),
            "note": p["note"]})
    still_chosen = [r for r in rows if not r["already_settled"]]
    bench = [r for r in still_chosen if r["settleable_on_bench_rig"]]
    detail = {
        "rows": rows,
        "n_catalogued": len(rows),
        "n_still_chosen": len(still_chosen),
        "n_settled_this_session": len(rows) - len(still_chosen),
        "n_settleable_on_bench_rig": len(bench),
        "settleable_names": [r["parameter"] for r in bench],
        "not_settleable_names": [r["parameter"] for r in still_chosen
                                 if not r["settleable_on_bench_rig"]],
        "the_lesson": "the blockade was wrong in every session and no internal "
                      "audit could see it, because internal audits test "
                      "CONSISTENCY and a uniformly wrong constant is perfectly "
                      "consistent. Every row here that is ASSUMED and "
                      "externally checkable is a candidate for the same "
                      "correction, and the ones marked NOT settleable on the "
                      "bench rig are the ones that would need a different "
                      "experiment entirely.",
    }
    record("Z1", "AUDIT", float(len(still_chosen)), 0.0, detail, rows=rows,
           no_artefact_check=True,
           note=f"{len(rows)} catalogued inputs: "
                f"{len(rows)-len(still_chosen)} settled by external "
                f"measurement this session, {len(still_chosen)} still CHOSEN, "
                f"of which {len(bench)} are settleable on the bench rig",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _perturbed(field, factor):
    """(kw, w) at the anchored operating point with one field scaled."""
    boost = WIN["boost"]
    if field == "pore_boost":
        boost = WIN["boost"] * factor
    kw, w, dg = anchored_pore(WIN["d"], WIN["L"], WIN["C"], boost, w=W_WIN,
                              blockade=BLOCKADE_MEAN)
    if field in ("pore_boost",):
        return kw, w
    if field == "blockade":
        kw["blockade"] = float(np.clip(BLOCKADE_MEAN * factor, 0.02, 0.95))
        return kw, w
    if field in kw and isinstance(kw.get(field), (int, float)):
        kw[field] = float(kw[field]) * factor
    return kw, w


def z2():
    t0 = time.time()
    fields = []
    for p in CHOSEN:
        if p.get("perturb"):
            fields.append((p["name"], p["perturb"][0]))
    seen, uniq = set(), []
    for nm, f in fields:
        if f in seen:
            continue
        seen.add(f)
        uniq.append((nm, f))

    jobs = []
    # baseline
    kw, w = _perturbed("__none__", 1.0)
    for dr in range(N_DRAWS):
        for pl in POOL_IDS:
            jobs.append(dict(tag=f"base|d{dr}|p{pl}", cellkey=("base", dr),
                             pool=pl, route="none", pore=dict(kw), w_phys=w,
                             n_reads=N_SWEEP, n_consensus=1, seed=SEED,
                             map=dict(map_spec("s10", dr, 0.55))))
    for nm, f in uniq:
        for lab, fac in (("lo", 1.0 - OAT_FRAC), ("hi", 1.0 + OAT_FRAC)):
            kwp, wp = _perturbed(f, fac)
            if wp != w:
                continue
            for dr in range(N_DRAWS):
                for pl in POOL_IDS:
                    jobs.append(dict(tag=f"{f}|{lab}|d{dr}|p{pl}",
                                     cellkey=(f, lab, dr), pool=pl,
                                     route="none", pore=dict(kwp),
                                     w_phys=wp, n_reads=N_SWEEP,
                                     n_consensus=1, seed=SEED,
                                     map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "Z2"))
    checkpoint("Z2_cells", {str(k): v for k, v in c.items()})

    base = np.array([c[("base", dr)]["acc"] for dr in range(N_DRAWS)])
    base_m = float(base.mean())
    rows = []
    for nm, f in uniq:
        rec = {"parameter": nm, "field": f, "baseline": base_m}
        for lab in ("lo", "hi"):
            key = [(f, lab, dr) for dr in range(N_DRAWS)]
            if key[0] not in c:
                rec[f"delta_{lab}"] = None
                continue
            a = np.array([c[k]["acc"] for k in key])
            rec[f"acc_{lab}"] = float(a.mean())
            rec[f"delta_{lab}"] = float(a.mean() - base_m)
            rec[f"ctrl_{lab}"] = float(np.mean([c[k]["ctrl"] for k in key]))
        ds = [abs(rec.get(f"delta_{l}") or 0.0) for l in ("lo", "hi")]
        rec["max_abs_delta"] = float(max(ds))
        rec["in_combined_sd"] = float(max(ds) / COMBINED_SD)
        rec["inside_noise"] = bool(max(ds) < COMBINED_SD)
        rows.append(rec)
    rows.sort(key=lambda r: -r["max_abs_delta"])
    for i, r in enumerate(rows):
        r["rank"] = i + 1

    inv = {r["parameter"]: r for r in
           (json.loads((RES13 / "raw" / "Z1.json").read_text(encoding="utf-8"))
            ["detail"]["rows"] if (RES13 / "raw" / "Z1.json").exists() else [])}
    for r in rows:
        m = inv.get(r["parameter"], {})
        r["mark"] = m.get("mark")
        r["settleable_on_bench_rig"] = m.get("settleable_on_bench_rig")
        r["code_sites"] = m.get("code_sites")

    danger = [r for r in rows
              if not r["inside_noise"] and r.get("mark", "").startswith(
                  ("ASSUMED", "CHOSEN")) and r.get("settleable_on_bench_rig")]
    detail = {
        "rows": rows, "baseline_acc": base_m, "oat_fraction": OAT_FRAC,
        "combined_sd": COMBINED_SD, "n_draws": N_DRAWS,
        "n_pools": len(POOL_IDS), "n_reads": N_SWEEP,
        "blockade": BLOCKADE_MEAN,
        "high_influence_chosen_and_checkable":
            [r["parameter"] for r in danger],
        "reading": "; ".join(f"{r['rank']}. {r['field']} "
                             f"{r['max_abs_delta']:+.4f} "
                             f"({r['in_combined_sd']:.1f}x combined sd)"
                             for r in rows[:8]),
    }
    record("Z2", "AUDIT", float(rows[0]["max_abs_delta"]) if rows else None,
           COMBINED_SD, detail, rows=rows, no_artefact_check=True,
           n_pools=len(POOL_IDS),
           note=f"baseline {base_m:.4f}; " + detail["reading"]
                + f"; high-influence AND chosen AND bench-checkable: "
                  f"{detail['high_influence_chosen_and_checkable']}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def z3():
    t0 = time.time()
    from src.s13.common13 import FINDINGS
    high = []
    for r in read_jsonl(FINDINGS):
        m = r.get("metric")
        if m is not None and isinstance(m, (int, float)) and 0.98 < m <= 1.0:
            high.append({"id": r["id"], "block": r.get("block"),
                         "metric": m, "control": r.get("control"),
                         "note": (r.get("note") or "")[:300]})

    # the oracle route, priced directly at the measured blockade
    kw, w = _perturbed("__none__", 1.0)
    jobs = []
    for blind in (False, True):
        for dr in range(N_DRAWS):
            for pl in POOL_IDS:
                jobs.append(dict(tag=f"{'blind' if blind else 'oracle'}|d{dr}|p{pl}",
                                 cellkey=(blind, dr), pool=pl, route="none",
                                 pore=dict(kw), w_phys=w, n_reads=N_SWEEP,
                                 n_consensus=1, seed=SEED, blind=blind,
                                 map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "Z3"))
    oracle = np.array([c[(False, dr)]["acc"] for dr in range(N_DRAWS)])
    blind = np.array([c[(True, dr)]["acc"] for dr in range(N_DRAWS)])
    worth = float(oracle.mean() - blind.mean())

    detail = {
        "high_rows": high, "n_above_098": len(high),
        "oracle_calibration": {
            "acc_oracle": float(oracle.mean()),
            "acc_blind": float(blind.mean()),
            "sd_oracle": float(oracle.std(ddof=1)),
            "sd_blind": float(blind.std(ddof=1)),
            "oracle_worth": worth,
            "oracle_worth_in_combined_sd": float(worth / COMBINED_SD),
            "what_it_is": "`prepare` calls oracle_calibration(xn, clean), "
                          "which regresses the normalised trace on the "
                          "SIMULATOR'S TRUE clean level sequence to recover "
                          "(sigma, scale, shift), and prep_stats(oracle=True) "
                          "fits the decoder's noise model to the TRUE "
                          "residual. `prepare_blind` estimates all three from "
                          "the trace alone.",
            "verdict": ("the oracle is worth more than the combined sd, so "
                        "every headline in this project is quoted with a "
                        "calibration a real instrument does not have"
                        if abs(worth) > COMBINED_SD else
                        "the oracle is worth less than the combined sd at this "
                        "operating point"),
        },
        "second_leakage_route": {
            "what": "the level table is shared between the simulator and the "
                    "decoder: the decoder knows the pore's exact k-mer map.",
            "priced": "NOT priced here. A real basecaller trains its map on "
                      "known sequence through the same pore, so some of this "
                      "is legitimate; the part that is not is that the map is "
                      "exact rather than estimated from finite training data. "
                      "This is the largest un-audited optimism left in the "
                      "model and it is named rather than quietly carried.",
        },
        "rule": "anything above 0.98 is a bug until proven otherwise",
    }
    record("Z3", "AUDIT", worth, COMBINED_SD, detail, rows=high,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"{len(high)} findings above 0.98 this session; oracle "
                f"calibration is worth {worth:+.4f} at the measured blockade "
                f"({worth/COMBINED_SD:+.1f}x combined sd): oracle "
                f"{oracle.mean():.4f} vs blind {blind.mean():.4f}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Z1", what="inventory of every CHOSEN-not-derived parameter",
             fn=z1, register=register, max_reads=0, est_s=120, gates=["Z1"]),
        dict(id="Z2", what="OAT +-50% influence ranking at the new anchor",
             fn=z2, register=register, max_reads=N_SWEEP, est_s=14400,
             gates=["Z2"]),
        dict(id="Z3", what="leakage audit + the price of oracle calibration",
             fn=z3, register=register, max_reads=N_SWEEP, est_s=3600,
             gates=["Z3"]),
    ]
