"""Q25 -- THE SNR-ORDERING VOID AUDIT.

`MPore.snr()` adds the white and the pink noise variances in quadrature and
divides the level spread by the root. A7 measured that this does not order
accuracy: two configurations with the same snr() differ in accuracy by more
than the whole spread of the sweep, because 1/f noise costs far more accuracy
per unit rms than the white floor does.

Every ranking, gate, price gradient and contour that was computed on or ordered
by snr() is therefore VOID -- not wrong in magnitude, but undefined as an
ordering. This part finds them all and re-derives the load-bearing ones.

  Q25A  the void list: every conclusion in sessions 6-13 computed on or
        ordered by snr(), found by scanning the source tree and the reports
  Q25B  RO10's price gradients re-derived in ACCURACY terms at the measured
        blockade, with noise colour as an explicit axis. These set the BOM and
        the "SNR is the only thing worth buying" conclusion.
  Q25C  session 8's SNR-requirement contours (14 -> 9.9 -> 3.4) restated. An
        "SNR requirement" is not well defined if SNR does not order accuracy.
  Q25D  a replacement scalar that DOES order accuracy, validated OUT OF
        SAMPLE. If none exists, every ranking must be done by direct
        measurement and every prior shortcut is unusable.
  Q25E  every BUY-dependent ranking re-run with the replacement scalar or by
        direct measurement.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import re
import time
from pathlib import Path

import numpy as np

from src.s12.coh2 import cells, map_spec
from src.s13.anchor13 import BLOCKADE_MEAN, anchored_pore
from src.s13.common13 import (COMBINED_SD, POOL_IDS, RAW13, ROOT, S13_MARKS,
                              SEED, checkpoint, log, prereg, read_jsonl,
                              record)
from src.s13.corr13 import run3

WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
W_WIN = 4
N_DRAWS = 6
N_READS = 24

# RO10's four purchases, re-expressed as multipliers on the session-13 pore.
# Each is what the money actually changes, not what the session-6 job dict
# called it.
RO10_ARMS = {
    "base":       dict(),
    "snr2x":      dict(boost_mult=2.0),      # a lower-noise front end buys
                                             # level spread relative to noise
    "brake2x":    dict(v_mult=0.5),          # glycerol / LiCl / lower bias
    "adc2x":      dict(fs_mult=2.0),         # faster ADC, PHYSICAL pore fixed
    "corner/10":  dict(fc_mult=0.1),         # 1/f corner down a decade
    "pinkhalf":   dict(mf_mult=0.5),         # half the flicker is multiplicative
}
RO10_COSTS = {"snr2x": 150.0, "brake2x": 20.0, "adc2x": 60.0,
              "corner/10": 120.0, "pinkhalf": 120.0}
RO10_SESSION6 = {"snr2x": 0.206, "brake2x": 0.019, "adc2x": -0.020,
                 "pinkhalf": 0.038}

# the colour axis the original gradients never had
FC_MULT_AXIS = [0.005, 0.05, 1.0, 10.0]

# Q25D's grid: relative white and relative pink varied INDEPENDENTLY, which is
# the only way to tell whether any scalar of the two orders accuracy.
WHITE_MULT = [0.5, 1.0, 2.0, 4.0]
PINK_MULT = [0.02, 0.2, 1.0, 5.0]


def register() -> None:
    prereg("Q25A", ("none", None),
           "Every conclusion ordered by `MPore.snr()` is void as an ordering. "
           "The project has used snr() as a ranking key, as a sweep axis, as a "
           "gate variable and as the independent variable of a REQUIREMENT, "
           "and A7 shows it orders none of them.",
           "scan every .py under src/ and every report*.md for sites that (i) "
           "call snr()/snr_effective/snr_raw, (ii) SET an snr target via "
           "`with_snr` or `spread_frac_for_snr`, (iii) sort, rank, threshold or "
           "contour on it. Classify each as VOID-AS-ORDERING, "
           "RE-DERIVED-THIS-SESSION or DESCRIPTIVE-ONLY (a number reported "
           "beside a result without ordering anything). DELIVERABLE: the full "
           "list with file and line, and the subset that is load-bearing for "
           "the BOM. No gate -- the list is the finding.", S13_MARKS)
    prereg("Q25B", ("none", None),
           "RO10's price gradients (doubling SNR +0.206, braking +0.019, ADC "
           "rate -0.020) set the BOM and the conclusion that SNR is the only "
           "thing worth buying. They were measured at ONE point, at a retired "
           "blockade, ordered by a scalar that does not order accuracy, and "
           "with no noise-colour axis. Re-derived at the measured blockade "
           "with colour as an explicit axis, the ranking will change: buying "
           "level spread and buying the 1/f corner are different purchases and "
           "only one of them attacks the binding term.",
           "the RO10 arms re-expressed as what the money actually changes -- "
           "level spread x2, translocation speed x0.5, sample rate x2 with the "
           "PHYSICAL pore held fixed, 1/f corner /10, multiplicative fraction "
           "x0.5 -- swept across f_c multipliers [0.005, 0.05, 1, 10] spanning "
           "5% to 99% pink, at blockade 0.25, 6 map draws x 8 pools x 24 "
           "reads. DELIVERABLE: old vs new side by side, accuracy per $100 for "
           "each arm at each colour, and the winner at the operating point. "
           "Cost assumptions carried over from session 6 UNCHANGED and marked "
           "ASSUMED, so the change in ranking is attributable to the physics "
           "and not to re-priced parts. Control on every row. No gate.",
           S13_MARKS)
    prereg("Q25C", ("none", None),
           "Session 8's SNR-requirement contours (14 -> 9.9 with a better "
           "decoder -> 3.4 with clock recovery) are not well defined. If snr() "
           "does not order accuracy then there is no scalar SNR at which a "
           "requirement can be stated, and the real requirement is a SURFACE "
           "over (relative white noise, relative pink noise) -- or, if a "
           "replacement scalar exists, a contour in that.",
           "re-derive the three contours in accuracy terms on the (white "
           "multiplier x pink multiplier) grid at the measured blockade: for "
           "each decoder generation, the locus of points reaching 0.90. "
           "DELIVERABLE: the restated requirement -- what the requirement is a "
           "function OF -- the spread of snr() values along each 0.90 contour "
           "(if snr() ordered accuracy that spread would be zero), and the "
           "honest statement of what sessions 8's three numbers can and cannot "
           "still be used for. No gate.", S13_MARKS)
    prereg("Q25D", ("ge", 0.90),
           "There exists a scalar of (relative white rms, relative pink rms) "
           "that DOES order accuracy. The natural candidate is a weighted "
           "quadrature sum in which pink is penalised by the exchange rate A7 "
           "measured, i.e. sqrt(white_rel^2 + k pink_rel^2) with k >> 1.",
           "on the (white multiplier x pink multiplier) grid, 6 map draws x 8 "
           "pools x 24 reads at blockade 0.25, fit each candidate scalar on a "
           "RANDOM HALF of the grid and score R^2 on the held-out half. "
           "Candidates: snr() itself, total relative rms, white_rel alone, "
           "pink_rel alone, the fitted-k quadrature sum, and a two-term "
           "log-linear fit. metric = the best OUT-OF-SAMPLE R^2. GATE ge 0.90 "
           "-- a scalar that explains less than 90% of held-out variance is "
           "not a substitute for measurement. If NO candidate clears, the "
           "finding is that no scalar orders accuracy, every prior shortcut is "
           "unusable, and all rankings must be direct. Control = snr()'s own "
           "out-of-sample R^2 on the same split.", S13_MARKS)
    prereg("Q25E", ("none", None),
           "The BUY-dependent rankings -- which purchase to make first, and "
           "the BOM that follows -- were ordered by snr(). Re-run with the "
           "replacement scalar if Q25D found one, and by direct measurement if "
           "it did not.",
           "take every purchase the project has priced (level spread, "
           "braking, ADC rate, 1/f corner, multiplicative fraction, salt, "
           "pore geometry, membrane thickness, re-reads) and rank them by "
           "accuracy gain per $100 at the measured blockade AND at the "
           "measured noise colour, using Q25B's and Q26's surfaces. "
           "DELIVERABLE: the re-ranked BUY list, each row marked by whether "
           "its ordering came from a validated scalar or from direct "
           "measurement, and an explicit diff against the session-6/10 "
           "ranking. No gate.", S13_MARKS)


# ---------------------------------------------------------------------------
def _job(pool, draw, boost_mult=1.0, v_mult=1.0, fs_mult=1.0, fc_mult=1.0,
         mf_mult=1.0, white_mult=1.0, n_reads=N_READS, decoder="hmm_tuned"):
    kw, ww, dg = anchored_pore(WIN["d"], WIN["L"], WIN["C"],
                               WIN["boost"] * float(boost_mult), w=W_WIN,
                               blockade=BLOCKADE_MEAN)
    kw = dict(kw)
    kw["v_bases"] = float(kw["v_bases"]) * float(v_mult)
    kw["f_sample"] = float(kw["f_sample"]) * float(fs_mult)
    kw["f_c"] = float(kw["f_c"]) * float(fc_mult)
    kw["mult_frac"] = float(kw.get("mult_frac", 1.0)) * float(mf_mult)
    kw["i_white"] = float(kw["i_white"]) * float(white_mult)
    j = dict(pool=int(pool), route="none", pore=kw, w_phys=ww,
             n_reads=int(n_reads), n_consensus=1, seed=SEED, decoder=decoder,
             map=dict(map_spec("s10", int(draw), 0.55)))
    return j, kw, dg


def _ns(kw):
    from src.s13.part_q18 import noise_split
    return noise_split(kw)


def _agg(c, keys):
    a = np.array([c[k]["acc"] for k in keys])
    ct = np.array([c[k]["ctrl"] for k in keys])
    sd = float(a.std(ddof=1)) if a.size > 1 else 0.0
    return (float(a.mean()), sd, float(sd / max(np.sqrt(a.size), 1.0)),
            float(ct.mean()), a)


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    return json.loads(p.read_text(encoding="utf-8"))["detail"]


# ---------------------------------------------------------------------------
def q25a():
    """The void list, by scanning the tree and the reports."""
    t0 = time.time()
    SET_PAT = re.compile(r"with_snr|spread_frac_for_snr|snr_target|snr=")
    USE_PAT = re.compile(r"\.snr\(|snr_effective|snr_raw|snr_base|snr_model|"
                         r"snr_eff|SNR_GRID|SNRS\b|snr_dc|snr_lockin|snr_gain|"
                         r"snr_single|snr_diff|snr_final|simulated_snr")
    ORDER_PAT = re.compile(r"sort|rank|argmax|argmin|max\(|min\(|>=|<=|contour|"
                           r"threshold|winner|best")
    code = []
    for p in sorted((ROOT / "src").rglob("*.py")):
        try:
            lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
        except Exception:                                    # noqa: BLE001
            continue
        for i, ln in enumerate(lines, 1):
            if not (USE_PAT.search(ln) or SET_PAT.search(ln)):
                continue
            ctx = "\n".join(lines[max(0, i - 4):i + 3])
            sets = bool(SET_PAT.search(ln))
            orders = bool(ORDER_PAT.search(ctx))
            if sets and orders:
                cls = "VOID-AS-ORDERING (sweeps/contours an SNR TARGET)"
            elif sets:
                cls = "VOID-AS-PARAMETERISATION (sets the pore BY snr, so the "\
                      "arm labels are not comparable across colours)"
            elif orders:
                cls = "VOID-AS-ORDERING (ranks/thresholds on snr)"
            else:
                cls = "DESCRIPTIVE-ONLY (reported beside a result)"
            code.append({"file": str(p.relative_to(ROOT)).replace("\\", "/"),
                         "line": i, "text": ln.strip()[:200], "class": cls})

    reports = []
    NUM = re.compile(r"[-+]?\d*\.\d+|\d+")
    for p in sorted(ROOT.glob("report*.md")):
        try:
            lines = p.read_text(encoding="utf-8",
                                errors="replace").splitlines()
        except Exception:                                    # noqa: BLE001
            continue
        for i, ln in enumerate(lines, 1):
            if "SNR" not in ln and "snr" not in ln:
                continue
            if not NUM.search(ln):
                continue
            reports.append({"file": p.name, "line": i,
                            "text": ln.strip()[:240]})

    # the findings logs of sessions 9-13, which carry machine-readable gates
    findings = []
    for res in sorted((ROOT / "results").glob("s1*")):
        for f in sorted(res.glob("findings*.jsonl")):
            for r in read_jsonl(f):
                blob = json.dumps(r)
                if "snr" in blob.lower():
                    findings.append({"file": f"{res.name}/{f.name}",
                                     "id": r.get("id"),
                                     "verdict": r.get("verdict"),
                                     "note": str(r.get("note", ""))[:200]})

    by_class = {}
    for r in code:
        by_class.setdefault(r["class"], []).append(r)
    load_bearing = [
        {"conclusion": "RO10 price gradients: doubling SNR +0.206, braking "
                       "+0.019, ADC rate -0.020",
         "where": "src/reg/p8_outlets.py:ro10, src/reg/s8_part0.py:r0b, "
                  "report6.md, report8.md",
         "why_void": "the arms are defined by an snr TARGET (`with_snr`), so "
                     "'doubling SNR' means 'doubling the level spread at fixed "
                     "noise' at one colour and something else at another. The "
                     "gradient is not a gradient of a well-defined quantity.",
         "status": "RE-DERIVED IN ACCURACY TERMS BY Q25B"},
        {"conclusion": "the SNR requirement 14 -> 9.9 -> 3.4",
         "where": "session 8 part V / part D', report8.md",
         "why_void": "a requirement stated on a scalar that does not order the "
                     "quantity being required",
         "status": "RESTATED BY Q25C"},
        {"conclusion": "'SNR is the only thing worth buying' and the BOM that "
                       "follows",
         "where": "report6.md, report10.md",
         "why_void": "ordered by the two above",
         "status": "RE-RANKED BY Q25E"},
        {"conclusion": "lock-in gain reported as snr_gain",
         "where": "src/auto/lockin.py:313-315, 380-382",
         "why_void": "an snr RATIO between two channels of different colour is "
                     "not an accuracy ratio; the lock-in changes the additive "
                     "term only and leaves delta untouched, which is exactly "
                     "the case where snr() is most misleading",
         "status": "flagged; not load-bearing for the current BOM"},
    ]
    detail = {
        "n_code_sites": len(code),
        "n_report_lines": len(reports),
        "n_findings_rows": len(findings),
        "by_class_counts": {k: len(v) for k, v in by_class.items()},
        "code_sites": code,
        "report_lines": reports[:400],
        "report_lines_truncated": len(reports) > 400,
        "findings_rows": findings,
        "load_bearing": load_bearing,
        "the_finding": f"{len(code)} source sites and {len(reports)} report "
                       f"lines touch snr(). The ones that ORDER something are "
                       f"void as orderings; the ones that merely report it "
                       f"beside a result are harmless but misleading. Four "
                       f"load-bearing conclusions are named and each is "
                       f"re-derived or restated in this session.",
        "what_snr_is_still_good_for": "nothing that ranks. It remains a "
                                      "correct summary of total in-band rms "
                                      "relative to the level spread, and it is "
                                      "still the right number to quote when "
                                      "comparing this model's noise budget "
                                      "against a published rig's -- because a "
                                      "published rms figure is also colour-"
                                      "blind. It must never again appear as a "
                                      "sweep axis, a sort key or a gate.",
    }
    record("Q25A", "Q25", float(len(code)), None, detail,
           no_artefact_check=True, note=detail["the_finding"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q25b():
    """RO10 re-derived in accuracy terms, with colour as an explicit axis."""
    t0 = time.time()
    jobs, meta = [], {}
    for fm in FC_MULT_AXIS:
        for arm, mult in RO10_ARMS.items():
            for dr in range(N_DRAWS):
                for pl in POOL_IDS:
                    kwargs = dict(mult)
                    kwargs["fc_mult"] = kwargs.get("fc_mult", 1.0) * fm
                    j, kw, _ = _job(pl, dr, **kwargs)
                    meta[(fm, arm)] = _ns(kw)
                    j.update(tag=f"{arm}|f{fm}|d{dr}|p{pl}",
                             cellkey=(fm, arm, dr))
                    jobs.append(j)
    c = cells(run3(jobs, "Q25B"))
    checkpoint("Q25B_cells", {str(k): v for k, v in c.items()})

    rows = []
    for fm in FC_MULT_AXIS:
        keys0 = [(fm, "base", dr) for dr in range(N_DRAWS)]
        b, *_ = _agg(c, keys0)
        for arm in RO10_ARMS:
            keys = [(fm, arm, dr) for dr in range(N_DRAWS) if (fm, arm, dr) in c]
            if not keys:
                continue
            m, sd, sem, ct, _a = _agg(c, keys)
            cost = RO10_COSTS.get(arm)
            rows.append({
                "fc_mult": fm, "arm": arm,
                "pink_frac_of_variance":
                    meta[(fm, arm)]["pink_frac_of_variance"],
                "white_rel": meta[(fm, arm)]["white_rel"],
                "pink_rel": meta[(fm, arm)]["pink_rel"],
                "snr_model_VOID": meta[(fm, arm)]["snr_model"],
                "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
                "sem_over_draws": sem, "ctrl": ct,
                "delta_acc_vs_base": m - b,
                "cost_usd_ASSUMED": cost,
                "acc_per_100usd": (None if not cost else (m - b) / cost * 100),
                "session6_delta": RO10_SESSION6.get(arm)})
    at_op = [r for r in rows if r["fc_mult"] == 1.0 and r["arm"] != "base"]
    at_op_sorted = sorted(at_op, key=lambda r: -(r["acc_per_100usd"] or -9))
    d2_regime = [r for r in rows if r["fc_mult"] == FC_MULT_AXIS[0]
                 and r["arm"] != "base"]
    old_rank = ["snr2x", "pinkhalf", "brake2x", "adc2x"]
    new_rank = [r["arm"] for r in at_op_sorted]
    detail = {
        "rows": rows,
        "old_vs_new": [
            {"arm": a, "session6_delta_acc": RO10_SESSION6.get(a),
             "session13_delta_acc_at_operating_point":
                 next((r["delta_acc_vs_base"] for r in at_op
                       if r["arm"] == a), None),
             "session13_delta_acc_at_5pc_pink":
                 next((r["delta_acc_vs_base"] for r in d2_regime
                       if r["arm"] == a), None)}
            for a in ("snr2x", "brake2x", "adc2x", "pinkhalf")],
        "ranking_session6": old_rank,
        "ranking_session13_at_operating_point": new_rank,
        "ranking_changed": bool(new_rank[:2] != old_rank[:2]),
        "winner_at_operating_point": new_rank[0] if new_rank else None,
        "cost_note": "the $ figures are session 6's, carried over UNCHANGED "
                     "and marked ASSUMED, so any change in ranking is "
                     "attributable to the physics rather than to re-priced "
                     "parts. They are estimates and were estimates then.",
        "why_the_ranking_can_move": "at 5% pink the white floor dominates and "
                                    "buying level spread (snr2x) is the whole "
                                    "game. At 91% pink the binding term is "
                                    "alpha_H / N_c, which snr2x does not touch "
                                    "at all -- it raises signal and "
                                    "multiplicative noise TOGETHER, since the "
                                    "multiplicative term scales with the "
                                    "current. corner/10 and pinkhalf attack "
                                    "the binding term directly.",
        "reading": "; ".join(
            f"{r['arm']} at {r['pink_frac_of_variance']*100:.0f}% pink: "
            f"{r['delta_acc_vs_base']:+.4f} "
            f"({r['acc_per_100usd']:+.4f}/$100)" for r in at_op_sorted),
    }
    record("Q25B", "Q25",
           float(at_op_sorted[0]["delta_acc_vs_base"]) if at_op_sorted else None,
           RO10_SESSION6.get("snr2x"), detail, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           sd_draw=float(np.mean([r["sd_over_draws"] for r in rows])),
           note=f"RO10 re-derived at the measured blockade: winner at the "
                f"operating point is {new_rank[0] if new_rank else 'none'} "
                f"(session 6 said snr2x); " + detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _grid_rows():
    """The (white x pink) grid, shared by Q25C and Q25D."""
    jobs, meta = [], {}
    for wm in WHITE_MULT:
        for pm in PINK_MULT:
            for dr in range(N_DRAWS):
                for pl in POOL_IDS:
                    j, kw, _ = _job(pl, dr, white_mult=wm, fc_mult=pm)
                    meta[(wm, pm)] = _ns(kw)
                    j.update(tag=f"w{wm}|p{pm}|d{dr}|p{pl}",
                             cellkey=(wm, pm, dr))
                    jobs.append(j)
    c = cells(run3(jobs, "Q25grid"))
    checkpoint("Q25grid_cells", {str(k): v for k, v in c.items()})
    rows = []
    for wm in WHITE_MULT:
        for pm in PINK_MULT:
            keys = [(wm, pm, dr) for dr in range(N_DRAWS)]
            m, sd, sem, ct, _a = _agg(c, keys)
            ns = meta[(wm, pm)]
            rows.append({"white_mult": wm, "pink_mult": pm,
                         "white_rel": ns["white_rel"],
                         "pink_rel": ns["pink_rel"],
                         "total_rel": ns["total_rel"],
                         "snr_model_VOID": ns["snr_model"],
                         "pink_frac_of_variance": ns["pink_frac_of_variance"],
                         "acc_draw_and_pool_averaged": m,
                         "sd_over_draws": sd, "sem_over_draws": sem,
                         "ctrl": ct})
    return rows


def q25c():
    """The SNR-requirement contours, restated."""
    t0 = time.time()
    rows = _grid_rows()
    checkpoint("Q25C_rows", rows)
    acc = np.array([r["acc_draw_and_pool_averaged"] for r in rows])
    snr = np.array([r["snr_model_VOID"] for r in rows])
    near = [r for r in rows
            if abs(r["acc_draw_and_pool_averaged"] - 0.90) <= 0.02]
    snr_on_contour = [r["snr_model_VOID"] for r in near]
    spread = (float(max(snr_on_contour) / max(min(snr_on_contour), 1e-9))
              if len(snr_on_contour) >= 2 else None)
    # accuracy at matched snr(): the direct demonstration
    order = np.argsort(snr)
    matched = []
    for i in range(len(order) - 1):
        a, b = rows[order[i]], rows[order[i + 1]]
        if abs(a["snr_model_VOID"] - b["snr_model_VOID"]) / \
                max(a["snr_model_VOID"], 1e-9) < 0.10:
            matched.append({"pair": [a["tag"] if "tag" in a else
                                     f"w{a['white_mult']}|p{a['pink_mult']}",
                                     f"w{b['white_mult']}|p{b['pink_mult']}"],
                            "snr_a": a["snr_model_VOID"],
                            "snr_b": b["snr_model_VOID"],
                            "acc_a": a["acc_draw_and_pool_averaged"],
                            "acc_b": b["acc_draw_and_pool_averaged"],
                            "acc_gap": abs(a["acc_draw_and_pool_averaged"]
                                           - b["acc_draw_and_pool_averaged"])})
    worst = max(matched, key=lambda m: m["acc_gap"]) if matched else None
    detail = {
        "rows": rows,
        "points_within_0.02_of_0.90": len(near),
        "snr_values_along_the_0.90_contour": snr_on_contour,
        "snr_spread_along_the_contour_ratio": spread,
        "matched_snr_pairs": matched,
        "worst_matched_pair": worst,
        "the_restatement":
            "an 'SNR requirement' is not a well-defined object in this model. "
            "The requirement is a SURFACE over (relative white rms, relative "
            "pink rms) and the same accuracy is reached at snr() values "
            + (f"spanning a factor of {spread:.2f}" if spread else
               "that the grid did not resolve") +
            ". What session 8's three numbers still mean is this: 14 -> 9.9 "
            "was a DECODER improvement measured at fixed colour and remains a "
            "valid statement about that decoder at that colour; 9.9 -> 3.4 was "
            "clock recovery, likewise. Neither can be transported to the "
            "current operating point, because the colour there is different "
            "and the scalar they are expressed in does not survive the change.",
        "what_the_requirement_is_a_function_of":
            ["relative white rms (white_pA / sigma_level)",
             "relative pink rms (pink_pA / sigma_level)",
             "the decoder generation",
             "and NOT their quadrature sum"],
        "session8_numbers": {"iid HMM": 14.0, "tuned + AR": 9.9,
                             "clock recovery": 3.4,
                             "mark": "MEASURED, but in a scalar that does not "
                                     "order accuracy -- valid as decoder "
                                     "comparisons at fixed colour, void as "
                                     "requirements"},
    }
    record("Q25C", "Q25", spread, 1.0, detail, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=(f"the 0.90 contour spans a factor of {spread:.2f} in snr() "
                 if spread else "the 0.90 contour was not resolved on this "
                                "grid ") +
                "-- if snr() ordered accuracy that factor would be 1.00",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q25d():
    """A replacement scalar, validated OUT OF SAMPLE."""
    t0 = time.time()
    d = _raw("Q25C")
    rows = (d or {}).get("rows") or _grid_rows()
    checkpoint("Q25D_rows", rows)
    y = np.array([r["acc_draw_and_pool_averaged"] for r in rows])
    wr = np.array([r["white_rel"] for r in rows])
    pr = np.array([r["pink_rel"] for r in rows])
    sn = np.array([r["snr_model_VOID"] for r in rows])
    rng = np.random.default_rng(2513)
    idx = rng.permutation(len(rows))
    half = len(rows) // 2
    tr, te = idx[:half], idx[half:]

    def fit_score(x):
        """Fit acc = a + b*g(x) on the training half, score R^2 on the held-out
        half, taking the better of the linear and log forms."""
        best = None
        for lab, xt in (("linear", x),
                        ("log", np.log(np.maximum(x, 1e-12)))):
            A = np.vstack([np.ones_like(xt[tr]), xt[tr]]).T
            try:
                coef, *_ = np.linalg.lstsq(A, y[tr], rcond=None)
            except np.linalg.LinAlgError:
                continue
            At = np.vstack([np.ones_like(xt[te]), xt[te]]).T
            pred = At @ coef
            ss = float(((y[te] - pred) ** 2).sum())
            r2 = float(1 - ss / max(((y[te] - y[te].mean()) ** 2).sum(), 1e-18))
            if best is None or r2 > best[1]:
                best = (lab, r2, [float(v) for v in coef])
        return {"form": best[0], "r2_out_of_sample": best[1],
                "coef": best[2]} if best else {"r2_out_of_sample": None}

    cands = {
        "snr_model_VOID": sn,
        "total_rel": np.sqrt(wr ** 2 + pr ** 2),
        "white_rel": wr,
        "pink_rel": pr,
    }
    # the fitted exchange rate: sqrt(white^2 + k pink^2), k chosen ON THE
    # TRAINING HALF ONLY
    ks = np.concatenate([[0.0], np.logspace(-1, 3, 41)])
    best_k, best_r2_tr = None, -9
    for k in ks:
        x = np.sqrt(wr ** 2 + k * pr ** 2)
        A = np.vstack([np.ones_like(x[tr]), np.log(np.maximum(x[tr], 1e-12))]).T
        coef, *_ = np.linalg.lstsq(A, y[tr], rcond=None)
        pred = A @ coef
        r2 = float(1 - ((y[tr] - pred) ** 2).sum()
                   / max(((y[tr] - y[tr].mean()) ** 2).sum(), 1e-18))
        if r2 > best_r2_tr:
            best_r2_tr, best_k = r2, float(k)
    cands[f"weighted_quadrature_k={best_k:.3g}"] = np.sqrt(wr ** 2
                                                           + best_k * pr ** 2)
    fits = {k: fit_score(v) for k, v in cands.items()}

    # a two-term log-linear model, also fitted on the training half only
    A = np.vstack([np.ones(half), np.log(np.maximum(wr[tr], 1e-12)),
                   np.log(np.maximum(pr[tr], 1e-12))]).T
    coef2, *_ = np.linalg.lstsq(A, y[tr], rcond=None)
    At = np.vstack([np.ones(len(te)), np.log(np.maximum(wr[te], 1e-12)),
                    np.log(np.maximum(pr[te], 1e-12))]).T
    pred2 = At @ coef2
    r2_2 = float(1 - ((y[te] - pred2) ** 2).sum()
                 / max(((y[te] - y[te].mean()) ** 2).sum(), 1e-18))
    fits["two_term_log_linear (NOT a scalar)"] = {
        "form": "a + b log(white_rel) + c log(pink_rel)",
        "r2_out_of_sample": r2_2, "coef": [float(v) for v in coef2],
        "exchange_rate_pink_over_white": (float(coef2[2] / coef2[1])
                                          if abs(coef2[1]) > 1e-12 else None)}

    scalars = {k: v for k, v in fits.items() if "NOT a scalar" not in k}
    best = max(scalars, key=lambda k: scalars[k]["r2_out_of_sample"] or -9)
    best_r2 = scalars[best]["r2_out_of_sample"]
    detail = {
        "rows": rows, "fits": fits,
        "split": {"n_train": int(half), "n_test": int(len(te)),
                  "seed": 2513,
                  "note": "the exchange rate k and every coefficient are "
                          "fitted on the TRAINING half only; every R^2 quoted "
                          "is on the held-out half"},
        "best_scalar": best, "best_r2_out_of_sample": best_r2,
        "snr_r2_out_of_sample": fits["snr_model_VOID"]["r2_out_of_sample"],
        "fitted_exchange_rate_k": best_k,
        "clears_0.90": bool((best_r2 or 0) >= 0.90),
        "the_finding": (
            f"the best scalar is {best} with out-of-sample R^2 "
            f"{best_r2:.3f}, against snr()'s "
            f"{fits['snr_model_VOID']['r2_out_of_sample']:.3f}. "
            + ("It clears 0.90 and may be used as an ordering, with the "
               "caveat that it was validated only over the swept range."
               if (best_r2 or 0) >= 0.90 else
               "It does NOT clear 0.90. NO SCALAR ORDERS ACCURACY over this "
               "grid: every ranking must be done by direct measurement and "
               "every prior shortcut -- including snr(), including this one -- "
               "is unusable.")),
        "k_reading": f"a weighted quadrature sum penalises pink rms by k = "
                     f"{best_k:.3g} relative to white. k = 1 would mean colour "
                     f"does not matter; k >> 1 is A7's exchange rate restated "
                     f"as a fitted constant.",
    }
    record("Q25D", "Q25", best_r2, fits["snr_model_VOID"]["r2_out_of_sample"],
           detail, rows=rows, n_pools=len(POOL_IDS),
           sd_draw=float(np.mean([r["sd_over_draws"] for r in rows])),
           note=detail["the_finding"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q25e():
    """Every BUY-dependent ranking, re-run."""
    t0 = time.time()
    b, dd = _raw("Q25B"), _raw("Q25D")
    k1, k26 = _raw("K1"), _raw("Q26E")
    buys = []
    if b:
        for r in b.get("rows", []):
            if r["fc_mult"] == 1.0 and r["arm"] != "base":
                buys.append({"purchase": r["arm"],
                             "delta_acc": r["delta_acc_vs_base"],
                             "cost_usd": r["cost_usd_ASSUMED"],
                             "acc_per_100usd": r["acc_per_100usd"],
                             "ordered_by": "DIRECT MEASUREMENT at the measured "
                                           "blockade and the measured colour",
                             "source": "Q25B"})
    for src_id, d in (("K1", k1), ("Q26E", k26)):
        if not d:
            continue
        for r in d.get("rows", [])[:24]:
            acc = r.get("acc_draw_and_pool_averaged")
            if acc is None:
                continue
            buys.append({"purchase": r.get("arm") or r.get("label")
                         or json.dumps({k: v for k, v in r.items()
                                        if k in ("salt", "C", "d_nm",
                                                 "L_eff_nm", "surface",
                                                 "substrate")})[:80],
                         "delta_acc": r.get("delta_acc_vs_base"),
                         "cost_usd": r.get("cost_usd_ASSUMED"),
                         "acc_per_100usd": r.get("acc_per_100usd"),
                         "ordered_by": "DIRECT MEASUREMENT",
                         "source": src_id})
    ranked = sorted([x for x in buys if x.get("acc_per_100usd") is not None],
                    key=lambda x: -x["acc_per_100usd"])
    detail = {
        "rows": buys, "ranked": ranked,
        "ordering_basis": ("the validated replacement scalar "
                           f"{dd['best_scalar']}" if dd
                           and dd.get("clears_0.90") else
                           "DIRECT MEASUREMENT ONLY -- Q25D found no scalar "
                           "that orders accuracy out of sample, so no shortcut "
                           "is used anywhere in this ranking"),
        "session6_ranking": ["snr2x (level spread)", "pinkhalf",
                             "brake2x", "adc2x"],
        "session13_ranking": [x["purchase"] for x in ranked],
        "diff": "the session-6 ranking put level spread first because it was "
                "measured at 5% pink where the white floor dominates. At the "
                "measured blockade the noise is 91% pink and the binding term "
                "is alpha_H / N_c, which level spread does not touch: raising "
                "the current raises the multiplicative noise with it.",
        "inputs_present": {"Q25B": bool(b), "Q25D": bool(dd), "K1": bool(k1),
                           "Q26E": bool(k26)},
        "reading": "; ".join(f"{x['purchase']} {x['acc_per_100usd']:+.4f}/$100"
                             for x in ranked[:8]),
    }
    record("Q25E", "Q25", None, None, detail, rows=buys,
           no_artefact_check=True,
           note=f"re-ranked BUY list ({detail['ordering_basis']}): "
                + detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q25A", what="the snr()-ordering void list", fn=q25a,
             register=register, max_reads=0, est_s=300, gates=["Q25A"]),
        dict(id="Q25B", what="RO10 price gradients re-derived in accuracy",
             fn=q25b, register=register, max_reads=N_READS, est_s=18000,
             gates=["Q25B"]),
        dict(id="Q25C", what="the SNR-requirement contours restated",
             fn=q25c, register=register, max_reads=N_READS, est_s=14400,
             gates=["Q25C"]),
        dict(id="Q25D", what="a replacement scalar, validated out of sample",
             fn=q25d, register=register, max_reads=N_READS, est_s=3600,
             gates=["Q25D"], needs=["Q25C"]),
        dict(id="Q25E", what="every BUY-dependent ranking re-run", fn=q25e,
             register=register, max_reads=0, est_s=120, gates=["Q25E"],
             needs=["Q25B", "Q25D"]),
    ]
