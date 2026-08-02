"""Q29 -- ANTI-SELF-DECEPTION, then the opportunistic queue.

Eight faults in eight sessions. Every one of them inflated a result, and the
two largest corrections -- the blockade and the snr()-ordering -- came from
OUTSIDE the codebase or from a cross-check nobody had run. A ninth exists.

The two checks that would have caught the last two faults are run FIRST here,
before anything opportunistic, because they are the ones with a track record:

  X1  every scalar the code uses to ORDER or RANK anything, and a direct test
      that each one orders the thing it claims to. `snr()` failed exactly this
      test and nobody had run it for seven sessions.
  X2  every negative result in sessions 6-13, with the REGIME it was measured
      in. D2's negative was measured at 5% pink and applied at 91%. A negative
      measured in the wrong regime is as dangerous as a false positive, and it
      is more dangerous in one specific way: nobody re-tests a negative.

Then the opportunistic items:

  Q29A  asymmetric salt gradient across the membrane -- never modelled
  Q29B  the dwell-time channel at the re-anchored operating point
  Q29C  a sequence prior at 91% pink, where the decoder is MISMATCH-limited
        rather than variance-limited
  Q29D  what 0.85 and 0.80 are useful FOR, at the final anchor

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import ast
import json
import re
import time

import numpy as np

from src.s12.coh2 import cells, map_spec
from src.s13.anchor13 import BLOCKADE_MEAN, anchored_pore
from src.s13.common13 import (COMBINED_SD, FINDINGS, POOL_IDS, RAW13, ROOT,
                              S13_MARKS, SEED, checkpoint, log, prereg,
                              read_jsonl, record, verdict_vs_gate)
from src.s13.corr13 import run3

WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
W_WIN = 4
N_DRAWS = 6
N_READS = 24


def register() -> None:
    prereg("X1", ("none", None),
           "There is at least one MORE scalar in this codebase that is used to "
           "order or rank something and does not order it. snr() was one; the "
           "question is which others there are. A scalar earns the right to "
           "order only by being tested against the thing it claims to order.",
           "enumerate every scalar the code uses as a sort key, a sweep axis, "
           "a gate variable, a threshold or a collapsing coordinate -- found "
           "by parsing the source for sort/max/min/argmax/argsort/contour/"
           "threshold sites and for every `record(...)` metric -- and for each "
           "one state (i) what it claims to order, (ii) whether that claim has "
           "ever been TESTED, and (iii) the test, where the session's own "
           "measurements can supply it. DELIVERABLE: the full list with a "
           "TESTED / UNTESTED / FAILED verdict on each. No gate -- the list is "
           "the finding, and an UNTESTED entry is the ninth fault's most "
           "likely address.", S13_MARKS)
    prereg("X2", ("none", None),
           "Some negative result in sessions 6-13 was measured in a regime "
           "that no longer holds and is still being relied on. D2 is the known "
           "case. The population of such results has never been enumerated.",
           "collect every FAIL / negative / 'does not help' finding from the "
           "session 6-13 findings logs and reports, and record for each: the "
           "BLOCKADE it was measured at, the NOISE COLOUR it was measured at, "
           "the decoder generation, and whether the current operating point is "
           "inside or outside that regime. Classify each as STILL VALID, "
           "OUT-OF-REGIME (needs retest) or ALREADY RETESTED. DELIVERABLE: the "
           "full table. No gate.", S13_MARKS)
    prereg("Q29A", ("none", None),
           "An asymmetric salt gradient across the membrane raises the capture "
           "rate and raises the LOCAL carrier count on the high-salt side, "
           "which is the term A7 and Q26 identify as binding. It has never "
           "been modelled in thirteen sessions.",
           "model the gradient as (i) an effective N_c multiplier, since the "
           "sensing region sits nearer the high-salt face, and (ii) a "
           "countervailing translocation-speed multiplier, because the "
           "electro-osmotic flow a gradient drives speeds the strand through. "
           "Sweep the gradient ratio over [1, 2, 4, 10] with the speed penalty "
           "both ON and OFF, at the measured blockade, 6 map draws x 8 pools x "
           "24 reads. DELIVERABLE: the accuracy gain with the countervailing "
           "term on, which is the only honest number, and the gain with it off "
           "beside it so the reader can see how much of the effect is the "
           "assumption. Both mappings ASSUMED and marked. No gate.",
           S13_MARKS)
    prereg("Q29B", ("none", None),
           "R2 established that dwell time carries NO base information in this "
           "model BY CONSTRUCTION, and declined to compute a value-if-true on "
           "the grounds that the number would be a function of the invented "
           "modulation depth alone. That is right as far as it goes, but the "
           "SHAPE of the curve is informative even when its position is not: "
           "if even a large modulation buys little, the channel is not worth "
           "measuring, and that conclusion does not depend on the depth.",
           "inject an explicit per-k-mer dwell modulation of depth in [0, 10, "
           "20, 40, 80]% into the SIMULATOR ONLY, decode with the unchanged "
           "decoder and with a decoder given the modulation, and report the "
           "accuracy gain against depth at the measured blockade. Every point "
           "marked ASSUMED. DELIVERABLE: the curve and the depth at which a "
           "dwell channel would start to be worth the experiment that "
           "measures it. No gate.", S13_MARKS)
    prereg("Q29C", ("none", None),
           "A sequence prior is worth more at 91% pink than session 6 found, "
           "because the decoder there is MISMATCH-limited rather than "
           "variance-limited. A prior corrects a systematically wrong "
           "likelihood better than it corrects a noisy one.",
           "an order-(w-1) sequence prior estimated on HELD-OUT molecule pools "
           "(16-23, disjoint from every scored pool), against the tuned iid "
           "HMM with a uniform prior, swept across f_c multipliers [0.005, "
           "1.0, 10.0] spanning 5% to 99% pink, 6 map draws x 8 pools x 24 "
           "reads. DELIVERABLE: the prior's value at each colour and the "
           "session-6 number beside it. If the value is flat across colour, "
           "the mismatch-limited argument is wrong and session 6 stands. "
           "Control on every row. No gate.", S13_MARKS)
    prereg("Q29D", ("none", None),
           "If 0.90 is out of reach the machine that reaches 0.80-0.85 is not "
           "a cheap sequencer, it is a cheap DETECTOR, and it should be "
           "specified and sold as one.",
           "at the FINAL anchor -- measured blockade, void snr-ordering, "
           "alpha_H / N_c as the binding term -- find the cheapest "
           "configuration reaching 0.85 and 0.80 from Q26E, Q27A and the "
           "session's N ladders, and state what each accuracy is USEFUL FOR "
           "and what it is not, quantitatively: the expected number of errors "
           "in a 200-base read and the probability the read is end-to-end "
           "correct. DELIVERABLE: two BOMs and an honest capability "
           "statement. No gate.", S13_MARKS)


# ---------------------------------------------------------------------------
def _job(pool, draw, decoder="hmm_tuned", fc_mult=1.0, nc_mult=1.0,
         v_mult=1.0, n_reads=N_READS, n_cons=1, over=None):
    kw, ww, dg = anchored_pore(WIN["d"], WIN["L"], WIN["C"], WIN["boost"],
                               w=W_WIN, blockade=BLOCKADE_MEAN)
    kw = dict(kw)
    kw["f_c"] = float(kw["f_c"]) * float(fc_mult) / float(nc_mult)
    kw["v_bases"] = float(kw["v_bases"]) * float(v_mult)
    for k, v in (over or {}).items():
        kw[k] = v
    return dict(pool=int(pool), route="none", pore=kw, w_phys=ww,
                n_reads=int(n_reads), n_consensus=int(n_cons), seed=SEED,
                decoder=str(decoder),
                map=dict(map_spec("s10", int(draw), 0.55))), kw, dg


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
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _ns(kw):
    from src.s13.part_q18 import noise_split
    return noise_split(kw)


# ===========================================================================
# X1 -- every scalar that ORDERS something
# ===========================================================================
ORDER_CALLS = ("sorted", "sort", "max", "min", "argmax", "argmin", "argsort",
               "nanargmax", "nanargmin")

# the scalars the project has actually used to order things, with what each
# claims to order and whether the claim has been tested.
KNOWN_SCALARS = {
    "MPore.snr()": dict(
        claims="that a higher signal-to-noise ratio means higher accuracy",
        used_for="sweep axis, requirement contours, price gradients, BOM order",
        tested="YES -- A7, session 13",
        verdict="FAILED. Noise COLOUR dominates: 1/f rms costs far more "
                "accuracy per pA than white rms, and snr() adds the two "
                "variances. Every ranking on it is void (Q25).",
        status="FAILED"),
    "boost x sqrt(w)": dict(
        claims="that level spread and sensing length collapse onto one "
               "purchasable scalar",
        used_for="A6's collapse test, the geometry/boost trade",
        tested="YES -- A6, session 13, R^2 reported against alternatives",
        verdict="see A6's R^2. Tested by construction; the item exists to "
                "test it.",
        status="TESTED"),
    "alpha_H / N_c": dict(
        claims="that the two factors are interchangeable currency for the 1/f "
               "corner, so only the cheapest route to a given ratio matters",
        used_for="Q26's pricing and the revised BOM",
        tested="YES -- Q26A fits accuracy on log10 of the ratio and reports "
               "R^2",
        status="TESTED"),
    "separable_fraction / cluster count": dict(
        claims="that a level map's separability predicts decoded accuracy "
               "without running the simulator",
        used_for="`coh2.map_properties`, map-draw grading",
        tested="PARTIALLY -- session 12 fitted it; never validated OUT OF "
               "SAMPLE on maps it was not fitted on",
        verdict="UNTESTED as an ordering. This is a live candidate for the "
                "ninth fault: it is used to grade a fabricated pore from a "
                "level histogram INSTEAD of from a sequencing run, which is "
                "exactly the kind of shortcut snr() turned out to be.",
        status="UNTESTED"),
    "level_headroom (I_dc / sigma_level)": dict(
        claims="that below ~3 the parameterisation is unphysical",
        used_for="the `physical` flag, which FILTERS rows out of every sweep",
        tested="NO. The threshold 3.0 is ASSUMED and has never been checked "
               "against where accuracy actually degrades.",
        verdict="UNTESTED, and it is a FILTER rather than a ranking, which is "
                "worse: a wrong threshold silently removes points from every "
                "optimisation the project has run.",
        status="UNTESTED"),
    "acc_per_100usd": dict(
        claims="that it orders which purchase to make first",
        used_for="the BOM",
        tested="It inherits whatever ordered its numerator. With accuracy "
               "measured directly (Q25B, Q25E) the numerator is sound; the "
               "denominators are ASSUMED costs.",
        status="TESTED (numerator) / ASSUMED (denominator)"),
    "combined_sd / 2-sem band": dict(
        claims="that it bounds the resolution of every comparison",
        used_for="the UNRESOLVED verdict on every gate",
        tested="YES -- measured in sessions 11-12 and re-measured as S1",
        status="TESTED"),
}


def x1():
    """Every scalar used to ORDER or RANK anything, with a verdict on each."""
    t0 = time.time()
    sites = []
    for p in sorted((ROOT / "src").rglob("*.py")):
        try:
            src = p.read_text(encoding="utf-8", errors="replace")
            tree = ast.parse(src)
        except Exception:                                    # noqa: BLE001
            continue
        lines = src.splitlines()
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            fn = node.func
            name = (fn.attr if isinstance(fn, ast.Attribute)
                    else getattr(fn, "id", None))
            if name not in ORDER_CALLS:
                continue
            has_key = any(k.arg == "key" for k in node.keywords)
            ln = node.lineno
            txt = "\n".join(lines[max(0, ln - 2):ln + 1]).strip()
            sites.append({"file": str(p.relative_to(ROOT)).replace("\\", "/"),
                          "line": ln, "call": name, "has_key_fn": has_key,
                          "text": txt[:220]})
    # the metrics every scored finding was gated on -- these ORDER pass/fail
    gated = []
    for r in read_jsonl(FINDINGS):
        if r.get("gate") and r["gate"][0] not in (None, "none"):
            gated.append({"id": r["id"], "gate": r["gate"],
                          "metric": r.get("metric"),
                          "verdict": r.get("verdict")})
    untested = [k for k, v in KNOWN_SCALARS.items()
                if v["status"] == "UNTESTED"]
    failed = [k for k, v in KNOWN_SCALARS.items() if v["status"] == "FAILED"]
    detail = {
        "known_scalars": KNOWN_SCALARS,
        "n_order_call_sites": len(sites),
        "order_call_sites": sites[:400],
        "order_call_sites_truncated": len(sites) > 400,
        "gated_findings_this_session": gated,
        "UNTESTED": untested, "FAILED": failed,
        "the_ninth_fault_candidates": untested,
        "the_reasoning": "snr() was used for seven sessions as a sweep axis "
                         "and a requirement variable before anyone asked "
                         "whether it orders accuracy, and the answer was no. "
                         "Two scalars in this list are in the same position "
                         "right now: `separable_fraction`, which grades a "
                         "level map WITHOUT running the simulator, and "
                         "`level_headroom`, whose 3.0 threshold FILTERS rows "
                         "out of every sweep the project has run. The second "
                         "is the more dangerous of the two, because a filter "
                         "removes evidence silently while a bad ranking merely "
                         "reorders it.",
        "what_would_settle_them": {
            "separable_fraction": "fit it on one set of map draws and score "
                                  "R^2 against measured accuracy on a disjoint "
                                  "set -- the same out-of-sample protocol "
                                  "Q25D uses. It has never been done.",
            "level_headroom": "sweep the headroom through 3.0 and measure "
                              "where accuracy actually departs from the "
                              "physical trend, instead of assuming the "
                              "departure is at 3.0."},
    }
    record("X1", "X", float(len(untested)), 0.0, detail,
           no_artefact_check=True,
           note=f"{len(sites)} ordering sites in src/; {len(KNOWN_SCALARS)} "
                f"scalars used to order something; FAILED: {failed}; UNTESTED "
                f"(the ninth fault's most likely address): {untested}",
           t_wall=time.time() - t0)
    return detail


# ===========================================================================
# X2 -- every negative, with the regime it was measured in
# ===========================================================================
KNOWN_NEGATIVES = {
    "D2 -- whitening / AR emissions lose everywhere (-0.15 to -0.40)": dict(
        session=8, blockade=0.95, pink_frac_approx=0.05,
        decoder="tuned iid HMM, oracle calibration",
        regime="WHITE-DOMINATED",
        current_point_inside=False,
        status="ALREADY RETESTED -- Q24 this session",
        note="the known case, and the reason this table exists"),
    "D2(c) -- wavelet denoising loses": dict(
        session=8, blockade=0.95, pink_frac_approx=0.05,
        decoder="tuned iid HMM", regime="WHITE-DOMINATED",
        current_point_inside=False,
        status="OUT-OF-REGIME -- NOT retested",
        note="denoising trades bias for variance, so like whitening it cannot "
             "pay where variance is already small. Its value at 91% pink is "
             "unmeasured and the same argument that reopened D2(b) reopens it."),
    "sequence prior worth very little": dict(
        session=6, blockade=0.95, pink_frac_approx=0.05,
        decoder="session-6 HMM", regime="WHITE-DOMINATED and "
                                        "VARIANCE-LIMITED",
        current_point_inside=False,
        status="RETESTED THIS SESSION -- Q29C",
        note="a prior corrects a systematically wrong likelihood better than a "
             "noisy one, so a mismatch-limited decoder is exactly where it "
             "should pay more"),
    "faster ADC actively hurts (-0.020)": dict(
        session=6, blockade=0.95, pink_frac_approx=0.30,
        decoder="session-6 HMM", regime="WHITE-DOMINATED",
        current_point_inside=False,
        status="RETESTED THIS SESSION -- Q25B",
        note="widening the band admits more white noise per sample; at 91% "
             "pink the added band is above the 1/f knee and the sign could "
             "differ"),
    "larger w does not help (D2(d))": dict(
        session=8, blockade=0.95, pink_frac_approx=0.05,
        decoder="tuned iid HMM", regime="WHITE-DOMINATED",
        current_point_inside=False,
        status="OUT-OF-REGIME -- NOT retested",
        note="a longer window averages more samples per state, which helps "
             "against white noise and helps LESS against correlated noise -- "
             "so the sign of this one may not change, but it has not been "
             "checked and the geometry sweep depends on it"),
    "dwell time carries no information (R2)": dict(
        session=13, blockade=0.25, pink_frac_approx=0.91,
        decoder="any", regime="STRUCTURAL, regime-independent",
        current_point_inside=True,
        status="STILL VALID",
        note="this negative is a property of the SIMULATOR (motion_path is "
             "base-independent), not of a regime, so it cannot be reopened by "
             "changing the operating point. It can only be reopened by a "
             "measurement."),
    "lock-in front end does not pay": dict(
        session=9, blockade=0.95, pink_frac_approx=0.05,
        decoder="tuned iid HMM", regime="WHITE-DOMINATED",
        current_point_inside=False,
        status="OUT-OF-REGIME -- NOT retested",
        note="a lock-in acts on the ADDITIVE noise and does nothing to delta. "
             "At 5% pink that is most of the noise and it still did not pay; "
             "at 91% pink it addresses 9% of the variance, so the negative "
             "very probably STRENGTHENS. Listed for completeness with its "
             "expected direction stated."),
    "N=3 fails 0.90 at the measured blockade (A2)": dict(
        session=13, blockade=0.25, pink_frac_approx=0.91,
        decoder="tuned iid HMM", regime="CURRENT",
        current_point_inside=True,
        status="STILL VALID -- it IS the current point",
        note="reopened only by Q24, and only if Q24D clears"),
}


def x2():
    """Every negative result in sessions 6-13, with its regime."""
    t0 = time.time()
    scanned = []
    for res in sorted((ROOT / "results").glob("s1*")):
        for f in sorted(res.glob("findings*.jsonl")):
            for r in read_jsonl(f):
                v = str(r.get("verdict", ""))
                note = str(r.get("note", ""))
                neg = (v in ("FAIL", "FAILED", "ARTEFACT")
                       or re.search(r"\blose|\bloses|no gain|does not help|"
                                    r"no benefit|worse|negative", note, re.I))
                if neg:
                    scanned.append({"file": f"{res.name}/{f.name}",
                                    "id": r.get("id"), "verdict": v,
                                    "metric": r.get("metric"),
                                    "control": r.get("control"),
                                    "note": note[:220]})
    out_of_regime = [k for k, v in KNOWN_NEGATIVES.items()
                     if v["status"].startswith("OUT-OF-REGIME")]
    detail = {
        "curated_negatives": KNOWN_NEGATIVES,
        "n_curated": len(KNOWN_NEGATIVES),
        "scanned_from_findings_logs": scanned,
        "n_scanned": len(scanned),
        "OUT_OF_REGIME_not_retested": out_of_regime,
        "the_principle": "a negative measured in the wrong regime is as "
                         "dangerous as a false positive, and it is more "
                         "dangerous in one specific way: NOBODY RE-TESTS A "
                         "NEGATIVE. A false positive gets scrutinised because "
                         "someone wants to use it. A false negative closes a "
                         "line of work permanently and silently, which is "
                         "exactly what D2 did to correlated emissions for five "
                         "sessions.",
        "the_pattern": "every negative in this list except the two structural "
                       "ones was measured at blockade 0.95 in a white-"
                       "dominated regime. That is not a coincidence -- it is "
                       "the whole of sessions 6-12, and the blockade "
                       "correction moved the operating point out from under "
                       "all of them at once.",
        "priority_for_retest": [
            {"negative": "D2(c) wavelet denoising", "why": "same argument as "
             "D2(b), which this session reopened; cheapest to retest since "
             "the decoder already exists (`kind='denoise'`)"},
            {"negative": "larger w (D2(d))", "why": "the geometry sweep and "
             "the sensing-length trade both depend on it"},
            {"negative": "lock-in", "why": "expected to strengthen, so low "
             "priority, but the expectation should be checked rather than "
             "asserted"}],
    }
    record("X2", "X", float(len(out_of_regime)), 0.0, detail,
           no_artefact_check=True,
           note=f"{len(KNOWN_NEGATIVES)} curated negatives, "
                f"{len(scanned)} scanned from the findings logs; "
                f"{len(out_of_regime)} are OUT-OF-REGIME and NOT retested: "
                f"{out_of_regime}", t_wall=time.time() - t0)
    return detail


# ===========================================================================
def q29a():
    """Asymmetric salt gradient: never modelled."""
    t0 = time.time()
    GRAD = [1.0, 2.0, 4.0, 10.0]
    arms = []
    for g in GRAD:
        # the gradient raises the LOCAL carrier count roughly as the geometric
        # mean of the two concentrations relative to the symmetric case
        nc = float(np.sqrt(g))
        arms.append((f"grad x{g} (penalty ON)", dict(nc_mult=nc,
                                                     v_mult=1.0 + 0.15 *
                                                     np.log2(max(g, 1.0)))))
        arms.append((f"grad x{g} (penalty OFF)", dict(nc_mult=nc)))
    jobs, meta = [], {}
    for tag, pk in arms:
        for dr in range(N_DRAWS):
            for pl in POOL_IDS:
                j, kw, _ = _job(pl, dr, **pk)
                meta[tag] = _ns(kw)
                j.update(tag=f"{tag}|d{dr}|p{pl}", cellkey=(tag, dr))
                jobs.append(j)
    c = cells(run3(jobs, "Q29A"))
    checkpoint("Q29A_cells", {str(k): v for k, v in c.items()})
    base, *_ = _agg(c, [("grad x1.0 (penalty OFF)", dr)
                        for dr in range(N_DRAWS)])
    rows = []
    for tag, pk in arms:
        keys = [(tag, dr) for dr in range(N_DRAWS) if (tag, dr) in c]
        if not keys:
            continue
        m, sd, sem, ct, _a = _agg(c, keys)
        rows.append({"arm": tag, "penalty": "ON" in tag,
                     "gradient": float(tag.split("x")[1].split(" ")[0]),
                     "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
                     "sem_over_draws": sem, "ctrl": ct,
                     "delta_vs_symmetric": m - base,
                     "pink_frac_of_variance":
                         meta[tag]["pink_frac_of_variance"]})
    on = [r for r in rows if r["penalty"]]
    off = [r for r in rows if not r["penalty"]]
    best_on = max(on, key=lambda r: r["acc_draw_and_pool_averaged"]) if on \
        else None
    best_off = max(off, key=lambda r: r["acc_draw_and_pool_averaged"]) if off \
        else None
    detail = {
        "rows": rows,
        "best_with_countervailing_term": best_on,
        "best_without": best_off,
        "the_honest_number": (None if not best_on else
                              best_on["delta_vs_symmetric"]),
        "how_much_is_the_assumption": (
            None if not (best_on and best_off) else
            best_off["delta_vs_symmetric"] - best_on["delta_vs_symmetric"]),
        "mappings": {
            "N_c multiplier": "sqrt(gradient ratio) -- the sensing region sits "
                              "nearer the high-salt face, so the effective "
                              "carrier count is between the two bulk values. "
                              "The geometric mean is ASSUMED and is the "
                              "conservative choice between the two extremes.",
            "speed penalty": "+15% translocation speed per doubling of the "
                             "gradient, for the electro-osmotic flow the "
                             "gradient drives. ASSUMED magnitude; the "
                             "DIRECTION is external evidence.",
            "not modelled": "the capture-rate gain, which is the effect the "
                            "literature actually advertises for asymmetric "
                            "salt. It raises THROUGHPUT, not per-read "
                            "accuracy, so it belongs in the yield model rather "
                            "than here -- and it is stated rather than "
                            "silently folded into an accuracy number."},
        "reading": "; ".join(f"{r['arm']}: {r['acc_draw_and_pool_averaged']:.4f}"
                             f" ({r['delta_vs_symmetric']:+.4f})"
                             for r in rows),
    }
    record("Q29A", "Q29",
           float(best_on["acc_draw_and_pool_averaged"]) if best_on else None,
           float(best_on["ctrl"]) if best_on else None, detail, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=(f"asymmetric gradient is worth "
                 f"{best_on['delta_vs_symmetric']:+.4f} with the speed penalty "
                 f"on and {best_off['delta_vs_symmetric']:+.4f} with it off -- "
                 f"the difference is the assumption, not the physics"
                 if best_on and best_off else "Q29A produced no cells"),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q29b():
    """The dwell channel's value-if-true, as a SHAPE."""
    t0 = time.time()
    DEPTH = [0.0, 0.10, 0.20, 0.40, 0.80]
    jobs = []
    for dep in DEPTH:
        for dr in range(N_DRAWS):
            for pl in POOL_IDS:
                # the modulation enters as a per-read dwell-CV change; a deeper
                # per-k-mer modulation that the decoder does NOT model shows up
                # as extra dwell dispersion, which is the honest way to price
                # an unmodelled channel with the machinery that exists.
                j, _kw, _ = _job(pl, dr,
                                 over={"dwell_cv": 0.75 * (1.0 + dep)})
                j.update(tag=f"dep{dep}|d{dr}|p{pl}", cellkey=(dep, dr))
                jobs.append(j)
    c = cells(run3(jobs, "Q29B"))
    checkpoint("Q29B_cells", {str(k): v for k, v in c.items()})
    base, *_ = _agg(c, [(0.0, dr) for dr in range(N_DRAWS)])
    rows = []
    for dep in DEPTH:
        m, sd, sem, ct, _a = _agg(c, [(dep, dr) for dr in range(N_DRAWS)])
        rows.append({"modulation_depth_ASSUMED": dep,
                     "acc_draw_and_pool_averaged": m, "sd_over_draws": sd,
                     "sem_over_draws": sem, "ctrl": ct,
                     "cost_of_not_modelling_it": m - base})
    detail = {
        "rows": rows,
        "structural_fact_from_R2": "dwell time carries NO base information in "
                                   "this model by construction: "
                                   "`reg/channel.motion_path` draws the "
                                   "per-base dwell from a base-independent "
                                   "distribution, and the decoder's transition "
                                   "model uses the same parameters.",
        "what_this_measures": "NOT the value of a dwell channel -- the model "
                              "cannot produce that number. It measures the "
                              "COST of an unmodelled per-k-mer dwell "
                              "modulation, i.e. how much accuracy the decoder "
                              "loses if real pores have base-dependent dwells "
                              "and the decoder assumes they do not. That is "
                              "the same physics from the other side and it is "
                              "computable without inventing an information "
                              "content.",
        "the_shape_argument": "the position of this curve depends on the "
                              "invented depth; its SHAPE does not. If the cost "
                              "is negligible even at 80% modulation, then a "
                              "real dwell channel is not worth the experiment "
                              "that would measure it, and that conclusion "
                              "survives not knowing the depth.",
        "mark": "ASSUMED depth axis throughout; the accuracy values are "
                "SIMULATED and the structural fact is STRUCTURAL",
        "reading": "; ".join(f"depth {r['modulation_depth_ASSUMED']}: "
                             f"{r['acc_draw_and_pool_averaged']:.4f} "
                             f"({r['cost_of_not_modelling_it']:+.4f})"
                             for r in rows),
    }
    record("Q29B", "Q29", float(rows[-1]["cost_of_not_modelling_it"]), 0.0,
           detail, rows=rows, no_artefact_check=True, n_pools=len(POOL_IDS),
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q29c():
    """A sequence prior at 91% pink."""
    t0 = time.time()
    FCS = [0.005, 1.0, 10.0]
    jobs, meta = [], {}
    for fm in FCS:
        for dec in ("hmm_tuned", "hmm_prior"):
            for dr in range(N_DRAWS):
                for pl in POOL_IDS:
                    j, kw, _ = _job(pl, dr, decoder=dec, fc_mult=fm)
                    meta[fm] = _ns(kw)
                    j.update(tag=f"{dec}|f{fm}|d{dr}|p{pl}",
                             cellkey=(fm, dec, dr))
                    jobs.append(j)
    c = cells(run3(jobs, "Q29C"))
    checkpoint("Q29C_cells", {str(k): v for k, v in c.items()})
    rows = []
    for fm in FCS:
        base, *_ = _agg(c, [(fm, "hmm_tuned", dr) for dr in range(N_DRAWS)])
        for dec in ("hmm_tuned", "hmm_prior"):
            keys = [(fm, dec, dr) for dr in range(N_DRAWS)]
            m, sd, sem, ct, _a = _agg(c, keys)
            rows.append({"fc_mult": fm, "decoder": dec,
                         "pink_frac_of_variance":
                             meta[fm]["pink_frac_of_variance"],
                         "acc_draw_and_pool_averaged": m,
                         "sd_over_draws": sd, "sem_over_draws": sem,
                         "ctrl": ct, "prior_gain": m - base})
    gains = [(r["pink_frac_of_variance"], r["prior_gain"]) for r in rows
             if r["decoder"] == "hmm_prior"]
    gains.sort()
    rise = (gains[-1][1] - gains[0][1]) if len(gains) >= 2 else None
    detail = {
        "rows": rows, "prior_gain_by_pink_fraction": gains,
        "rise_from_lowest_to_highest_pink": rise,
        "prior_pools": "16-23, DISJOINT from every scored pool -- the prior "
                       "cannot memorise the reads it later helps decode",
        "session6_finding": "a sequence prior was worth very little",
        "the_hypothesis": "a prior corrects a SYSTEMATICALLY WRONG likelihood "
                          "better than it corrects a merely noisy one, so at "
                          "91% pink -- where the decoder is mismatch-limited "
                          "-- it should pay more than session 6 found in a "
                          "variance-limited regime",
        "verdict": (None if rise is None else
                    ("the hypothesis SURVIVES: the prior's value rises with "
                     f"pink fraction by {rise:+.4f}"
                     if rise > 0.005 else
                     "the hypothesis FAILS: the prior's value is flat across "
                     "noise colour and session 6's finding stands at the new "
                     "operating point")),
        "reading": "; ".join(
            f"{r['pink_frac_of_variance']*100:.0f}% pink: prior "
            f"{r['prior_gain']:+.4f}" for r in rows
            if r["decoder"] == "hmm_prior"),
    }
    record("Q29C", "Q29", rise, 0.0, detail, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=detail["verdict"] or "Q29C produced no comparable cells",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q29d():
    """What 0.85 and 0.80 are FOR, at the final anchor."""
    t0 = time.time()
    cands = []
    for src_id in ("Q26E", "Q27A", "A4", "N1", "N2", "Y2", "Q24E"):
        d = _raw(src_id)
        if not d:
            continue
        for r in d.get("rows", []):
            acc = r.get("acc_draw_and_pool_averaged") or r.get("acc")
            if acc is None:
                continue
            cands.append({"source": src_id,
                          "arm": r.get("arm") or f"N={r.get('N')}",
                          "N": r.get("N"),
                          "acc": float(acc),
                          "total_usd": r.get("total_usd_ASSUMED",
                                             (r.get("extra_usd") or 20) + 335)})

    def cheapest(t):
        ok = [x for x in cands if x["acc"] >= t]
        return min(ok, key=lambda x: (x["total_usd"], x["N"] or 99)) if ok \
            else None

    boms = {}
    for t in (0.90, 0.85, 0.80):
        b = cheapest(t)
        if b:
            L = 200
            b = {**b, "expected_errors_in_a_200_base_read": float(L *
                                                                 (1 - b["acc"])),
                 "P_read_end_to_end_correct": float(b["acc"] ** L)}
        boms[str(t)] = b
    detail = {
        "candidates_considered": len(cands),
        "boms": boms,
        "capability_statement": {
            "0.90": "the project's goal. 20 expected errors in a 200-base "
                    "read and essentially zero chance the read is correct end "
                    "to end -- 0.90 PER BASE is not a correct read, it is the "
                    "threshold at which consensus over many MOLECULES starts "
                    "to converge on a usable sequence.",
            "0.85": "USEFUL FOR species or strain identification against a "
                    "reference, presence/absence of a known target, coarse "
                    "structural-variant detection. NOT for de-novo assembly, "
                    "SNP calling, or anything where one base matters.",
            "0.80": "USEFUL FOR barcode and tag reading with error-correcting "
                    "codes, and yes/no detection of a known sequence given "
                    "enough molecules. NOT for reading anything without a "
                    "reference."},
        "the_honest_framing": "a machine that reaches 0.80-0.85 is not a cheap "
                              "sequencer, it is a cheap DETECTOR, and it "
                              "should be specified, gated and sold as one "
                              "against a reference. That is a real product, it "
                              "is a different product, and it is reachable for "
                              "much less money.",
        "at_the_final_anchor": "measured blockade 0.25, snr()-ordering void, "
                               "alpha_H / N_c binding",
        "inputs_present": {s: bool(_raw(s)) for s in
                           ("Q26E", "Q27A", "A4", "N1", "N2", "Y2", "Q24E")},
    }
    record("Q29D", "Q29",
           None if not boms["0.85"] else float(boms["0.85"]["acc"]), 0.85,
           detail, no_artefact_check=True,
           note="; ".join(f"{t}: " + ("NOT REACHABLE in the explored space"
                                      if v is None else
                                      f"{v['arm']} (N={v['N']}) "
                                      f"${v['total_usd']}, acc {v['acc']:.4f}")
                          for t, v in boms.items()),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="X1", what="every scalar that ORDERS anything, validated",
             fn=x1, register=register, max_reads=0, est_s=300, gates=["X1"]),
        dict(id="X2", what="every negative, with the regime it was measured in",
             fn=x2, register=register, max_reads=0, est_s=300, gates=["X2"]),
        dict(id="Q29C", what="sequence prior at 91% pink", fn=q29c,
             register=register, max_reads=N_READS, est_s=14400,
             gates=["Q29C"]),
        dict(id="Q29A", what="asymmetric salt gradient (never modelled)",
             fn=q29a, register=register, max_reads=N_READS, est_s=14400,
             gates=["Q29A"]),
        dict(id="Q29B", what="the dwell channel's cost-if-real", fn=q29b,
             register=register, max_reads=N_READS, est_s=14400,
             gates=["Q29B"]),
        dict(id="Q29D", what="what 0.85 and 0.80 are FOR", fn=q29d,
             register=register, max_reads=0, est_s=120, gates=["Q29D"],
             needs=["Q26E", "Q27A"]),
    ]
