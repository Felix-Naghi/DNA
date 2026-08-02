"""Q56 -- WHAT THE CHEAP SOLID-STATE PORE ACTUALLY DELIVERS.

De-novo base resolution failed (Q54C). The device is not thereby worthless:
sessions 1-5 found coarse screening robust at 20-30% symbol error with no
co-registration, and a barcode you DESIGNED never needed base resolution at all.

  Q56P  COMPOSITION, measured rather than inferred. GC fraction and 3-mer
        profile error of the consensus against the target, at the realistic
        bracket endpoints, with coverage. A per-base accuracy curve cannot
        answer this: random confusion damages per-base accuracy without moving
        GC, and a biased basecaller destroys GC while leaving per-base accuracy
        untouched.
  Q56B  DESIGNED BARCODES, measured end-to-end: codebooks at three minimum edit
        distances, identification accuracy against codebook size, at read depth
        1 and with depth voting. This is the most likely surviving product and
        it has never been measured.
  Q56A  the TASK LADDER at the realistic endpoint, twelve rungs, each scored on
        the measurement that rung actually needs -- per-base for the sequencing
        rungs, GC error for composition, identification error for barcodes.
  Q56C  reference-guided resequencing, separately, with its historic 0.996
        figure, what it requires and which rungs it unlocks.
  Q56D  the highest rung that clears at the WORST realistic endpoint. That is
        what a cheap solid-state device can honestly be sold as.

EVERY NUMBER HERE IS AT THE CORRECTED SENSING LENGTH (L_eff = 2.4 nm MEASURED,
w = 7), because Q54A established that is where the device is. The legacy
L = 1.36 nm arm is carried on the barcode item only, as a comparison, so the
size of the correction is visible on the one rung that survives.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import s_b_of
from src.s13.cell56 import (codebook, gv_bound, jobs_barcode, jobs_profile,
                            run_barcode, run_profile, workers_for_w)
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record, verdict_vs_gate)
from src.s13.part_q49 import ss_bracket, ss_points
from src.s13.part_q54 import ARMS as Q54_ARMS
from src.s13.part_q54 import L_ASSUMED, L_MEASURED, W_PHYS_MEASURED, _at

POOLS = tuple(range(8))
DRAWS = tuple(range(8))
SITES = tuple(range(2))
PROFILE_COVERAGES = (1, 5, 20)
BARCODE_COVERAGES = (1, 5, 20)
BARCODE_LEN = 24
BARCODE_DISTS = (4, 6, 8)
BARCODE_SIZES = (4, 16, 64, 256)
N_WORDS_TESTED = 12

# ASSUMED thresholds for the two non-per-base rungs, stated on the row.
GC_TOL = 0.02          # |GC(consensus) - GC(target)| for composition profiling
KMER_COS = 0.90        # 3-mer profile cosine for family-level binning
BARCODE_ERR = 0.01     # identification error rate for barcode reading

LADDER56 = [
    dict(rung=1, task="contamination triage -- is there DNA here that is not "
                      "what I expect?",
         metric="per_base", need=0.65, depth=1,
         basis="a 200-base read at 65% identity still carries enough exact "
               "k-mers (k=11-15) to hit the right clade in a k-mer "
               "classifier; triage needs a yes/no on an unexpected clade.",
         mark="ASSUMED (Q46A)"),
    dict(rung=2, task="GC / composition profiling",
         metric="gc", need=GC_TOL, depth=5,
         basis="the deliverable is a GC fraction, not a sequence. The test is "
               "whether |GC(consensus) - GC(target)| stays inside 0.02, which "
               "is the resolution at which GC actually distinguishes "
               "organisms. MEASURED here rather than inferred from per-base "
               "accuracy, because the two are not the same failure.",
         mark="ASSUMED threshold; the ERROR is MEASURED (Q56P)"),
    dict(rung=3, task="family / genus-level binning by k-mer profile",
         metric="kmer", need=KMER_COS, depth=20,
         basis="coarse taxonomic binning uses composition rather than "
               "alignment. The test is the 3-mer profile cosine between "
               "consensus and target; 0.90 is the loosest value at which "
               "profile-based binning is not noise.",
         mark="ASSUMED threshold; the COSINE is MEASURED (Q56P)"),
    dict(rung=4, task="reading a DESIGNED barcode from a template you control",
         metric="barcode", need=BARCODE_ERR, depth=5,
         basis="nearest-codeword decoding against a codebook you designed. "
               "Needs no reference database, no assembly and no base "
               "resolution -- only that the codewords stay separated under "
               "the measured edit channel. MEASURED end-to-end in Q56B.",
         mark="ASSUMED threshold (1% mis-identification); the RATE is "
              "MEASURED"),
    dict(rung=5, task="foreign-insert / GMO detection -- is a known vector or "
                      "insert present?",
         metric="per_base", need=0.80, depth=3,
         basis="the query is KNOWN, so this is detection against a specific "
               "target rather than open classification.",
         mark="ASSUMED (Q46A)"),
    dict(rung=6, task="species ID against a reference database",
         metric="per_base", need=0.85, depth=3,
         basis="species assignment needs the read to align unambiguously to "
               "one reference rather than several.",
         mark="ASSUMED (Q46A)"),
    dict(rung=7, task="amplicon / primer verification",
         metric="per_base", need=0.90, depth=5,
         basis="the intended product is known and short; the test is whether "
               "the consensus matches it better than a mis-priming product.",
         mark="ASSUMED (Q46A)"),
    dict(rung=8, task="AMR gene presence / absence",
         metric="per_base", need=0.90, depth=8,
         basis="alignment to a curated reference set with an identity "
               "cut-off; presence/absence tolerates per-base error far better "
               "than point-mutation-mediated resistance.",
         mark="ASSUMED (Q46A)"),
    dict(rung=9, task="strain ID / sub-species typing",
         metric="per_base", need=0.98, depth=15,
         basis="strains differ by well under 1% of bases, so consensus error "
               "must be below the inter-strain distance.",
         mark="ASSUMED (Q46A)"),
    dict(rung=10, task="de-novo draft assembly",
         metric="per_base", need=0.99, depth=30,
         basis="an assembler needs overlaps detectable and the consensus "
               "usable downstream.",
         mark="ASSUMED (Q46A)"),
    dict(rung=11, task="single point-variant calling, de novo",
         metric="per_base", need=0.999, depth=30,
         basis="a variant caller must separate a real single-base difference "
               "from consensus error.",
         mark="ASSUMED (Q46A)"),
    dict(rung=12, task="methylation calling",
         metric=None, need=None, depth=None,
         basis="NOT ADDRESSABLE BY THIS MODEL AT ALL. Methylation needs a "
               "FIFTH symbol in the level table; this model has four bases "
               "and no modified-base state. No accuracy number on any curve "
               "can clear it, and that is an answer rather than a gap.",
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


def _realistic_points():
    """The REALISTIC endpoints: mid and high of the solid-state bracket.

    The brief asks for the realistic endpoint 'mid to high'. The low endpoint
    is still reported by Q54, and Q56D's headline is the worst of THESE two --
    not the worst of the whole bracket, which would be a different (and more
    pessimistic) question than the one asked.
    """
    pts, src = ss_points()
    return sorted(pts)[1:], src              # drop the low endpoint


def _pore(b, corrected=True):
    return (dict(boost=float(b), L=L_MEASURED, w=W_PHYS_MEASURED) if corrected
            else dict(boost=float(b), L=L_ASSUMED, w=4))


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q56P", ("none", None),
           "COMPOSITION is not per-base accuracy and cannot be read off a "
           "per-base curve: random confusion damages per-base accuracy without "
           "moving GC, and a biased basecaller destroys GC while leaving "
           "per-base accuracy untouched. Measure GC error and 3-mer profile "
           "similarity directly, at the realistic solid-state endpoints, at "
           "the CORRECTED sensing length.",
           "no gate on the run; Q56A applies the rung thresholds. Report "
           "|GC(consensus) - GC(target)|, the signed GC error, the 3-mer "
           "profile cosine and L1, and the consensus length ratio, at "
           "coverages 1, 5 and 20 at the mid and high bracket points, "
           "pool- and draw-averaged with the spread over draws. PREDICTION: "
           "GC error is dominated by a SIGNED bias rather than by scatter, "
           "because the level table's chosen contrast vector puts A and G on "
           "one side and C and T on the other.",
           {"accuracy": S13_MARKS["accuracy"],
            "composition": "MEASURED here end-to-end; the thresholds are "
                           "ASSUMED and stated on the rung",
            "sensing_length": S13_MARKS["effective_sensing_length"],
            "molecule_pool": S13_MARKS["molecule_pool"]})
    prereg("Q56B", ("none", None),
           "DESIGNED BARCODES. With sequences you control and a codebook "
           "matched to the measured error profile, identification is "
           "nearest-codeword decoding under an edit channel rather than "
           "sequencing. This never needed base resolution and is the most "
           "likely surviving product; it has never been measured.",
           "build codebooks of 24-base words at minimum Levenshtein distance "
           "4, 6 and 8 (no homopolymer above 2, GC in [0.4, 0.6]), read "
           "designed constructs end-to-end through the pore at the realistic "
           "bracket points, decode each read against the FULL codebook by "
           "edit distance, and report identification accuracy against codebook "
           "SIZE at depth 1 and under depth voting. The greedy codebook size "
           "is a LOWER bound and is reported as one, with a "
           "Gilbert-Varshamov-style bound beside it. The legacy L = 1.36 nm "
           "arm is carried as a comparison. PREDICTION: identification is far "
           "more robust than base calling -- a codebook of tens of words is "
           "readable at depth 5 even where per-base accuracy is ~0.5.",
           {"codebook": "DESIGNED here; construction is greedy and its size is "
                        "a LOWER bound",
            "decoding": "nearest-codeword by Levenshtein distance over the "
                        "whole construct, flanks included",
            "error_profile": "MEASURED end-to-end through the same pore, "
                             "simulator and decoder as every other item",
            "threshold": "1% mis-identification, ASSUMED"})
    prereg("Q56A", ("none", None),
           "The TASK LADDER at the realistic solid-state endpoints with free "
           "coverage: twelve rungs from contamination triage to point-variant "
           "calling, each scored on the measurement that rung actually needs.",
           "per-base rungs from Q54A's corrected-length curve; the composition "
           "rungs from Q56P's MEASURED GC error and 3-mer cosine; the barcode "
           "rung from Q56B's MEASURED identification rate. CLEARS / MARGINAL / "
           "FAILS per rung per endpoint on the +-2 sem rule, with the required "
           "coverage, and every threshold re-scored at +-0.02 (or +-50% for "
           "the composition and barcode tolerances) with the flipping rows "
           "named.",
           {"curve": "MEASURED (Q54A, corrected sensing length)",
            "composition": "MEASURED (Q56P)", "barcode": "MEASURED (Q56B)",
            "thresholds": "ASSUMED, re-scored, and named per row"})
    prereg("Q56C", ("none", None),
           "Reference-guided resequencing, separately, with its 0.996 figure: "
           "what it requires and which rungs it unlocks that de novo does not.",
           "read Q52E's measured reference-guided rows at the bracket, state "
           "the requirements as requirements rather than as a free "
           "improvement, name the rungs it unlocks over de novo, and restate "
           "the +0.063 de-novo leak that makes merging the two illegitimate. "
           "The historic 0.9957 is reported with its anchor named -- it was "
           "measured at a PROTEIN-class s_b and cannot be carried across.",
           {"reference_guided": "MEASURED (Q52E) at the solid-state bracket",
            "historic_figure": "MEASURED at the historic x3 anchor, which "
                               "Q49 places in the PROTEIN bracket",
            "leak": "MEASURED at +0.063 (Q34)"})
    prereg("Q56D", ("none", None),
           "The highest rung that clears at the WORST REALISTIC endpoint. That "
           "is what a cheap solid-state device can honestly be sold as.",
           "the worst of the two realistic endpoints, on the +-2 sem rule, "
           "with the required coverage, the threshold-robustness check, and an "
           "explicit statement of what the device is NOT. No rung is claimed "
           "on the best endpoint.",
           {"headline": "the WORST realistic endpoint, stated so it cannot be "
                        "quietly upgraded later"})


# ---------------------------------------------------------------------------
def _agg_profile(rows):
    if not rows:
        return {}
    def by_draw(key):
        o = {}
        for r in rows:
            o.setdefault(r["draw"], []).append(float(r[key]))
        return np.array([float(np.mean(v)) for v in o.values()])
    out = {}
    for key in ("gc_abs_error", "gc_signed_error", "kmer3_cosine",
                "kmer3_l1", "len_ratio", "single_read_acc"):
        d = by_draw(key)
        out[key] = float(np.mean([float(r[key]) for r in rows]))
        out[f"{key}_sem_over_draws"] = (float(d.std(ddof=1) / np.sqrt(d.size))
                                        if d.size > 1 else 0.0)
    out["n_cells"] = len(rows)
    out["gc_target_mean"] = float(np.mean([r["gc_target"] for r in rows]))
    return out


def q56p():
    """Composition, measured."""
    t0 = time.time()
    pts, src = _realistic_points()
    table = []
    for b in pts:
        for c in PROFILE_COVERAGES:
            jobs = jobs_profile(f"Q56P_b{b:g}_c{c}", _pore(b), c=int(c),
                                pools=POOLS, draws=DRAWS, sites=SITES)
            rows = run_profile(jobs, f"Q56P b={b:g} c={c}",
                               n_workers=workers_for_w(W_PHYS_MEASURED))
            a = _agg_profile(rows)
            table.append({"boost": float(b), "s_b": s_b_of(float(b)),
                          "endpoint": ("MID" if b == min(pts) else
                                       "HIGH (best)"),
                          "coverage": int(c), "L_eff_nm": L_MEASURED,
                          "w": W_PHYS_MEASURED, **a})
            checkpoint(f"Q56P_b{b:g}_c{c}", {"n": len(rows),
                                             "gc": a.get("gc_abs_error")})
            log(f"      [Q56P] boost {b:g} c={c} -> GC err "
                f"{a.get('gc_abs_error', float('nan')):.4f} (signed "
                f"{a.get('gc_signed_error', float('nan')):+.4f}), 3-mer cos "
                f"{a.get('kmer3_cosine', float('nan')):.4f}")
    best = min(table, key=lambda r: r["gc_abs_error"], default={})
    detail = {
        "realistic_points": pts, "bracket_source": src,
        "sensing_length_nm": L_MEASURED, "w": W_PHYS_MEASURED,
        "coverages": list(PROFILE_COVERAGES),
        "rows": table,
        "best_gc_error": best.get("gc_abs_error"),
        "gc_tolerance_for_the_rung": GC_TOL,
        "kmer_cosine_threshold": KMER_COS,
        "bias_vs_scatter": (
            "compare `gc_signed_error` with `gc_abs_error` on each row. If "
            "they are close, the error is a BIAS -- the basecaller "
            "systematically prefers one base pair -- and depth cannot remove "
            "it. If the signed error is near zero while the absolute error is "
            "not, it is scatter, and depth can."),
        "why_this_is_not_per_base_accuracy": (
            "GC counts C and G together. A basecaller that confuses C with G "
            "loses per-base accuracy and moves GC not at all; one with a "
            "standing bias from C toward A destroys GC at the same per-base "
            "accuracy. The two failures are independent, which is why this "
            "rung is measured rather than inferred from the accuracy curve."),
    }
    detail["reading"] = "; ".join(
        f"boost {r['boost']:g} c={r['coverage']}: |dGC| {r['gc_abs_error']:.4f} "
        f"(signed {r['gc_signed_error']:+.4f}, target GC "
        f"{r['gc_target_mean']:.3f}), 3-mer cos {r['kmer3_cosine']:.4f}, "
        f"len ratio {r['len_ratio']:.3f}" for r in table)
    record("Q56P", "Q56", best.get("gc_abs_error"), GC_TOL, detail,
           rows=table, no_artefact_check=True, note=detail["reading"],
           lower_is_better=True, t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q56b():
    """Designed barcodes, measured end-to-end."""
    t0 = time.time()
    pts, src = _realistic_points()
    b = max(pts)          # the realistic HIGH endpoint for the size sweep
    books = {}
    for dmin in BARCODE_DISTS:
        cw, info = codebook(max(BARCODE_SIZES), BARCODE_LEN, dmin,
                            seed=560001 + dmin)
        info["gv_lower_bound_hamming_proxy"] = gv_bound(BARCODE_LEN, dmin)
        books[dmin] = (cw, info)
        log(f"      [Q56B] codebook d>={dmin}: {info['n_achieved']} words in "
            f"{info['tries']} tries")

    table = []
    for dmin in BARCODE_DISTS:
        cw_full, info = books[dmin]
        for size in BARCODE_SIZES:
            if cw_full.shape[0] < size:
                continue
            cw = cw_full[:size]
            words = list(range(min(N_WORDS_TESTED, size)))
            for c in BARCODE_COVERAGES:
                for corrected in (True, False):
                    if not corrected and (dmin != BARCODE_DISTS[1]
                                          or size != BARCODE_SIZES[1]):
                        continue        # legacy arm only at one reference point
                    jobs = jobs_barcode(
                        f"Q56B_d{dmin}_n{size}_c{c}"
                        f"{'' if corrected else '_legacy'}",
                        _pore(b, corrected), cw, words, c=int(c), draws=DRAWS)
                    rows = run_barcode(
                        jobs, f"Q56B d{dmin} n{size} c={c}"
                              f"{'' if corrected else ' LEGACY'}",
                        n_workers=workers_for_w(W_PHYS_MEASURED if corrected
                                                else 4))
                    sr = float(np.mean([r["single_read_id_correct"]
                                        for r in rows]))
                    vt = float(np.mean([r["vote_correct"] for r in rows]))
                    per_draw = {}
                    for r in rows:
                        per_draw.setdefault(r["draw"], []).append(
                            r["vote_correct"])
                    dv = np.array([float(np.mean(v))
                                   for v in per_draw.values()])
                    table.append({
                        "min_dist": dmin, "codebook_size": size,
                        "coverage": int(c),
                        "arm": "corrected_L2.4_w7" if corrected
                               else "legacy_L1.36_w4",
                        "boost": float(b), "s_b": s_b_of(float(b)),
                        "single_read_id_accuracy": sr,
                        "vote_id_accuracy": vt,
                        "id_error_rate": float(1.0 - vt),
                        "sem_over_draws": (float(dv.std(ddof=1)
                                                 / np.sqrt(dv.size))
                                           if dv.size > 1 else 0.0),
                        "chance_level": float(1.0 / size),
                        "beats_chance_by": float(vt - 1.0 / size),
                        "mean_margin": float(np.mean([r["mean_margin"]
                                                      for r in rows])),
                        "base_accuracy_on_the_construct":
                            float(np.mean([r["single_read_base_acc"]
                                           for r in rows])),
                        "n_words_tested": len(words),
                        "n_cells": len(rows)})
                    checkpoint(f"Q56B_d{dmin}_n{size}_c{c}",
                               {"vote": vt, "single": sr})
                    log(f"      [Q56B] d>={dmin} n={size} c={c} "
                        f"{'corrected' if corrected else 'LEGACY'} -> vote "
                        f"{vt:.4f} (single-read {sr:.4f}, chance "
                        f"{1.0/size:.4f})")

    corr = [r for r in table if r["arm"] == "corrected_L2.4_w7"]
    clearing = [r for r in corr if r["id_error_rate"] <= BARCODE_ERR]
    biggest = max((r["codebook_size"] for r in clearing), default=None)
    at5 = [r for r in corr if r["coverage"] == 5]
    detail = {
        "measured_at_boost": b, "s_b": s_b_of(b), "bracket_source": src,
        "sensing_length_nm": L_MEASURED, "w": W_PHYS_MEASURED,
        "barcode_length": BARCODE_LEN,
        "codebooks": {str(d): books[d][1] for d in BARCODE_DISTS},
        "rows": table,
        "threshold_id_error": BARCODE_ERR,
        "largest_codebook_meeting_the_threshold": biggest,
        "configurations_meeting_the_threshold": [
            {k: r[k] for k in ("min_dist", "codebook_size", "coverage",
                               "id_error_rate")} for r in clearing],
        "how_many_distinguishable_barcodes": (
            f"{biggest} words of {BARCODE_LEN} bases at the measured error "
            f"profile, at the depth shown on the row" if biggest else
            "NONE of the codebook sizes measured reaches the 1% threshold at "
            "the realistic endpoint"),
        "the_ECC_argument": (
            "minimum edit distance is the error-correcting code. A codebook at "
            "distance d corrects floor((d-1)/2) edits per word, so the "
            "identification error falls steeply with d while the codebook size "
            "falls only polynomially -- which is why designed barcodes survive "
            "an error rate that destroys de-novo sequencing. The greedy "
            "construction here is a LOWER bound on how many words exist at "
            "each distance; a real code (a Varshamov-Tenengolts or a "
            "watermark code) would do better."),
        "why_this_is_the_surviving_product": (
            "it needs no reference database, no assembly, no co-registration "
            "and no base resolution -- only that codewords you chose stay "
            "separated under the measured channel. Every other rung on the "
            "ladder asks the device to read something it did not design."),
        "what_it_cannot_do": (
            "a barcode reader identifies SAMPLES, not sequences. It cannot "
            "tell you what is in an unknown sample, only which of the tagged "
            "things you put in is present. That is a real product (sample "
            "tracking, multiplexed assays, chain-of-custody) and it is not "
            "sequencing."),
    }
    detail["reading"] = "; ".join(
        f"d>={r['min_dist']} n={r['codebook_size']} c={r['coverage']} "
        f"{r['arm']}: vote {r['vote_id_accuracy']:.4f} (single "
        f"{r['single_read_id_accuracy']:.4f}, chance {r['chance_level']:.4f})"
        for r in table)
    best = max(at5, key=lambda r: r["vote_id_accuracy"], default={})
    record("Q56B", "Q56", best.get("vote_id_accuracy"),
           best.get("chance_level"), detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _per_base_curve(b):
    """coverage -> (acc, sem) at one boost, from Q54A's CORRECTED arm."""
    rows = [r for r in ((_raw("Q54A") or {}).get("rows") or [])
            if r.get("arm_name") == Q54_ARMS[1][0] and r.get("acc") is not None
            and abs(float(r["boost"]) - float(b)) < 1e-4]
    return {int(r["coverage"]): (float(r["acc"]),
                                 float(r.get("sem_over_draws") or 0.0))
            for r in rows}


def _at_depth(curve, depth):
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


def _verdict(acc, sem, need, lower_is_better=False):
    if acc is None or need is None:
        return "NOT RUN"
    m = (float(need) - float(acc)) if lower_is_better else (float(acc)
                                                            - float(need))
    s = max(float(sem), 1e-9)
    if m >= 2 * s:
        return "CLEARS"
    if m <= -2 * s:
        return "FAILS"
    return "MARGINAL"


def q56a():
    """The task ladder at the realistic endpoints."""
    t0 = time.time()
    pts, src = _realistic_points()
    prof = _raw("Q56P") or {}
    bar = _raw("Q56B") or {}
    per_endpoint = {}
    for b in pts:
        curve = _per_base_curve(b)
        prows = [r for r in (prof.get("rows") or [])
                 if abs(float(r["boost"]) - b) < 1e-4]
        rows = []
        for rung in LADDER56:
            if rung["metric"] is None:
                rows.append({**{k: rung[k] for k in ("rung", "task", "mark")},
                             "required": None, "required_depth": None,
                             "achieved": None, "verdict": "OUT OF SCOPE",
                             "why": rung["basis"][:200]})
                continue
            flips = []
            if rung["metric"] == "per_base":
                acc, sem, where = _at_depth(curve, rung["depth"])
                v = _verdict(acc, sem, rung["need"])
                for d in (-0.02, 0.02):
                    if _verdict(acc, sem, rung["need"] + d) != v:
                        flips.append(round(rung["need"] + d, 3))
            elif rung["metric"] in ("gc", "kmer"):
                pr = next((r for r in prows
                           if r["coverage"] >= rung["depth"]), None)
                pr = pr or (prows[-1] if prows else None)
                if pr is None:
                    acc, sem, where, v = None, None, "Q56P NOT RUN", "NOT RUN"
                elif rung["metric"] == "gc":
                    acc = pr["gc_abs_error"]
                    sem = pr.get("gc_abs_error_sem_over_draws", 0.0)
                    where = f"measured at coverage {pr['coverage']}"
                    v = _verdict(acc, sem, rung["need"], lower_is_better=True)
                    for f in (0.5, 1.5):
                        if _verdict(acc, sem, rung["need"] * f,
                                    lower_is_better=True) != v:
                            flips.append(round(rung["need"] * f, 4))
                else:
                    acc = pr["kmer3_cosine"]
                    sem = pr.get("kmer3_cosine_sem_over_draws", 0.0)
                    where = f"measured at coverage {pr['coverage']}"
                    v = _verdict(acc, sem, rung["need"])
                    for f in (-0.05, 0.05):
                        if _verdict(acc, sem, rung["need"] + f) != v:
                            flips.append(round(rung["need"] + f, 3))
            else:
                brows = [r for r in (bar.get("rows") or [])
                         if r.get("arm") == "corrected_L2.4_w7"
                         and r["coverage"] >= rung["depth"]]
                br = (min(brows, key=lambda r: r["id_error_rate"])
                      if brows else None)
                if br is None:
                    acc, sem, where, v = None, None, "Q56B NOT RUN", "NOT RUN"
                else:
                    acc = br["id_error_rate"]
                    sem = br.get("sem_over_draws", 0.0)
                    where = (f"measured at coverage {br['coverage']}, "
                             f"codebook {br['codebook_size']}, min edit "
                             f"distance {br['min_dist']}")
                    v = _verdict(acc, sem, rung["need"], lower_is_better=True)
                    for f in (0.5, 2.0):
                        if _verdict(acc, sem, rung["need"] * f,
                                    lower_is_better=True) != v:
                            flips.append(round(rung["need"] * f, 4))
            rows.append({
                "rung": rung["rung"], "task": rung["task"],
                "metric": rung["metric"], "required": rung["need"],
                "required_depth": rung["depth"], "achieved": acc, "sem": sem,
                "measured_at": where, "verdict": v,
                "verdict_flips_if_threshold_moves": flips or None,
                "mark": rung["mark"]})
        clears = [r for r in rows if r["verdict"] == "CLEARS"]
        per_endpoint[f"{b:g}"] = {
            "boost": float(b), "s_b": s_b_of(float(b)),
            "endpoint": "MID (worst realistic)" if b == min(pts)
                        else "HIGH (best)",
            "rows": rows,
            "highest_rung_clearing": (max(r["rung"] for r in clears)
                                      if clears else None),
            "highest_task_clearing": (max(clears,
                                          key=lambda r: r["rung"])["task"]
                                      if clears else None),
            "n_clears": len(clears),
            "n_marginal": sum(1 for r in rows if r["verdict"] == "MARGINAL"),
            "n_fails": sum(1 for r in rows if r["verdict"] == "FAILS")}
    worst = per_endpoint.get(f"{min(pts):g}", {})
    best = per_endpoint.get(f"{max(pts):g}", {})
    detail = {
        "realistic_points": pts, "bracket_source": src,
        "why_mid_to_high": (
            "the brief asks for the REALISTIC endpoint, mid to high. The low "
            "endpoint is still measured and reported by Q54; excluding it here "
            "is a stated choice and not an omission."),
        "sensing_length_nm": L_MEASURED, "w": W_PHYS_MEASURED,
        "per_endpoint": per_endpoint,
        "ladder": LADDER56,
        "highest_at_worst_realistic": worst.get("highest_rung_clearing"),
        "highest_at_best": best.get("highest_rung_clearing"),
        "coverage_is_free": (
            "MEASURED in Q34D at -0.0017 +- 0.0018, so every rung is scored at "
            "the shallowest MEASURED coverage meeting its required depth "
            "rather than at depth 1."),
        "thresholds_are_ASSUMED": (
            "every `required` on this ladder is a chosen number. Each verdict "
            "is re-scored with the threshold moved (+-0.02 for accuracies, "
            "x0.5/x1.5 for the GC tolerance, x0.5/x2 for the barcode error) "
            "and the flipping rows are named. A ladder whose headline rung "
            "flips under that shift is not a usable ladder."),
    }
    detail["reading"] = "; ".join(
        f"{ep['endpoint']}: highest clearing rung "
        f"{ep['highest_rung_clearing']} ({ep['n_clears']} clear, "
        f"{ep['n_marginal']} marginal, {ep['n_fails']} fail)"
        for ep in per_endpoint.values())
    record("Q56A", "Q56",
           float(worst.get("highest_rung_clearing") or 0),
           float(best.get("highest_rung_clearing") or 0), detail,
           rows=(worst.get("rows") or []), no_artefact_check=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q56c():
    """Reference-guided resequencing, separately."""
    t0 = time.time()
    q52e = _raw("Q52E") or {}
    rows = q52e.get("rows") or []
    pts, src = _realistic_points()
    unlocked = []
    for b in pts:
        rs = [r for r in rows if abs(float(r["boost"]) - b) < 1e-4]
        if not rs:
            continue
        deep = max(rs, key=lambda r: r["coverage"])
        acc, sem = float(deep["acc"]), float(deep.get("sem_over_draws") or 0.0)
        ref_rungs = [r["rung"] for r in LADDER56
                     if r["metric"] == "per_base"
                     and r["depth"] <= deep["coverage"]
                     and _verdict(acc, sem, r["need"]) == "CLEARS"]
        dn = _per_base_curve(b)
        dn_acc, dn_sem, _w = _at_depth(dn, deep["coverage"])
        dn_rungs = [r["rung"] for r in LADDER56
                    if r["metric"] == "per_base"
                    and r["depth"] <= deep["coverage"]
                    and _verdict(dn_acc, dn_sem, r["need"]) == "CLEARS"]
        unlocked.append({
            "boost": float(b), "coverage": deep["coverage"],
            "refguided_accuracy": acc,
            "denovo_accuracy_at_the_same_depth": dn_acc,
            "lift": (None if dn_acc is None else float(acc - dn_acc)),
            "refguided_highest_rung": max(ref_rungs) if ref_rungs else None,
            "denovo_highest_rung": max(dn_rungs) if dn_rungs else None,
            "rungs_unlocked": [r for r in ref_rungs if r not in dn_rungs]})
    detail = {
        "source": "Q52E (MEASURED at the solid-state bracket)",
        "realistic_points": pts, "bracket_source": src,
        "rows": rows, "unlocked": unlocked,
        "what_it_REQUIRES": q52e.get("what_it_REQUIRES"),
        "the_historic_figure": q52e.get("the_historic_figure"),
        "the_de_novo_leak": (
            "+0.063 MEASURED (Q34). The reference pins the consensus LENGTH "
            "and repairs homopolymer miscounts, i.e. the reference does some "
            "of the work the pore did not. That is why this number is never "
            "merged into a de-novo figure."),
        "the_honest_framing": (
            "reference-guided resequencing is a legitimate product and the "
            "strongest thing this device does on genome DNA. It answers 'is "
            "this the sequence I expect, and where does it differ' -- which is "
            "the amplicon, GMO and AMR-presence family of questions -- and it "
            "cannot discover anything novel."),
        "note_on_the_corrected_length": (
            "Q52E was measured at the ASSUMED L = 1.36 nm. Q54A corrects the "
            "sensing length, and the reference-guided arm was NOT re-run at "
            "the corrected length in this session. Its numbers are therefore "
            "OPTIMISTIC by roughly the size of Q54A's correction, and are "
            "flagged as such rather than quietly carried."),
    }
    detail["reading"] = "; ".join(
        f"boost {u['boost']:g} c={u['coverage']}: ref-guided "
        f"{u['refguided_accuracy']:.4f} vs de-novo "
        f"{'-' if u['denovo_accuracy_at_the_same_depth'] is None else format(u['denovo_accuracy_at_the_same_depth'], '.4f')}, "
        f"rungs unlocked {u['rungs_unlocked']}" for u in unlocked) or \
        "NOT RUN: Q52E has no rows on disk."
    m = max((u["refguided_accuracy"] for u in unlocked), default=None)
    d = max((u["denovo_accuracy_at_the_same_depth"] or 0.0
             for u in unlocked), default=None)
    record("Q56C", "Q56", m, d, detail, rows=unlocked,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q56d():
    """The headline: the highest rung clearing at the worst realistic point."""
    t0 = time.time()
    a = _raw("Q56A") or {}
    pts, src = _realistic_points()
    worst = (a.get("per_endpoint") or {}).get(f"{min(pts):g}", {})
    best = (a.get("per_endpoint") or {}).get(f"{max(pts):g}", {})
    rows = worst.get("rows") or []
    clearing = [r for r in rows if r["verdict"] == "CLEARS"]
    marginal = [r for r in rows if r["verdict"] == "MARGINAL"]
    top = max(clearing, key=lambda r: r["rung"], default=None)
    fragile = [r["rung"] for r in clearing
               if r.get("verdict_flips_if_threshold_moves")]
    detail = {
        "realistic_points": pts, "bracket_source": src,
        "worst_realistic_endpoint": worst.get("endpoint"),
        "highest_rung_clearing": worst.get("highest_rung_clearing"),
        "highest_task_clearing": worst.get("highest_task_clearing"),
        "all_clearing_rungs": [{"rung": r["rung"], "task": r["task"],
                                "achieved": r["achieved"],
                                "required": r["required"],
                                "depth": r["required_depth"],
                                "measured_at": r["measured_at"]}
                               for r in clearing],
        "marginal_rungs": [r["rung"] for r in marginal],
        "clearing_rungs_that_flip_under_the_threshold_shift": fragile,
        "at_the_best_endpoint_for_comparison": best.get(
            "highest_rung_clearing"),
        "WHAT_IT_CAN_HONESTLY_BE_SOLD_AS": (
            (top["task"] if top else "NOTHING ON THE LADDER CLEARS") +
            (f" -- at coverage {top['required_depth']}, "
             f"{top['measured_at']}." if top else ".")),
        "WHAT_IT_IS_NOT": (
            "not a sequencer. It does not do de-novo base resolution (Q54C), "
            "de-novo assembly, variant calling, strain typing or methylation. "
            "Any claim above the rung named here is a claim the measurements "
            "in this session contradict."),
        "the_caveat_that_travels_with_it": (
            "every number behind this verdict assumes the live spec's "
            "kinetics, which Q59A shows are a MOTOR's: 1000 bases/s with "
            "regularised dwells. The BOM has no motor. Q59B measured that "
            "unbraked transit at 1e4 bases/s already costs ~0.12 of accuracy "
            "and at 1e5 lands on the control. Whatever rung clears here "
            "clears ON THAT ASSUMPTION, and the assumption has never been "
            "bought."),
    }
    detail["reading"] = (
        f"At the WORST REALISTIC endpoint (boost {min(pts):g}, s_b "
        f"{s_b_of(min(pts)):.4f}, corrected sensing length) the highest "
        f"clearing rung is {worst.get('highest_rung_clearing')} -- "
        f"{worst.get('highest_task_clearing') or 'NOTHING ON THE LADDER'}. "
        f"{len(clearing)} rungs clear, {len(marginal)} are marginal. At the "
        f"best endpoint the highest is {best.get('highest_rung_clearing')}.")
    record("Q56D", "Q56",
           float(worst.get("highest_rung_clearing") or 0),
           float(best.get("highest_rung_clearing") or 0), detail,
           rows=clearing, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q56P", what="COMPOSITION measured: GC error and 3-mer "
                             "profile at the realistic endpoints",
             fn=q56p, register=register, max_reads=20, est_s=10800,
             gates=["Q56P"], needs=["Q49B"]),
        dict(id="Q56B", what="DESIGNED BARCODES measured end-to-end: "
                             "identification vs codebook size",
             fn=q56b, register=register, max_reads=20, est_s=14400,
             gates=["Q56B"], needs=["Q49B"]),
        dict(id="Q56A", what="the twelve-rung task ladder at the realistic "
                             "endpoints, each rung on its own metric",
             fn=q56a, register=register, max_reads=0, est_s=180,
             gates=["Q56A"], needs=["Q54A", "Q56P", "Q56B"]),
        dict(id="Q56C", what="reference-guided resequencing, separately",
             fn=q56c, register=register, max_reads=0, est_s=180,
             gates=["Q56C"], needs=["Q54A"]),
        dict(id="Q56D", what="the highest rung clearing at the WORST "
                             "REALISTIC endpoint",
             fn=q56d, register=register, max_reads=0, est_s=180,
             gates=["Q56D"], needs=["Q56A"]),
    ]
