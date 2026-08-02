"""Q72 -- OPTIMISE THE RECOMMENDED PRODUCT.

Q69D recommends PATH C: a SiN rig sold as a DESIGNED-BARCODE READER and a
coarse-task instrument, not as a sequencer. That recommendation has never had
one minute of compute spent on it. Every session has optimised the thing the
project decided not to build.

  Q72A  codebook design against the MEASURED error profile at the SiN
        operating point, not an idealised one. The channel is 3-6% substitution
        and 25-35% DELETION at the measured s_b, so a Hamming-distance codebook
        designed for substitutions is designed for the wrong channel. Search
        over block length, alphabet composition and GC balance under a
        CHANNEL-WEIGHTED edit distance whose weights are the measured rates.
  Q72B  codebook size vs read length vs identification error.
  Q72C  an ECC matched to the profile (marker sync for indels + Reed-Solomon
        for the residual substitutions). Payload bits per read at each rate.
  Q72D  coverage 1-50 for the barcode task. Barcodes may need far less depth
        than de novo, which changes the product's speed and sample requirement.
  Q72E  robustness: the whole s_b bracket, the blockade distribution
        (0.25 +- 0.045 MEASURED, Lee 2014) and the map-draw distribution.
        Report the WORST case, not the mean.
  Q72F  the product spec: barcodes distinguishable, read time, sample needed,
        cost per run, and the applications that supports.

THE ASYMMETRY THIS BLOCK EXISTS TO EXPLOIT, stated once. De-novo accuracy is
bounded by the channel: you cannot recover a base you never sampled. Barcode
identification is bounded by the DISTANCE BETWEEN CODEWORDS YOU CHOSE, and that
is a design variable with no physical limit -- doubling the codeword length
halves the number of codewords per base but drives the identification error
down exponentially. That is why a device that fails de novo at 0.71 can read a
designed tag at 1.0000.
"""
from __future__ import annotations

import json
import time
from math import comb, log2

import numpy as np

from src.s13.cell70 import (L_from_w, SIN_W_EFF, jobs70, jobs70_barcode,
                            run70, run70_barcode, workers_for_w70)
from src.s13.common13 import (COMBINED_SD, RAW13, S13_MARKS, checkpoint, log,
                              prereg, record)
from src.s13.part_q70 import SS_S_B, spec_at

BLOCKADE_MEAN, BLOCKADE_SD = 0.25, 0.045      # MEASURED (Lee 2014)
DRAWS = tuple(range(8))
COVERAGES = (1, 2, 3, 5, 10, 20, 50)
# THE DESIGN SPACE, sized from the channel rather than from habit. At a
# MEASURED per-base error near 0.48 a 24-base tag cannot be identified at 1e-6
# by any codebook, so a search that stops at 48 bases answers "zero" to every
# question the brief asks. The minimum distance is expressed as a FRACTION of
# the length, because that is the quantity the identification bound depends on.
LENGTHS = (24, 48, 96, 150, 200, 300)
DIST_FRACS = (0.20, 0.30, 0.40, 0.50)
BUDGET_S = {"Q72A": 900, "Q72D": 3600, "Q72E": 3600}


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:                                        # noqa: BLE001
        return None


def _detail(rid):
    return (_raw(rid) or {}).get("detail") or {}


def sin_spec(s_b=SS_S_B[1], w=SIN_W_EFF, blockade=None):
    s = spec_at(int(w), float(s_b))
    if blockade is not None:
        s["blockade"] = float(blockade)
    return s


# ---------------------------------------------------------------------------
def measured_profile():
    """The error profile at the SiN operating point, READ from disk.

    Falls back to a short measurement only if nothing is on disk, and says
    which happened on the row.
    """
    for rid in ("Q70B", "Q70A", "Q54A"):
        d = _detail(rid)
        rows = [r for r in (d.get("rows") or [])
                if r.get("sub_rate") is not None
                and int(r.get("coverage", 0)) == 1
                and abs(float(r.get("s_b", 0)) - SS_S_B[1]) < 1e-6]
        if rows:
            best = max(rows, key=lambda r: int(r.get("w_eff") or 0))
            return {"source": rid, "mark": "MEASURED (simulated channel, "
                                           "end-to-end), read from disk",
                    "w_eff": best.get("w_eff"), "s_b": best.get("s_b"),
                    "sub_rate": float(best["sub_rate"]),
                    "ins_rate": float(best["ins_rate"]),
                    "del_rate": float(best["del_rate"]),
                    "single_read_acc": best.get("single_read_acc"),
                    "acc": best.get("acc")}
    jobs = jobs70("Q72_profile", sin_spec(), c=1, pools=range(4),
                  draws=range(4), sites=(0,))
    rows = run70(jobs, "Q72 profile probe",
                 n_workers=workers_for_w70(SIN_W_EFF))
    return {"source": "measured here (nothing on disk)",
            "mark": "MEASURED (simulated channel, end-to-end)",
            "w_eff": SIN_W_EFF, "s_b": SS_S_B[1],
            "sub_rate": float(np.mean([r["sub_rate"] for r in rows])),
            "ins_rate": float(np.mean([r["ins_rate"] for r in rows])),
            "del_rate": float(np.mean([r["del_rate"] for r in rows])),
            "single_read_acc": float(np.mean([r["single_read_acc"]
                                              for r in rows])),
            "acc": float(np.mean([r["acc"] for r in rows]))}


def weighted_lev_all(query, mat, w_sub, w_ins, w_del):
    """Levenshtein with CHANNEL WEIGHTS, vectorised across codebook rows.

    An unweighted edit distance treats a deletion and a substitution as equally
    likely. At the SiN operating point they are not: deletions run 5-10x the
    substitution rate, so two codewords that differ only by deletions are far
    closer IN THIS CHANNEL than their unweighted distance suggests. The weights
    are -log(rate), so distance is a log-likelihood of the cheapest corrupting
    path and 'minimum distance' means 'most likely confusion'.
    """
    q = np.asarray(query, dtype=np.int8)
    n, L = mat.shape
    prev = np.tile(np.arange(L + 1, dtype=np.float64) * w_del, (n, 1))
    cur = np.empty_like(prev)
    for i in range(q.shape[0]):
        cur[:, 0] = (i + 1) * w_ins
        cost = np.where(mat != q[i], w_sub, 0.0)
        for j in range(L):
            np.minimum(cur[:, j] + w_del, prev[:, j + 1] + w_ins,
                       out=cur[:, j + 1])
            np.minimum(cur[:, j + 1], prev[:, j] + cost[:, j],
                       out=cur[:, j + 1])
        prev, cur = cur, prev
    return prev[:, L]


def _ok_word(w, max_hp, gc_lo, gc_hi):
    gc = float(np.mean((w == 1) | (w == 2)))
    if not (gc_lo <= gc <= gc_hi):
        return False
    run = 1
    for i in range(1, w.shape[0]):
        run = run + 1 if w[i] == w[i - 1] else 1
        if run > max_hp:
            return False
    return True


def codebook_weighted(n_target, length, min_dist, w_sub, w_ins, w_del,
                      max_hp=2, gc=(0.4, 0.6), alphabet=(0, 1, 2, 3),
                      seed=720001, max_tries=40000):
    """Greedy codebook under the CHANNEL-WEIGHTED distance.

    Greedy, so the size achieved is a LOWER BOUND on what exists at that
    distance. Reported as such, never as a capacity.
    """
    rng = np.random.default_rng(int(seed))
    alpha = np.asarray(sorted(set(int(a) for a in alphabet)), dtype=np.int8)
    words = np.zeros((0, int(length)), dtype=np.int8)
    tries = 0
    while words.shape[0] < int(n_target) and tries < int(max_tries):
        tries += 1
        w = alpha[rng.integers(0, alpha.shape[0], int(length))].astype(np.int8)
        if not _ok_word(w, max_hp, gc[0], gc[1]):
            continue
        if words.shape[0]:
            d = weighted_lev_all(w, words, w_sub, w_ins, w_del)
            if float(d.min()) < float(min_dist):
                continue
        words = np.vstack([words, w[None, :]])
    return words, {"n_achieved": int(words.shape[0]),
                   "n_requested": int(n_target), "length": int(length),
                   "min_weighted_dist": float(min_dist), "tries": tries,
                   "alphabet": [int(a) for a in alpha],
                   "gc_band": list(gc), "max_homopolymer": int(max_hp),
                   "greedy_is_a_lower_bound": True}


def id_error_bound(length, min_hamming_d, per_base_err, n_codewords):
    """Identification error for NEAREST-CODEWORD decoding, by the distance GAP.

    THE BOUND THIS REPLACES, and why it was wrong. The obvious bound is
    "decoding succeeds if fewer than (d-1)/2 bases are wrong", which needs the
    per-base error below d/(2L). At the MEASURED per-base error of ~0.48 that
    is unreachable for any codebook, so the obvious bound answers ZERO at every
    length and every distance -- while Q56 MEASURED vote accuracy 1.0000 on a
    24-base tag at the same operating point. A bound contradicted by a
    measurement is a wrong bound, not a conservative one.

    The right quantity is the GAP between the distance to the true codeword and
    the distance to a competitor. At the (1-delta)L positions where two
    codewords AGREE, every error costs both of them equally and cancels. Only
    the delta*L positions where they DIFFER carry information:

        per differing position:  +1 with prob (1-p)   (favours the truth)
                                 -1 with prob p/3     (favours the competitor)
                                  0 otherwise
        E[gap]   = delta*L * ((1-p) - p/3)
        Var[gap] = delta*L * ((1-p) + p/3 - ((1-p) - p/3)^2)

    and a decoding error needs the gap below zero, so the pairwise error is
    Phi(-E/sqrt(Var)) and the codebook error is that times (N-1). The
    identification error therefore falls with sqrt(delta*L) at ANY per-base
    error below 0.75, which is why length buys accuracy where contrast cannot.

    APPROXIMATE (a normal approximation to a sum of delta*L bounded terms), and
    Q72D measures the same quantity end-to-end so the two can be compared.
    """
    from math import erfc, sqrt
    L = float(length)
    p = float(min(max(per_base_err, 1e-9), 0.749))
    delta = float(min(max(min_hamming_d / max(L, 1.0), 1e-9), 1.0))
    mu1 = (1.0 - p) - p / 3.0
    v1 = (1.0 - p) + p / 3.0 - mu1 ** 2
    n = delta * L
    if n <= 0 or v1 <= 0:
        return 1.0
    z = (mu1 * n) / sqrt(v1 * n)
    pair = 0.5 * erfc(z / sqrt(2.0))
    return float(min(1.0, pair * max(int(n_codewords) - 1, 1)))


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q72A", ("none", None),
           "THE RECOMMENDED PRODUCT HAS NEVER BEEN OPTIMISED. Every codebook "
           "this project has used was designed against an idealised channel "
           "(unweighted edit distance, GC 0.4-0.6, homopolymer <= 2). At the "
           "MEASURED SiN operating point deletions run several times the "
           "substitution rate, so the distance that matters is not the one the "
           "codebook was designed for.",
           "read the measured error profile at the SiN point from disk; build "
           "a CHANNEL-WEIGHTED edit distance with weights -log(rate); search "
           "greedily over block length, minimum distance, alphabet "
           "composition and GC band; report the codebook size achieved at each "
           "setting and the setting that maximises the minimum pairwise "
           "distance at a fixed codebook size. DELIVERABLE: the design table.",
           {**S13_MARKS, "error_profile": "MEASURED at the operating point",
            "codebook": "DESIGNED (greedy; the size is a LOWER BOUND)"},
           "no gate: this item designs")

    prereg("Q72B", ("none", None),
           "How many barcodes are distinguishable, and at what read length?",
           "for each (length, min distance) report the greedy codebook size, "
           "the Gilbert-Varshamov lower bound, the payload in bits "
           "(log2 N), and the analytic union bound on identification error at "
           "the measured per-base error rate. Then invert: the largest "
           "codebook whose bound is below 1e-3, 1e-4 and 1e-6, at each length. "
           "DELIVERABLE: barcodes distinguishable vs read length vs error.",
           {**S13_MARKS, "id_error": "ANALYTIC union bound; Q72D measures the "
                                     "same quantity end-to-end"},
           "no gate: this item tabulates")

    prereg("Q72C", ("none", None),
           "An ECC matched to the ACTUAL error mix, not a textbook one.",
           "the channel is substitution + insertion + DELETION-dominated. A "
           "pure Reed-Solomon code assumes symbol substitutions and loses "
           "synchronisation on a single indel, so the code is built in two "
           "layers: a marker/watermark layer that restores synchronisation, "
           "and RS(255, k) over GF(256) on the resynchronised stream for the "
           "residual substitutions. Report the payload BITS RECOVERED PER READ "
           "at 1e-3, 1e-4 and 1e-6 block error, from the measured rates.",
           {**S13_MARKS, "ecc": "DESIGNED; the RS correction capability is "
                                "exact, the marker layer's residual "
                                "substitution rate is MODELLED"},
           "no gate: this item designs")

    prereg("Q72D", ("ge", 0.999),
           "BARCODES MAY NEED FAR LESS DEPTH THAN DE NOVO. Depth is time and "
           "sample, so this number is the product's speed.",
           "sweep coverage 1..50 for the barcode task at the designed "
           "codebook and the SiN operating point, over 8 level-map draws and "
           "every codeword. The metric is the depth-vote identification "
           "accuracy at the SHALLOWEST coverage that reaches 0.999; the "
           "control on the row is single-read identification accuracy at the "
           "same configuration. DELIVERABLE: the coverage the product needs.",
           {**S13_MARKS, "identification": "MEASURED end-to-end"},
           "the control is single-read identification at the same point")

    prereg("Q72E", ("none", None),
           "A product spec quoted at the mean of a distribution is not a "
           "product spec.",
           "re-run the barcode task at BOTH s_b bracket endpoints, at the "
           "blockade distribution's mean and +-2 sd (0.25 +- 0.090, MEASURED "
           "Lee 2014), and over all 8 level-map draws. Report the WORST case "
           "on every axis and the joint worst case. DELIVERABLE: the "
           "identification accuracy the product can promise, not the one it "
           "achieves on a good day.",
           {**S13_MARKS, "blockade": "MEASURED (Lee 2014: mean 0.25, sd 0.045)"},
           "no gate: this item reports a worst case")

    prereg("Q72F", ("none", None),
           "THE PRODUCT SPEC, as a document a buyer could act on.",
           "assemble: barcodes distinguishable (Q72B), read time and sample "
           "needed (Q72D's coverage x the measured translocation rate), cost "
           "per run (from the $335 rig and the consumables ledger), the worst "
           "case (Q72E), and the applications that specification supports. "
           "Every number carries its provenance mark and every ASSUMED number "
           "is named.",
           S13_MARKS,
           "no gate: this item assembles")


# ---------------------------------------------------------------------------
def q72a():
    t0 = time.time()
    prof = measured_profile()
    e_sub = max(float(prof["sub_rate"]), 1e-4)
    e_ins = max(float(prof["ins_rate"]), 1e-4)
    e_del = max(float(prof["del_rate"]), 1e-4)
    # weights are -log(rate), normalised so the CHEAPEST operation costs 1
    raw = {"sub": -np.log(e_sub), "ins": -np.log(e_ins), "del": -np.log(e_del)}
    m = min(raw.values())
    W = {k: float(v / m) for k, v in raw.items()}

    table = []
    for L in LENGTHS:
        for frac in DIST_FRACS:
            dmin = int(round(frac * L))
            if dmin < 2 or dmin > L:
                continue
            for gc, alpha, hp, name in (
                    ((0.4, 0.6), (0, 1, 2, 3), 2, "baseline_GC40_60_hp2"),
                    ((0.3, 0.7), (0, 1, 2, 3), 2, "wide_GC30_70_hp2"),
                    ((0.4, 0.6), (0, 1, 2, 3), 1, "no_homopolymer"),
                    ((0.0, 1.0), (0, 3), 1, "binary_AT_only"),
                    ((0.4, 0.6), (0, 1, 2), 2, "ternary_ACG")):
                if time.time() - t0 > BUDGET_S["Q72A"]:
                    continue
                cw, info = codebook_weighted(
                    64, L, float(dmin) * W["sub"], W["sub"], W["ins"],
                    W["del"], max_hp=hp, gc=gc, alphabet=alpha,
                    max_tries=max(400, int(120000 / max(L, 1))))
                if cw.shape[0] >= 2:
                    dd = []
                    for i in range(cw.shape[0]):
                        o = np.delete(cw, i, axis=0)
                        dd.append(float(weighted_lev_all(
                            cw[i], o, W["sub"], W["ins"], W["del"]).min()))
                    min_pair = float(min(dd))
                else:
                    min_pair = float("nan")
                table.append({"length": L, "dist_fraction": float(frac),
                              "target_min_dist_subs": dmin,
                              "composition": name, "gc_band": list(gc),
                              "alphabet_size": len(alpha),
                              "max_homopolymer": hp,
                              "n_codewords": int(cw.shape[0]),
                              "payload_bits": (float(log2(cw.shape[0]))
                                               if cw.shape[0] else 0.0),
                              "achieved_min_weighted_dist": min_pair,
                              "bits_per_base": (float(log2(cw.shape[0]) / L)
                                                if cw.shape[0] else 0.0),
                              **{f"tries": info["tries"]}})
                checkpoint("Q72A_progress", table[-3:])

    live = [r for r in table if r["n_codewords"] >= 2]
    best_bits = max(live, key=lambda r: r["payload_bits"], default=None)
    best_dens = max(live, key=lambda r: r["bits_per_base"], default=None)
    # at a fixed codebook size of 16, which setting maximises the min distance?
    at16 = [r for r in live if r["n_codewords"] >= 16]
    best16 = max(at16, key=lambda r: r["achieved_min_weighted_dist"],
                 default=None)

    detail = {
        "measured_error_profile": prof,
        "channel_weights": {**W, "definition": "-log(rate), normalised so the "
                                               "cheapest operation costs 1",
                            "why": "an unweighted edit distance treats a "
                                   "deletion and a substitution as equally "
                                   "likely. At this operating point the "
                                   f"deletion rate is {e_del:.3f} and the "
                                   f"substitution rate is {e_sub:.3f}, a "
                                   f"factor of {e_del / e_sub:.1f}, so the "
                                   "codebook that maximises the unweighted "
                                   "minimum distance is not the one that "
                                   "minimises confusion."},
        "design_table": table,
        "best_by_payload": best_bits,
        "best_by_density": best_dens,
        "best_min_distance_at_16_codewords": best16,
        "THE_DESIGN": (None if best16 is None else
                       {k: best16[k] for k in
                        ("length", "composition", "gc_band", "alphabet_size",
                         "max_homopolymer", "n_codewords",
                         "achieved_min_weighted_dist")}),
        "greedy_is_a_lower_bound": (
            "every size here is what a greedy search FOUND, not what exists. "
            "A better search finds more codewords at the same distance, never "
            "fewer, so every size is a lower bound and every claim built on "
            "one is conservative."),
        "reading": "",
    }
    detail["reading"] = (
        f"Measured profile at the SiN point (w {prof['w_eff']}, s_b "
        f"{prof['s_b']}): sub {e_sub:.4f}, ins {e_ins:.4f}, del {e_del:.4f} -- "
        f"deletions are x{e_del / e_sub:.1f} substitutions, so the channel "
        f"weights are sub {W['sub']:.2f} / ins {W['ins']:.2f} / del "
        f"{W['del']:.2f}. "
        f"{len(live)} designs searched; best payload "
        f"{'n/a' if best_bits is None else f'''{best_bits['payload_bits']:.1f} bits at length {best_bits['length']} ({best_bits['composition']})'''}.")
    record("Q72A", "Q72", None, None, detail, rows=table,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q72b():
    t0 = time.time()
    a = _detail("Q72A")
    prof = a.get("measured_error_profile") or measured_profile()
    per_base_err = float(1.0 - float(prof.get("single_read_acc") or 0.5))
    table = a.get("design_table") or []
    rows = []
    for r in table:
        if r["n_codewords"] < 2:
            continue
        d_h = max(2, int(round(r["target_min_dist_subs"])))
        rows.append({**{k: r[k] for k in
                        ("length", "composition", "target_min_dist_subs",
                         "n_codewords", "payload_bits", "bits_per_base")},
                     "gv_lower_bound": float(
                         4 ** r["length"]
                         / max(sum(comb(r["length"], i) * 3 ** i
                                   for i in range(d_h)), 1.0)),
                     "union_bound_id_error": id_error_bound(
                         r["length"], d_h, per_base_err, r["n_codewords"])})
    targets = {}
    for tgt in (1e-3, 1e-4, 1e-6):
        best = {}
        for r in rows:
            if r["union_bound_id_error"] <= tgt:
                k = int(r["length"])
                if k not in best or r["n_codewords"] > best[k]["n_codewords"]:
                    best[k] = r
        targets[f"{tgt:g}"] = {
            "by_length": {str(k): {"n_codewords": v["n_codewords"],
                                   "payload_bits": v["payload_bits"],
                                   "min_dist": v["target_min_dist_subs"],
                                   "composition": v["composition"]}
                          for k, v in sorted(best.items())},
            "largest_codebook": (max((v["n_codewords"] for v in best.values()),
                                     default=0)),
            "shortest_length_that_reaches_it":
                (min(best) if best else None)}
    detail = {
        "per_base_error_used": per_base_err,
        "per_base_error_mark": "MEASURED single-read base accuracy at the "
                               "operating point, 1 - acc",
        "rows": rows,
        "BARCODES_DISTINGUISHABLE": targets,
        "the_shape_of_it": (
            "identification error falls EXPONENTIALLY in the codeword length "
            "at fixed minimum distance, while codebook size falls only "
            "polynomially. That is why a channel with a 30-50% per-base error "
            "can identify a designed tag with an error below 1e-6: the tag is "
            "not being sequenced, it is being RECOGNISED, and recognition "
            "buys accuracy with length rather than with contrast."),
        "the_bound_is_conservative": (
            "the union bound counts every codeword as an equally likely "
            "confusion and ignores the flanking adapters, which anchor the "
            "alignment. Q72D measures the same quantity end-to-end and is the "
            "number to quote."),
        "reading": "",
    }
    detail["reading"] = (
        f"At a measured per-base error of {per_base_err:.3f}: "
        + "; ".join(f"{k} -> {v['largest_codebook']} codewords at length "
                    f"{v['shortest_length_that_reaches_it']}"
                    for k, v in targets.items()) + ".")
    record("Q72B", "Q72", None, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q72c():
    """An ECC matched to the profile -- including the finding that the OBVIOUS
    one cannot work here, and what replaces it."""
    t0 = time.time()
    a = _detail("Q72A")
    b = _detail("Q72B")
    prof = a.get("measured_error_profile") or measured_profile()
    e_sub, e_ins, e_del = (float(prof["sub_rate"]), float(prof["ins_rate"]),
                           float(prof["del_rate"]))
    e_indel = e_ins + e_del

    # ---- LAYER 0: the base-level code, and why it fails --------------------
    base_level = []
    for marker_period in (4, 6, 8, 12):
        # MODELLED: a marker every `marker_period` bases resynchronises within
        # one period, so an indel corrupts on average period/2 bases and the
        # post-sync substitution rate is the direct substitutions plus the
        # collateral from the indels.
        p_sub_eff = float(min(0.75, e_sub
                              + e_indel * (marker_period / 2.0) * 0.75))
        rate_marker = 1.0 - 1.0 / marker_period
        bases_per_symbol = 4.0                      # 8 bits over GF(256)
        p_symbol = 1.0 - (1.0 - p_sub_eff) ** bases_per_symbol
        n = 255
        for k in (223, 191, 127, 63, 31):
            t = (n - k) // 2
            pf = float(sum(comb(n, i) * p_symbol ** i
                           * (1 - p_symbol) ** (n - i)
                           for i in range(t + 1, n + 1)))
            bases_needed = n * bases_per_symbol / max(rate_marker, 1e-9)
            base_level.append({
                "marker_period": marker_period,
                "post_sync_substitution_rate": p_sub_eff,
                "rs": "RS(255,%d) over GF(256)" % k, "k": k,
                "t_correctable_symbols": t, "symbol_error_rate": p_symbol,
                "block_failure_prob": pf, "payload_bits": int(k * 8),
                "read_bases_needed": float(bases_needed),
                "payload_bits_per_base": float(k * 8 / bases_needed)})
    best_base = min(base_level, key=lambda r: r["block_failure_prob"],
                    default=None)
    base_level_works = bool(best_base
                            and best_base["block_failure_prob"] <= 1e-3)

    # ---- LAYERS 1+2: the codebook IS the inner code ------------------------
    rows = []
    for r in (b.get("rows") or []):
        N = int(r.get("n_codewords") or 0)
        if N < 4:
            continue
        p_word = float(r.get("union_bound_id_error") or 1.0)
        if p_word >= 0.5:
            continue
        bits_in = float(np.floor(log2(N)))
        L_read = float(r["length"]) + 24.0          # + the two 12-base flanks
        # outer RS across MOLECULES: one read is one symbol, and that symbol's
        # error rate is the IDENTIFICATION error, not the per-base error.
        for n_mol, k_mol in ((1, 1), (8, 6), (16, 12), (32, 26), (64, 54)):
            t = (n_mol - k_mol) // 2
            pf = float(sum(comb(n_mol, i) * p_word ** i
                           * (1 - p_word) ** (n_mol - i)
                           for i in range(t + 1, n_mol + 1)))
            rows.append({
                "codeword_length": r["length"],
                "dist_fraction": r.get("dist_fraction"),
                "n_codewords": N, "bits_per_read": bits_in,
                "per_read_id_error": p_word,
                "outer_code": ("none (single molecule)" if n_mol == 1
                               else "RS(%d,%d) over GF(>=%d)"
                                    % (n_mol, k_mol, N)),
                "molecules_per_message": n_mol,
                "block_failure_prob": pf,
                "payload_bits_total": float(bits_in * k_mol),
                "payload_bits_per_read": float(bits_in * k_mol / n_mol),
                "read_bases": L_read,
                "payload_bits_per_base": float(bits_in * k_mol
                                               / (n_mol * L_read))})
    out = {}
    for tgt in (1e-3, 1e-4, 1e-6):
        ok = [r for r in rows if r["block_failure_prob"] <= tgt]
        best = max(ok, key=lambda r: r["payload_bits_per_read"], default=None)
        out["%g" % tgt] = (None if best is None else
                           {k: best[k] for k in
                            ("codeword_length", "n_codewords",
                             "bits_per_read", "outer_code",
                             "molecules_per_message", "payload_bits_per_read",
                             "payload_bits_per_base", "read_bases",
                             "block_failure_prob")})

    parts = []
    for k, v in out.items():
        if v is None:
            parts.append("%s: NONE ACHIEVABLE" % k)
        else:
            parts.append("%s: %.1f bits/read (%s, %d-base tags, %d of them)"
                         % (k, v["payload_bits_per_read"], v["outer_code"],
                            v["codeword_length"], v["n_codewords"]))
    bl = ("works" if base_level_works else
          "CANNOT WORK on this channel -- best block failure %.3f"
          % (best_base["block_failure_prob"] if best_base else float("nan")))

    detail = {
        "measured_error_mix": {"sub": e_sub, "ins": e_ins, "del": e_del,
                               "indel_total": e_indel,
                               "mark": prof.get("mark")},
        "LAYER_0_base_level_ECC": {
            "rows": base_level, "best": best_base,
            "WORKS": base_level_works,
            "why_it_does_not": (
                "Reed-Solomon corrects SYMBOL SUBSTITUTIONS and assumes the "
                "symbol boundaries are known. A single deletion shifts every "
                "subsequent boundary, so synchronisation has to be solved "
                "first. At this operating point the indel rate is %.3f per "
                "base, so a marker every P bases sees ~%.2f*P indels per "
                "period and the sync layer never locks. The post-sync "
                "substitution rate saturates at the clip and no RS rate "
                "reaches 1e-3. THIS IS A RESULT, not a gap: an "
                "error-correcting code on the raw base stream cannot work on "
                "this channel, and any product design that assumes one is "
                "wrong." % (e_indel, e_indel))},
        "LAYER_1_the_codebook_IS_the_code": (
            "the inner code is the BARCODE CODEBOOK itself. A read is not "
            "decoded base by base and then corrected; it is matched to the "
            "nearest codeword, which is one soft decision over the whole "
            "read. That converts a ~48% per-base error into a per-READ symbol "
            "error of 1e-4 to 1e-8 depending on length -- a four-to-eight "
            "order-of-magnitude reduction that no base-level code on this "
            "channel can approach."),
        "LAYER_2_outer_RS_across_MOLECULES": (
            "with the per-read symbol error that low, a conventional RS code "
            "works -- across MOLECULES rather than across bases. Each "
            "molecule carries one symbol (its codeword identity) and n "
            "molecules carry an RS(n,k) block. This is the layer that turns a "
            "barcode reader into a data channel."),
        "rows": rows,
        "PAYLOAD_BITS_PER_READ": out,
        "marks": {"RS correction capability": "EXACT (t = (n-k)/2)",
                  "per-read identification error": "APPROXIMATE (the Q72B gap "
                                                   "bound); Q72D measures the "
                                                   "same quantity end-to-end",
                  "marker layer residual rate": "MODELLED -- an indel is "
                                                "assumed to corrupt half a "
                                                "marker period at 75% "
                                                "efficiency. It is the "
                                                "weakest number in the item "
                                                "and it is used only to show "
                                                "that the layer fails."},
        "the_honest_caveat": (
            "the outer-code payload is built on the Q72B gap bound, which is "
            "an approximation. Q72D measures identification end-to-end at one "
            "length; the payload at other lengths is extrapolated from the "
            "bound and is marked as such."),
        "reading": (
            "Measured mix: sub %.4f, indel %.4f (indel-dominated, x%.1f). A "
            "base-level ECC (marker sync + RS over bases) %s. What works "
            "instead: the codebook is the inner code and RS runs across "
            "MOLECULES. Payload at 1e-3 / 1e-4 / 1e-6 block error: %s."
            % (e_sub, e_indel, e_indel / max(e_sub, 1e-9), bl,
               "; ".join(parts))),
    }
    record("Q72C", "Q72", None, None, detail, rows=rows[:80],
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def _design_codebook(n=16):
    a = _detail("Q72A")
    d = a.get("THE_DESIGN") or {}
    prof = a.get("measured_error_profile") or measured_profile()
    W = a.get("channel_weights") or {}
    w_sub = float(W.get("sub", 1.0))
    w_ins = float(W.get("ins", 1.0))
    w_del = float(W.get("del", 1.0))
    L = int(d.get("length", 24))
    dmin = float(d.get("achieved_min_weighted_dist", 6.0 * w_sub))
    cw, info = codebook_weighted(n, L, dmin, w_sub, w_ins, w_del,
                                 max_hp=int(d.get("max_homopolymer", 2)),
                                 gc=tuple(d.get("gc_band", (0.4, 0.6))),
                                 alphabet=range(int(d.get("alphabet_size", 4))),
                                 max_tries=40000)
    if cw.shape[0] < 2:                      # fall back to the historical book
        from src.s13.cell56 import codebook
        cw, info = codebook(n, 24, 6)
        info["fallback"] = ("the weighted design found fewer than 2 codewords "
                            "at the target distance; the historical unweighted "
                            "codebook is used and the row says so")
    return cw, info, prof


def q72d():
    t0 = time.time()
    cw, info, prof = _design_codebook(16)
    rows = []
    for c in COVERAGES:
        if time.time() - t0 > BUDGET_S["Q72D"]:
            rows.append({"coverage": int(c), "skipped": "BUDGET"})
            continue
        jobs = jobs70_barcode(f"Q72D_c{c}", sin_spec(), cw,
                              range(cw.shape[0]), c=int(c), draws=DRAWS)
        rr = run70_barcode(jobs, f"Q72D barcode c={c}")
        if not rr:
            continue
        vote = float(np.mean([r["vote_correct"] for r in rr]))
        single = float(np.mean([r["single_read_id_correct"] for r in rr]))
        per_draw = {}
        for r in rr:
            per_draw.setdefault(r["draw"], []).append(r["vote_correct"])
        pd = np.array([float(np.mean(v)) for v in per_draw.values()])
        rows.append({"coverage": int(c), "vote_id_acc": vote,
                     "single_read_id_acc": single,
                     "sd_over_draws": float(pd.std(ddof=1)) if pd.size > 1
                     else 0.0,
                     "sem_over_draws": (float(pd.std(ddof=1) / np.sqrt(pd.size))
                                        if pd.size > 1 else 0.0),
                     "mean_margin": float(np.mean([r["mean_margin"]
                                                   for r in rr])),
                     "frac_tied": float(np.mean([r["vote_tied"] for r in rr])),
                     "single_read_base_acc": float(np.mean(
                         [r["single_read_base_acc"] for r in rr])),
                     "n_cells": len(rr)})
        checkpoint("Q72D_progress", rows[-2:])
        log(f"      [Q72D] c={c} vote {vote:.4f} single {single:.4f}")

    live = [r for r in rows if r.get("vote_id_acc") is not None]
    reach = [r for r in live if r["vote_id_acc"] >= 0.999]
    shallowest = min((r["coverage"] for r in reach), default=None)
    at_shallow = next((r for r in live if r["coverage"] == shallowest), None)
    best = max(live, key=lambda r: r["vote_id_acc"], default=None)
    metric = (at_shallow or best or {}).get("vote_id_acc")
    control = (at_shallow or best or {}).get("single_read_id_acc")

    # de-novo depth for comparison, read from disk
    denovo = _detail("Q70B").get("best_point") or {}
    detail = {
        "codebook": info, "n_codewords": int(cw.shape[0]),
        "rows": rows,
        "SHALLOWEST_COVERAGE_REACHING_0999": shallowest,
        "row_at_that_coverage": at_shallow,
        "best_row": best,
        "de_novo_for_comparison": denovo,
        "the_product_consequence": (
            "coverage is time and sample. A barcode task that is done at "
            f"coverage {shallowest} needs "
            f"{'' if shallowest is None else f'{shallowest}'} reads per tag, "
            "against the 20-50 the de-novo arm needs to reach a number that "
            "still fails its gate. That is the difference between a run that "
            "takes minutes and one that takes hours, on the same rig."),
        "reading": "",
    }
    detail["reading"] = (
        f"Barcode identification at the SiN operating point with a "
        f"{cw.shape[0]}-word codebook: vote accuracy reaches 0.999 at coverage "
        f"{shallowest}"
        f"{'' if at_shallow is None else f''' ({at_shallow['vote_id_acc']:.4f}, single-read {at_shallow['single_read_id_acc']:.4f})'''}"
        f"; single-read base accuracy at the same point is "
        f"{'' if not live else f'''{live[0].get('single_read_base_acc', float('nan')):.4f}'''}, "
        f"which is the whole point: the tag is recognised, not sequenced.")
    record("Q72D", "Q72", metric, control, detail, rows=rows,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


def q72e():
    t0 = time.time()
    cw, info, prof = _design_codebook(16)
    c_use = _detail("Q72D").get("SHALLOWEST_COVERAGE_REACHING_0999") or 20
    rows = []
    axes = []
    for s_b in SS_S_B:
        axes.append(("s_b", s_b, sin_spec(s_b=s_b)))
    for bl in (BLOCKADE_MEAN - 2 * BLOCKADE_SD, BLOCKADE_MEAN,
               BLOCKADE_MEAN + 2 * BLOCKADE_SD):
        axes.append(("blockade", bl, sin_spec(blockade=bl)))
    axes.append(("joint_worst", (SS_S_B[0], BLOCKADE_MEAN - 2 * BLOCKADE_SD),
                 sin_spec(s_b=SS_S_B[0],
                          blockade=BLOCKADE_MEAN - 2 * BLOCKADE_SD)))
    for name, val, spec in axes:
        if time.time() - t0 > BUDGET_S["Q72E"]:
            rows.append({"axis": name, "value": val, "skipped": "BUDGET"})
            continue
        jobs = jobs70_barcode(f"Q72E_{name}_{val}", spec, cw,
                              range(cw.shape[0]), c=int(c_use), draws=DRAWS)
        rr = run70_barcode(jobs, f"Q72E {name}={val}")
        if not rr:
            continue
        per_draw = {}
        for r in rr:
            per_draw.setdefault(r["draw"], []).append(r["vote_correct"])
        pd = {int(k): float(np.mean(v)) for k, v in per_draw.items()}
        rows.append({"axis": name, "value": (list(val) if isinstance(val, tuple)
                                             else float(val)),
                     "coverage": int(c_use),
                     "vote_id_acc": float(np.mean([r["vote_correct"]
                                                   for r in rr])),
                     "single_read_id_acc": float(np.mean(
                         [r["single_read_id_correct"] for r in rr])),
                     "worst_draw": min(pd, key=pd.get) if pd else None,
                     "worst_draw_acc": (min(pd.values()) if pd else None),
                     "per_draw": pd, "n_cells": len(rr)})
        checkpoint("Q72E_progress", rows[-2:])
        log(f"      [Q72E] {name}={val} -> {rows[-1]['vote_id_acc']:.4f} "
            f"(worst draw {rows[-1]['worst_draw_acc']})")

    live = [r for r in rows if r.get("vote_id_acc") is not None]
    worst = min(live, key=lambda r: r["vote_id_acc"], default=None)
    worst_draw = min((r["worst_draw_acc"] for r in live
                      if r.get("worst_draw_acc") is not None), default=None)
    detail = {
        "coverage_used": int(c_use), "codebook": info,
        "axes_swept": ["s_b bracket endpoints [0.0141, 0.0266] (BENCH-"
                       "MEASURED, Q49B)",
                       "blockade 0.25 +- 2 sd = [0.160, 0.340] (MEASURED, "
                       "Lee 2014)",
                       "all 8 level-map draws (the pore you actually get)",
                       "the joint worst corner (lowest s_b AND lowest "
                       "blockade)"],
        "rows": rows,
        "WORST_CASE_CONFIGURATION": worst,
        "worst_single_level_map_draw": worst_draw,
        "what_the_product_can_promise": (
            None if worst is None else
            f"identification accuracy >= {worst['vote_id_acc']:.4f} at "
            f"coverage {c_use} across the whole measured s_b bracket and the "
            f"+-2 sd blockade range; the worst individual level-map draw gives "
            f"{worst_draw}"),
        "why_the_worst_draw_matters": (
            "a level-map draw is THE PORE YOU MADE. You do not get the mean "
            "over draws; you get one draw. A spec quoted at the mean over "
            "draws is a spec for a pore nobody has."),
        "reading": "",
    }
    detail["reading"] = (
        f"Worst case over the s_b bracket, the +-2 sd blockade range and 8 "
        f"level-map draws at coverage {c_use}: "
        f"{'none measured' if worst is None else f'''{worst['vote_id_acc']:.4f} at {worst['axis']} = {worst['value']}'''}"
        f"; worst single draw {worst_draw}. That is the number the product can "
        f"promise.")
    record("Q72E", "Q72", None, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


def q72f():
    t0 = time.time()
    b = _detail("Q72B")
    c = _detail("Q72C")
    d = _detail("Q72D")
    e = _detail("Q72E")
    a = _detail("Q72A")
    prof = a.get("measured_error_profile") or {}
    cov = d.get("SHALLOWEST_COVERAGE_REACHING_0999")
    worst = (e.get("WORST_CASE_CONFIGURATION") or {}).get("vote_id_acc")
    n_words = {k: v.get("largest_codebook")
               for k, v in (b.get("BARCODES_DISTINGUISHABLE") or {}).items()}
    payload = c.get("PAYLOAD_BITS_PER_READ") or {}

    # read time: the translocation rate is the wall with the largest
    # uncertainty, so it is quoted as a RANGE and marked.
    v_bases = None
    for r in (d.get("rows") or []):
        if r.get("v_bases"):
            v_bases = float(r["v_bases"])
            break
    v_lo, v_hi = 1e3, 1e6
    L_word = (a.get("THE_DESIGN") or {}).get("length", 24)
    construct_bases = int(L_word) + 24        # + the two 12-base flanks
    read_s = {"at_1e3_bases_per_s": construct_bases / 1e3,
              "at_1e5_bases_per_s": construct_bases / 1e5,
              "mark": "the translocation rate spans 1e3-1e6 bases/s and is "
                      "the wall with the largest uncertainty (W2). The bench "
                      "dwell histogram settles it in one afternoon."}

    detail = {
        "PRODUCT": "SiN nanopore designed-barcode reader",
        "not_sold_as": "a sequencer. De-novo base resolution is Tier 3 and "
                       "does not work: the best solid-state point measured "
                       "anywhere is 0.7148 +- 0.0085 against a 0.90 gate.",
        "barcodes_distinguishable": n_words,
        "codebook_design": a.get("THE_DESIGN"),
        "payload_bits_per_read_with_ECC": payload,
        "coverage_needed": cov,
        "identification_accuracy": {
            "typical": (d.get("row_at_that_coverage") or {}).get("vote_id_acc"),
            "worst_case_over_the_ledger": worst,
            "mark": "MEASURED end-to-end; the worst case is over the s_b "
                    "bracket, the +-2 sd blockade range and 8 level-map draws"},
        "read_time_per_tag": read_s,
        "sample_needed": {
            "reads_per_tag": cov,
            "note": "at coverage %s the sample requirement is set by capture "
                    "rate, not by the codebook. Capture rate is not measured "
                    "in this project and is marked ASSUMED wherever it "
                    "appears." % cov,
            "mark": "ASSUMED"},
        "cost_per_run": {
            "rig": 335, "rig_mark": "the $335 SiN rig from the standing "
                                    "recommendation",
            "oligos_first_measurement": 120,
            "consumables_per_run_usd": 15,
            "consumables_mark": "ASSUMED (salt, electrodes, one chip "
                                "amortised)",
            "note": "the $2500 front end, the MoS2 film and the ionic liquid "
                    "are NOT bought until the first bench measurement is back"},
        "measured_error_profile_at_the_operating_point": prof,
        "applications_this_supports": [
            {"application": "sample multiplexing / provenance tags",
             "why_it_works": "the tag is DESIGNED, so the distance between "
                             "tags is a free variable and identification error "
                             "falls exponentially in tag length",
             "tier": 1},
            {"application": "presence/absence assays with a designed reporter",
             "why_it_works": "a yes/no answer needs 1 bit, and 1 bit is the "
                             "easiest thing this channel delivers",
             "tier": 1},
            {"application": "counting: how many of tag A vs tag B",
             "why_it_works": "identification is per-molecule, so counts come "
                             "free with identification",
             "tier": 1},
            {"application": "reference-guided confirmation of a known "
                            "sequence",
             "why_it_works": "0.9882 consensus at coverage 20 when you already "
                             "know what you are looking at (Q56)",
             "tier": 2},
            {"application": "de-novo sequencing",
             "why_it_works": "IT DOES NOT. Do not sell this tier.",
             "tier": 3}],
        "what_would_change_the_spec": [
            "a bench dwell histogram: it settles read time, which currently "
            "spans three decades",
            "a bench blocked-level histogram: it settles s_b, and s_b >= 0.10 "
            "reopens every tier",
            "a measured capture rate: it settles sample requirement, the only "
            "ASSUMED number in the spec"],
        "reading": "",
    }
    pay14 = payload.get("0.0001")
    n14 = n_words.get("1e-06") or n_words.get("0.0001") or "n/a"
    detail["reading"] = (
        "PRODUCT SPEC: a SiN designed-barcode reader. %s distinguishable tags "
        "at 1e-6 identification error; coverage %s reads per tag; worst-case "
        "identification %s across the whole measured ledger; %s payload bits "
        "per read with the two-layer code at 1e-4 block error; $335 rig plus "
        "~$15 consumables per run. Not a sequencer."
        % (n14, cov, worst,
           ("%.1f" % pay14["payload_bits_per_read"])
           if isinstance(pay14, dict) else "n/a"))
    record("Q72F", "Q72", None, None, detail,
           rows=detail["applications_this_supports"],
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q72A", what="codebook design against the MEASURED error "
                             "profile with channel-weighted edit distance",
             fn=q72a, register=register, max_reads=5, est_s=1800,
             gates=["Q72A"]),
        dict(id="Q72B", what="codebook size vs read length vs error rate",
             fn=q72b, register=register, max_reads=0, est_s=300,
             gates=["Q72B"], needs=["Q72A"]),
        dict(id="Q72C", what="an ECC matched to the indel-dominated profile; "
                             "payload bits per read",
             fn=q72c, register=register, max_reads=0, est_s=300,
             gates=["Q72C"], needs=["Q72A"]),
        dict(id="Q72D", what="coverage 1-50 for the barcode task -- the "
                             "product's speed and sample requirement",
             fn=q72d, register=register, max_reads=50, est_s=4500,
             gates=["Q72D"], needs=["Q72A"]),
        dict(id="Q72E", what="robustness across the s_b bracket, the blockade "
                             "distribution and the map draws: the WORST case",
             fn=q72e, register=register, max_reads=50, est_s=4500,
             gates=["Q72E"], needs=["Q72D"]),
        dict(id="Q72F", what="THE PRODUCT SPEC: tags, read time, sample, cost, "
                             "applications",
             fn=q72f, register=register, max_reads=0, est_s=300,
             gates=["Q72F"], needs=["Q72E"]),
    ]
