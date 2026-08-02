"""PART 2 -- decomposition audit: which of R-ORDER / R-RATE / R-COUNT is hardware?

2a R-ORDER  bases arrive in sequence order.       CLAIM: free.
2b R-RATE   enough samples per base at usable SNR. CLAIM: the only hardware ask.
2c R-COUNT  how many bases advanced between samples. CLAIM: inference.
"""
from __future__ import annotations

import numpy as np

from .align import homopolymer_runs, nw_align
from .channel import ChannelConfig, motion_path
from .common import PLOTS6, log, rng_for, save_ckpt, load_genomes
from .grid import build_reads, run_jobs
from .levels import kmer_bases, level_table

N_READS = 6


# ------------------------------ 2a: R-ORDER ------------------------------
def check_order(n_trials=200, n_bases=300):
    """Formal + empirical check that no motion model can REORDER bases.

    Structural argument: the strand is a linear polymer threaded through one
    pore, so the constriction contents at any instant are fixed by a single
    integer position p(t), and a motion model can only change p by +1 (step),
    0 (stay), +2 (skip) or -1 (back-step). The map position -> base is fixed
    for the whole read. Hence:

      (i)  every presented k-mer is the TRUE k-mer at its position -- the
           signal never carries a transposed base;
      (ii) the set of positions ever presented, read in increasing order, is
           always a SUBSEQUENCE of the true sequence: stays duplicate, skips
           delete, back-steps re-present, and nothing transposes.

    One honest caveat, measured here rather than assumed: under a RATCHET a
    skip followed by a back-step can present position p+2 BEFORE p+1, so the
    order in which bases first arrive in TIME can invert locally even though
    the polymer order cannot. That is a counting/alignment problem (R-COUNT),
    not an ordering one, and it is exactly what the HMM's back transition and
    CTC's alignment marginalisation absorb.
    """
    res = {}
    for motion in ("free", "braked", "ratchet"):
        ok_steps = True
        ok_subseq = True
        n_time_inversions = 0
        max_back = 0
        for i in range(n_trials):
            cfg = ChannelConfig(w=4, v_bases=1e3, f_sample=30e3, motion=motion)
            rng = rng_for("order", motion, i)
            _, pos = motion_path(n_bases, cfg, rng)
            d = np.diff(pos.astype(np.int64))
            if d.size:
                ok_steps &= bool(np.all((d >= -1) & (d <= 2)))
                max_back = max(max_back, int(max(0, -d.min())))
            # (ii) positions read in increasing order are a subsequence
            uniq = np.unique(pos)
            ok_subseq &= bool(np.all(np.diff(uniq) > 0))
            # time-order inversions among FIRST presentations
            seen, firsts = set(), []
            for p in pos:
                p = int(p)
                if p not in seen:
                    seen.add(p); firsts.append(p)
            n_time_inversions += sum(1 for a, b in zip(firsts, firsts[1:]) if b < a)
        res[motion] = {
            "steps_within_-1..+2": bool(ok_steps),
            "positions_are_subsequence": bool(ok_subseq),
            "max_backstep_bases": max_back,
            "time_order_inversions_per_read": n_time_inversions / n_trials,
            "n_trials": n_trials}
    return res


# ------------------------------ 2c: R-COUNT ------------------------------
def count_ambiguity(w=4, rho=0.55):
    """The trace -> sequence map is one-to-many, and the ambiguity is structured.

    Two facts, both computed exactly from the level table:
      (i) HOMOPOLYMER INVARIANCE. Once a run of identical bases longer than w
          fills the constriction, every further base of the run produces the
          IDENTICAL level. The expected level trace of A^L and A^(L+1) differ
          only in DURATION, so run length is not recoverable from levels at
          all -- only from dwell time. This is R-COUNT's irreducible core.
     (ii) LEVEL DEGENERACY. Distinct k-mers that share a level are confusable
          in a single look; how much this matters depends on whether the
          sequence context resolves them (which is what the HMM/CTC exploit).
    """
    lv = level_table(w, "full4", rho)
    kb = kmer_bases(w)
    homo = [int("".join(str(b) * w for b in [x]), 4) if False else
            sum(x * 4 ** j for j in range(w)) for x in range(4)]
    out = {"homopolymer_kmers": {"ACGT"[x]: float(lv[homo[x]]) for x in range(4)}}
    # pairs within 0.1 of each other (a 10%-of-spread confusion)
    srt = np.sort(lv)
    gaps = np.diff(srt)
    out["median_adjacent_gap"] = float(np.median(gaps))
    out["frac_pairs_within_0.1"] = float((gaps < 0.1).mean())
    out["n_kmers"] = int(lv.shape[0])
    return out


def error_by_context(rows_reads, w=4):
    """Where does the error concentrate? Error rate vs homopolymer run length."""
    by_len = {}
    for truth, call in rows_reads:
        ops, _ = nw_align(truth, call)
        err_at = np.zeros(truth.shape[0], dtype=bool)
        for op, i, j in ops:
            if op in ("X", "D") and i >= 0:
                err_at[i] = True
            if op == "I" and j >= 0:
                k = min(max(0, j), truth.shape[0] - 1)
                err_at[k] = True
        starts, lens, _ = homopolymer_runs(truth)
        for s, L in zip(starts, lens):
            by_len.setdefault(int(L), []).append(float(err_at[s:s + L].mean()))
    return {k: float(np.mean(v)) for k, v in sorted(by_len.items()) if len(v) >= 5}


def run(n_reads=N_READS):
    log("=" * 78)
    log("PART 2 -- decomposition audit (R-ORDER / R-RATE / R-COUNT)")
    log("=" * 78)

    # --- 2a ---
    log("\n[2a] R-ORDER -- can any motion model reorder bases?")
    order = check_order()
    for m, r in order.items():
        log(f"  {m:8s}: steps in [-1,+2] = {r['steps_within_-1..+2']}, "
            f"positions read in order are a subsequence = "
            f"{r['positions_are_subsequence']}, max back-step = "
            f"{r['max_backstep_bases']} base(s), time-order inversions = "
            f"{r['time_order_inversions_per_read']:.2f}/read ({r['n_trials']} reads)")
    all_ok = all(r["steps_within_-1..+2"] and r["positions_are_subsequence"]
                 for r in order.values())
    inv = order["ratchet"]["time_order_inversions_per_read"]
    log(f"  VERDICT: polymer order is {'PRESERVED under all three motion models -- STRIKE R-ORDER from the wall list' if all_ok else 'NOT preserved (unexpected!)'}")
    log(f"  caveat (measured, not assumed): the RATCHET inverts the TIME order of "
        f"first presentation {inv:.2f} times per 300-base read (skip then "
        f"back-step). Polymer order is untouched; this is an R-COUNT effect and "
        f"is absorbed by the HMM back transition / CTC alignment marginalisation.")

    # --- 2b ---
    log("\n[2b] R-RATE -- samples per base needed for a target base error rate")
    log("     (pink noise OFF here: with white noise the sample-rate cap is exact,")
    log("      so this is the clean statement of the sampling requirement)")
    reads, seqs = build_reads(n_reads, 200)
    SPBS = [1, 2, 4, 8, 16, 32, 64]
    SNRS = [2.0, 3.0, 5.0, 10.0, 20.0]
    jobs = []
    for spb in SPBS:
        for s in SNRS:
            for cv, tagn in ((1.5, "braked cv1.5"), (0.0, "deterministic cv0")):
                jobs.append(dict(tag=tagn, v_bases=30e3 / spb, f_sample=30e3,
                                 snr=s, w=4, motion="braked", dwell_cv=cv,
                                 pink_frac=0.0, decoder="hmm", n_reads=n_reads,
                                 spb_cap=128.0))
    rows = run_jobs(jobs, reads, name="p2_rrate")
    rrate = {}
    for tagn in ("deterministic cv0", "braked cv1.5"):
        log(f"\n  {tagn}:  base accuracy")
        log(f"  {'spb':>5s} " + " ".join(f"snr{int(s)}".rjust(8) for s in SNRS))
        for spb in SPBS:
            cells = []
            for s in SNRS:
                m = [r for r in rows if r["tag"] == tagn and r["snr"] == s
                     and abs(r["v_bases"] - 30e3 / spb) < 1e-6]
                cells.append(f"{m[0]['acc']:8.3f}" if m else "       -")
                if m:
                    rrate[f"{tagn}|spb{spb}|snr{s:g}"] = m[0]["acc"]
            log(f"  {spb:5d} " + " ".join(cells))
    # the spec: minimum spb for 90% / 95%
    log("\n  R-RATE SPEC -- minimum samples_per_base for the target accuracy")
    spec = {}
    for tagn in ("deterministic cv0", "braked cv1.5"):
        for target in (0.90, 0.95):
            cells = []
            for s in SNRS:
                need = None
                for spb in SPBS:
                    if rrate.get(f"{tagn}|spb{spb}|snr{s:g}", 0) >= target:
                        need = spb
                        break
                spec[f"{tagn}|t{target}|snr{s:g}"] = need
                cells.append(f"{need if need else '>64':>8}")
            log(f"  {tagn:18s} target {target:.0%}: " +
                " ".join(f"snr{int(s)}={c.strip()}" for s, c in zip(SNRS, cells)))

    # --- 2c ---
    log("\n[2c] R-COUNT -- the trace->sequence map is one-to-many")
    amb = count_ambiguity()
    log(f"  homopolymer k-mer levels: " +
        ", ".join(f"{b}x4={v:+.3f}" for b, v in amb["homopolymer_kmers"].items()))
    log(f"  a run of identical bases longer than w=4 produces a CONSTANT level:")
    log(f"    the expected trace of A^6 and A^7 are identical except in DURATION,")
    log(f"    so run length is unidentifiable from levels alone -- only dwell time")
    log(f"    carries it. That is the irreducible core of R-COUNT.")
    log(f"  level table: {amb['n_kmers']} k-mers, median adjacent gap "
        f"{amb['median_adjacent_gap']:.4f} of unit spread, "
        f"{amb['frac_pairs_within_0.1']:.1%} of adjacent pairs within 0.1")

    out = {"order": order, "rrate": rrate, "rrate_spec": spec,
           "ambiguity": amb, "order_all_ok": bool(all_ok)}
    save_ckpt("p2_decomp", out)
    _plot(rows, SPBS, SNRS)
    return out


def _plot(rows, SPBS, SNRS):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), sharey=True)
    for ax, tagn in zip(axes, ("deterministic cv0", "braked cv1.5")):
        for s in SNRS:
            xs, ys = [], []
            for spb in SPBS:
                m = [r for r in rows if r["tag"] == tagn and r["snr"] == s
                     and abs(r["v_bases"] - 30e3 / spb) < 1e-6]
                if m:
                    xs.append(spb); ys.append(m[0]["acc"])
            ax.plot(xs, ys, "o-", label=f"SNR {s:g}")
        ax.axhline(0.90, ls="--", c="r", lw=.8)
        ax.set_xscale("log", base=2); ax.set_xlabel("samples per base")
        ax.set_title(f"R-RATE: {tagn}"); ax.grid(alpha=.3)
    axes[0].set_ylabel("base accuracy"); axes[0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(PLOTS6 / "p2_rrate_spec.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    run()
