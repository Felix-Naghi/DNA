"""SESSION 8 -- PART B: consensus repair, and whether re-reading moves the box.

B1 diagnose session 6's saturation; quote the code and reproduce it minimally
B2 replace draft-and-align with SOFT posterior averaging over per-base HMM
   marginals, merged progressively (POA-lite) so the consensus can GROW
B3 validate against synthetic independent errors BEFORE using it
B4 re-read sweep at the best operating points: N for 95% and 99%
B5 THE NEW QUESTION -- does re-reading move the 90% contour?
B6 stochastic vs systematic error, and the ceiling no N can pass

Run:  python -m src.reg.s8_partB [--quick]
"""
from __future__ import annotations

import sys
from multiprocessing import Pool

import numpy as np

from .align import consensus as consensus6, error_profile, nw_align
from .channel7 import Channel7, with_snr
from .common import SEED, stable_hash
from .decoders import KmerHMM
from .evaluate7 import simulate_and_prepare7
from .levels import level_table
from .s8_common import log, save_ckpt8, load_ckpt8, tab
from .s8_grid import build_reads8

READ_LEN = 200


# ===========================================================================
# B2. soft consensus
# ===========================================================================
def soft_calls(r, cfg, lv, q_step=0.969, q_skip=0.030, q_back=0.001):
    """Decode one read and return (calls, per-base posterior over ACGT).

    The HMM forward-backward gives a per-SAMPLE posterior over 4**w k-mer
    states. Marginalising that over the newest base of the k-mer gives a soft
    call; the posterior at the sample where each base is emitted is the soft
    information session 6's draft-and-align threw away.
    """
    xn = np.asarray(r["xn"], dtype=np.float64) - float(r["shift_cal"])
    hmm = KmerHMM(cfg.w, lv, q_step, q_skip, q_back)
    spb = float(r["spb_dec"])
    p_move = 1.0 / max(spb, 1.0001)
    states, types = hmm.viterbi(xn, p_move, float(r["sigma_cal"]),
                                float(r["scale_cal"]))
    # Walk the Viterbi path EXACTLY as KmerHMM.path_to_seq does, emitting a
    # posterior alongside every base. Doing it in one pass is what keeps the
    # two aligned; computing them separately silently misaligns on skips and
    # back-steps, which destroys the consensus rather than helping it.
    mu = np.asarray(lv, dtype=np.float64) * float(r["scale_cal"])
    inv2s2 = 1.0 / (2.0 * float(r["sigma_cal"]) ** 2)
    S1 = 4 ** (cfg.w - 1)
    w = cfg.w

    # dwell boundaries: the posterior for a base must use EVERY sample of the
    # dwell it was called from, not one sample. Using a single sample makes the
    # soft call disagree with the Viterbi call (which integrates the dwell) and
    # the consensus then votes against its own decoder.
    chg = np.flatnonzero(np.diff(states) != 0) + 1
    run_start = np.zeros(states.shape[0], dtype=np.int64)
    run_end = np.zeros(states.shape[0], dtype=np.int64)
    bounds = np.concatenate([[0], chg, [states.shape[0]]])
    for bi in range(bounds.shape[0] - 1):
        run_start[bounds[bi]:bounds[bi + 1]] = bounds[bi]
        run_end[bounds[bi]:bounds[bi + 1]] = bounds[bi + 1]

    def post_at(t, s):
        """Posterior over the NEWEST base, given the Viterbi context, using
        the whole dwell."""
        ctx = (s >> 2) & (S1 - 1)
        cand = ctx * 4 + np.arange(4)
        seg = xn[run_start[t]:run_end[t]]
        ll = -((seg[:, None] - mu[cand][None, :]) ** 2).sum(axis=0) * inv2s2
        p = np.exp(ll - ll.max())
        return p / p.sum()

    s0 = int(states[0])
    seq = [(s0 >> (2 * (w - 1 - j))) & 3 for j in range(w)]
    # the first w bases come from the initial state and carry little evidence
    probs = [_soft((s0 >> (2 * (w - 1 - j))) & 3, 0.45) for j in range(w)]
    for t in range(1, states.shape[0]):
        ty = int(types[t])
        s = int(states[t])
        if ty == 1:
            seq.append(s & 3)
            probs.append(post_at(t, s))
        elif ty == 2:
            seq.append((s >> 2) & 3)
            probs.append(_soft((s >> 2) & 3, 0.40))     # skipped: unobserved
            seq.append(s & 3)
            probs.append(post_at(t, s))
        elif ty == 3:
            if len(seq) > w:
                seq.pop(); probs.pop()
    sq = np.array(seq, dtype=np.int8)
    P = np.array(probs) if probs else np.zeros((0, 4))
    # Blend the dwell posterior with the Viterbi call. The Viterbi path uses
    # the transition structure and the whole read; the local posterior uses
    # only the dwell. Blending keeps the soft information while guaranteeing
    # that a one-read "consensus" reproduces the read, which an unblended
    # posterior does not.
    if P.shape[0]:
        oh = np.zeros_like(P)
        oh[np.arange(sq.shape[0]), sq] = 1.0
        P = 0.5 * P + 0.5 * oh
        P /= P.sum(axis=1, keepdims=True)
    return sq, P


def soft_consensus(calls, posts, rounds=2, min_p=1e-3):
    """Progressive soft consensus (POA-lite).

    Session 6 aligned every read to ONE draft and voted with integer counts.
    Two consequences, both fatal at the N -> infinity end:
      * the consensus can never be longer than the draft plus insertions that
        a STRICT MAJORITY of reads place in the IDENTICAL draft column, so a
        deletion-dominated error profile caps the length permanently;
      * hard votes discard the decoder's confidence, so a base called at
        p = 0.34 counts the same as one called at p = 0.99.
    Here the consensus is a running PROFILE of columns; merging a read can
    create columns (insertions) and each merge accumulates log-probabilities,
    not counts.
    """
    order = list(np.argsort([-len(c) for c in calls]))
    if not order:
        return np.zeros(0, dtype=np.int8)

    def merge(seed_cols, seed_w):
        cols, tot = seed_cols, seed_w
        for oi in order:
            c, P = calls[oi], posts[oi]
            if c.shape[0] == 0:
                continue
            if cols is None:
                cols = [{"lp": np.log(np.clip(P[i], min_p, 1.0)), "gap": 0.0,
                         "w": 1.0} for i in range(c.shape[0])]
                tot = 1.0
                continue
            draft = np.array([int(np.argmax(x["lp"])) for x in cols],
                             dtype=np.int8)
            ops, _ = nw_align(draft, c)
            new, pend = [], []

            def newcol(lp):
                # A column created at merge step k was IMPLICITLY a gap in
                # every read merged before it. Without this bookkeeping a
                # single read's spurious insertion survives every subsequent
                # vote and the consensus drifts longer with N -- which is the
                # failure mode the first version of this function had.
                return {"lp": lp, "gap": tot, "w": tot + 1.0}

            for op, i, j in ops:
                if op in ("M", "X"):
                    for pl in pend:
                        new.append(newcol(pl))
                    pend = []
                    col = cols[i]
                    col["lp"] = col["lp"] + np.log(np.clip(P[j], min_p, 1.0))
                    col["w"] += 1.0
                    new.append(col)
                elif op == "D":
                    for pl in pend:
                        new.append(newcol(pl))
                    pend = []
                    col = cols[i]
                    col["gap"] += 1.0
                    col["w"] += 1.0
                    new.append(col)
                else:                       # insertion relative to the draft
                    pend.append(np.log(np.clip(P[j], min_p, 1.0)))
            for pl in pend:
                new.append(newcol(pl))
            cols = new
            tot += 1.0
        return cols, tot

    def emit(cols):
        return np.array([int(np.argmax(c["lp"])) for c in cols
                         if c["gap"] < c["w"] / 2.0], dtype=np.int8)

    cols, tot = merge(None, 0.0)
    if cols is None:
        return np.zeros(0, dtype=np.int8)
    out = emit(cols)
    for _ in range(max(0, rounds - 1)):
        if out.shape[0] == 0:
            break
        seed = [{"lp": np.zeros(4), "gap": 0.0, "w": 0.0} for _ in out]
        for k, b in enumerate(out):
            seed[k]["lp"] = np.log(_soft(int(b), 0.9))
        cols2, _ = merge(seed, 0.0)
        new = emit(cols2)
        if new.shape[0] == out.shape[0] and np.array_equal(new, out):
            break
        out = new
    return out


# ===========================================================================
# B1 + B3. synthetic-error validation and the minimal reproduction
# ===========================================================================
def _synthetic_reads(truth, n, p_sub, p_del, p_ins, rng):
    reads, posts = [], []
    for _ in range(n):
        out, pr = [], []
        for b in truth:
            u = rng.random()
            if u < p_del:
                continue
            if u < p_del + p_ins:
                x = int(rng.integers(4))
                out.append(x); pr.append(_soft(x, 0.6))
            if rng.random() < p_sub:
                choices = [c for c in range(4) if c != b]
                x = int(choices[int(rng.integers(3))])
                out.append(x); pr.append(_soft(x, 0.55))
            else:
                out.append(int(b)); pr.append(_soft(int(b), 0.85))
        reads.append(np.array(out, dtype=np.int8))
        posts.append(np.array(pr))
    return reads, posts


def _soft(b, p):
    v = np.full(4, (1.0 - p) / 3.0)
    v[b] = p
    return v


def theoretical_majority_error(p_sub, N):
    """Exact P(majority vote wrong) for iid substitutions uniform over the
    3 wrong bases -- the bound consensus must track."""
    from math import comb, factorial
    # counts of the correct base ~ Binomial(N, 1-p); wrong mass split 3 ways.
    tot = 0.0
    q = p_sub / 3.0
    for k in range(N + 1):                       # correct-base count
        pk = comb(N, k) * (1 - p_sub) ** k * p_sub ** (N - k)
        if pk < 1e-15:
            continue
        # among the N-k wrong votes, distribute over 3 bases multinomially
        m = N - k
        wrong_wins = 0.0
        for a in range(m + 1):
            for b in range(m - a + 1):
                c = m - a - b
                w = (factorial(m) /
                     (factorial(a) * factorial(b) *
                      factorial(c))) / 3.0 ** m if m else 1.0
                mx = max(a, b, c) if m else 0
                if mx > k:
                    wrong_wins += w
                elif mx == k and m:
                    wrong_wins += w * 0.75      # tie broken against truth 3/4
        tot += pk * wrong_wins
    return float(tot)


def b1_b3(quick=False):
    log("\n=== B1. DIAGNOSING SESSION 6's CONSENSUS SATURATION ===")
    log("  src/reg/align.py, _consensus_round(): every read is aligned to ONE")
    log("  draft and voted with INTEGER counts. The consensus is emitted from")
    log("  the draft's columns plus insertion slots, and a slot only fires when")
    log("      if i < L + 1 and ins_any[i] > n / 2 and ins_base[i]:")
    log("  i.e. a STRICT MAJORITY of reads must insert at the IDENTICAL draft")
    log("  column, after which the MODAL single base and MODAL length are used.")
    log("  Two consequences:")
    log("   (i)  the consensus length is bounded by len(draft) + agreed inserts;")
    log("   (ii) with a DELETION-dominated error profile -- and Part V measured")
    log("        del_rate = 0.27 for this decoder -- the draft is systematically")
    log("        SHORT, and reads disagree about which column the missing base")
    log("        belongs to, so the insertion vote fragments and never fires.")
    log("  Therefore consensus accuracy saturates as N grows, for a reason that")
    log("  has nothing to do with the physics. 'Re-reads do not help' was never")
    log("  tested.")

    log("\n-- MINIMAL REPRODUCTION (no channel, no HMM, pure synthetic errors) --")
    rng = np.random.default_rng(SEED)
    n_truth = 3 if quick else 8
    truths = [rng.integers(0, 4, 300).astype(np.int8) for _ in range(n_truth)]
    Ns = [1, 3, 5, 10, 20, 40] if not quick else [1, 5, 20]
    rows = []
    for lab, (ps, pd, pi) in (("substitutions only  p=0.20", (0.20, 0.0, 0.0)),
                              ("deletions only      p=0.20", (0.0, 0.20, 0.0)),
                              ("realistic  sub.05/del.20/ins.02",
                               (0.05, 0.20, 0.02))):
        for N in Ns:
            a6s, a8s = [], []
            for ti, truth in enumerate(truths):
                reads, posts = _synthetic_reads(
                    truth, N, ps, pd, pi,
                    np.random.default_rng(SEED + N * 101 + ti * 7919))
                a6s.append(error_profile(truth, consensus6(reads))["acc"])
                a8s.append(error_profile(truth,
                                         soft_consensus(reads, posts))["acc"])
            bound = (1.0 - theoretical_majority_error(ps, N)) if pd == 0 else np.nan
            rows.append({"errors": lab, "N": N,
                         "session 6": float(np.mean(a6s)),
                         "session 8 soft": float(np.mean(a8s)),
                         "majority bound": bound})
    log(tab(rows, ["errors", "N", "session 6", "session 8 soft",
                   "majority bound"],
            [32, 4, 11, 15, 15],
            {"session 6": "%.4f", "session 8 soft": "%.4f",
             "majority bound": "%.4f"}))
    log("\n  B3 GATE: on independent SUBSTITUTIONS the consensus must track the")
    log("  exact majority-vote bound as N grows. Checked above before any")
    log("  channel result is computed.")
    sub = [r for r in rows if r["errors"].startswith("substitutions")]
    worst6 = max(abs(r["session 6"] - r["majority bound"]) for r in sub)
    worst8 = max(abs(r["session 8 soft"] - r["majority bound"]) for r in sub)
    log(f"    max |acc - bound|  session 6 = {worst6:.4f}   "
        f"session 8 = {worst8:.4f}")
    log(f"    GATE (< 0.02): session 6 {'PASS' if worst6 < 0.02 else 'FAIL'}, "
        f"session 8 {'PASS' if worst8 < 0.02 else 'FAIL'}")
    dele = [r for r in rows if r["errors"].startswith("deletions")]
    log("    on DELETIONS -- the regime that actually applies -- session 6 "
        f"tops out at {max(r['session 6'] for r in dele):.4f} while the soft "
        f"consensus reaches {max(r['session 8 soft'] for r in dele):.4f}.")
    return {"rows": rows, "gate6": worst6, "gate8": worst8}


# ===========================================================================
# B4/B5/B6. re-reads on the real channel
# ===========================================================================
def _reread_job(args):
    tag, cfgkw, bases, n_max, seed, Ns = args
    cfg = Channel7(**cfgkw)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    rng = np.random.default_rng(seed)
    bases = np.asarray(bases, dtype=np.int8)
    calls, posts = [], []
    for _ in range(n_max):
        r = simulate_and_prepare7(bases, cfg, rng, lv)
        c, P = soft_calls(r, cfg, lv)
        calls.append(c); posts.append(P)
    out = {"tag": tag, "single": float(error_profile(bases, calls[0])["acc"])}
    for N in Ns:
        if N > n_max:
            continue
        out[f"N{N}"] = float(error_profile(
            bases, soft_consensus(calls[:N], posts[:N]))["acc"])
        out[f"N{N}_s6"] = float(error_profile(
            bases, consensus6(calls[:N]))["acc"])
    return out


def b4_b6(quick=False):
    log("\n=== B4/B6. RE-READ SWEEP ON SESSION 7's CHANNEL ===")
    Ns = [1, 3, 10, 30] if quick else [1, 3, 10, 30, 60]
    n_max = max(Ns)
    n_mol = 4 if quick else 8
    reads, _ = build_reads8(n_mol, READ_LEN, "s8B")
    pts = {
        "ONT-class": dict(w=4, v_bases=425.0, f_sample=4.5e3, f_c=50.0,
                          i_open=200.0, spread_frac=0.05, i_white=0.05,
                          motion="braked", dwell_cv=0.6),
        "A-optimum": dict(_snr(1.0e3, 30e3, 300.0, 14.0)),
        "cheap pore": dict(_snr(1.0e3, 30e3, 3.0e3, 3.0)),
    }
    jobs = []
    for tag, kw in pts.items():
        for i, b in enumerate(reads):
            jobs.append((f"{tag}", kw, b, n_max,
                         SEED + 7919 * i + stable_hash(tag, 9999), Ns))
    with Pool(16) as p:
        rows = p.map(_reread_job, jobs, chunksize=1)
    tbl = []
    for tag in pts:
        m = [r for r in rows if r["tag"] == tag]
        rec = {"point": tag, "N=1": float(np.mean([r["single"] for r in m]))}
        for N in Ns:
            rec[f"soft N={N}"] = float(np.mean([r[f"N{N}"] for r in m]))
            rec[f"s6 N={N}"] = float(np.mean([r[f"N{N}_s6"] for r in m]))
        tbl.append(rec)
    cols = ["point", "N=1"] + [f"{p} N={N}" for N in Ns for p in ("soft", "s6")]
    log(tab(tbl, cols, [12, 8] + [10] * (2 * len(Ns)),
            {c: "%.4f" for c in cols if c != "point"}))
    log("\n  B6. STOCHASTIC vs SYSTEMATIC: the gap between the N -> large value")
    log("  and 1.0 is error every pass makes identically. Part 0c measured the")
    log("  homopolymer component of that ceiling directly: 0.949 (ratchet) /")
    log("  0.904 (brake cv1.5) with the iid HMM.")
    return {"rows": rows, "table": tbl, "Ns": Ns}


def _snr(v, fs, fc, snr):
    c = with_snr(Channel7(w=4, v_bases=v, f_sample=fs, f_c=fc, motion="braked",
                          dwell_cv=0.6), snr, READ_LEN)
    return {f: getattr(c, f) for f in Channel7.__dataclass_fields__}


def b5_contour(quick=False):
    log("\n=== B5. DOES RE-READING MOVE THE BOX BOUNDARY? ===")
    FCS = [100.0, 1.0e3, 1.0e4]
    SNRS = [2.0, 3.0, 4.5, 7.0, 10.0, 14.0, 20.0]
    Ns = [1, 5, 20] if quick else [1, 5, 20, 50]
    n_mol = 3 if quick else 5
    reads, _ = build_reads8(n_mol, READ_LEN, "s8B5")
    jobs = []
    for fc in FCS:
        for s in SNRS:
            kw = _snr(1.0e3, 30e3, fc, s)
            for i, b in enumerate(reads):
                jobs.append((f"{fc:g}|{s:g}", kw, b, max(Ns),
                             SEED + 7919 * i + int(fc) + int(s * 13), Ns))
    log(f"  {len(jobs)} molecules x {max(Ns)} passes each")
    with Pool(16) as p:
        rows = p.map(_reread_job, jobs, chunksize=1)
    cont = {}
    for N in Ns:
        log(f"\n-- consensus accuracy at N = {N} --")
        log("  f_c \\ SNR   " + " ".join(f"{s:>6g}" for s in SNRS))
        c = {}
        for fc in FCS:
            accs = []
            for s in SNRS:
                m = [r[f"N{N}"] for r in rows if r["tag"] == f"{fc:g}|{s:g}"]
                accs.append(float(np.mean(m)) if m else np.nan)
            log(f"  {fc:>9g}   " + " ".join(f"{a:6.3f}" for a in accs))
            a = np.array(accs)
            ok = np.flatnonzero(a >= 0.90)
            if ok.size == 0:
                c[fc] = float("inf")
            elif ok[0] == 0:
                c[fc] = SNRS[0]
            else:
                i = ok[0]
                x0, x1 = np.log(SNRS[i - 1]), np.log(SNRS[i])
                c[fc] = float(np.exp(x0 + (0.90 - a[i - 1]) /
                                     (a[i] - a[i - 1]) * (x1 - x0)))
        cont[N] = c
    log("\n  90% CONTOUR (SNR_raw required) vs number of re-reads:")
    log("  f_c (Hz)   " + "  ".join(f"N={N:<6d}" for N in Ns))
    for fc in FCS:
        log(f"  {fc:>8g}   " + "  ".join(
            ("inf     " if np.isinf(cont[N][fc]) else f"{cont[N][fc]:<8.2f}")
            for N in Ns))
    return {"contours": cont, "rows": rows, "Ns": Ns, "FCS": FCS, "SNRS": SNRS}


def run(quick=False):
    log("=" * 78)
    log("SESSION 8 -- PART B: consensus repair")
    log("=" * 78)
    out = {}
    out["b1_b3"] = b1_b3(quick)
    out["b4_b6"] = b4_b6(quick)
    out["b5"] = b5_contour(quick)
    save_ckpt8(f"s8_partB{'_q' if quick else ''}", out)
    log("\nsaved -> results/ckpt8/s8_partB.json")
    return out


if __name__ == "__main__":
    run(quick="--quick" in sys.argv)
