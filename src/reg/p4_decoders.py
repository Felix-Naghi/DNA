"""PART 4 -- decode by MARGINALISING, not registering.

4a HMM over w-mer states: Viterbi and posterior decoding.
4b neural CTC decoder (see ctc.py) -- what ONT actually uses.
4c HEAD-TO-HEAD against report3's framing. report3.B2 measured downstream
   accuracy vs per-base registration JITTER and found collapse (0.573 at
   sigma=0 -> 0.298 at sigma=1, below the 0.352 marginal floor). Here the same
   downstream task is re-run through a decoder that never registers anything.
4d DECODER-vs-HARDWARE TRADE: minimum slowdown for 90% base accuracy per
   decoder. The ratio is what good software is worth in units of braking.
"""
from __future__ import annotations

from multiprocessing import Pool

import numpy as np

from .align import error_profile
from .channel import ChannelConfig
from .common import PLOTS6, SEED, load_genomes, load_labels, log, save_ckpt
from .evaluate import decode, simulate_and_prepare
from .grid import build_reads, run_jobs, sequence_prior
from .levels import level_table
from .p1_sanity import RY_MAP, SW_MAP, freq_matrix, fused_accuracy, make_clf, cv_splitter

V_LIST = [3e4, 1e4, 3e3, 1e3, 3e2, 1e2, 3e1]
SNRS = [3.0, 10.0]


# ------------------------------------------------------------------ 4a/4d
def decoder_sweep(n_reads=8, ctc=None):
    reads, seqs = build_reads(n_reads, 200, seed_tag="p4")
    lp = sequence_prior(3, seqs)
    jobs = []
    for v in V_LIST:
        for snr in SNRS:
            for tag, kw in (("threshold", dict(decoder="threshold")),
                            ("hmm", dict(decoder="hmm")),
                            ("hmm+prior", dict(decoder="hmm", use_prior=True))):
                jobs.append(dict(tag=tag, v_bases=v, snr=snr, f_sample=30e3,
                                 w=4, motion="braked", n_reads=n_reads, **kw))
    rows = run_jobs(jobs, reads, prior=lp, name="p4_decoder_rows")
    res = {}
    for tag in ("threshold", "hmm", "hmm+prior"):
        for v in V_LIST:
            for snr in SNRS:
                m = [r["acc"] for r in rows if r["tag"] == tag
                     and r["v_bases"] == v and r["snr"] == snr]
                if m:
                    res[f"{tag}|v{v:g}|snr{snr:g}"] = float(np.mean(m))
    if ctc is not None:
        res.update(_ctc_sweep(reads, ctc))
    return res, reads


def _ctc_sweep(reads, ctc):
    from .ctc import ctc_logits, greedy_decode, prep_for_ctc
    net, dev = ctc
    out = {}
    for v in V_LIST:
        for snr in SNRS:
            cfg = ChannelConfig(w=4, v_bases=v, f_sample=30e3, snr=snr,
                                motion="braked")
            lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
            traces, spbs, truths = [], [], []
            rng = np.random.default_rng(SEED + int(v) + int(snr * 31))
            for t in reads:
                r = simulate_and_prepare(t, cfg, rng, lv)
                x = (r["xn"] / max(r["scale_cal"], 1e-3)).astype(np.float32)
                x, s = prep_for_ctc(x, r["spb_dec"])
                traces.append(x); spbs.append(s); truths.append(t)
            lps = ctc_logits(net, dev, traces, spbs)
            accs = [error_profile(t, greedy_decode(l))["acc"]
                    for t, l in zip(truths, lps)]
            out[f"ctc|v{v:g}|snr{snr:g}"] = float(np.mean(accs))
    return out


def min_slowdown(res, tag, snr, target=0.90):
    pts = sorted([(v, res.get(f"{tag}|v{v:g}|snr{snr:g}")) for v in V_LIST],
                 key=lambda t: -t[0])
    pts = [(v, a) for v, a in pts if a is not None]
    prev = None
    for v, a in pts:
        if a >= target:
            if prev is None:
                return 1e6 / v
            x0, y0 = np.log10(prev[0]), prev[1]
            x1, y1 = np.log10(v), a
            xv = x0 + (target - y0) * (x1 - x0) / (y1 - y0) if y1 != y0 else x1
            return 1e6 / (10 ** xv)
        prev = (v, a)
    return None


# ------------------------------------------------------------------ 4c
def _p4c_job(args):
    """Decode one genome window through the physical channel."""
    (gi, seq_window, v, snr, dwell_cv, seed) = args
    rng = np.random.default_rng(seed)
    cfg = ChannelConfig(w=4, v_bases=v, f_sample=30e3, snr=snr,
                        motion="braked", dwell_cv=dwell_cv)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    r = simulate_and_prepare(seq_window, cfg, rng, lv)
    call = decode(r, cfg, lv, "hmm")
    # The per-base accuracy is measured on a 600-base prefix: global alignment
    # is O(n*m) and aligning the full 6 kb window costs far more than the
    # decode itself. The family-classification result -- the actual object of
    # 4c -- uses the WHOLE called window.
    m = 600
    frac = call.shape[0] / max(seq_window.shape[0], 1)
    p = error_profile(seq_window[:m], call[:max(1, int(m * frac))])
    return gi, call, p["acc"]


def part4c(window=6000, v=1e3, snr=10.0, n_workers=10):
    """report3.B2's task, re-run through a decoder that never registers.

    report3 paired two per-base bits into a 4-symbol code and jittered one
    channel; accuracy collapsed from 0.573 (sigma=0) to 0.298 (sigma=1),
    BELOW the 0.352 marginal-concatenation floor, and report4 showed fiducial
    re-registration could not rescue it.

    Here the physical cause of that jitter -- randomness in how far the strand
    moves between samples -- is dialled with the dwell CV, and the sequence is
    recovered by HMM decoding, which marginalises over alignment instead of
    registering. The downstream task is identical: 6-mer family classification
    over the 543 genomes, restricted to the SAME windows for every arm so the
    comparison is internally matched.
    """
    ids, seqs = load_genomes()
    lids, fams = load_labels()
    fam_u = sorted(set(fams))
    y = np.array([fam_u.index(f) for f in fams])
    rng0 = np.random.default_rng(SEED)
    windows = []
    for s in seqs:
        if s.shape[0] <= window:
            windows.append(s.copy())
        else:
            st = int(rng0.integers(0, s.shape[0] - window))
            windows.append(s[st:st + window].copy())

    log(f"  windows: {window} bases x {len(windows)} genomes "
        f"(same windows for every arm)")
    # reference: the TRUE windows (perfect read) -- the ceiling for this task
    acc_true = fused_accuracy([SW_MAP[w] for w in windows],
                              [RY_MAP[w] for w in windows], y)
    X4 = freq_matrix(windows, 6, 4)
    from sklearn.model_selection import cross_val_score
    acc_true_4l = float(cross_val_score(make_clf(), X4, y, cv=cv_splitter(),
                                        scoring="accuracy", n_jobs=-1).mean())
    log(f"  perfect-read ceiling on these windows: 4-letter k=6 acc = "
        f"{acc_true_4l:.3f}  (SW+RY marginal-concat = {acc_true:.3f})")

    out = {"window": window, "v_bases": v, "snr": snr,
           "acc_perfect_4letter": acc_true_4l,
           "acc_perfect_marginal_concat": acc_true,
           "report3_reference": {"offset0_ceiling": 0.573, "jitter_sigma1": 0.298,
                                 "jitter_sigma2": 0.258,
                                 "marginal_concat_floor": 0.352},
           "arms": {}}
    for dwell_cv, label in ((0.0, "cv 0 (deterministic dwell)"),
                            (1.0, "cv 1 (Poissonian)"),
                            (1.5, "cv 1.5 (braked)")):
        jobs = [(i, wnd, v, snr, dwell_cv, SEED + 17 * i + int(dwell_cv * 100))
                for i, wnd in enumerate(windows)]
        with Pool(n_workers) as p:
            res = p.map(_p4c_job, jobs, chunksize=4)
        res.sort(key=lambda t: t[0])
        calls = [r[1] for r in res]
        base_acc = float(np.mean([r[2] for r in res]))
        acc = float(cross_val_score(make_clf(), freq_matrix(calls, 6, 4), y,
                                    cv=cv_splitter(), scoring="accuracy",
                                    n_jobs=-1).mean())
        out["arms"][label] = {"dwell_cv": dwell_cv, "base_acc": base_acc,
                              "family_acc_k6": acc}
        log(f"  {label:28s}: per-base acc {base_acc:.3f}   "
            f"family k=6 acc {acc:.3f}")
    return out


def run(n_reads=8, ctc=None, do_4c=True, window=6000):
    log("=" * 78)
    log("PART 4 -- decode by marginalising over alignment")
    log("=" * 78)
    res, reads = decoder_sweep(n_reads, ctc)
    tags = ["threshold", "hmm", "hmm+prior"] + (["ctc"] if ctc else [])
    log("\n[4a/4b] base accuracy by decoder (f=30 kSPS, w=4, braked)")
    for snr in SNRS:
        log(f"\n  SNR {snr:g}:")
        log(f"  {'decoder':12s} " + " ".join(f"v={v:g}".rjust(8) for v in V_LIST))
        for tag in tags:
            cells = [f"{res[f'{tag}|v{v:g}|snr{snr:g}']:8.3f}"
                     if f"{tag}|v{v:g}|snr{snr:g}" in res else "       -"
                     for v in V_LIST]
            log(f"  {tag:12s} " + " ".join(cells))

    log("\n[4d] DECODER-vs-HARDWARE TRADE: min slowdown for a target accuracy")
    trade = {}
    for target in (0.80, 0.90):
        for snr in SNRS:
            log(f"  target {target:.0%}, SNR {snr:g}:")
            base = None
            for tag in tags:
                s = min_slowdown(res, tag, snr, target)
                trade[f"t{target}|{tag}|snr{snr:g}"] = s
                if tag == "threshold":
                    base = s
                rel = (f"  ({base/s:.1f}x less braking than threshold)"
                       if (s and base) else "")
                log(f"    {tag:12s}: {'%.0fx' % s if s else 'not reached'}{rel}")
    out = {"sweep": res, "trade": trade, "v_list": V_LIST, "snrs": SNRS}

    if do_4c:
        log("\n[4c] HEAD-TO-HEAD vs report3/report4: does marginalising over")
        log("     alignment recover what explicit registration lost?")
        out["part4c"] = part4c(window=window)
    save_ckpt("p4_decoders", out)
    _plot(res, tags)
    return out


def _plot(res, tags):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.5), sharey=True)
    for ax, snr in zip(axes, SNRS):
        for tag in tags:
            xs, ys = [], []
            for v in V_LIST:
                k = f"{tag}|v{v:g}|snr{snr:g}"
                if k in res:
                    xs.append(1e6 / v); ys.append(res[k])
            ax.plot(xs, ys, "o-", label=tag)
        ax.axhline(0.90, ls="--", c="r", lw=.8)
        ax.axvspan(50, 100, color="green", alpha=.12)
        ax.axvspan(2000, 10000, color="orange", alpha=.12)
        ax.set_xscale("log"); ax.set_xlabel("slowdown factor (1e6 / v)")
        ax.set_title(f"SNR {snr:g}"); ax.grid(alpha=.3)
    axes[0].set_ylabel("base accuracy"); axes[0].legend(fontsize=8)
    fig.suptitle("Part 4: what good software is worth in units of braking",
                 fontsize=11)
    fig.tight_layout(); fig.savefig(PLOTS6 / "p4_decoder_trade.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    run()
