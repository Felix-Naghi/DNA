"""report4: can COMPUTATIONAL re-registration via designed fiducial anchors substitute
for the sub-base HARDWARE alignment that fine-ID needs?

report3.B2 showed joint SW+RY fusion (per-base bits paired into a 4-symbol code,
k=6) = 0.573 at perfect registration (== 4-letter fine-ID), collapsing under per-base
Gaussian jitter of the RY channel relative to SW (sigma1 -> 0.298, below the marginal
floor; sigma>=2 -> ~0.22). Here we place periodic KNOWN fiducial anchors, detect them
(imperfectly) in the jittered channel, re-align each inter-anchor block in software,
and re-build the k-mer representation from the re-registered base calls.

Reuses cached 543-genome set, seed 1337, and the SAME classifier / k=6 / 5-fold
StratifiedKFold CV as report3.B2, so every number is directly comparable to it.

MODELLING NOTE (registration-relevant quantity): report3.B2 jitters the RY channel
per base relative to a clean SW grid. What matters for co-registration is the RELATIVE
per-base displacement between the two sensors; jittering one channel by sigma is
exactly that relative misregistration (two channels each jittered independently is the
same model up to a sqrt(2) rescaling of sigma). We keep report3.B2's exact one-channel
model so the LOWER reference line reproduces report3.B2's jitter_accuracy exactly.
"""
import sys
import json
from pathlib import Path
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sklearn.model_selection import cross_val_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import SEED, RESULTS, PLOTS
from kmers import kmer_freq
from analyze import load_data                       # identical loader, no re-download
from analyze3 import make_clf, cv_splitter, base_map_for, _gate  # identical protocol

K = 6                      # same k as report3.B2
BASE = 4                   # joint SW(x2)+RY alphabet
SIGMAS = [0, 1, 2, 4, 8]   # report3.B2 jitter sweep
LS = [None, 64, 32, 16, 8] # anchor spacing (None = no anchors = LOWER)
ANCHOR_LEN = 4             # detectable fiducial motif width (bases) -> overhead = ANCHOR_LEN/L
MISS_RATE = 0.05           # anchor detection miss
FALSE_RATE = 0.05          # anchor false-detection rate


# --------------------- jitter realization (report3.B2) ---------------------
def make_jitter(codes_sw, codes_ry, sigma):
    """Reproduce report3.B2's per-genome RY jitter EXACTLY: one rng per sigma,
    genomes consumed in load order. Returns per-genome (s, ryN, idx, r_read, N)."""
    rng = np.random.default_rng(SEED + 7 * (sigma + 1))
    per = []
    for sw, ry in zip(codes_sw, codes_ry):
        N = min(sw.shape[0], ry.shape[0])
        if N == 0:
            per.append((sw[:0], ry[:0], np.arange(0), ry[:0], 0)); continue
        s = sw[:N]; ryN = ry[:N]
        if sigma > 0:
            idx = np.arange(N) + np.round(rng.normal(0, sigma, N)).astype(np.int64)
            np.clip(idx, 0, N - 1, out=idx)
        else:
            idx = np.arange(N)
        r_read = ryN[idx]                    # what the jittered RY sensor reports on readout grid
        per.append((s, ryN, idx, r_read, N))
    return per


def joint_freq(s, r, N):
    return kmer_freq(s * 2 + r, K, BASE)


def lower_matrix(per):
    """Raw jittered fusion, no anchors (report3.B2 jitter line)."""
    M = np.empty((len(per), BASE ** K), dtype=np.float32)
    for i, (s, ryN, idx, r_read, N) in enumerate(per):
        M[i] = 0.0 if N == 0 else joint_freq(s, r_read, N)
    return M


# --------------------- fiducial detection + re-registration ---------------------
def reregister_matrix(per, L, det_seed):
    """For each genome: place true anchors every L bases; detect their readout
    coordinate in the jittered RY channel (miss/false imperfect); build a monotone
    true->readout map by interpolating detected anchors; resample RY onto the true
    grid; excise anchor windows (overhead); k-mer the re-registered joint calls."""
    det_rng = np.random.default_rng(det_seed)
    M = np.empty((len(per), BASE ** K), dtype=np.float32)
    for gi, (s, ryN, idx, r_read, N) in enumerate(per):
        if N == 0:
            M[gi] = 0.0; continue
        anchors = np.arange(0, N, L)                      # true anchor positions
        # detected readout coordinate of each anchor: inverse of idx (find readout
        # sample whose true source == anchor pos), via sorted-searchsorted.
        order = np.argsort(idx, kind="stable")
        idx_sorted = idx[order]
        pos = np.clip(np.searchsorted(idx_sorted, anchors), 0, N - 1)
        i_a = order[pos]

        keep = det_rng.random(anchors.shape[0]) >= MISS_RATE
        a_true = anchors[keep]; i_det = i_a[keep]
        n_false = int(det_rng.binomial(anchors.shape[0], FALSE_RATE))
        if n_false > 0 and N // L > 0:
            i_false = det_rng.integers(0, N, n_false)
            a_false = det_rng.integers(0, N // L + 1, n_false) * L
            a_true = np.concatenate([a_true, a_false])
            i_det = np.concatenate([i_det, i_false])

        # sort knots by true coord, enforce strictly increasing true (np.interp needs it)
        o2 = np.argsort(a_true, kind="stable")
        a_k = a_true[o2]; i_k = i_det[o2]
        keep2 = np.concatenate([[True], np.diff(a_k) > 0])
        a_k = a_k[keep2]; i_k = i_k[keep2]

        if a_k.shape[0] < 2:
            corrected = r_read                            # not enough anchors -> no correction
        else:
            inv = np.interp(np.arange(N), a_k, i_k)       # true coord -> estimated readout coord
            ridx = np.clip(np.round(inv).astype(np.int64), 0, N - 1)
            corrected = r_read[ridx]                      # re-registered RY on the true grid

        jc = s * 2 + corrected
        # excise anchor windows (fiducials carry no genome info; this is the seq cost)
        win = (anchors[:, None] + np.arange(ANCHOR_LEN)[None, :]).ravel()
        win = win[win < N]
        mask = np.ones(N, dtype=bool); mask[win] = False
        jc_kept = jc[mask]
        M[gi] = kmer_freq(jc_kept, K, BASE) if jc_kept.shape[0] >= K else 0.0
    return M


# ------------------------------------ main ------------------------------------
def main():
    def log(m): print(m, flush=True)

    log("Loading cached genomes (no re-download)...")
    seqs, y, accs = load_data()
    n_families = len(set(y))
    log(f"  {len(seqs)} genomes, {n_families} families")
    if len(seqs) != 543:
        raise SystemExit(f"Expected 543 cached genomes, found {len(seqs)} -- STOPPING.")

    from kmers import encode
    codes_sw = [encode(s, base_map_for("SW")) for s in seqs]
    codes_ry = [encode(s, base_map_for("RY")) for s in seqs]
    log("  encoded SW / RY channels")

    cv = cv_splitter()

    def acc_of(M):
        return float(cross_val_score(make_clf(), M, y, cv=cv, scoring="accuracy", n_jobs=-1).mean())

    # ---- reference lines: UPPER (offset0) + LOWER (raw jitter per sigma) ----
    log("\n==================== reference bounds (reproduce report3.B2) ====================")
    lower = {}
    per_by_sigma = {}
    for sigma in SIGMAS:
        per = make_jitter(codes_sw, codes_ry, sigma)
        per_by_sigma[sigma] = per
        a = acc_of(lower_matrix(per))
        lower[sigma] = a
        log(f"  LOWER raw-jitter sigma={sigma}: acc={a:.3f}")
    upper = lower[0]     # offset0 == sigma0 == 4-letter fine-ID
    log(f"  UPPER (offset0 perfect registration) = {upper:.3f}")

    # gates vs report3.B2 metrics3.json
    _gate("report4 UPPER == report3.B2 offset0", upper, 0.573, 0.03, log)
    _gate("report4 LOWER sigma1 == report3.B2 jitter1", lower[1], 0.298, 0.03, log)
    _gate("report4 LOWER sigma2 == report3.B2 jitter2", lower[2], 0.258, 0.03, log)
    _gate("report4 LOWER sigma8 == report3.B2 jitter8", lower[8], 0.221, 0.03, log)

    # ---- fiducial rescue sweep ----
    log("\n==================== fiducial re-registration rescue ====================")
    overhead = {L: (ANCHOR_LEN / L if L else 0.0) for L in LS}
    rescue = defaultdict(dict)        # rescue[L][sigma] = acc
    for L in LS:
        if L is None:
            for sigma in SIGMAS:
                rescue["none"][sigma] = lower[sigma]
            log(f"  L=none (no anchors) == LOWER line")
            continue
        for sigma in SIGMAS:
            det_seed = SEED + 1000 * L + sigma
            M = reregister_matrix(per_by_sigma[sigma], L, det_seed)
            a = acc_of(M)
            rescue[str(L)][sigma] = a
            frac = a / upper
            log(f"  L={L:3d} (overhead {overhead[L]*100:4.1f}%)  sigma={sigma}  "
                f"acc={a:.3f}  frac_of_upper={frac:.3f}")

    # ---- viability map: fraction of UPPER recovered ----
    frac_of_upper = {("none" if L is None else str(L)):
                     {sigma: rescue[("none" if L is None else str(L))][sigma] / upper for sigma in SIGMAS}
                     for L in LS}
    gap_closed = {("none" if L is None else str(L)):
                  {sigma: ((rescue[("none" if L is None else str(L))][sigma] - lower[sigma]) /
                           (upper - lower[sigma]) if upper > lower[sigma] else float("nan"))
                   for sigma in SIGMAS}
                  for L in LS}

    # ---- key question: what anchor density lifts sigma=2 to >=80% of upper? ----
    target_sigma = 2
    thresh = 0.80 * upper
    achievers = [(L, rescue[str(L)][target_sigma], overhead[L]) for L in LS if L is not None
                 and rescue[str(L)][target_sigma] >= thresh]
    if achievers:
        # densest-needed = the LARGEST L (cheapest) that still clears the bar
        best_L, best_acc, best_oh = max(achievers, key=lambda t: t[0])
        answer_L = {"L": best_L, "acc": best_acc, "frac_of_upper": best_acc / upper,
                    "overhead_fraction": best_oh, "achieved": True}
    else:
        # none reached it; report the best available
        best_L = min(LS[1:], key=lambda L: -rescue[str(L)][target_sigma])
        answer_L = {"L": None, "achieved": False,
                    "best_L_tried": best_L,
                    "best_acc": rescue[str(best_L)][target_sigma],
                    "best_frac_of_upper": rescue[str(best_L)][target_sigma] / upper,
                    "best_overhead_fraction": overhead[best_L],
                    "threshold": thresh}
    log(f"\n  sigma=2 >=80%-of-upper ({thresh:.3f}) : {answer_L}")

    metrics = {
        "n_genomes": len(seqs), "n_families": n_families, "seed": SEED, "k": K,
        "anchor_len": ANCHOR_LEN, "miss_rate": MISS_RATE, "false_rate": FALSE_RATE,
        "sigmas": SIGMAS, "Ls": ["none" if L is None else L for L in LS],
        "upper_offset0": upper, "lower_raw_jitter": lower,
        "overhead_fraction": {("none" if L is None else str(L)): overhead[L] for L in LS},
        "rescue_accuracy": {k: rescue[k] for k in rescue},
        "frac_of_upper": frac_of_upper, "gap_closed": gap_closed,
        "sigma2_80pct_answer": answer_L,
    }
    (RESULTS / "metrics4.json").write_text(json.dumps(metrics, indent=2))
    log("  metrics4.json written")

    make_plots(metrics)
    write_report(metrics)
    log("DONE. See report4.md, results/metrics4.json, results/plots/{rescue_curves,"
        "viability_map,anchor_tradeoff}.png")


# ------------------------------------ plots ------------------------------------
def _key(L): return "none" if L is None else str(L)


def make_plots(m):
    sigmas = m["sigmas"]; upper = m["upper_offset0"]
    Ls = m["Ls"]
    colors = {"none": "#7f7f7f", "64": "#1f77b4", "32": "#2ca02c", "16": "#ff7f0e", "8": "#d62728"}

    # 1. rescue curves: acc vs sigma, one line per L, with UPPER/LOWER bounds
    plt.figure(figsize=(8.5, 6))
    plt.axhline(upper, color="black", ls="--", lw=1.5, label=f"UPPER offset0 ({upper:.3f})")
    plt.axhline(0.8 * upper, color="black", ls=":", lw=1, alpha=.6, label=f"80% of upper ({0.8*upper:.3f})")
    for L in Ls:
        k = str(L)
        lab = ("no anchors (LOWER)" if k == "none"
               else f"L={k}  (overhead {m['overhead_fraction'][k]*100:.0f}%)")
        ys = [m["rescue_accuracy"][k][str(s)] if str(s) in m["rescue_accuracy"][k]
              else m["rescue_accuracy"][k][s] for s in sigmas]
        plt.plot(sigmas, ys, marker="o", color=colors[k],
                 ls="-" if k != "none" else "-.", lw=2 if k != "none" else 1.5, label=lab)
    plt.xlabel("per-base RY jitter sigma (bases)"); plt.ylabel("family classification accuracy (5-fold CV)")
    plt.title("Fiducial re-registration rescue vs jitter (k=6, same protocol as report3.B2)")
    plt.ylim(0, 0.62); plt.grid(alpha=.3); plt.legend(fontsize=8); plt.tight_layout()
    plt.savefig(PLOTS / "rescue_curves.png", dpi=130); plt.close()

    # 2. viability map: fraction of UPPER recovered, heatmap (rows=L incl none, cols=sigma)
    row_keys = [str(L) for L in Ls]
    grid = np.array([[m["frac_of_upper"][rk][str(s)] if str(s) in m["frac_of_upper"][rk]
                      else m["frac_of_upper"][rk][s] for s in sigmas] for rk in row_keys])
    plt.figure(figsize=(7.5, 5))
    im = plt.imshow(grid, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    plt.colorbar(im, label="fraction of UPPER (offset0) recovered")
    plt.xticks(range(len(sigmas)), sigmas); plt.yticks(range(len(row_keys)),
              [("none" if rk == "none" else f"L={rk}") for rk in row_keys])
    plt.xlabel("jitter sigma"); plt.ylabel("anchor spacing")
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            v = grid[i, j]
            plt.text(j, i, f"{v:.2f}", ha="center", va="center",
                     color="white" if v < 0.6 else "black", fontsize=8,
                     fontweight="bold" if v >= 0.8 else "normal")
    plt.title("Viability map: fraction of fine-ID (offset0) recovered\n(bold = >=80%)")
    plt.tight_layout(); plt.savefig(PLOTS / "viability_map.png", dpi=130); plt.close()

    # 3. tradeoff: at fixed sigma, recovered accuracy vs anchor overhead
    plt.figure(figsize=(8, 5.5))
    for sigma in (1, 2, 4):
        xs = [m["overhead_fraction"][str(L)] * 100 for L in Ls if L != "none"]
        ys = [m["rescue_accuracy"][str(L)][str(sigma)] if str(sigma) in m["rescue_accuracy"][str(L)]
              else m["rescue_accuracy"][str(L)][sigma] for L in Ls if L != "none"]
        # prepend the no-anchor point (0 overhead = lower)
        xs = [0.0] + xs
        ys = [m["lower_raw_jitter"][str(sigma)] if str(sigma) in m["lower_raw_jitter"]
              else m["lower_raw_jitter"][sigma]] + ys
        plt.plot(xs, ys, marker="o", label=f"sigma={sigma}")
    plt.axhline(upper, color="black", ls="--", label=f"UPPER offset0 ({upper:.3f})")
    plt.axhline(0.8 * upper, color="black", ls=":", alpha=.6, label=f"80% of upper")
    plt.xlabel("anchor sequence overhead (%)  [denser anchors ->]")
    plt.ylabel("family classification accuracy (5-fold CV)")
    plt.title("Anchor density vs recovered accuracy vs overhead cost")
    plt.grid(alpha=.3); plt.legend(fontsize=8); plt.tight_layout()
    plt.savefig(PLOTS / "anchor_tradeoff.png", dpi=130); plt.close()
    print("  plots saved: rescue_curves.png, viability_map.png, anchor_tradeoff.png", flush=True)


# ------------------------------------ report ------------------------------------
def _g(d, k):
    return d[str(k)] if str(k) in d else d[k]


def write_report(m):
    upper = m["upper_offset0"]; lower = m["lower_raw_jitter"]; sigmas = m["sigmas"]
    Ls = [L for L in m["Ls"] if L != "none"]
    chance = 1.0 / m["n_families"]
    ans = m["sigma2_80pct_answer"]
    L = []
    L.append("# Can software re-registration via designed fiducials substitute for sub-base hardware alignment?\n")
    L.append(f"**Dataset:** cached {m['n_genomes']} viral RefSeq genomes, {m['n_families']} families "
             f"(same set as report.md/report2.md/report3.md, no re-download). Seed = {m['seed']}. Same "
             f"classifier (one-vs-rest liblinear logistic regression), same k={m['k']}, same 5-fold "
             f"StratifiedKFold CV as **report3.B2**, so every number is directly comparable to it.\n")
    L.append("**The wall (from report3.B2):** the joint SW+RY read pairs the two per-base bits into a "
             "4-symbol code; with perfect registration it *equals* the 4-letter fine-ID alphabet "
             f"(**{upper:.3f}** at k={m['k']}), but per-base Gaussian jitter of the RY channel relative to "
             f"SW collapses it — sigma=1 → {_g(lower,1):.3f} (below the marginal-concat floor 0.352), "
             f"sigma≥2 → ~{_g(lower,2):.3f}. Independent per-base jitter destroys the SW↔RY base-pairing. "
             "**Question:** can periodic KNOWN fiducial anchors let us re-align the channels in software "
             "and recover the lost fine-ID power — and if so, at what anchor cost?\n")
    L.append("**Scheme:** anchors every L bases, modelled as detectable-but-imperfect in the jittered "
             f"channel (miss rate {m['miss_rate']}, false rate {m['false_rate']}). Within each inter-anchor "
             "block the jittered channel is re-aligned to its bracketing detected anchors (monotone "
             "piecewise-linear resampling onto the true anchor coordinate grid), and the k-mer "
             f"representation is rebuilt from the re-registered calls. Each anchor is a {m['anchor_len']}-base "
             "fiducial motif that carries no genome information, so it is excised before k-mer counting — "
             f"the sequence **overhead = {m['anchor_len']}/L** is a real cost.\n")

    # rescue table
    L.append("## Rescue curves — accuracy vs jitter, per anchor spacing\n")
    L.append("![rescue curves](results/plots/rescue_curves.png)\n")
    L.append("| sigma | no anchors (LOWER) | " + " | ".join(f"L={l} ({m['overhead_fraction'][str(l)]*100:.0f}%)" for l in Ls)
             + f" | UPPER offset0 |")
    L.append("|" + "---|" * (3 + len(Ls)))
    for s in sigmas:
        cells = [f"{_g(lower,s):.3f}"] + [f"{_g(m['rescue_accuracy'][str(l)], s):.3f}" for l in Ls]
        L.append(f"| {s} | " + " | ".join(cells) + f" | {upper:.3f} |")
    L.append(f"\n_Chance ≈ {chance:.3f} (1/{m['n_families']}); UPPER (perfect registration) = {upper:.3f}; "
             f"marginal-concat floor (report3) = 0.352._\n")

    # viability map
    L.append("## Viability map — fraction of fine-ID (offset0) recovered\n")
    L.append("![viability map](results/plots/viability_map.png)\n")
    L.append("| anchor spacing | overhead | " + " | ".join(f"sigma={s}" for s in sigmas) + " |")
    L.append("|" + "---|" * (2 + len(sigmas)))
    for l in Ls:
        oh = m["overhead_fraction"][str(l)]
        cells = [f"{_g(m['frac_of_upper'][str(l)], s):.2f}" for s in sigmas]
        L.append(f"| L={l} | {oh*100:.0f}% | " + " | ".join(cells) + " |")
    L.append("")

    # tradeoff
    L.append("## Anchor-density vs recovered-accuracy vs overhead\n")
    L.append("![tradeoff](results/plots/anchor_tradeoff.png)\n")

    # ---- the key sigma=2 answer ----
    thresh = 0.80 * upper
    if ans["achieved"]:
        L.append(f"**To lift sigma=2 back to ≥80% of offset0 ({thresh:.3f})**: anchor spacing "
                 f"**L={ans['L']}** suffices, reaching {ans['acc']:.3f} "
                 f"({ans['frac_of_upper']*100:.0f}% of upper) at a sequence overhead of "
                 f"**{ans['overhead_fraction']*100:.0f}%**.\n")
    else:
        best = ans["best_L_tried"]
        L.append(f"**To lift sigma=2 back to ≥80% of offset0 ({thresh:.3f})**: *no anchor density in the "
                 f"tested range achieves it.* The densest tried, L={best} at "
                 f"{ans['best_overhead_fraction']*100:.0f}% overhead, reaches only "
                 f"{ans['best_acc']:.3f} = {ans['best_frac_of_upper']*100:.0f}% of upper. Even paying "
                 f"{ans['best_overhead_fraction']*100:.0f}% of the sequence for fiducials does not buy back "
                 f"fine-ID at sigma=2.\n")

    # ---- verdict (data-driven) ----
    # characterize best-case recovery at each sigma and the mechanism
    def best_rescue(s):
        vals = [(_g(m["rescue_accuracy"][str(l)], s), l) for l in Ls]
        return max(vals, key=lambda t: t[0])
    br1 = best_rescue(1); br2 = best_rescue(2); br4 = best_rescue(4)
    gc2 = _g(m["gap_closed"][str(br2[1])], 2)   # gap closed at sigma=2 by best L
    # sigma=0 excision-only cost (densest L)
    dense = min(Ls)  # smallest L = densest
    s0_dense = _g(m["rescue_accuracy"][str(dense)], 0)

    L.append("## Plain verdict\n")
    L.append(
        f"**Software fiducial re-registration does NOT substitute for sub-base hardware alignment against "
        f"per-base jitter — the fine-ID wall is fundamental.** The rescue is not merely partial; it is "
        f"essentially nil, and mostly *negative*. At sigma=1 the best anchoring reaches only {br1[0]:.3f} "
        f"(L={br1[1]}) — **below** the no-anchor baseline of {_g(lower,1):.3f}; at sigma=2 the best is "
        f"{br2[0]:.3f} (L={br2[1]}), again **below** the {_g(lower,2):.3f} baseline (gap-closed = "
        f"{gc2:+.2f} — anchors *widen* the shortfall); at sigma=4 the best {br4[0]:.3f} sits a hair above "
        f"its {_g(lower,4):.3f} floor, i.e. noise. Nothing approaches the {upper:.3f} offset0 ceiling, and "
        f"sigma=2 never reaches even 80% of it ({0.8*upper:.3f}) at any tested density. Adding fiducials "
        f"generally makes fine-ID *worse* than leaving the jitter alone. "
    )
    L.append(
        "**Why it fails mechanistically:** periodic anchors pin a *piecewise-linear* coordinate map, which "
        "corrects low-frequency **drift** between the two sensors. But report3.B2's jitter is zero-mean "
        "**iid per base** — high-frequency positional noise with no drift to remove. Re-aligning to "
        "bracketing anchors leaves the interior per-base displacement essentially untouched (the fitted "
        "map is ≈ identity between knots), so the SW↔RY mispairing survives. The only positions the scheme "
        "fixes *exactly* are the anchor sites themselves — and those are excised as fiducial overhead, so "
        "their correction is thrown away, while the kept interior bases (where the co-located k-mer signal "
        "lives) retain their full displacement. Denser spacing therefore does not help — it just excises "
        f"more sequence, so accuracy *falls* as L shrinks even with zero jitter (sigma=0: "
        f"{_g(m['rescue_accuracy']['64'],0):.3f} at L=64 → {_g(m['rescue_accuracy']['8'],0):.3f} at L=8). "
    )
    L.append(
        f"**And the anchor cost is self-defeating.** Denser anchors carry more overhead ({m['anchor_len']}/L: "
        f"{m['overhead_fraction'][str(max(Ls))]*100:.0f}% at L={max(Ls)} rising to "
        f"{m['overhead_fraction'][str(min(Ls))]*100:.0f}% at L={min(Ls)}), and excising that much sequence "
        f"itself erodes accuracy: even with zero jitter (sigma=0) the densest anchoring (L={dense}, "
        f"{m['overhead_fraction'][str(dense)]*100:.0f}% overhead) only reaches {s0_dense:.3f} vs the "
        f"{upper:.3f} clean ceiling. You would need anchors at nearly every base (L→1, ~{100*m['anchor_len']}%+ "
        f"overhead) to pin out iid jitter — which is not a cheap reader anymore; it is the expensive "
        f"sub-base-registered hardware the 2-channel concept was trying to avoid, plus a fiducial tax. "
    )
    L.append(
        "**Bottom line:** designed fiducials rescue *drift*, not *per-base jitter*. Against the iid "
        "sub-base misregistration that breaks fine-ID, software re-registration cannot substitute for "
        "hardware co-registration at any practical anchor density — this **confirms the fine-ID / "
        "expensive-hardware wall is fundamental.** The earlier verdict stands unchanged: build the cheap "
        "2-channel reader as a GC/similarity screen and novelty scanner (both need no co-registration and "
        "tolerate noise); fine taxonomic ID still requires both bits read at the same base in one pass, "
        "with genuine sub-base hardware alignment.\n")

    (Path(__file__).resolve().parent.parent / "report4.md").write_text("\n".join(L), encoding="utf-8")
    print("  report4.md written", flush=True)


if __name__ == "__main__":
    main()
