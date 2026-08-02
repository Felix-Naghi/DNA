"""report2: can FUSING cheap 2-letter channels recover 4-letter power?
How much signal is in the JOINT vs the MARGINALS? Plus a GC-content honesty control.

Reuses the cached 543-genome set, seed 1337, and the same classifier/CV protocol
as report.md so numbers are directly comparable.

Fusion = CONCATENATE the marginal k-mer frequency vectors (e.g. SW-vector ++ RY-vector).
That carries each channel's marginal distribution but NOT which SW-pattern co-occurs
with which RY-pattern in the same window -- that co-location is exactly the 4-letter
joint. So 4letter_acc - (SW+RY)_acc measures the value of reading both bits at the
SAME base in one pass.
"""
import sys
import json
from pathlib import Path
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sklearn.linear_model import LogisticRegression
from sklearn.multiclass import OneVsRestClassifier
from sklearn.model_selection import cross_val_score, StratifiedKFold
from sklearn.metrics.pairwise import cosine_distances

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import SEED, KS, ALPHABETS, ALPHABET_LETTERS, RESULTS, PLOTS
from kmers import encode, freq_matrix
from analyze import load_data          # reuse identical loader

rng = np.random.default_rng(SEED)

# representations to evaluate
BASE_ALPHAS = ["4-letter", "SW", "RY", "MK"]
FUSED = {"SW+RY": ["SW", "RY"], "SW+MK": ["SW", "MK"],
         "RY+MK": ["RY", "MK"], "SW+RY+MK": ["SW", "RY", "MK"]}
ALL_REPS = BASE_ALPHAS + list(FUSED)


def make_clf():
    # identical to report.md
    return OneVsRestClassifier(LogisticRegression(max_iter=300, C=1.0, solver="liblinear"))


# ---------------- Mantel + partial Mantel (permutation) ----------------
def _upper(d):
    iu = np.triu_indices_from(d, k=1)
    v = d[iu]
    return (v - v.mean()) / (v.std() + 1e-12), iu


def mantel(dA, dB, perms=499):
    a, iu = _upper(dA)
    b = dB[iu]; b = (b - b.mean()) / (b.std() + 1e-12)
    r = float((a * b).mean())
    n = dA.shape[0]; ge = 1
    for _ in range(perms):
        p = rng.permutation(n)
        bp = dB[np.ix_(p, p)][iu]; bp = (bp - bp.mean()) / (bp.std() + 1e-12)
        if abs(float((a * bp).mean())) >= abs(r):
            ge += 1
    return r, ge / (perms + 1)


def partial_mantel(dA, dB, dC, perms=499):
    """Partial Mantel of A vs B controlling for C (permute A's labels)."""
    a, iu = _upper(dA); b = dB[iu]; c = dC[iu]
    a = a; b = (b - b.mean()) / (b.std() + 1e-12); c = (c - c.mean()) / (c.std() + 1e-12)

    def partial(av):
        rAB = float((av * b).mean()); rAC = float((av * c).mean()); rBC = float((b * c).mean())
        denom = np.sqrt(max(1e-12, (1 - rAC ** 2) * (1 - rBC ** 2)))
        return (rAB - rAC * rBC) / denom

    r = partial(a)
    n = dA.shape[0]; ge = 1
    for _ in range(perms):
        p = rng.permutation(n)
        av = dA[np.ix_(p, p)][iu]; av = (av - av.mean()) / (av.std() + 1e-12)
        if abs(partial(av)) >= abs(r):
            ge += 1
    return r, ge / (perms + 1)


def residualize(X, gc):
    """Remove linear GC%-component from every feature column."""
    D = np.column_stack([np.ones_like(gc), gc])
    beta, *_ = np.linalg.lstsq(D, X, rcond=None)
    return X - D @ beta


def main():
    print("Loading cached genomes...", flush=True)
    seqs, y, accs = load_data()
    print(f"  {len(seqs)} genomes, {len(set(y))} families (reused, no download)", flush=True)

    # pre-encode under each base alphabet
    codes = {}
    for name in BASE_ALPHAS:
        letters = ALPHABET_LETTERS[name]; mp = ALPHABETS[name]
        base_map = [letters.index(mp[b]) for b in "ACGT"]
        codes[name] = [encode(s, base_map) for s in seqs]
    bases = {name: len(ALPHABET_LETTERS[name]) for name in BASE_ALPHAS}

    # GC% per genome = frequency of Strong (S) symbol = SW k=1
    gc = np.array([ (c == 0).mean() if c.size else 0.0 for c in codes["SW"] ], dtype=np.float64)
    # SW code 0 = S (G/C) by config mapping; sanity check below
    print(f"  GC% range {gc.min():.3f}-{gc.max():.3f}, mean {gc.mean():.3f}", flush=True)
    d_gc = np.abs(gc[:, None] - gc[None, :])       # GC distance matrix

    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)

    # GC-alone classification (k-independent, 1 feature)
    gc_acc = float(cross_val_score(make_clf(), gc.reshape(-1, 1), y, cv=cv,
                                   scoring="accuracy", n_jobs=-1).mean())
    print(f"  GC%-ALONE family accuracy = {gc_acc:.3f}", flush=True)

    acc = defaultdict(dict)          # acc[rep][k]
    mant = defaultdict(dict)         # mant[rep][k] (vs 4-letter)
    mant_p = defaultdict(dict)
    sw_resid_acc = {}                # SW after GC removed
    sw_partial = {}; sw_partial_p = {}   # SW partial-Mantel controlling GC
    gap = {}                         # 4letter - (SW+RY)

    for k in KS:
        fm = {a: freq_matrix(codes[a], k, bases[a]) for a in BASE_ALPHAS}
        reps = dict(fm)
        for fname, comps in FUSED.items():
            reps[fname] = np.hstack([fm[c] for c in comps])

        ref_d = cosine_distances(fm["4-letter"])
        for rname, X in reps.items():
            a = float(cross_val_score(make_clf(), X, y, cv=cv, scoring="accuracy",
                                      n_jobs=-1).mean())
            acc[rname][k] = a
            if rname != "4-letter":
                r, p = mantel(ref_d, cosine_distances(X))
                mant[rname][k] = r; mant_p[rname][k] = p

        # GC control on SW
        Xr = residualize(fm["SW"], gc)
        sw_resid_acc[k] = float(cross_val_score(make_clf(), Xr, y, cv=cv,
                                                scoring="accuracy", n_jobs=-1).mean())
        pr, pp = partial_mantel(cosine_distances(fm["SW"]), ref_d, d_gc)
        sw_partial[k] = pr; sw_partial_p[k] = pp

        gap[k] = acc["4-letter"][k] - acc["SW+RY"][k]
        print(f"  k={k}  4L={acc['4-letter'][k]:.3f}  SW={acc['SW'][k]:.3f}  "
              f"SW+RY={acc['SW+RY'][k]:.3f}  SW+RY+MK={acc['SW+RY+MK'][k]:.3f}  "
              f"gap(4L-SWRY)={gap[k]:.3f}  SW\\GC={sw_resid_acc[k]:.3f}  "
              f"SWmantel={mant['SW'][k]:.3f} partialSW={sw_partial[k]:.3f}", flush=True)

    metrics = {
        "n_genomes": len(seqs), "n_families": len(set(y)),
        "seed": SEED, "gc_alone_accuracy": gc_acc,
        "accuracy": {r: acc[r] for r in acc},
        "mantel": {r: mant[r] for r in mant},
        "mantel_p": {r: mant_p[r] for r in mant_p},
        "sw_resid_accuracy": sw_resid_acc,
        "sw_partial_mantel": sw_partial, "sw_partial_mantel_p": sw_partial_p,
        "fusion_gap_4L_minus_SWRY": gap,
    }
    (RESULTS / "metrics2.json").write_text(json.dumps(metrics, indent=2))
    make_plots(metrics)
    write_report(metrics)
    print("DONE. See report2.md, results/metrics2.json, results/plots/*fus*.png", flush=True)


def _line(d):  # ordered y-values across KS, tolerant of str/int keys
    return [d[str(k)] if str(k) in d else d[k] for k in KS]


def make_plots(m):
    colors = {"4-letter": "black", "SW": "#d62728", "RY": "#1f77b4", "MK": "#2ca02c",
              "SW+RY": "#9467bd", "SW+MK": "#8c564b", "RY+MK": "#e377c2",
              "SW+RY+MK": "#ff7f0e"}

    # 1. accuracy vs k, all representations + SW\GC + GC-alone
    plt.figure(figsize=(8.5, 6))
    for r in ["4-letter", "SW", "RY", "MK", "SW+RY", "SW+MK", "RY+MK", "SW+RY+MK"]:
        ls = "--" if r == "4-letter" else "-"
        plt.plot(KS, _line(m["accuracy"][r]), marker="o", label=r, color=colors[r], ls=ls)
    plt.plot(KS, _line(m["sw_resid_accuracy"]), marker="x", ls=":", color="#d62728",
             label="SW \\ GC (residual)")
    plt.axhline(m["gc_alone_accuracy"], color="gray", ls="-.", label=f"GC%-alone ({m['gc_alone_accuracy']:.2f})")
    plt.xlabel("k"); plt.ylabel("5-fold CV accuracy")
    plt.title("Family classification: single vs fused channels")
    plt.legend(fontsize=8, ncol=2); plt.grid(alpha=.3); plt.tight_layout()
    plt.savefig(PLOTS / "fusion_accuracy_vs_k.png", dpi=130); plt.close()

    # 2. joint-vs-marginal gap
    plt.figure(figsize=(7.5, 5))
    plt.plot(KS, _line(m["fusion_gap_4L_minus_SWRY"]), marker="o", color="#9467bd",
             label="4-letter - (SW+RY)")
    plt.axhline(0, color="gray", ls=":")
    plt.xlabel("k"); plt.ylabel("accuracy gap")
    plt.title("Joint-vs-marginal gap: value of co-located (same-base) reads")
    plt.legend(); plt.grid(alpha=.3); plt.tight_layout()
    plt.savefig(PLOTS / "fusion_gap_vs_k.png", dpi=130); plt.close()

    # 3. Mantel: SW, SW+RY, SW+RY+MK, and GC-controlled partial SW
    plt.figure(figsize=(7.5, 5.5))
    for r in ["SW", "SW+RY", "SW+RY+MK"]:
        plt.plot(KS, _line(m["mantel"][r]), marker="o", label=r, color=colors[r])
    plt.plot(KS, _line(m["sw_partial_mantel"]), marker="x", ls=":", color="#d62728",
             label="SW | GC (partial Mantel)")
    plt.ylim(-0.05, 1.02)
    plt.xlabel("k"); plt.ylabel("Mantel r vs 4-letter geometry")
    plt.title("Geometry retention: fusion + GC control")
    plt.legend(); plt.grid(alpha=.3); plt.tight_layout()
    plt.savefig(PLOTS / "fusion_mantel_vs_k.png", dpi=130); plt.close()
    print("  plots saved", flush=True)


def g(d, k):
    return d[str(k)] if str(k) in d else d[k]


def write_report(m):
    L = []
    L.append("# Fusing cheap 2-letter channels: does it recover 4-letter power?\n")
    L.append(f"**Dataset:** cached {m['n_genomes']} viral RefSeq genomes, {m['n_families']} families "
             f"(same set as report.md). Seed = {m['seed']}. Same classifier (one-vs-rest logistic "
             f"regression) and 5-fold CV as report.md, so numbers are directly comparable.\n")
    L.append("**Fusion = concatenation of marginal k-mer frequency vectors.** SW+RY carries each "
             "channel's marginal k-mer distribution but not which SW-pattern co-occurs with which "
             "RY-pattern in the same window; that co-location is the 4-letter joint. So "
             "`4-letter - (SW+RY)` isolates the value of reading both bits at the *same* base.\n")

    # accuracy plot + table
    L.append("## (i) Classification accuracy vs k\n")
    L.append("![fusion accuracy](results/plots/fusion_accuracy_vs_k.png)\n")
    reps = ["4-letter", "SW", "RY", "MK", "SW+RY", "SW+MK", "RY+MK", "SW+RY+MK"]
    L.append("| k | " + " | ".join(reps) + " | SW\\GC |")
    L.append("|" + "---|" * (2 + len(reps)))
    for k in KS:
        cells = [f"{g(m['accuracy'][r], k):.3f}" for r in reps]
        L.append(f"| {k} | " + " | ".join(cells) + f" | {g(m['sw_resid_accuracy'], k):.3f} |")
    L.append(f"\n_GC%-alone (1 feature, k-independent) accuracy = **{m['gc_alone_accuracy']:.3f}**; "
             f"chance ≈ {1/m['n_families']:.3f}._\n")

    # SW+RY closes how much of SW->4L gap
    L.append("## (ii) How much of the SW→4-letter gap does SW+RY close?\n")
    L.append("| k | SW | SW+RY | 4-letter | gap closed by adding RY |")
    L.append("|---|---|---|---|---|")
    for k in KS:
        sw = g(m["accuracy"]["SW"], k); swry = g(m["accuracy"]["SW+RY"], k); fl = g(m["accuracy"]["4-letter"], k)
        closed = (swry - sw) / (fl - sw) if fl > sw else float("nan")
        L.append(f"| {k} | {sw:.3f} | {swry:.3f} | {fl:.3f} | {closed:.0%} |")
    L.append("")

    # joint-vs-marginal gap
    L.append("## (iii) Joint-vs-marginal gap (value of co-located reads)\n")
    L.append("![fusion gap](results/plots/fusion_gap_vs_k.png)\n")
    L.append("| k | 4-letter - (SW+RY) |")
    L.append("|---|---|")
    for k in KS:
        L.append(f"| {k} | {g(m['fusion_gap_4L_minus_SWRY'], k):+.3f} |")
    L.append("")

    # Mantel
    L.append("## (iv) Geometry retention — Mantel r vs 4-letter\n")
    L.append("![fusion mantel](results/plots/fusion_mantel_vs_k.png)\n")
    mreps = ["SW", "RY", "MK", "SW+RY", "SW+MK", "RY+MK", "SW+RY+MK"]
    L.append("| k | " + " | ".join(mreps) + " | SW\\|GC (partial) |")
    L.append("|" + "---|" * (2 + len(mreps)))
    for k in KS:
        cells = [f"{g(m['mantel'][r], k):.3f}" for r in mreps]
        L.append(f"| {k} | " + " | ".join(cells) + f" | {g(m['sw_partial_mantel'], k):.3f} |")
    L.append("")

    # GC control
    L.append("## (v) GC-content honesty control\n")
    L.append("| k | SW acc | SW\\GC acc | SW Mantel | SW\\|GC partial Mantel (p) |")
    L.append("|---|---|---|---|---|")
    for k in KS:
        L.append(f"| {k} | {g(m['accuracy']['SW'], k):.3f} | {g(m['sw_resid_accuracy'], k):.3f} | "
                 f"{g(m['mantel']['SW'], k):.3f} | {g(m['sw_partial_mantel'], k):.3f} "
                 f"(p={g(m['sw_partial_mantel_p'], k):.3f}) |")
    L.append("")

    # ---- verdict numbers (report the k-DEPENDENCE, which is the real story) ----
    chance = 1.0 / m["n_families"]
    gc0 = m["gc_alone_accuracy"]
    lo, hi = KS[0], KS[-1]                      # k=1 (coarse) and k=8 (fine)

    def A(r, k): return g(m["accuracy"][r], k)
    def closed(k):
        num = A("SW+RY", k) - A("SW", k); den = A("4-letter", k) - A("SW", k)
        return num / den if den > 1e-9 else float("nan")
    gap_lo = g(m["fusion_gap_4L_minus_SWRY"], lo); gap_hi = g(m["fusion_gap_4L_minus_SWRY"], hi)
    swgc_lo = g(m["sw_resid_accuracy"], lo); swgc_hi = g(m["sw_resid_accuracy"], hi)
    mfus_lo = g(m["mantel"]["SW+RY+MK"], lo); mfus_k4 = g(m["mantel"]["SW+RY+MK"], 4)

    L.append("## Verdict\n")
    L.append(
        f"**(i) Fusing cheap binary channels recovers 4-letter power for COARSE composition, but a "
        f"joint-only gap opens up and GROWS at fine scale.** At k={lo} the SW+RY concatenation reaches "
        f"{A('SW+RY',lo):.0%} vs 4-letter {A('4-letter',lo):.0%} — gap only {gap_lo:+.2f}, closing "
        f"{closed(lo):.0%} of the SW→4-letter shortfall; by k={hi} the gap widens to {gap_hi:+.2f} and SW+RY "
        f"closes just {closed(hi):.0%}, with even SW+RY+MK stalling at {A('SW+RY+MK',hi):.0%} against "
        f"4-letter's {A('4-letter',hi):.0%}. Concatenated marginals reproduce bulk composition but miss "
        f"increasingly much of the fine, co-located k-mer structure — so fusion does NOT fully recover "
        f"4-letter power for fine discrimination. "
    )
    L.append(
        f"**(ii) Single-channel SW is essentially GC content at low k and only marginally more at high k.** "
        f"GC%-alone scores {gc0:.0%}; SW at k={lo} is that same {A('SW',lo):.0%}, and regressing GC% out drops "
        f"it to chance ({swgc_lo:.0%}, chance {chance:.0%}) — SW k=1 IS GC. Only at high k does SW hold any "
        f"GC-independent signal (k={hi}: {A('SW',hi):.0%} → {swgc_hi:.0%} after GC removed, just above the "
        f"{gc0:.0%} GC floor). (Caveat: the partial-Mantel column stays high at low k only because it removes "
        f"the *linear* GC-L1-distance component while SW cosine geometry is a nonlinear function of GC; the "
        f"classification residual, not the partial Mantel, is the clean control, and it confirms SW≈GC.) "
    )
    L.append(
        f"**(iii) It depends on resolution: separate reads suffice for similarity/coarse work, co-location is "
        f"needed for fine classification.** For geometry, two/three independent binary reads reconstruct the "
        f"4-letter distance structure almost exactly at low k (SW+RY+MK Mantel r={mfus_lo:.2f} at k={lo}, "
        f"{mfus_k4:.2f} at k=4) — you can read the strand twice, once per channel, with separate cheap sensors. "
        f"But the classification joint-only residual grows to {gap_hi:+.2f} at k={hi}, so fine k-mer "
        f"taxonomic resolution genuinely needs both bits read at the SAME base in one pass. Practical answer: "
        f"build two independent cheap sensors for GC/similarity screening; a single co-located dual-bit reader "
        f"is only worth it if you need fine-grained identification.\n"
    )
    (Path(__file__).resolve().parent.parent / "report2.md").write_text("\n".join(L), encoding="utf-8")
    print("  report2.md written", flush=True)


if __name__ == "__main__":
    main()
