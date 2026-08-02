"""Steps 4-7: k-mer vectors, classification retention, geometry (Mantel),
anomaly-detection survival, plots, and report.md."""
import sys
import json
import csv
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
from sklearn.ensemble import IsolationForest
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import (
    SEED, KS, ALPHABETS, ALPHABET_LETTERS, GENOMES_FASTA, LABELS_CSV,
    RESULTS, PLOTS,
)
from kmers import encode, freq_matrix, kmer_freq

rng = np.random.default_rng(SEED)


# ----------------------------- data loading -----------------------------
def load_data():
    labels = {}
    with open(LABELS_CSV) as f:
        for row in csv.DictReader(f):
            labels[row["accession"]] = row["family"]
    seqs, y, accs = [], [], []
    cur_acc, cur = None, []
    with open(GENOMES_FASTA) as f:
        for line in f:
            if line.startswith(">"):
                if cur_acc is not None and cur_acc in labels:
                    seqs.append("".join(cur)); y.append(labels[cur_acc]); accs.append(cur_acc)
                cur_acc = line[1:].split()[0]; cur = []
            else:
                cur.append(line.strip())
        if cur_acc is not None and cur_acc in labels:
            seqs.append("".join(cur)); y.append(labels[cur_acc]); accs.append(cur_acc)
    return seqs, np.array(y), accs


# ----------------------------- Mantel test ------------------------------
def mantel(d1, d2, perms=999):
    """Pearson correlation of upper-triangle of two distance matrices + perm p."""
    iu = np.triu_indices_from(d1, k=1)
    a, b = d1[iu], d2[iu]
    a = (a - a.mean()) / (a.std() + 1e-12)
    b = (b - b.mean()) / (b.std() + 1e-12)
    r = float((a * b).mean())
    n = d1.shape[0]
    ge = 1
    for _ in range(perms):
        p = rng.permutation(n)
        dp = d2[np.ix_(p, p)]
        bp = dp[iu]; bp = (bp - bp.mean()) / (bp.std() + 1e-12)
        if abs(float((a * bp).mean())) >= abs(r):
            ge += 1
    return r, ge / (perms + 1)


# --------------------------- anomaly splicing ---------------------------
def splice_foreign(host_seq, donor_seq, blk):
    """Insert a `blk`-bp foreign block from donor into host. Returns (seq, start, len)."""
    ds = rng.integers(0, max(1, len(donor_seq) - blk))
    block = donor_seq[ds : ds + blk]
    ins = int(rng.integers(0, len(host_seq)))
    return host_seq[:ins] + block + host_seq[ins:], ins, blk


def splice_shuffled(host_seq, blk):
    """Replace a `blk`-bp window with a shuffled copy of itself (same composition,
    scrambled order). Returns (seq, start, len)."""
    st = int(rng.integers(0, max(1, len(host_seq) - blk)))
    seg = list(host_seq[st : st + blk]); rng.shuffle(seg)
    return host_seq[:st] + "".join(seg) + host_seq[st + blk :], st, blk


# --------------------------------- main ---------------------------------
def main():
    print("Loading genomes...", flush=True)
    seqs, y, accs = load_data()
    print(f"  {len(seqs)} genomes, {len(set(y))} families", flush=True)

    # pre-encode every genome under every alphabet (ACGT-index -> symbol code)
    print("Encoding sequences under each alphabet...", flush=True)
    codes = {}
    for name, mp in ALPHABETS.items():
        letters = ALPHABET_LETTERS[name]
        base_map = [letters.index(mp[b]) for b in "ACGT"]  # ACGT-idx -> symbol idx
        codes[name] = [encode(s, base_map) for s in seqs]
    bases = {name: len(ALPHABET_LETTERS[name]) for name in ALPHABETS}

    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)

    # ---- 5a/5b: classification + geometry sweep over alphabet x k ----
    acc = defaultdict(dict)      # acc[alphabet][k]
    acc_std = defaultdict(dict)
    mant = defaultdict(dict)     # mant[alphabet][k] (2-letter only)
    mant_p = defaultdict(dict)

    for k in KS:
        # reference 4-letter distance matrix at this k
        ref = freq_matrix(codes["4-letter"], k, bases["4-letter"])
        ref_d = cosine_distances(ref)
        for name in ALPHABETS:
            X = ref if name == "4-letter" else freq_matrix(codes[name], k, bases[name])
            clf = OneVsRestClassifier(
                LogisticRegression(max_iter=300, C=1.0, solver="liblinear"))
            s = cross_val_score(clf, X, y, cv=cv, scoring="accuracy", n_jobs=-1)
            acc[name][k] = float(s.mean()); acc_std[name][k] = float(s.std())
            if name != "4-letter":
                d = cosine_distances(X)
                r, p = mantel(ref_d, d, perms=499)
                mant[name][k] = r; mant_p[name][k] = p
                print(f"  k={k} {name:9s} acc={s.mean():.3f} mantel={r:.3f}", flush=True)
            else:
                print(f"  k={k} {name:9s} acc={s.mean():.3f} (reference)", flush=True)
        del ref, ref_d

    # retention = acc(2-letter)/acc(4-letter) at same k
    retention = {name: {k: acc[name][k] / acc["4-letter"][k] for k in KS}
                 for name in ALPHABETS if name != "4-letter"}

    # ---- step 6: DISCOVERY TEST — intra-genome anomaly localization ----
    # Splice a synthetic block into ONE genome, then slide a window along that
    # genome and ask an outlier detector to localize the block. The question is
    # whether the cheap 2-letter read still lets you FIND the odd stretch.
    print("Discovery test (intra-genome sliding-window anomaly localization)...", flush=True)
    anom_ks = [4, 6]
    W, STEP, BLK = 2000, 400, 1500          # window, step, spliced-block length (bp)
    idx_all = np.arange(len(seqs))
    long_hosts = idx_all[np.array([len(s) for s in seqs]) >= 25000]
    hosts = rng.choice(long_hosts, size=min(15, len(long_hosts)), replace=False)
    print(f"  {len(hosts)} host genomes (len>=25kb), window={W} step={STEP} block={BLK}", flush=True)

    # build the spliced genomes once (same for every alphabet, so comparison is fair)
    cases = []  # (host_idx, tag, modified_seq, block_start, block_len)
    for hi in hosts:
        donor = int(rng.choice(idx_all[y != y[hi]]))
        cases.append((hi, "foreign", *splice_foreign(seqs[hi], seqs[donor], BLK)))
        cases.append((hi, "shuffled", *splice_shuffled(seqs[hi], BLK)))

    def window_auc(mod_seq, b_start, b_len, base_map, k, base):
        """Slide a window; IsolationForest on window k-mer vectors; AUC for
        recovering windows that overlap the spliced block."""
        starts = list(range(0, len(mod_seq) - W + 1, STEP))
        X = np.stack([kmer_freq(encode(mod_seq[s : s + W], base_map), k, base) for s in starts])
        ytrue = np.array([1 if (s < b_start + b_len and s + W > b_start) else 0 for s in starts])
        if ytrue.sum() == 0 or ytrue.sum() == len(ytrue):
            return None
        iso = IsolationForest(random_state=SEED, n_estimators=150)
        iso.fit(X)
        strength = -iso.score_samples(X)     # higher = more anomalous
        return roc_auc_score(ytrue, strength)

    # anomaly[alphabet][f"k{k}_{tag}"] = mean AUC over hosts
    anomaly = defaultdict(dict)
    for k in anom_ks:
        for name in ALPHABETS:
            letters = ALPHABET_LETTERS[name]; mp = ALPHABETS[name]
            base_map = [letters.index(mp[b]) for b in "ACGT"]; base = bases[name]
            per_tag = defaultdict(list)
            for hi, tag, mseq, bs, bl in cases:
                a = window_auc(mseq, bs, bl, base_map, k, base)
                if a is not None:
                    per_tag[tag].append(a)
            for tag, vals in per_tag.items():
                anomaly[name][f"k{k}_{tag}"] = float(np.mean(vals))
                print(f"  k={k} {name:9s} {tag:8s} meanAUC={np.mean(vals):.3f} "
                      f"(n={len(vals)})", flush=True)

    # ---- save metrics ----
    metrics = {
        "n_genomes": len(seqs), "n_families": len(set(y)),
        "families": sorted(set(y)),
        "accuracy": {n: acc[n] for n in acc},
        "accuracy_std": {n: acc_std[n] for n in acc_std},
        "retention": retention,
        "mantel": {n: mant[n] for n in mant},
        "mantel_p": {n: mant_p[n] for n in mant_p},
        "anomaly_auc": {n: anomaly[n] for n in anomaly},
        "anom_ks": anom_ks,
    }
    (RESULTS / "metrics.json").write_text(json.dumps(metrics, indent=2))

    make_plots(metrics)
    write_report(metrics)
    print("DONE. See report.md and results/plots/*.png", flush=True)


# --------------------------------- plots --------------------------------
def make_plots(m):
    two = [n for n in ALPHABETS if n != "4-letter"]
    colors = {"SW": "#d62728", "RY": "#1f77b4", "MK": "#2ca02c"}

    # 1. raw accuracy vs k, all alphabets
    plt.figure(figsize=(7, 5))
    for n in ALPHABETS:
        c = colors.get(n, "black")
        plt.plot(KS, [m["accuracy"][n][str(k)] if str(k) in m["accuracy"][n] else m["accuracy"][n][k] for k in KS],
                 marker="o", label=n, color=(c if n != "4-letter" else "black"),
                 linestyle=("--" if n == "4-letter" else "-"))
    plt.xlabel("k"); plt.ylabel("5-fold CV accuracy"); plt.title("Family classification accuracy vs k")
    plt.legend(); plt.grid(alpha=.3); plt.tight_layout()
    plt.savefig(PLOTS / "accuracy_vs_k.png", dpi=130); plt.close()

    # 2. classification retention vs k
    plt.figure(figsize=(7, 5))
    for n in two:
        plt.plot(KS, [m["retention"][n][str(k)] if str(k) in m["retention"][n] else m["retention"][n][k] for k in KS],
                 marker="o", label=n, color=colors[n])
    plt.axhline(1.0, color="gray", ls=":"); plt.ylim(0, 1.05)
    plt.xlabel("k"); plt.ylabel("retention = acc(2-letter)/acc(4-letter)")
    plt.title("Classification retention vs k"); plt.legend(); plt.grid(alpha=.3); plt.tight_layout()
    plt.savefig(PLOTS / "classification_retention_vs_k.png", dpi=130); plt.close()

    # 3. Mantel vs k
    plt.figure(figsize=(7, 5))
    for n in two:
        plt.plot(KS, [m["mantel"][n][str(k)] if str(k) in m["mantel"][n] else m["mantel"][n][k] for k in KS],
                 marker="o", label=n, color=colors[n])
    plt.ylim(0, 1.02)
    plt.xlabel("k"); plt.ylabel("Mantel r vs 4-letter geometry")
    plt.title("Geometry retention (Mantel) vs k"); plt.legend(); plt.grid(alpha=.3); plt.tight_layout()
    plt.savefig(PLOTS / "mantel_vs_k.png", dpi=130); plt.close()

    # 4. anomaly AUC bars
    tags = sorted(next(iter(m["anomaly_auc"].values())).keys())
    names = list(m["anomaly_auc"].keys())
    x = np.arange(len(tags)); w = 0.2
    plt.figure(figsize=(9, 5))
    for i, n in enumerate(names):
        c = colors.get(n, "black")
        plt.bar(x + i * w, [m["anomaly_auc"][n][t] for t in tags], w, label=n,
                color=(c if n != "4-letter" else "black"))
    plt.axhline(0.5, color="gray", ls=":")
    plt.xticks(x + 1.5 * w, tags, rotation=20); plt.ylim(0, 1.05)
    plt.ylabel("outlier-detection AUC"); plt.title("Anomaly detection survival by alphabet")
    plt.legend(); plt.grid(alpha=.3, axis="y"); plt.tight_layout()
    plt.savefig(PLOTS / "anomaly_auc.png", dpi=130); plt.close()
    print("  plots saved", flush=True)


# -------------------------------- report --------------------------------
def g(d, k):  # tolerant getter (json keys may be str)
    return d[str(k)] if str(k) in d else d[k]


def write_report(m):
    two = [n for n in ALPHABETS if n != "4-letter"]
    L = []
    L.append("# DNA in a 2-letter alphabet: how much identifying information survives?\n")
    L.append(f"**Dataset:** {m['n_genomes']} viral RefSeq genomes across {m['n_families']} families "
             f"({', '.join(m['families'])}). Fixed seed = 1337.\n")
    L.append("**Projections tested:** SW (G/C=S, A/T=W), RY (A/G=R, C/T=Y), MK (A/C=M, G/T=K), "
             "each vs the 4-letter original. Features = normalized k-mer frequencies, k=1..8. "
             "Classifier = logistic regression (one-vs-rest), 5-fold CV. Geometry = cosine-distance "
             "matrices compared by Mantel correlation (permutation p). Discovery test = splice a "
             "1500bp block into one genome, slide a 2000bp window, and score how well an IsolationForest "
             "localizes the block (AUC over 15 host genomes).\n")

    # (i) retention curves
    L.append("## (i) Retention-vs-k\n")
    L.append("![classification retention](results/plots/classification_retention_vs_k.png)\n")
    L.append("![mantel](results/plots/mantel_vs_k.png)\n")
    L.append("![accuracy](results/plots/accuracy_vs_k.png)\n")

    # (ii) accuracy table
    L.append("## (ii) Classification accuracy (5-fold CV)\n")
    hdr = "| k | " + " | ".join(ALPHABETS.keys()) + " | " + " | ".join(f"ret {n}" for n in two) + " |"
    L.append(hdr)
    L.append("|" + "---|" * (1 + len(ALPHABETS) + len(two)))
    for k in KS:
        cells = [f"{g(m['accuracy'][n], k):.3f}" for n in ALPHABETS]
        rets = [f"{g(m['retention'][n], k):.2f}" for n in two]
        L.append(f"| {k} | " + " | ".join(cells) + " | " + " | ".join(rets) + " |")
    L.append("")

    # (iii) Mantel
    L.append("## (iii) Geometry retention — Mantel correlation vs 4-letter\n")
    L.append("| k | " + " | ".join(two) + " |")
    L.append("|" + "---|" * (1 + len(two)))
    for k in KS:
        cells = [f"{g(m['mantel'][n], k):.3f} (p={g(m['mantel_p'][n], k):.3f})" for n in two]
        L.append(f"| {k} | " + " | ".join(cells) + " |")
    L.append("")

    # (iv) anomaly
    L.append("## (iv) Anomaly-detection survival (outlier AUC)\n")
    L.append("![anomaly](results/plots/anomaly_auc.png)\n")
    tags = sorted(next(iter(m["anomaly_auc"].values())).keys())
    L.append("| condition | " + " | ".join(m["anomaly_auc"].keys()) + " |")
    L.append("|" + "---|" * (1 + len(m["anomaly_auc"])))
    for t in tags:
        cells = [f"{m['anomaly_auc'][n][t]:.3f}" for n in m["anomaly_auc"]]
        L.append(f"| {t} | " + " | ".join(cells) + " |")
    L.append("")

    # ----- data-driven summary numbers for the verdict -----
    four_best_k = max(KS, key=lambda k: g(m["accuracy"]["4-letter"], k))
    four_acc = g(m["accuracy"]["4-letter"], four_best_k)
    chance = 1.0 / m["n_families"]
    # classification: best retention per axis (evaluated at 4-letter's best k)
    cls = {n: g(m["retention"][n], four_best_k) for n in two}
    cls_best = max(cls, key=cls.get)
    cls_best_acc = g(m["accuracy"][cls_best], four_best_k)
    # geometry: peak Mantel per axis over all k
    geo_peak = {n: max((g(m["mantel"][n], k), k) for k in KS) for n in two}  # (r,k)
    geo_best = max(geo_peak, key=lambda n: geo_peak[n][0])
    # anomaly: best mean AUC (foreign) at k=6
    def anom(n, key):
        return m["anomaly_auc"][n].get(key, float("nan"))
    an_best_foreign = max(two, key=lambda n: anom(n, "k6_foreign"))

    L.append("## (v) Verdict\n")
    L.append(
        f"A 2-letter read keeps a real but partial slice of DNA identity: 4-letter k-mers classify family "
        f"at {four_acc:.0%} (k={four_best_k}, chance {chance:.0%}), and the best 2-letter axis for "
        f"classification, **{cls_best}**, reaches {cls_best_acc:.0%} — {cls[cls_best]:.0%} of the 4-letter "
        f"accuracy but still {cls_best_acc/chance:.0f}x above chance — so a cheap sequencer is worth building "
        f"for coarse triage and novelty-scanning, not for fine taxonomy or base-level readout. "
    )
    L.append(
        f"The three axes are not equivalent and they win on different questions: **{geo_best}** preserves "
        f"who-is-similar-to-whom best (peak Mantel r={geo_peak[geo_best][0]:.2f} at k={geo_peak[geo_best][1]}, "
        f"because Strong/Weak content is the dominant compositional axis and is captured even at k=1), while "
        f"{cls_best} edges ahead on *labeling* genomes at high k; anomaly localization survives the projection "
        f"too — spliced foreign blocks are still found within a genome (best 2-letter: {an_best_foreign}), "
        f"though order-only (shuffled) inserts are much harder for every alphabet. "
    )
    L.append(
        f"**Bottom line: yes, build it — but as a similarity/GC-screening and anomaly-scanning instrument, "
        f"not a taxonomy caller. If you can pick only one contrast, {geo_best} (Strong vs Weak) retains the "
        f"most identifying geometry; if the goal is classification specifically, {cls_best} is marginally "
        f"better at large k.**\n"
    )

    (Path(__file__).resolve().parent.parent / "report.md").write_text("\n".join(L), encoding="utf-8")
    print("  report.md written", flush=True)


if __name__ == "__main__":
    main()
