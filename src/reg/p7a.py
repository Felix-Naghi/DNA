"""PART 7a (run EARLY) -- WALL 2: four-way discriminability of the level table.

Question: independently of registry, how much of the 4-letter alphabet is even
readable? If only a handful of the 4**w levels separate at achievable SNR then
registry was never the binding constraint.

Three measures, all as a function of SNR and of the number of samples averaged
per base (n_avg), because averaging is exactly what slowing the strand buys:

  1. n_clusters / isolated_frac  -- static separability of the level table at
     d' > 2 (single-linkage merge of levels closer than 2*sigma).
  2. Bayes-optimal SINGLE-LOOK base accuracy: observe one (averaged) level,
     infer the base at the pore's most sensitive window position. This is the
     hard static bound on 4-way discrimination.
  3. Per-base confusion asymmetry and the 3-symbol {A, G, pyrimidine} alphabet
     (outlet RO9).

Note the single-look bound is PESSIMISTIC by design: a base transits all w
window positions and the sequence itself is constrained, so a sequence decoder
sees w correlated looks plus context. The gap between this bound and the Part 3
HMM/CTC result is precisely what marginalising over alignment recovers.
"""
from __future__ import annotations

import json

import numpy as np

from .common import PLOTS6, load_genomes, log, rng_for, save_ckpt
from .levels import (C_VEC, constriction_profile, kmer_bases, level_table,
                     separable_fraction)

SNRS = [1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 40.0]
WS = [1, 2, 3, 4, 5, 6]
NAVGS = [1, 4, 16, 64, 256, 1024]


def kmer_prior_from_genomes(w, seqs, alpha=1.0):
    """Empirical w-mer distribution of the 543 cached genomes."""
    counts = np.full(4 ** w, alpha, dtype=np.float64)
    for s in seqs:
        c = np.asarray(s, dtype=np.int64)
        if c.shape[0] < w:
            continue
        idx = c[: c.shape[0] - w + 1].copy()
        for j in range(1, w):
            idx = idx * 4 + c[j: c.shape[0] - w + 1 + j]
        counts += np.bincount(idx, minlength=4 ** w)
    return counts / counts.sum()


def bayes_single_look(lv, w, sigma_eff, prior, read_pos, rng, n_mc=200_000):
    """Monte-Carlo Bayes-optimal base call from ONE averaged level observation.

    Returns (accuracy, 4x4 confusion, accuracy of the {A,G,Y} 3-letter alphabet).
    """
    kb = kmer_bases(w)
    base_of = kb[:, read_pos].astype(np.int64)
    k_true = rng.choice(lv.shape[0], size=n_mc, p=prior)
    y = lv[k_true] + rng.normal(0, sigma_eff, n_mc)
    # posterior over k-mers, collapsed onto the base at read_pos
    # (chunk to keep memory bounded)
    conf = np.zeros((4, 4), dtype=np.int64)
    conf3 = np.zeros((3, 3), dtype=np.int64)
    # map ACGT -> {A=0, G=1, pyrimidine(C,T)=2}
    to3 = np.array([0, 2, 1, 2])
    logp = np.log(prior + 1e-300)
    chunk = 20000
    for s in range(0, n_mc, chunk):
        yy = y[s:s + chunk]
        ll = -0.5 * ((yy[:, None] - lv[None, :]) / sigma_eff) ** 2 + logp[None, :]
        ll -= ll.max(axis=1, keepdims=True)
        p = np.exp(ll)
        pb = np.zeros((yy.shape[0], 4))
        for b in range(4):
            pb[:, b] = p[:, base_of == b].sum(axis=1)
        call = pb.argmax(axis=1)
        truth = base_of[k_true[s:s + chunk]]
        np.add.at(conf, (truth, call), 1)
        pb3 = np.zeros((yy.shape[0], 3))
        for b3 in range(3):
            pb3[:, b3] = pb[:, to3 == b3].sum(axis=1)
        np.add.at(conf3, (to3[truth], pb3.argmax(axis=1)), 1)
    acc = float(np.trace(conf) / conf.sum())
    acc3 = float(np.trace(conf3) / conf3.sum())
    return acc, conf, acc3


def run(quick=False):
    log("=" * 78)
    log("PART 7a (EARLY) -- WALL 2: is 4-way discrimination the binding wall?")
    log("=" * 78)
    _, seqs = load_genomes()
    log(f"  loaded {len(seqs)} cached genomes for the empirical k-mer prior")

    out = {"snrs": SNRS, "ws": WS, "navgs": NAVGS, "separability": {},
           "bayes": {}, "confusion": {}, "notes": {}}

    # ---- 1. static separability of the level table ----
    log("\n[7a.1] static separability at d' > 2  (n_clusters of 4**w levels)")
    log(f"  {'w':>2s} {'kmers':>6s} " + " ".join(f"snr={s:g}".rjust(9) for s in SNRS))
    for w in WS:
        lv = level_table(w, "full4", 0.55)
        row = []
        for snr in SNRS:
            st = separable_fraction(lv, 1.0 / snr, 2.0)
            out["separability"][f"w{w}_snr{snr:g}"] = st
            row.append(f"{st['n_clusters']:5d}/{st['n_kmers']:<4d}"[:9].rjust(9))
        log(f"  {w:2d} {4 ** w:6d} " + " ".join(row))

    # ---- 2. Bayes single-look base accuracy vs SNR and averaging ----
    log("\n[7a.2] Bayes-optimal SINGLE-LOOK base accuracy (w=4, empirical prior)")
    w = 4
    lv = level_table(w, "full4", 0.55)
    prior = kmer_prior_from_genomes(w, seqs)
    read_pos = int(np.argmax(constriction_profile(w)))
    out["notes"]["read_pos"] = read_pos
    out["notes"]["prior"] = "empirical 4-mer distribution of the 543 genomes"
    rng = rng_for("p7a", "bayes")
    navgs = NAVGS[:4] if quick else NAVGS
    log("  effective sigma = (1/snr)/sqrt(n_avg); chance = 0.25")
    log(f"  {'n_avg':>6s} " + " ".join(f"snr={s:g}".rjust(8) for s in SNRS))
    for n_avg in navgs:
        row = []
        for snr in SNRS:
            sig = (1.0 / snr) / np.sqrt(n_avg)
            acc, conf, acc3 = bayes_single_look(lv, w, sig, prior, read_pos,
                                                rng, n_mc=60_000 if quick else 200_000)
            out["bayes"][f"navg{n_avg}_snr{snr:g}"] = {
                "acc4": acc, "acc3_AGY": acc3,
                "per_base_acc": (np.diag(conf) / conf.sum(axis=1)).tolist()}
            out["confusion"][f"navg{n_avg}_snr{snr:g}"] = conf.tolist()
            row.append(f"{acc:8.3f}")
        log(f"  {n_avg:6d} " + " ".join(row))

    # ---- 3. RO9 preview: per-base asymmetry + 3-letter alphabet ----
    log("\n[7a.3] RO9 preview -- per-base accuracy and the {A,G,pyrimidine} alphabet")
    log(f"  {'n_avg':>6s} {'snr':>5s}   {'A':>6s} {'C':>6s} {'G':>6s} {'T':>6s}   {'4-way':>6s} {'3-way':>6s}")
    for n_avg in (16, 256):
        if n_avg not in navgs:
            continue
        for snr in (3.0, 10.0):
            key = f"navg{n_avg}_snr{snr:g}"
            b = out["bayes"][key]
            pb = b["per_base_acc"]
            log(f"  {n_avg:6d} {snr:5g}   " + " ".join(f"{v:6.3f}" for v in pb) +
                f"   {b['acc4']:6.3f} {b['acc3_AGY']:6.3f}")

    # per-base contribution table for the record
    out["notes"]["base_contributions"] = {b: float(C_VEC[i]) for i, b in enumerate("ACGT")}
    out["notes"]["constriction_profile_w4"] = constriction_profile(4).tolist()
    save_ckpt("p7a", out)
    _plots(out)
    return out


def _plots(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    for w in WS:
        ys = [out["separability"][f"w{w}_snr{s:g}"]["n_clusters"] for s in SNRS]
        ax[0].plot(SNRS, ys, "o-", label=f"w={w} ({4**w} k-mers)")
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel("SNR (level spread / sigma, per sample @30 kSPS)")
    ax[0].set_ylabel("separable level clusters (d' > 2)")
    ax[0].set_title("Wall 2: how many levels are resolvable")
    ax[0].grid(alpha=.3); ax[0].legend(fontsize=7)

    navgs = sorted({int(k.split("_")[0][4:]) for k in out["bayes"]})
    for n in navgs:
        ys = [out["bayes"][f"navg{n}_snr{s:g}"]["acc4"] for s in SNRS]
        ax[1].plot(SNRS, ys, "o-", label=f"n_avg={n}")
    ax[1].axhline(0.25, ls=":", c="k", label="chance")
    ax[1].axhline(0.90, ls="--", c="r", lw=.8)
    ax[1].set_xscale("log"); ax[1].set_xlabel("SNR"); ax[1].set_ylabel("single-look base accuracy")
    ax[1].set_title("Bayes 4-way base call (w=4)")
    ax[1].grid(alpha=.3); ax[1].legend(fontsize=7)

    n = navgs[len(navgs) // 2]
    ys4 = [out["bayes"][f"navg{n}_snr{s:g}"]["acc4"] for s in SNRS]
    ys3 = [out["bayes"][f"navg{n}_snr{s:g}"]["acc3_AGY"] for s in SNRS]
    ax[2].plot(SNRS, ys4, "o-", label="4-letter ACGT")
    ax[2].plot(SNRS, ys3, "s-", label="3-letter {A,G,Y}")
    ax[2].set_xscale("log"); ax[2].set_xlabel("SNR"); ax[2].set_ylabel("accuracy")
    ax[2].set_title(f"RO9: alphabet cost (n_avg={n})")
    ax[2].grid(alpha=.3); ax[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(PLOTS6 / "p7a_wall2_discrimination.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    import sys
    run(quick="--quick" in sys.argv)
