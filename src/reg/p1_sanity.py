"""PART 1 -- forward model demo + the mandatory w=1 EQUIVALENCE GATE.

The gate: with w=1, zero dwell variance, no drift, no gain/offset and one
sample per base, the time-axis simulator must reproduce the OLD SYMBOLIC MODEL
(report3 Part B.1: per-channel bit-flip noise -> SW+RY fused family accuracy at
k=6). Two things are checked:

  GATE A  the old symbolic pipeline is reproduced exactly from the cached data
          (report3 B.1 numbers: 0.352 / 0.307 / 0.274 / 0.230 / 0.201 / 0.164)
  GATE B  the physical channel, run in the degenerate w=1 configuration, lands
          on that same curve once its INDUCED per-channel flip rates are
          measured and fed to the symbolic model.

Gate B is the real equivalence test. The physical channel cannot produce
exactly symmetric independent flips -- its errors come from Gaussian level
confusion, which is asymmetric (C/T are the close pair) and correlated between
the SW and RY bits -- so the test is: does the symbolic model, run at the
MEASURED induced flip rates, predict the physical model's downstream accuracy?
"""
from __future__ import annotations

import time

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.multiclass import OneVsRestClassifier

from .channel import ChannelConfig, simulate_read
from .common import (PLOTS6, SEED, load_genomes, load_labels, log, rng_for,
                     save_ckpt)
from .decoders import decode_threshold, oracle_calibration
from .channel import normalise_trace
from .levels import level_table

# report3 Part B.1, table (v) -- the numbers this session must reproduce
REPORT3_B1 = {0.0: 0.352, 0.05: 0.307, 0.10: 0.274, 0.15: 0.230,
              0.20: 0.201, 0.30: 0.164}
K_FUSE = 6

SW_MAP = np.array([0, 1, 1, 0], dtype=np.int8)   # A C G T -> W S S W
RY_MAP = np.array([0, 1, 0, 1], dtype=np.int8)   # A C G T -> R Y R Y


def make_clf():
    return OneVsRestClassifier(
        LogisticRegression(max_iter=300, C=1.0, solver="liblinear"))


def cv_splitter():
    return StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)


def kmer_freq(codes, k, base):
    n = codes.shape[0]
    if n < k:
        return np.zeros(base ** k, dtype=np.float32)
    idx = codes[: n - k + 1].astype(np.int64).copy()
    for j in range(1, k):
        idx = idx * base + codes[j: n - k + 1 + j]
    c = np.bincount(idx, minlength=base ** k).astype(np.float32)
    s = c.sum()
    return c / s if s > 0 else c


def freq_matrix(codes_list, k, base):
    m = np.empty((len(codes_list), base ** k), dtype=np.float32)
    for i, c in enumerate(codes_list):
        m[i] = kmer_freq(c, k, base)
    return m


def fused_accuracy(sw_list, ry_list, y):
    X = np.hstack([freq_matrix(sw_list, K_FUSE, 2), freq_matrix(ry_list, K_FUSE, 2)])
    return float(cross_val_score(make_clf(), X, y, cv=cv_splitter(),
                                 scoring="accuracy", n_jobs=-1).mean())


def flip(codes_list, eps, rng):
    """report3's noise model: independent per-channel bit flip."""
    if eps <= 0:
        return codes_list
    out = []
    for c in codes_list:
        if c.size:
            m = rng.random(c.shape) < eps
            out.append(np.where(m, 1 - c, c).astype(np.int8))
        else:
            out.append(c)
    return out


def run():
    log("=" * 78)
    log("PART 1 -- forward model with a time axis + w=1 EQUIVALENCE GATE")
    log("=" * 78)
    ids, seqs = load_genomes()
    lids, fams = load_labels()
    assert ids == lids, "labels.csv and genomes.fasta are out of order"
    fam_u = sorted(set(fams))
    y = np.array([fam_u.index(f) for f in fams])
    log(f"  {len(seqs)} genomes, {len(fam_u)} families, chance = {1/len(fam_u):.3f}")

    out = {"report3_b1_reference": REPORT3_B1, "gateA": {}, "gateB": {}}

    # ---------------- GATE A: reproduce the old symbolic numbers ----------------
    log("\n[GATE A] reproduce report3 Part B.1 (symbolic bit-flip model, k=6)")
    sw = [SW_MAP[s] for s in seqs]
    ry = [RY_MAP[s] for s in seqs]
    log(f"  {'eps':>5s} {'report3':>8s} {'this run':>9s} {'delta':>7s}")
    ok_a = True
    for eps in (0.0, 0.05, 0.10, 0.15, 0.20, 0.30):
        rng = np.random.default_rng(SEED + int(round(eps * 1000)))
        a = fused_accuracy(flip(sw, eps, rng), flip(ry, eps, rng), y)
        ref = REPORT3_B1[eps]
        out["gateA"][f"{eps:g}"] = {"this_run": a, "report3": ref, "delta": a - ref}
        flag = "" if abs(a - ref) <= 0.02 else "   <-- MISMATCH"
        ok_a &= abs(a - ref) <= 0.02
        log(f"  {eps:5.2f} {ref:8.3f} {a:9.3f} {a-ref:+7.3f}{flag}")
    out["gateA_pass"] = bool(ok_a)
    log(f"  GATE A: {'PASS' if ok_a else 'FAIL'} (tolerance 0.02)")

    # ---------------- GATE B: physical channel in the w=1 regime ----------------
    log("\n[GATE B] physical time-axis channel, w=1, fixed dwell, 1 sample/base,")
    log("         no drift / no gain / no offset / no pink noise")
    lv1 = level_table(1, "full4", 0.0)     # w=1 -> exactly the 4 base levels
    log(f"  w=1 level table (A,C,G,T) = {np.round(lv1, 3).tolist()}")
    gate_b_rows = []
    for snr in (0.6, 0.8, 1.0, 1.4, 2.0, 3.0):
        cfg = ChannelConfig(w=1, levelfn="full4", rho=0.0, v_bases=1e3,
                            f_sample=1e3, snr=snr, motion="fixed",
                            pink_frac=0.0, drift_sigma=0.0, gain_sigma=0.0,
                            offset_sigma=0.0)
        t0 = time.time()
        calls = []
        rng = rng_for("gateB", snr)
        for s in seqs:
            r = simulate_read(s, cfg, rng, lv1, return_path=True)
            xn = normalise_trace(r["trace"])
            sig, sca, shf = oracle_calibration(xn, r["clean"])
            c = decode_threshold(r["trace"], 1.0, 1, lv1, sigma_known=sig,
                                 scale_known=sca, shift_known=shf, read_pos=0)
            n = min(c.shape[0], s.shape[0])
            calls.append((s[:n], c[:n]))
        # induced per-channel flip rates and the per-base substitution rate
        n_tot = sum(t.shape[0] for t, _ in calls)
        sub = sum(int((t != c).sum()) for t, c in calls) / n_tot
        eps_sw = sum(int((SW_MAP[t] != SW_MAP[c]).sum()) for t, c in calls) / n_tot
        eps_ry = sum(int((RY_MAP[t] != RY_MAP[c]).sum()) for t, c in calls) / n_tot
        # downstream accuracy of the PHYSICAL calls
        acc_phys = fused_accuracy([SW_MAP[c] for _, c in calls],
                                  [RY_MAP[c] for _, c in calls], y)
        # symbolic model run at the MEASURED induced rates
        rngs = np.random.default_rng(SEED + 4242 + int(snr * 100))
        acc_sym = fused_accuracy(flip(sw, eps_sw, rngs), flip(ry, eps_ry, rngs), y)
        row = {"snr": snr, "sub_rate": sub, "eps_sw": eps_sw, "eps_ry": eps_ry,
               "acc_physical": acc_phys, "acc_symbolic_matched": acc_sym,
               "delta": acc_phys - acc_sym, "secs": time.time() - t0}
        gate_b_rows.append(row)
        log(f"  snr={snr:4.1f}  sub={sub:.3f}  eps_SW={eps_sw:.3f} eps_RY={eps_ry:.3f}  "
            f"physical={acc_phys:.3f}  symbolic@matched={acc_sym:.3f}  "
            f"delta={acc_phys-acc_sym:+.3f}  [{row['secs']:.0f}s]")
    out["gateB"] = gate_b_rows
    worst = max(abs(r["delta"]) for r in gate_b_rows)
    ok_b = worst <= 0.05
    out["gateB_pass"] = bool(ok_b)
    out["gateB_worst_delta"] = worst
    log(f"  GATE B: {'PASS' if ok_b else 'FAIL'} (worst |delta| = {worst:.3f}, tolerance 0.05)")

    save_ckpt("p1_sanity", out)
    _plots(out, seqs)
    if not (ok_a and ok_b):
        log("\n  *** SANITY GATE FAILED -- see report6.md; downstream results are "
            "NOT to be trusted until this is resolved. ***")
    return out


def _plots(out, seqs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # (1) example traces for the three motion models
    rng = np.random.default_rng(SEED)
    bases = rng.integers(0, 4, 60).astype(np.int8)
    fig, ax = plt.subplots(3, 1, figsize=(11, 7), sharex=True)
    for a, motion in zip(ax, ("free", "braked", "ratchet")):
        cfg = ChannelConfig(w=4, v_bases=1e3, f_sample=30e3, snr=5, motion=motion)
        lv = level_table(4, "full4", 0.55)
        r = simulate_read(bases, cfg, rng_for("plot", motion), lv, return_path=True)
        t = np.arange(r["n_samples"]) / cfg.f_sample * 1e3
        a.plot(t, r["trace"], lw=.4, color="0.6", label="sampled trace")
        a.plot(t, r["clean"], lw=1.2, color="C3", label="true k-mer level")
        a.set_ylabel("level")
        a.set_title(f"motion = {motion}   (v=1e3 b/s, 30 kSPS, SNR 5, w=4, "
                    f"samples_per_base = {cfg.samples_per_base():.0f})", fontsize=9)
        a.legend(fontsize=7, loc="upper right"); a.grid(alpha=.3)
    ax[-1].set_xlabel("time (ms)")
    fig.tight_layout(); fig.savefig(PLOTS6 / "p1_example_traces.png", dpi=130)
    plt.close(fig)

    # (2) the equivalence gate
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    eps = sorted(float(k) for k in out["gateA"])
    ax[0].plot(eps, [out["gateA"][f"{e:g}"]["report3"] for e in eps], "s--",
               label="report3 B.1 (published)")
    ax[0].plot(eps, [out["gateA"][f"{e:g}"]["this_run"] for e in eps], "o-",
               label="this run (symbolic)")
    ax[0].set_xlabel("per-channel bit-flip eps"); ax[0].set_ylabel("SW+RY fused acc (k=6)")
    ax[0].set_title("GATE A: old symbolic model reproduced"); ax[0].grid(alpha=.3)
    ax[0].legend(fontsize=8)
    rows = out["gateB"]
    ax[1].plot([r["eps_sw"] for r in rows], [r["acc_symbolic_matched"] for r in rows],
               "s--", label="symbolic @ measured eps")
    ax[1].plot([r["eps_sw"] for r in rows], [r["acc_physical"] for r in rows],
               "o-", label="physical channel (w=1)")
    ax[1].set_xlabel("induced SW flip rate"); ax[1].set_ylabel("SW+RY fused acc (k=6)")
    ax[1].set_title("GATE B: time-axis channel == symbolic model at w=1")
    ax[1].grid(alpha=.3); ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(PLOTS6 / "p1_equivalence_gate.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    run()
