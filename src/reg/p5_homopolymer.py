"""PART 5 -- the homopolymer wall (where R-COUNT genuinely fails).

5a max reliably-countable run length vs samples_per_base, SNR, dwell CV and
   motion model -- INCLUDING the ratchet, to test whether an enzyme actually
   fixes homopolymers (prediction: it does not, which is evidence for the
   reframe that the enzyme is a brake and not a counter).
5b what fraction of the 543 real genomes lies in runs above that bound, and
   therefore what accuracy ceiling homopolymers alone impose.
5c is the homopolymer error stochastic (averages out over re-reads) or
   systematic (immune to averaging)? This decides whether Part 6 can work.
"""
from __future__ import annotations

from multiprocessing import Pool

import numpy as np

from .align import homopolymer_runs, run_length_calls
from .channel import ChannelConfig
from .common import PLOTS6, SEED, load_genomes, log, save_ckpt, stable_hash
from .evaluate import decode, simulate_and_prepare
from .levels import level_table

RUN_LENS = list(range(1, 11))
N_PLANT = 40          # planted runs per condition per length


def plant_reads(n_reads, run_len, rng, spacer=12, w=4):
    """Reads consisting of homopolymer runs of a fixed length separated by
    random spacers, so every read yields many countable runs."""
    out = []
    for _ in range(n_reads):
        parts = []
        for _ in range(10):
            parts.append(rng.integers(0, 4, spacer))
            b = int(rng.integers(0, 4))
            # avoid the spacer accidentally extending the run
            while parts[-1][-1] == b:
                parts[-1][-1] = int(rng.integers(0, 4))
            parts.append(np.full(run_len, b))
        parts.append(rng.integers(0, 4, spacer))
        out.append(np.concatenate(parts).astype(np.int8))
    return out


def _job(args):
    (tag, cfgkw, run_len, n_reads, seed) = args
    rng = np.random.default_rng(seed)
    cfg = ChannelConfig(**cfgkw)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    reads = plant_reads(n_reads, run_len, rng)
    correct, tot, called = 0, 0, []
    for b in reads:
        r = simulate_and_prepare(b, cfg, rng, lv)
        call = decode(r, cfg, lv, "hmm")
        rl = run_length_calls(b, call, min_len=run_len, max_len=run_len)
        for L, calls in rl.items():
            for c in calls:
                tot += 1
                called.append(c)
                if c == L:
                    correct += 1
    return {"tag": tag, "run_len": run_len, "n": tot,
            "p_correct": correct / max(tot, 1),
            "mean_called": float(np.mean(called)) if called else float("nan"),
            "sd_called": float(np.std(called)) if called else float("nan"),
            **cfgkw}


def _consensus_job(args):
    """Decode N independent passes of ONE molecule, consensus at each N."""
    from .align import consensus
    (run_len, Ns, seed) = args
    rng = np.random.default_rng(seed)
    cfg = ChannelConfig(w=4, v_bases=30e3 / 16, f_sample=30e3, snr=10.0,
                        motion="braked")
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    truth = plant_reads(1, run_len, rng)[0]
    calls = []
    for _ in range(max(Ns)):
        r = simulate_and_prepare(truth, cfg, rng, lv)
        calls.append(decode(r, cfg, lv, "hmm"))
    out = {}
    for n in Ns:
        cons = consensus(calls[:n])
        rl = run_length_calls(truth, cons, min_len=run_len, max_len=run_len)
        tot = sum(len(v) for v in rl.values())
        ok = sum(1 for L, v in rl.items() for c in v if c == L)
        out[n] = (ok, tot)
    return run_len, out


def _consensus_homopolymer(n_workers, Ns=(1, 3, 10, 30), run_lens=(2, 3, 4, 5, 6, 7),
                           n_molecules=8):
    jobs = [(L, list(Ns), SEED + 977 * L + 13 * m)
            for L in run_lens for m in range(n_molecules)]
    with Pool(n_workers) as p:
        res = p.map(_consensus_job, jobs, chunksize=1)
    agg = {}
    for L, d in res:
        for n, (ok, tot) in d.items():
            k = f"{L}|{n}"
            a, b = agg.get(k, (0, 0))
            agg[k] = (a + ok, b + tot)
    return {"Ns": list(Ns), "run_lens": list(run_lens),
            "p": {k: (v[0] / v[1] if v[1] else float("nan")) for k, v in agg.items()},
            "counts": {k: list(v) for k, v in agg.items()}}


def run(n_reads=6, n_workers=18):
    log("=" * 78)
    log("PART 5 -- the homopolymer wall")
    log("=" * 78)

    conditions = {
        "braked cv1.5, spb16, SNR10": dict(w=4, v_bases=30e3 / 16, f_sample=30e3,
                                           snr=10.0, motion="braked"),
        "braked cv1.5, spb16, SNR3": dict(w=4, v_bases=30e3 / 16, f_sample=30e3,
                                          snr=3.0, motion="braked"),
        "braked cv1.5, spb4, SNR10": dict(w=4, v_bases=30e3 / 4, f_sample=30e3,
                                          snr=10.0, motion="braked"),
        "free (Poisson cv1), spb16, SNR10": dict(w=4, v_bases=30e3 / 16,
                                                 f_sample=30e3, snr=10.0,
                                                 motion="free"),
        "RATCHET (enzyme), spb16, SNR10": dict(w=4, v_bases=30e3 / 16,
                                               f_sample=30e3, snr=10.0,
                                               motion="ratchet"),
        "deterministic dwell cv0, spb16, SNR10": dict(w=4, v_bases=30e3 / 16,
                                                      f_sample=30e3, snr=10.0,
                                                      motion="braked",
                                                      dwell_cv=0.0),
    }
    jobs = []
    for tag, kw in conditions.items():
        for L in RUN_LENS:
            jobs.append((tag, kw, L, n_reads,
                         SEED + 31 * L + stable_hash(tag, 9999)))
    log(f"  {len(jobs)} conditions x run lengths, {n_reads} reads each")
    with Pool(n_workers) as p:
        rows = p.map(_job, jobs, chunksize=1)

    log("\n[5a] P(called run length == true run length)")
    log(f"  {'condition':40s} " + " ".join(f"L{L}".rjust(6) for L in RUN_LENS))
    bounds = {}
    for tag in conditions:
        cells = []
        for L in RUN_LENS:
            m = [r for r in rows if r["tag"] == tag and r["run_len"] == L]
            cells.append(f"{m[0]['p_correct']:6.2f}" if m else "     -")
        log(f"  {tag:40s} " + " ".join(cells))
        p = {}
        for L in RUN_LENS:
            m = [r for r in rows if r["tag"] == tag and r["run_len"] == L]
            p[L] = m[0]["p_correct"] if m else 0.0
        bounds[tag] = {
            "L90": max([L for L in RUN_LENS if p[L] >= 0.90], default=0),
            "L50": max([L for L in RUN_LENS if p[L] >= 0.50], default=0),
            "p_correct": p}
    log("\n  largest countable run length (L90: P>=0.90; L50: P>=0.50)")
    for tag, b in bounds.items():
        log(f"    {tag:40s} L90 = {b['L90']}   L50 = {b['L50']}")
    log("  note the collapse at L = w+1 = 5: once a run longer than the window")
    log("  fills the constriction, every further base gives the IDENTICAL level,")
    log("  so length is carried only by DWELL TIME. That is R-COUNT's hard core.")

    # ---------- 5b: real genome homopolymer content ----------
    log("\n[5b] homopolymer content of the 543 cached genomes")
    _, seqs = load_genomes()
    hist = np.zeros(64, dtype=np.int64)
    total_bases = 0
    for s in seqs:
        _, lens, _ = homopolymer_runs(s)
        total_bases += int(s.shape[0])
        for L in lens:
            if L < 64:
                hist[L] += int(L)          # bases contained in runs of length L
    frac_at_least = {L: float(hist[L:].sum() / total_bases) for L in range(1, 16)}
    frac_exact = {L: float(hist[L] / total_bases) for L in range(1, 16)}
    log(f"  total bases: {total_bases:,}")
    log(f"  {'run length L':>13s} {'frac of bases in runs >= L':>27s}")
    for L in range(2, 12):
        log(f"  {L:13d} {frac_at_least[L]:27.4%}")

    # Base-weighted ceiling: each run of length L contributes L bases, and a
    # miscounted run costs (at least) one base. This is a far better estimate
    # than a hard cutoff at L_max, which throws away the fact that most bases
    # sit in short, countable runs.
    log("\n  accuracy ceiling imposed by homopolymers alone (base-weighted):")
    log("    ceiling = 1 - SUM_L  frac_bases_in_runs_of_length_L * P(miscount at L)")
    log("    (runs longer than 10 are scored as always miscounted -- conservative)")
    ceilings = {}
    for tag, b in bounds.items():
        loss = 0.0
        for L in range(1, 16):
            p_ok = b["p_correct"].get(L, 0.0) if L <= max(RUN_LENS) else 0.0
            loss += frac_exact.get(L, 0.0) * (1.0 - p_ok) / max(L, 1)
        ceilings[tag] = 1.0 - loss
        log(f"    {tag:40s} ceiling = {1.0-loss:.4f}")

    # ---------- 5c: does consensus over re-reads fix homopolymers? ----------
    log("\n[5c] stochastic or systematic? consensus over N passes of the SAME molecule")
    c5 = _consensus_homopolymer(n_workers)
    log(f"  {'run len':>8s} " + " ".join(f"N={n}".rjust(8) for n in c5["Ns"]))
    for L in c5["run_lens"]:
        log(f"  {L:8d} " + " ".join(f"{c5['p'][f'{L}|{n}']:8.2f}" for n in c5["Ns"]))
    log("  a run length whose P(correct) does NOT rise with N is a SYSTEMATIC")
    log("  error: every pass makes the same mistake, so no amount of re-reading")
    log("  removes it. That is the ceiling Part 6 cannot cross.")

    out = {"rows": rows, "bounds": bounds, "frac_at_least": frac_at_least,
           "frac_exact": frac_exact, "ceilings": ceilings,
           "total_bases": total_bases, "consensus": c5}
    save_ckpt("p5_homopolymer", out)
    _plot(rows, conditions, frac_at_least)
    return out


def _plot(rows, conditions, frac_at_least):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.4))
    for tag in conditions:
        sel = sorted([r for r in rows if r["tag"] == tag],
                     key=lambda r: r["run_len"])
        ax[0].plot([r["run_len"] for r in sel], [r["p_correct"] for r in sel],
                   "o-", ms=4, label=tag)
    ax[0].axhline(0.9, ls="--", c="r", lw=.8)
    ax[0].set_xlabel("true homopolymer run length")
    ax[0].set_ylabel("P(called length == true length)")
    ax[0].set_title("5a: can the run be counted?"); ax[0].grid(alpha=.3)
    ax[0].legend(fontsize=6.5)
    Ls = sorted(frac_at_least)
    ax[1].semilogy(Ls, [frac_at_least[L] for L in Ls], "o-")
    ax[1].set_xlabel("run length L")
    ax[1].set_ylabel("fraction of bases in runs >= L")
    ax[1].set_title("5b: real viral genomes (543)"); ax[1].grid(alpha=.3)
    fig.tight_layout(); fig.savefig(PLOTS6 / "p5_homopolymer_wall.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    run()
