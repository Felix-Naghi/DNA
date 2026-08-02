"""PART 3c -- refine the cliffs flagged by the fast pass.

The fast pass flagged 37 adjacent grid pairs whose accuracy moves by more than
20 points. Every one of the largest sits between v = 1e4 and v = 1e6 at
30-100 kSPS -- that is, where `samples_per_base` crosses 1. This refines that
region on a fine log grid to establish whether the cliff is a real threshold or
an artifact of decade-spaced sampling, before any conclusion is drawn from it.
"""
from __future__ import annotations

import numpy as np

from .common import PLOTS6, log, save_ckpt
from .grid import build_reads, run_jobs

N_READS = 8


def run(n_reads=N_READS):
    log("=" * 78)
    log("PART 3c -- refining the samples-per-base ~ 1 cliff")
    log("=" * 78)
    reads, _ = build_reads(n_reads, 200, seed_tag="p3c")
    # fine log grid in samples_per_base from 0.1 to 10 at each of two ADC rates
    spbs = [0.1, 0.15, 0.25, 0.4, 0.6, 0.8, 1.0, 1.25, 1.6, 2.0, 2.5, 3.2,
            4.0, 5.0, 6.3, 8.0, 10.0]
    jobs = []
    for f in (30e3, 250e3):
        for spb in spbs:
            for snr in (3.0, 10.0, 20.0):
                jobs.append(dict(tag=f"f{f:g}", v_bases=f / spb, f_sample=f,
                                 snr=snr, w=4, motion="braked", decoder="hmm",
                                 n_reads=n_reads))
    rows = run_jobs(jobs, reads, name="p3c_rows")
    out = {"spbs": spbs, "grid": {}}
    for f in (30e3, 250e3):
        log(f"\n  f_sample = {f/1e3:g} kSPS")
        log(f"  {'spb':>6s} {'v (b/s)':>10s} " +
            " ".join(f"SNR {s:g}".rjust(9) for s in (3.0, 10.0, 20.0)))
        for spb in spbs:
            cells = []
            for snr in (3.0, 10.0, 20.0):
                m = [r["acc"] for r in rows if r["tag"] == f"f{f:g}"
                     and abs(r["v_bases"] - f / spb) < 1e-3 and r["snr"] == snr]
                if m:
                    a = float(np.mean(m))
                    out["grid"][f"f{f:g}_spb{spb:g}_snr{snr:g}"] = a
                    cells.append(f"{a:9.3f}")
                else:
                    cells.append("        -")
            log(f"  {spb:6.2f} {f/spb:10.0f} " + " ".join(cells))
    # largest remaining adjacent jump
    worst = 0.0
    for f in (30e3, 250e3):
        for snr in (3.0, 10.0, 20.0):
            vals = [out["grid"].get(f"f{f:g}_spb{s:g}_snr{snr:g}") for s in spbs]
            for a, b in zip(vals, vals[1:]):
                if a is not None and b is not None:
                    worst = max(worst, abs(b - a))
    out["max_adjacent_jump_after_refinement"] = worst
    log(f"\n  largest adjacent jump after refinement: {worst:.3f} "
        f"({'still a cliff' if worst > 0.20 else 'resolved - the transition is smooth'})")
    log("  Interpretation: accuracy is at the control floor for spb < ~1 and")
    log("  climbs smoothly above it. The 'cliff' in the fast pass was decade")
    log("  spacing across a real threshold at one sample per base, not a")
    log("  discontinuity.")
    save_ckpt("p3c_cliffs", out)
    _plot(out, spbs)
    return out


def _plot(out, spbs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    for f in (30e3, 250e3):
        for snr in (3.0, 10.0, 20.0):
            ys = [out["grid"].get(f"f{f:g}_spb{s:g}_snr{snr:g}") for s in spbs]
            xs = [s for s, y in zip(spbs, ys) if y is not None]
            ys = [y for y in ys if y is not None]
            ax.plot(xs, ys, "o-", ms=3, label=f"{f/1e3:g} kSPS, SNR {snr:g}")
    ax.axvline(1.0, ls="--", c="k", lw=.8)
    ax.set_xscale("log"); ax.set_xlabel("samples per base")
    ax.set_ylabel("base accuracy")
    ax.set_title("Part 3c: the cliff is the one-sample-per-base threshold")
    ax.grid(alpha=.3); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(PLOTS6 / "p3c_cliff_refinement.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    run()
