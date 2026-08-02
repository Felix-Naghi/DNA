"""PART 3b -- what actually sets the accuracy ceiling?

The fast pass found that accuracy saturates well below 90% and then DECLINES as
the strand is slowed further. Before quoting any "required slowdown", the
ceiling has to be decomposed, because only one of these candidates is a
registry problem:

  A. 1/f (pink) noise      -- does NOT average away, sets a per-base SNR floor
  B. baseline drift        -- grows as sqrt(read duration), so slowing HURTS
  C. dwell-time VARIANCE   -- with stochastic dwells a fraction of bases are
                              presented for far less than the mean dwell and
                              are structurally unsampleable: this IS R-RATE
  D. the simulation's SPB_CAP -- a methodology check, not physics

A and B are analog-front-end properties. C is the registry question. D must be
shown to be immaterial or the cap must be raised.
"""
from __future__ import annotations

import numpy as np

from .common import PLOTS6, log, save_ckpt
from .grid import build_reads, run_jobs

V_LIST = [1e5, 1e4, 3e3, 1e3, 3e2, 1e2, 3e1, 1e1]
N_READS = 6


def run(n_reads=N_READS):
    log("=" * 78)
    log("PART 3b -- decomposing the accuracy ceiling")
    log("=" * 78)
    reads, _ = build_reads(n_reads, 200)

    # ---------- D. SPB_CAP methodology check ----------
    log("\n[3b.D] SPB_CAP check: does capping the simulated sample rate change "
        "the answer?")
    log("       (cap is exact for white noise, but it also coarsens dwell-time")
    log("        resolution, which matters when dwell CV is high)")
    jobs = []
    for cap in (32.0, 128.0, 512.0):
        for v in (1e3, 1e2, 1e1):
            for snr in (3.0, 10.0):
                jobs.append(dict(tag=f"cap{cap:g}", v_bases=v, f_sample=30e3,
                                 snr=snr, w=4, motion="braked", decoder="hmm",
                                 n_reads=n_reads, spb_cap=cap))
    rows = run_jobs(jobs, reads, name="p3b_cap")
    log(f"  {'v':>7s} {'snr':>4s} " + " ".join(f"cap={c:g}".rjust(9) for c in (32, 128, 512)))
    capres = {}
    for v in (1e3, 1e2, 1e1):
        for snr in (3.0, 10.0):
            cells = []
            for cap in (32.0, 128.0, 512.0):
                m = [r for r in rows if r["tag"] == f"cap{cap:g}"
                     and r["v_bases"] == v and r["snr"] == snr]
                cells.append(f"{m[0]['acc']:9.3f}" if m else "        -")
                if m:
                    capres[f"v{v:g}_snr{snr:g}_cap{cap:g}"] = m[0]["acc"]
            log(f"  {v:7.0f} {snr:4g} " + " ".join(cells))
    deltas = []
    for v in (1e3, 1e2, 1e1):
        for snr in (3.0, 10.0):
            a = capres.get(f"v{v:g}_snr{snr:g}_cap32")
            c = capres.get(f"v{v:g}_snr{snr:g}_cap512")
            if a is not None and c is not None:
                deltas.append(c - a)
    log(f"  max |cap512 - cap32| = {max(abs(d) for d in deltas):.3f}")

    # ---------- A/B/C. ceiling decomposition ----------
    log("\n[3b.ABC] ceiling decomposition at f=30 kSPS, w=4, SNR 3 and 10")
    variants = {
        "baseline (pink .30, drift .05, cv 1.5)": {},
        "no pink (pink 0)": dict(pink_frac=0.0),
        "no drift (drift 0)": dict(drift_sigma=0.0),
        "no pink + no drift": dict(pink_frac=0.0, drift_sigma=0.0),
        "regular dwell (cv 0.3)": dict(dwell_cv=0.3),
        "deterministic dwell (cv 0)": dict(dwell_cv=0.0),
        "no pink/drift + cv 0.3": dict(pink_frac=0.0, drift_sigma=0.0, dwell_cv=0.3),
        "no pink/drift + cv 0 (ideal)": dict(pink_frac=0.0, drift_sigma=0.0, dwell_cv=0.0),
    }
    jobs = []
    for name, kw in variants.items():
        for v in V_LIST:
            for snr in (3.0, 10.0):
                jobs.append(dict(tag=name, v_bases=v, f_sample=30e3, snr=snr,
                                 w=4, motion="braked", decoder="hmm",
                                 n_reads=n_reads, spb_cap=128.0, **kw))
    rows2 = run_jobs(jobs, reads, name="p3b_ceiling")

    out = {"cap_check": capres, "ceiling": {}}
    for snr in (3.0, 10.0):
        log(f"\n  SNR {snr:g}:  base accuracy vs translocation rate")
        log(f"  {'variant':38s} " + " ".join(f"{v:g}".rjust(7) for v in V_LIST))
        for name in variants:
            cells = []
            for v in V_LIST:
                m = [r for r in rows2 if r["tag"] == name and r["v_bases"] == v
                     and r["snr"] == snr]
                cells.append(f"{m[0]['acc']:7.3f}" if m else "      -")
                if m:
                    out["ceiling"][f"{name}|v{v:g}|snr{snr:g}"] = {
                        "acc": m[0]["acc"], "sub": m[0]["sub_rate"],
                        "ins": m[0]["ins_rate"], "del": m[0]["del_rate"],
                        "ctrl": m[0]["acc_shuffled_control"]}
            log(f"  {name:38s} " + " ".join(cells))

    save_ckpt("p3b_summary", out)
    _plot(rows2, variants)
    return out


def _plot(rows, variants):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
    for ax, snr in zip(axes, (3.0, 10.0)):
        for name in variants:
            sel = sorted([r for r in rows if r["tag"] == name and r["snr"] == snr],
                         key=lambda r: r["v_bases"])
            if sel:
                ax.plot([1e6 / r["v_bases"] for r in sel], [r["acc"] for r in sel],
                        "o-", ms=3, lw=1.2, label=name)
        ax.axhline(0.90, ls="--", c="r", lw=.8)
        ax.axvspan(50, 100, color="green", alpha=.12)
        ax.axvspan(2000, 10000, color="orange", alpha=.12)
        ax.set_xscale("log"); ax.set_xlabel("slowdown factor (1e6 / v)")
        ax.set_title(f"SNR {snr:g}"); ax.grid(alpha=.3)
    axes[0].set_ylabel("base accuracy")
    axes[0].legend(fontsize=6.5, loc="lower right")
    fig.suptitle("Part 3b: what sets the ceiling -- 1/f noise, drift, or dwell variance?",
                 fontsize=11)
    fig.tight_layout(); fig.savefig(PLOTS6 / "p3b_ceiling_decomposition.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    run()
