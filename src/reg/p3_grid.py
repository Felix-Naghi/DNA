"""PART 3 (fast pass) -- the required-slowdown computation.

Sweeps v_bases x f_sample x SNR (log-spaced) at w=4 with the BRAKED motion
model, plus slices over w, motion model and decoder. Produces iso-accuracy
surfaces and THE NUMBER: the minimum slowdown relative to unbraked 1e6 bases/s
needed for 90% base accuracy at 30 kSPS, SNR 3, w=4.

Every point carries a random-sequence control (the same call scored against a
shuffled truth of identical composition); any accuracy that does not clear its
control is an artifact.

Cliff detection: adjacent grid pairs whose accuracy moves more than 20 points
are flagged and refined before any conclusion is drawn from them.
"""
from __future__ import annotations

import numpy as np

from .common import PLOTS6, log, save_ckpt
from .grid import build_reads, run_jobs

V_BASES = [1e6, 1e5, 1e4, 3e3, 1e3, 3e2, 1e2, 3e1, 1e1]
F_SAMPLE = [30e3, 100e3, 250e3, 1e6]
SNRS = [1.0, 2.0, 3.0, 5.0, 10.0, 20.0]
WS = [1, 2, 3, 4, 5, 6]
MOTIONS = ["free", "braked", "ratchet"]
UNBRAKED = 1e6          # reference "no brake" translocation rate

N_READS = 6
READ_LEN = 200


def main_grid_jobs(n_reads=N_READS):
    jobs = []
    for v in V_BASES:
        for f in F_SAMPLE:
            for s in SNRS:
                jobs.append(dict(tag="main", v_bases=v, f_sample=f, snr=s,
                                 w=4, motion="braked", decoder="hmm",
                                 n_reads=n_reads))
    return jobs


def slice_jobs(n_reads=N_READS):
    jobs = []
    # w slice (f = 30 kSPS, SNR 3 and 10)
    for w in WS:
        for s in (3.0, 10.0):
            for v in V_BASES:
                jobs.append(dict(tag="wslice", v_bases=v, f_sample=30e3, snr=s,
                                 w=w, motion="braked", decoder="hmm",
                                 n_reads=n_reads))
    # motion slice
    for m in MOTIONS:
        for s in (3.0, 10.0):
            for v in V_BASES:
                jobs.append(dict(tag="motion", v_bases=v, f_sample=30e3, snr=s,
                                 w=4, motion=m, decoder="hmm", n_reads=n_reads))
    # threshold decoder over the same main axes (cheap; Part 4d)
    for v in V_BASES:
        for s in SNRS:
            jobs.append(dict(tag="thresh", v_bases=v, f_sample=30e3, snr=s,
                             w=4, motion="braked", decoder="threshold",
                             n_reads=n_reads))
    return jobs


def rows_to_dict(rows, tag):
    return {(_k(r)): r for r in rows if r.get("tag") == tag}


def _k(r):
    return (round(r["v_bases"], 6), round(r["f_sample"], 6), round(r["snr"], 6),
            r["w"], r["motion"], r["decoder"])


def find_cliffs(rows, tag, axis, thresh=0.20):
    """Flag adjacent grid pairs along `axis` whose accuracy jumps > thresh."""
    d = [r for r in rows if r.get("tag") == tag]
    cliffs = []
    keys = {"v_bases": V_BASES, "f_sample": F_SAMPLE, "snr": SNRS}[axis]
    others = [k for k in ("v_bases", "f_sample", "snr") if k != axis]
    groups = {}
    for r in d:
        groups.setdefault(tuple(round(r[o], 6) for o in others), []).append(r)
    for g, rs in groups.items():
        rs = sorted(rs, key=lambda r: r[axis])
        for a, b in zip(rs, rs[1:]):
            if abs(b["acc"] - a["acc"]) > thresh:
                cliffs.append({"axis": axis, "fixed": dict(zip(others, g)),
                               "lo": a[axis], "hi": b[axis],
                               "acc_lo": a["acc"], "acc_hi": b["acc"],
                               "jump": b["acc"] - a["acc"]})
    return cliffs


def min_slowdown_for(rows, target, f_sample, snr, w=4, motion="braked",
                     decoder="hmm"):
    """Smallest slowdown (1e6 / v) whose accuracy >= target. Log-interpolated."""
    sel = sorted([r for r in rows
                  if abs(r["f_sample"] - f_sample) < 1e-6
                  and abs(r["snr"] - snr) < 1e-9 and r["w"] == w
                  and r["motion"] == motion and r["decoder"] == decoder],
                 key=lambda r: -r["v_bases"])          # fast -> slow
    if not sel:
        return None
    prev = None
    for r in sel:
        if r["acc"] >= target:
            if prev is None:
                return {"v_bases": r["v_bases"], "slowdown": UNBRAKED / r["v_bases"],
                        "acc": r["acc"], "interpolated": False}
            # log-linear interpolation in v between prev (below) and r (above)
            x0, y0 = np.log10(prev["v_bases"]), prev["acc"]
            x1, y1 = np.log10(r["v_bases"]), r["acc"]
            xv = x0 + (target - y0) * (x1 - x0) / (y1 - y0) if y1 != y0 else x1
            v = 10 ** xv
            return {"v_bases": float(v), "slowdown": float(UNBRAKED / v),
                    "acc": target, "interpolated": True,
                    "bracket": [prev["v_bases"], r["v_bases"]]}
        prev = r
    return None


def run(n_reads=N_READS, read_len=READ_LEN):
    log("=" * 78)
    log("PART 3 (fast pass) -- required-slowdown grid")
    log("=" * 78)
    reads, _ = build_reads(n_reads, read_len)
    log(f"  {len(reads)} reads x {read_len} bases drawn from the 543 cached genomes")

    jobs = main_grid_jobs(n_reads) + slice_jobs(n_reads)
    log(f"  {len(jobs)} grid points "
        f"(main {len(main_grid_jobs(n_reads))}, slices {len(slice_jobs(n_reads))})")
    rows = run_jobs(jobs, reads, name="p3_fast")

    # ---- controls ----
    ctrl = np.array([r["acc_shuffled_control"] for r in rows])
    acc = np.array([r["acc"] for r in rows])
    log(f"\n  random-sequence control: mean {ctrl.mean():.3f} "
        f"(max {ctrl.max():.3f}); points failing to clear control by >0.05: "
        f"{int((acc - ctrl <= 0.05).sum())}/{len(rows)}")

    # ---- main table at 30 kSPS ----
    log("\n[3.1] base accuracy, w=4, BRAKED, f=30 kSPS (HMM decoder)")
    log(f"  {'v (b/s)':>9s} {'slowdown':>9s} {'spb':>8s} " +
        " ".join(f"snr{int(s)}".rjust(7) for s in SNRS))
    main = [r for r in rows if r["tag"] == "main"]
    for v in V_BASES:
        cells = []
        for s in SNRS:
            m = [r for r in main if r["v_bases"] == v and r["f_sample"] == 30e3
                 and r["snr"] == s]
            cells.append(f"{m[0]['acc']:7.3f}" if m else "      -")
        log(f"  {v:9.0f} {UNBRAKED/v:9.0f} {30e3/v:8.2f} " + " ".join(cells))

    # ---- THE NUMBER ----
    log("\n[3.2] THE NUMBER -- minimum slowdown for target base accuracy")
    the_number = {}
    for target in (0.80, 0.90, 0.95, 0.99):
        for s in SNRS:
            for f in F_SAMPLE:
                r = min_slowdown_for(rows, target, f, s)
                if r:
                    the_number[f"t{target}_snr{s:g}_f{f:g}"] = r
    key = "t0.9_snr3_f30000"
    hero = the_number.get(key)
    if hero:
        log(f"  90% base accuracy @ 30 kSPS, SNR 3, w=4, BRAKED:")
        log(f"     v = {hero['v_bases']:.0f} bases/s  ->  slowdown = "
            f"{hero['slowdown']:.0f}x  (vs unbraked 1e6 b/s)")
    else:
        log("  90% base accuracy @ 30 kSPS, SNR 3, w=4: NOT REACHED anywhere on "
            "the swept v range (10 .. 1e6 bases/s)")

    # ---- cliffs ----
    cliffs = []
    for ax in ("v_bases", "snr", "f_sample"):
        cliffs += find_cliffs(rows, "main", ax)
    log(f"\n[3.3] cliff detection: {len(cliffs)} adjacent pairs jump > 0.20 accuracy")
    for c in sorted(cliffs, key=lambda c: -abs(c["jump"]))[:12]:
        log(f"    {c['axis']}: {c['lo']:g} -> {c['hi']:g}  acc {c['acc_lo']:.3f} -> "
            f"{c['acc_hi']:.3f}  ({c['jump']:+.3f})  at {c['fixed']}")

    out = {"rows": rows, "the_number": the_number, "cliffs": cliffs,
           "v_bases": V_BASES, "f_sample": F_SAMPLE, "snrs": SNRS,
           "n_reads": n_reads, "read_len": read_len, "unbraked_ref": UNBRAKED}
    save_ckpt("p3_summary", {k: v for k, v in out.items() if k != "rows"})
    _plots(rows, the_number)
    return out


def _plots(rows, the_number):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    main = [r for r in rows if r["tag"] == "main"]
    fig, axes = plt.subplots(1, 4, figsize=(19, 4.3), sharey=True)
    for ax, f in zip(axes, F_SAMPLE):
        for s in SNRS:
            sel = sorted([r for r in main if r["f_sample"] == f and r["snr"] == s],
                         key=lambda r: r["v_bases"])
            if not sel:
                continue
            ax.plot([UNBRAKED / r["v_bases"] for r in sel],
                    [r["acc"] for r in sel], "o-", ms=3, label=f"SNR {s:g}")
        ax.axhline(0.90, ls="--", c="r", lw=.8)
        ax.axvspan(50, 100, color="green", alpha=.12)
        ax.axvspan(2000, 10000, color="orange", alpha=.12)
        ax.set_xscale("log"); ax.set_xlabel("slowdown factor (1e6 / v)")
        ax.set_title(f"f_sample = {f/1e3:g} kSPS", fontsize=10)
        ax.grid(alpha=.3)
    axes[0].set_ylabel("base accuracy (HMM, w=4, braked)")
    axes[0].legend(fontsize=7)
    fig.suptitle("Part 3: accuracy vs slowdown. green = passive braking (50-100x), "
                 "orange = enzyme (2,000-10,000x)", fontsize=10)
    fig.tight_layout()
    fig.savefig(PLOTS6 / "p3_accuracy_vs_slowdown.png", dpi=130)
    plt.close(fig)

    # iso-accuracy surface: required slowdown vs SNR, per f_sample
    fig, ax = plt.subplots(1, 4, figsize=(19, 4.3), sharey=True)
    for a, target in zip(ax, (0.80, 0.90, 0.95, 0.99)):
        for f in F_SAMPLE:
            xs, ys = [], []
            for s in SNRS:
                r = the_number.get(f"t{target}_snr{s:g}_f{f:g}")
                if r:
                    xs.append(s); ys.append(r["slowdown"])
            if xs:
                a.plot(xs, ys, "o-", label=f"{f/1e3:g} kSPS")
        a.axhspan(50, 100, color="green", alpha=.12)
        a.axhspan(2000, 10000, color="orange", alpha=.12)
        a.set_yscale("log"); a.set_xscale("log")
        a.set_xlabel("SNR"); a.set_title(f"iso-accuracy {target:.0%}", fontsize=10)
        a.grid(alpha=.3)
    ax[0].set_ylabel("required slowdown factor")
    ax[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(PLOTS6 / "p3_iso_accuracy_surfaces.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    run()
