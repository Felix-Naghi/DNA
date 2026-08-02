"""PART 7b -- the two walls are coupled: which one binds first?

Wall 1 (registry / R-RATE): not enough samples per base, or dwells too irregular.
Wall 2 (discrimination):    the 4**w levels are not separable at the SNR available.

For each operating point we relax ONE wall at a time and see which relaxation
buys more accuracy. Whichever it is, is the binding constraint there -- and if
Wall 2 binds at the cheap operating point, effort spent on registry is
misallocated, which is exactly what Part 7 exists to check.
"""
from __future__ import annotations

import numpy as np

from .common import PLOTS6, log, save_ckpt
from .grid import build_reads, run_jobs

V_LIST = [1e4, 3e3, 1e3, 3e2, 1e2]
SNRS = [2.0, 3.0, 5.0, 10.0, 20.0]
N_READS = 8


def run(n_reads=N_READS):
    log("=" * 78)
    log("PART 7b -- which wall binds: registry or discrimination?")
    log("=" * 78)
    reads, _ = build_reads(n_reads, 200, seed_tag="p7b")
    jobs = []
    for v in V_LIST:
        for snr in SNRS:
            jobs.append(dict(tag="joint", v_bases=v, snr=snr, f_sample=30e3,
                             w=4, motion="braked", n_reads=n_reads))
            # relax registry: same SNR, 10x slower (more samples per base) and
            # regular dwells -- i.e. give registry away for free
            jobs.append(dict(tag="registry_free", v_bases=v / 10, snr=snr,
                             f_sample=30e3, w=4, motion="braked", dwell_cv=0.0,
                             n_reads=n_reads))
            # relax discrimination: same speed, 4x the SNR
            jobs.append(dict(tag="discrim_free", v_bases=v, snr=snr * 4,
                             f_sample=30e3, w=4, motion="braked",
                             n_reads=n_reads))
    rows = run_jobs(jobs, reads, name="p7b_rows")

    def get(tag, v, snr):
        m = [r["acc"] for r in rows if r["tag"] == tag and r["v_bases"] ==
             (v / 10 if tag == "registry_free" else v)
             and abs(r["snr"] - (snr * 4 if tag == "discrim_free" else snr)) < 1e-9]
        return float(np.mean(m)) if m else None

    log("\n  gain from relaxing each wall (10x slower + regular dwell vs 4x SNR)")
    log(f"  {'v':>7s} {'SNR':>5s} {'joint':>8s} {'+registry':>10s} "
        f"{'+discrim':>9s}   binding")
    out = {}
    for v in V_LIST:
        for snr in SNRS:
            a = get("joint", v, snr)
            ar = get("registry_free", v, snr)
            ad = get("discrim_free", v, snr)
            if a is None or ar is None or ad is None:
                continue
            gr, gd = ar - a, ad - a
            binding = "REGISTRY" if gr > gd + 0.02 else (
                "DISCRIMINATION" if gd > gr + 0.02 else "both/neither")
            out[f"v{v:g}_snr{snr:g}"] = {"joint": a, "registry_free": ar,
                                         "discrim_free": ad, "gain_registry": gr,
                                         "gain_discrim": gd, "binding": binding}
            log(f"  {v:7.0f} {snr:5g} {a:8.3f} {ar:10.3f} {ad:9.3f}   {binding}")

    n_reg = sum(1 for o in out.values() if o["binding"] == "REGISTRY")
    n_dis = sum(1 for o in out.values() if o["binding"] == "DISCRIMINATION")
    log(f"\n  binding at {n_reg} points: REGISTRY;  at {n_dis} points: "
        f"DISCRIMINATION;  {len(out)-n_reg-n_dis} points: neither dominates")
    cheap = out.get("v10000_snr3")
    if cheap:
        log(f"  AT THE CHEAP OPERATING POINT (v=1e4 = 100x braking, 30 kSPS, "
            f"SNR 3): {cheap['binding']}")
        log(f"    relaxing registry buys {cheap['gain_registry']:+.3f}, "
            f"relaxing discrimination buys {cheap['gain_discrim']:+.3f}")
    res = {"points": out, "n_registry_bound": n_reg, "n_discrim_bound": n_dis,
           "cheap_point": cheap}
    save_ckpt("p7b_joint", res)
    _plot(out)
    return res


def _plot(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.2, 5.0))
    for v in V_LIST:
        for snr in SNRS:
            o = out.get(f"v{v:g}_snr{snr:g}")
            if not o:
                continue
            c = {"REGISTRY": "tab:blue", "DISCRIMINATION": "tab:red"}.get(
                o["binding"], "0.6")
            ax.scatter(1e6 / v, snr, s=260 * max(o["gain_registry"],
                                                 o["gain_discrim"], 0.02),
                       color=c, alpha=.75)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("slowdown factor (1e6 / v)"); ax.set_ylabel("SNR")
    ax.set_title("Which wall binds? blue = registry, red = discrimination\n"
                 "(marker size = size of the gain from relaxing it)", fontsize=10)
    ax.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(PLOTS6 / "p7b_binding_wall.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    run()
