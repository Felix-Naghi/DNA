"""PART 6 -- re-reads: buy registry with redundancy.

6a consensus base accuracy vs N independent passes of the SAME molecule.
6b THE KEY CURVE: iso-accuracy contours in (slowdown, N). How many re-reads
   does a 100x-braked cheap pore need to match a 10,000x enzyme single pass?
6c errors that average out (stochastic) vs errors that do not (systematic
   k-mer degeneracy, homopolymers) -- the ceiling no re-reading can pass.
6d three physical re-read mechanisms and their yield cost.
"""
from __future__ import annotations

from multiprocessing import Pool

import numpy as np

from .align import consensus, error_profile
from .channel import ChannelConfig
from .common import PLOTS6, SEED, log, save_ckpt
from .evaluate import decode, simulate_and_prepare
from .grid import build_reads
from .levels import level_table

NS = [1, 2, 5, 10, 20, 50, 100]
POINTS = [
    # (label, v_bases, snr)   f = 30 kSPS, w=4, braked
    ("100x brake (v=1e4)", 1e4, 3.0),
    ("100x brake (v=1e4)", 1e4, 10.0),
    ("1,000x brake (v=1e3)", 1e3, 3.0),
    ("1,000x brake (v=1e3)", 1e3, 10.0),
    ("10,000x brake (v=1e2)", 1e2, 3.0),
    ("10,000x brake (v=1e2)", 1e2, 10.0),
]


def _job(args):
    label, v, snr, truth, seed, n_max, ns = args
    rng = np.random.default_rng(seed)
    cfg = ChannelConfig(w=4, v_bases=v, f_sample=30e3, snr=snr, motion="braked")
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    calls = []
    for _ in range(n_max):
        r = simulate_and_prepare(truth, cfg, rng, lv)
        calls.append(decode(r, cfg, lv, "hmm"))
    out = {}
    for n in ns:
        cons = consensus(calls[:n])
        p = error_profile(truth, cons)
        out[n] = {"acc": p["acc"], "sub": p["sub_rate"], "ins": p["ins_rate"],
                  "del": p["del_rate"]}
    # control: consensus scored against a shuffled truth
    sh = truth.copy()
    rng.shuffle(sh)
    out["ctrl"] = error_profile(sh, consensus(calls[:max(ns)]))["acc"]
    return label, v, snr, out


def _corrupt(truth, sub, ins, dele, rng):
    """Independent per-base corruption at a given sub/ins/del rate."""
    out = []
    for b in truth:
        r = rng.random()
        if r < dele:
            continue
        if r < dele + ins:
            out.append(int(rng.integers(0, 4)))
        b = int(b)
        if rng.random() < sub:
            b = (b + 1 + int(rng.integers(0, 3))) % 4
        out.append(b)
    return np.array(out, dtype=np.int8)


def _ctrl_job(args):
    """CONTROL: same marginal error rates, but INDEPENDENT across passes.

    If consensus of these reaches high accuracy while consensus of the real
    decoded reads does not, the residual error is systematic (correlated
    across passes), not a limitation of the consensus algorithm.
    """
    truth, sub, ins, dele, seed, ns = args
    rng = np.random.default_rng(seed)
    calls = [_corrupt(truth, sub, ins, dele, rng) for _ in range(max(ns))]
    return {n: error_profile(truth, consensus(calls[:n]))["acc"] for n in ns}


def run(n_molecules=6, n_workers=10, n_max=None):
    n_max = n_max or max(NS)
    log("=" * 78)
    log("PART 6 -- re-reads: buying registry with redundancy")
    log("=" * 78)
    reads, _ = build_reads(n_molecules, 200, seed_tag="p6")
    jobs = []
    for (label, v, snr) in POINTS:
        for mi, truth in enumerate(reads):
            jobs.append((label, v, snr, truth,
                         SEED + 7717 * mi + int(v) + int(snr * 13), n_max, NS))
    log(f"  {len(jobs)} (point x molecule) jobs, {n_max} passes each "
        f"= {len(jobs)*n_max} decodes")
    with Pool(n_workers) as p:
        res = p.map(_job, jobs, chunksize=1)

    agg = {}
    for label, v, snr, out in res:
        k = (label, v, snr)
        agg.setdefault(k, []).append(out)

    log("\n[6a] consensus base accuracy vs number of passes N")
    log(f"  {'configuration':26s} {'SNR':>4s} " +
        " ".join(f"N={n}".rjust(7) for n in NS) + "   ctrl")
    table = {}
    for (label, v, snr), lst in sorted(agg.items(), key=lambda kv: (-kv[0][1], kv[0][2])):
        cells = []
        for n in NS:
            a = float(np.mean([o[n]["acc"] for o in lst]))
            table[f"{label}|snr{snr:g}|N{n}"] = a
            cells.append(f"{a:7.3f}")
        ctrl = float(np.mean([o["ctrl"] for o in lst]))
        log(f"  {label:26s} {snr:4g} " + " ".join(cells) + f"   {ctrl:.3f}")

    log("\n[6b] minimum N to reach a target consensus accuracy")
    iso = {}
    for target in (0.90, 0.95, 0.99):
        log(f"  target {target:.0%}:")
        for (label, v, snr), lst in sorted(agg.items(), key=lambda kv: (-kv[0][1], kv[0][2])):
            need = None
            for n in NS:
                if float(np.mean([o[n]["acc"] for o in lst])) >= target:
                    need = n
                    break
            iso[f"t{target}|{label}|snr{snr:g}"] = need
            log(f"    {label:26s} SNR {snr:4g}: N = {need if need else '>%d' % max(NS)}")

    log("\n[6c] stochastic vs systematic: the ceiling no re-reading can pass")
    log(f"  {'configuration':26s} {'SNR':>4s} {'err N=1':>9s} {'err N=100':>10s} "
        f"{'ratio':>7s} {'sys. floor est':>15s}")
    ceilings = {}
    for (label, v, snr), lst in sorted(agg.items(), key=lambda kv: (-kv[0][1], kv[0][2])):
        e1 = 1 - float(np.mean([o[1]["acc"] for o in lst]))
        eN = 1 - float(np.mean([o[max(NS)]["acc"] for o in lst]))
        # fit err(N) = e_sys + a/N over the measured Ns
        ns = np.array(NS, dtype=float)
        errs = np.array([1 - float(np.mean([o[n]["acc"] for o in lst])) for n in NS])
        A = np.vstack([np.ones_like(ns), 1.0 / ns]).T
        coef, *_ = np.linalg.lstsq(A, errs, rcond=None)
        e_sys = float(max(0.0, coef[0]))
        ceilings[f"{label}|snr{snr:g}"] = {"err_N1": e1, "err_Nmax": eN,
                                           "sys_floor": e_sys,
                                           "ceiling": 1 - e_sys}
        log(f"  {label:26s} {snr:4g} {e1:9.3f} {eN:10.3f} {e1/max(eN,1e-9):7.2f} "
            f"{1-e_sys:15.3f}")
    log("  'sys. floor est' = 1 - e_sys from a least-squares fit of "
        "err(N) = e_sys + a/N;")
    log("  e_sys is the part of the error that N cannot remove.")

    # ---- control: same error RATES, independent across passes ----
    log("\n[6c-control] is the consensus algorithm the bottleneck, or is the "
        "error systematic?")
    log("  Reads are replaced by INDEPENDENT corruptions at the SAME measured "
        "sub/ins/del rates.")
    log(f"  {'configuration':26s} {'SNR':>4s} " +
        " ".join(f"N={n}".rjust(7) for n in NS))
    ctrl_tab = {}
    cjobs, ckeys = [], []
    for (label, v, snr), lst in sorted(agg.items(), key=lambda kv: (-kv[0][1], kv[0][2])):
        sub = float(np.mean([o[1]["sub"] for o in lst]))
        ins = float(np.mean([o[1]["ins"] for o in lst]))
        dele = float(np.mean([o[1]["del"] for o in lst]))
        for mi, truth in enumerate(reads):
            cjobs.append((truth, sub, ins, dele,
                          SEED + 4441 * mi + int(v) + int(snr * 7), NS))
            ckeys.append((label, snr))
    with Pool(n_workers) as p:
        cres = p.map(_ctrl_job, cjobs, chunksize=1)
    cagg = {}
    for k, r in zip(ckeys, cres):
        cagg.setdefault(k, []).append(r)
    for (label, snr), lst in sorted(cagg.items()):
        cells = []
        for n in NS:
            a = float(np.mean([o[n] for o in lst]))
            ctrl_tab[f"{label}|snr{snr:g}|N{n}"] = a
            cells.append(f"{a:7.3f}")
        log(f"  {label:26s} {snr:4g} " + " ".join(cells))
    log("  If these rise steeply with N while the real curves are flat, the")
    log("  consensus machinery is fine and the real error is CORRELATED ACROSS")
    log("  PASSES -- systematic, and immune to re-reading.")

    out = {"table": table, "iso": iso, "ceilings": ceilings, "Ns": NS,
           "control_iid": ctrl_tab,
           "points": [(l, v, s) for (l, v, s) in POINTS],
           "n_molecules": n_molecules}
    save_ckpt("p6_rereads", out)
    _plot(agg)
    return out


def _plot(agg):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6), sharey=True)
    for ax, snr in zip(axes, (3.0, 10.0)):
        for (label, v, s), lst in sorted(agg.items(), key=lambda kv: -kv[0][1]):
            if s != snr:
                continue
            ys = [float(np.mean([o[n]["acc"] for o in lst])) for n in NS]
            ax.plot(NS, ys, "o-", label=f"{label}")
        ax.axhline(0.90, ls="--", c="r", lw=.8)
        ax.axhline(0.95, ls=":", c="r", lw=.8)
        ax.set_xscale("log"); ax.set_xlabel("N passes of the same molecule")
        ax.set_title(f"SNR {snr:g}"); ax.grid(alpha=.3)
    axes[0].set_ylabel("consensus base accuracy"); axes[0].legend(fontsize=7)
    fig.suptitle("Part 6: does redundancy buy registry?", fontsize=11)
    fig.tight_layout(); fig.savefig(PLOTS6 / "p6_reread_curves.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    run()
