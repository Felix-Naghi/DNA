"""Session-12 figures. Every number is read back from results/s12/*.json, so a
plot cannot disagree with the finding it illustrates."""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src.s12.common12 import PLOTS12, RAW12, RES12, log

C_OK, C_BAD, C_MID, C_REF = "#1f77b4", "#d62728", "#ff7f0e", "#7f7f7f"


def g(i):
    return json.load(open(RAW12 / f"{i}.json"))


def j(name):
    return json.load(open(RES12 / name))


def _save(fig, name):
    fig.tight_layout()
    p = PLOTS12 / name
    fig.savefig(p, dpi=130)
    plt.close(fig)
    log(f"  wrote {p}")


def p_floor():
    """V1: the pool-variance floor, both components, four read counts."""
    rows = j("v1_floor.json")["rows"]
    ops = sorted({r["operating_point"] for r in rows})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    for ax, key, ttl in ((axes[0], "sd_pool", "between-POOL sd"),
                         (axes[1], "sd_seed", "between-SEED sd")):
        for i, op in enumerate(ops):
            rs = sorted([r for r in rows if r["operating_point"] == op],
                        key=lambda z: z["n_reads"])
            ax.plot([r["n_reads"] for r in rs], [r[key] for r in rs], "o-",
                    label=f"{op} (acc~{rs[-1]['mean_acc']:.2f})",
                    color=plt.cm.viridis(i / max(len(ops) - 1, 1)))
        n = np.array([8, 96])
        ax.plot(n, 0.05 / np.sqrt(n), "k--", lw=1, alpha=.6,
                label=r"$\propto 1/\sqrt{n}$")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("reads averaged")
        ax.set_title(ttl)
        ax.grid(alpha=.3, which="both")
    axes[0].set_ylabel("sd of accuracy")
    axes[1].legend(fontsize=7, loc="upper right")
    fig.suptitle("V1 -- the noise floor sessions 8-10 never measured", y=1.02)
    _save(fig, "s12_v1_pool_floor.png")


def p_audit():
    """V2b: every sessions-9/10 conclusion whose margin is under 3 sd."""
    d = j("v2b_at_risk.json")
    rows = d["at_risk"]
    labels, vals, cols = [], [], []
    for r in rows:
        cand = [x for x in (r["gate_margin_in_sd"], r["control_margin_in_sd"])
                if x is not None]
        v = min(cand, key=abs)
        labels.append(f"{r['session'][-1]}:{r['id']}")
        vals.append(v)
        cols.append(C_BAD if abs(v) < 1 else (C_MID if abs(v) < 2 else C_OK))
    order = np.argsort([abs(v) for v in vals])
    labels = [labels[i] for i in order]
    vals = [vals[i] for i in order]
    cols = [cols[i] for i in order]
    fig, ax = plt.subplots(figsize=(9, 5.2))
    ax.barh(labels, vals, color=cols)
    for x, ls in ((1, ":"), (2, "-."), (3, "--"), (-1, ":"), (-2, "-."),
                  (-3, "--")):
        ax.axvline(x, color="k", lw=1, ls=ls, alpha=.5)
    ax.axvline(0, color="k", lw=1.2)
    ax.set_xlabel("smallest margin, in units of the measured pool sd")
    ax.set_title(f"V2b -- {d['n_at_risk']} of {d['n_rows_scanned']} "
                 f"sessions-9/10 rows decided inside 3 sd")
    ax.grid(alpha=.3, axis="x")
    _save(fig, "s12_v2_variance_audit.png")


def p_sobol():
    """V5: S_T with bootstrap CIs against a measured inert-dummy floor."""
    d = j("v5_sobol.json")
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    for ax, key in zip(axes, ("n8", "n32")):
        x = d[key]
        rows = sorted(x["rows"], key=lambda z: z["ST_total_effect"])
        names = [r["parameter"] for r in rows]
        st = [r["ST_total_effect"] for r in rows]
        lo = [r["ST_total_effect"] - r["ST_ci_lo"] for r in rows]
        hi = [r["ST_ci_hi"] - r["ST_total_effect"] for r in rows]
        cols = []
        for r in rows:
            if r["parameter"] == "dummy_inert":
                cols.append(C_BAD)
            elif r["parameter"] == "pool":
                cols.append(C_MID)
            else:
                cols.append(C_OK if r["above_noise_floor"] else C_REF)
        ax.barh(names, st, xerr=[lo, hi], color=cols,
                error_kw=dict(ecolor="k", lw=.8))
        ax.axvline(x["noise_floor_dummy_ci"][1], ls="--", c=C_BAD, lw=1,
                   label="inert-dummy floor (95% hi)")
        ax.set_xlabel("$S_T$ (total-effect index)")
        ax.set_title(f"{x['n_evaluations']} runs at {x['n_reads']} reads "
                     f"(mean acc {x['mean_acc']:.3f})")
        ax.grid(alpha=.3, axis="x")
        ax.legend(fontsize=8)
    fig.suptitle("V5 -- report10's F1, with the molecule pool as a factor and "
                 "a measured noise floor", y=1.01)
    _save(fig, "s12_v5_sobol.png")


def p_immunity():
    """V3: B4b2's mult_frac immunity, pool-averaged, with its own floor."""
    d = g("V3")["detail"]
    rows = d["rows"]
    Ns = sorted({r["N"] for r in rows if r["arm"] == "combined"})
    mfs = sorted({r["mult_frac"] for r in rows})
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    for i, N in enumerate(Ns):
        rs = [next(r for r in rows if r["arm"] == "combined" and r["N"] == N
                   and r["mult_frac"] == m) for m in mfs]
        ax.errorbar(mfs, [r["acc"] for r in rs],
                    yerr=[r["sem_pool"] for r in rs], marker="o", capsize=3,
                    label=f"combined, N={N}",
                    color=plt.cm.viridis(i / max(len(Ns) - 1, 1)))
    rs = [next(r for r in rows if r["arm"] == "single" and r["mult_frac"] == m)
          for m in mfs]
    ax.errorbar(mfs, [r["acc"] for r in rs], yerr=[r["sem_pool"] for r in rs],
                marker="s", capsize=3, color=C_BAD,
                label="single mechanism (control)")
    ax.axhline(0.90, ls="--", c="k", lw=1)
    ax.set_xlabel("mult_frac")
    ax.set_ylabel("accuracy (mean over 8 pools)")
    ax.set_title(f"V3 -- immunity survives: span {d['spans_by_N'][str(d['best_N'])]['span']:.4f} "
                 f"vs single-arm {d['single_arm_span']:.4f}")
    ax.legend(fontsize=8)
    ax.grid(alpha=.3)
    _save(fig, "s12_v3_immunity.png")


def main():
    p_floor()
    p_audit()
    p_sobol()
    p_immunity()
    log("plots12 complete")


if __name__ == "__main__":
    main()
