"""Session-12 figures for the autonomous queue (Q1-Q7).

Every number is read back from results/s12/store/*.json -- the driver's own
stored results -- so a figure cannot disagree with the finding it illustrates.
Missing items are skipped, not faked.
"""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src.s12.common12 import PLOTS12, RES12, log

STORE = RES12 / "store"
C_OK, C_BAD, C_MID, C_REF = "#1f77b4", "#d62728", "#ff7f0e", "#7f7f7f"


def g(key):
    p = STORE / f"{key}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:                                        # noqa: BLE001
        return None


def _save(fig, name):
    fig.tight_layout()
    fig.savefig(PLOTS12 / name, dpi=130)
    plt.close(fig)
    log(f"  wrote {PLOTS12 / name}")


def p_factorial():
    d = g("G1")
    if not d:
        return
    eff = d["main_effects"]
    inter = d["interactions"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    names = list(eff)
    vals = [eff[k]["effect"] for k in names]
    errs = [2 * eff[k]["sem_pool"] for k in names]
    order = np.argsort(vals)
    axes[0].barh([names[i] for i in order], [vals[i] for i in order],
                 xerr=[errs[i] for i in order],
                 color=[C_OK if vals[i] > 0 else C_BAD for i in order],
                 error_kw=dict(ecolor="k", lw=.9))
    axes[0].axvline(0, c="k", lw=1)
    axes[0].set_xlabel("accuracy bought by turning the factor ON (+-2 sem_pool)")
    axes[0].set_title("G1 main effects, coherent arms")
    axes[0].grid(alpha=.3, axis="x")
    ks = list(inter)
    iv = [inter[k]["interaction"] for k in ks]
    ie = [2 * inter[k]["sem_pool"] for k in ks]
    o2 = np.argsort(iv)
    axes[1].barh([ks[i] for i in o2], [iv[i] for i in o2],
                 xerr=[ie[i] for i in o2], color=C_MID,
                 error_kw=dict(ecolor="k", lw=.9))
    axes[1].axvline(0, c="k", lw=1)
    axes[1].set_xlabel("two-factor interaction (+-2 sem_pool)")
    axes[1].set_title("G1 interactions")
    axes[1].grid(alpha=.3, axis="x")
    _save(fig, "s12_g1_factorial.png")


def p_boost():
    d = g("G3")
    if not d:
        return
    r = d["rows"]
    x = [q["boost"] for q in r]
    y = [q["acc"] for q in r]
    e = [q["sem_pool"] for q in r]
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.errorbar(x, y, yerr=e, marker="o", capsize=3, color=C_OK,
                label="pool-averaged accuracy")
    ax.fill_between(x, np.array(y) - np.array(e), np.array(y) + np.array(e),
                    alpha=.18, color=C_OK)
    ax.axhline(0.90, ls="--", c="k", lw=1, label="0.90")
    thr = d.get("boost_at_0.90")
    if thr:
        ax.axvline(thr, ls=":", c=C_BAD, lw=1.6,
                   label=f"threshold boost = {thr:.2f}")
    ax.axvline(3.0, ls="-.", c=C_REF, lw=1.2, label="report10 assumes x3")
    ax.plot(x, [q["ctrl"] for q in r], "s--", ms=3, c=C_REF, alpha=.6,
            label="shuffled control")
    ax.set_xlabel("s_b boost factor (ASSUMED, chosen not measured)")
    ax.set_ylabel("accuracy")
    ax.set_title("G3 -- the single assumption the build rests on")
    ax.legend(fontsize=8)
    ax.grid(alpha=.3)
    _save(fig, "s12_g3_boost_threshold.png")


def p_tolerance():
    d = g("H3")
    if not d:
        return
    r = d["rows"]
    x = [q["L_eff_nm"] for q in r]
    y = [q["acc"] for q in r]
    e = [q["sem_pool"] for q in r]
    m = [q["decoder_matched"] for q in r]
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    ax.errorbar(x, y, yerr=e, marker="o", capsize=3, c=C_OK, zorder=3)
    xm = [a for a, k in zip(x, m) if k]
    ym = [a for a, k in zip(y, m) if k]
    ax.plot(xm, ym, "o", ms=9, mfc="none", mec=C_BAD, mew=1.5,
            label="decoder matched (w <= 6)")
    ax.axhline(0.90, ls="--", c="k", lw=1)
    tol = d.get("tolerance_L_eff_nm_at_0.90")
    if tol:
        ax.axvline(tol, ls=":", c=C_BAD, lw=1.8,
                   label=f"fabrication tolerance = {tol:.2f} nm")
    ax.plot(x, [q["ctrl"] for q in r], "s--", ms=3, c=C_REF, alpha=.6,
            label="shuffled control")
    ax2 = ax.twiny()
    ax2.set_xlim(ax.get_xlim())
    ax2.set_xticks(x[::2])
    ax2.set_xticklabels([str(q["w_phys"]) for q in r][::2], fontsize=8)
    ax2.set_xlabel("bases in the sensing volume (w)")
    ax.set_xlabel("effective sensing length (nm), 10 nm membrane")
    ax.set_ylabel("accuracy")
    ax.set_title("H3 -- the tolerance the first pore must hit")
    ax.legend(fontsize=8)
    ax.grid(alpha=.3)
    _save(fig, "s12_h3_fabrication_tolerance.png")


def p_c4b():
    d = g("H4")
    if not d:
        return
    rows = d["rows"]
    fig, ax = plt.subplots(figsize=(7.8, 4.6))
    for span, col, lab in ((False, C_REF, "fixed 0.9-base profile "
                                          "(session 10's code path)"),
                           (True, C_OK, "spanning profile (sd = w/4)")):
        ds = sorted({r["d_nm"] for r in rows})
        for i, dd in enumerate(ds):
            rs = sorted([r for r in rows
                         if r["d_nm"] == dd and r["spanning"] == span],
                        key=lambda z: z["L_eff_nm"])
            ax.plot([r["L_eff_nm"] for r in rs], [r["acc"] for r in rs],
                    "o-" if span else "s--", color=col, alpha=.35 + .12 * i,
                    label=lab if i == 0 else None)
    ax.set_xlabel("effective sensing length (nm)")
    ax.set_ylabel("accuracy")
    ax.set_title(f"H4 -- C4b corrected: span across L is "
                 f"{d['ratio_spanning_over_fixed']:.1f}x larger once the "
                 f"profile spans the window")
    ax.legend(fontsize=8)
    ax.grid(alpha=.3)
    _save(fig, "s12_h4_c4b_corrected.png")


def p_length_boost():
    d = g("H5")
    if not d:
        return
    grid = np.array(d["grid"])
    fig, ax = plt.subplots(figsize=(6.8, 4.8))
    im = ax.imshow(grid, origin="lower", aspect="auto", cmap="viridis",
                   extent=[min(d["boost_levels"]), max(d["boost_levels"]),
                           min(d["L_levels"]), max(d["L_levels"])])
    cs = ax.contour(np.linspace(min(d["boost_levels"]),
                                max(d["boost_levels"]), grid.shape[1]),
                    np.linspace(min(d["L_levels"]), max(d["L_levels"]),
                                grid.shape[0]), grid, levels=[0.90],
                    colors="w", linewidths=2)
    ax.clabel(cs, fmt="0.90")
    fig.colorbar(im, ax=ax, label="accuracy")
    ax.set_xlabel("s_b boost")
    ax.set_ylabel("effective sensing length (nm)")
    ax.set_title(f"H5 -- one risk or two? interaction = "
                 f"{d['interaction_over_smaller_main']:.2f}x the smaller main "
                 f"effect")
    _save(fig, "s12_h5_length_vs_boost.png")


def p_reads():
    d = g("N1")
    if not d:
        return
    rows = d["rows"]
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    archs = sorted({r["architecture"] for r in rows})
    for i, a in enumerate(archs):
        rs = sorted([r for r in rows if r["architecture"] == a],
                    key=lambda z: z["N"])
        ax.errorbar([r["N"] for r in rs], [r["acc"] for r in rs],
                    yerr=[r["sem_pool"] for r in rs], marker="o", capsize=3,
                    label=f"{a} (+${rs[0]['extra_usd']})",
                    color=plt.cm.tab10(i))
    ax.axhline(0.90, ls="--", c="k", lw=1)
    ax.set_xscale("log")
    ax.set_xlabel("re-reads N (soft consensus)")
    ax.set_ylabel("accuracy (mean over 8 pools)")
    ax.set_title("N1 -- re-reads across architectures")
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(alpha=.3, which="both")
    _save(fig, "s12_n1_reread_ladder.png")


def p_licl():
    d = g("K1")
    if not d:
        return
    rows = d["rows"]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    for salt, col in (("KCl", C_OK), ("LiCl", C_MID)):
        rs = sorted([r for r in rows if r["salt"] == salt],
                    key=lambda z: z["c_molar"])
        axes[0].errorbar([r["c_molar"] for r in rs], [r["acc"] for r in rs],
                         yerr=[r["sem_pool"] for r in rs], marker="o",
                         capsize=3, color=col, label=salt)
        axes[1].plot([r["c_molar"] for r in rs],
                     [r["N_carriers"] for r in rs], "o-", color=col,
                     label=f"{salt} N_c")
        axes[1].plot([r["c_molar"] for r in rs],
                     [r["sigma_S_per_m"] for r in rs], "s--", color=col,
                     alpha=.6, label=f"{salt} conductivity")
    axes[0].axhline(0.90, ls="--", c="k", lw=1)
    axes[0].set_xlabel("concentration (M)")
    axes[0].set_ylabel("accuracy")
    axes[0].set_title("K1 -- net accuracy, not N_c")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=.3)
    axes[1].set_xlabel("concentration (M)")
    axes[1].set_yscale("log")
    axes[1].set_title("the two competing terms")
    axes[1].legend(fontsize=7)
    axes[1].grid(alpha=.3, which="both")
    _save(fig, "s12_k1_licl.png")


def p_pspec():
    d = g("S2")
    if not d:
        return
    cases = d["cases"]
    ts = [0.70, 0.80, 0.90, 0.95]
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    w = 0.35
    for i, (name, col) in enumerate((("boost_3.0", C_OK),
                                     ("boost_1.5", C_BAD))):
        c = cases[name]
        vals = [c[f"P_ge_{t}"] for t in ts]
        errs = [[c[f"P_ge_{t}"] - c[f"P_ge_{t}_ci"][0] for t in ts],
                [c[f"P_ge_{t}_ci"][1] - c[f"P_ge_{t}"] for t in ts]]
        ax.bar(np.arange(len(ts)) + (i - .5) * w, vals, w, yerr=errs,
               color=col, capsize=3,
               label=f"{name.replace('_', ' ')} (median "
                     f"{c['median']:.3f})")
    ax.set_xticks(range(len(ts)))
    ax.set_xticklabels([f"acc >= {t}" for t in ts])
    ax.set_ylabel("P over the ledger")
    ax.set_title("S2 -- P(spec works), pool variance included")
    ax.legend(fontsize=8)
    ax.grid(alpha=.3, axis="y")
    _save(fig, "s12_s2_pspec.png")


def p_sobol_coherent():
    d = g("S3")
    if not d:
        return
    rows = sorted(d["rows"], key=lambda z: z["ST_total_effect"])
    fig, ax = plt.subplots(figsize=(8, 5))
    names = [r["parameter"] for r in rows]
    st = [r["ST_total_effect"] for r in rows]
    lo = [r["ST_total_effect"] - r["ST_ci_lo"] for r in rows]
    hi = [r["ST_ci_hi"] - r["ST_total_effect"] for r in rows]
    cols = [C_BAD if r["parameter"] == "dummy_inert" else
            (C_MID if r["parameter"] == "pool" else
             (C_OK if r["above_noise_floor"] else C_REF)) for r in rows]
    ax.barh(names, st, xerr=[lo, hi], color=cols,
            error_kw=dict(ecolor="k", lw=.8))
    ax.axvline(d["noise_floor_dummy_ci"][1], ls="--", c=C_BAD, lw=1,
               label="inert-dummy floor (95% hi)")
    ax.set_xlabel("$S_T$")
    ax.set_title(f"S3 -- Sobol on the coherent parameterisation "
                 f"({d['n_evaluations']} runs)")
    ax.legend(fontsize=8)
    ax.grid(alpha=.3, axis="x")
    _save(fig, "s12_s3_sobol_coherent.png")


def p_oracle():
    d = g("X1")
    if not d:
        return
    rows = d["rows"]
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    y = np.arange(len(rows))
    ax.barh(y - .2, [r["acc_oracle"] for r in rows], .4, color=C_OK,
            xerr=[2 * r["sem_pool_oracle"] for r in rows],
            error_kw=dict(ecolor="k", lw=.8), label="oracle calibration")
    ax.barh(y + .2, [r["acc_blind"] for r in rows], .4, color=C_BAD,
            xerr=[2 * r["sem_pool_blind"] for r in rows],
            error_kw=dict(ecolor="k", lw=.8), label="blind calibration")
    ax.set_yticks(y)
    ax.set_yticklabels([r["configuration"] for r in rows])
    ax.axvline(0.90, ls="--", c="k", lw=1)
    ax.set_xlabel("accuracy (mean over 8 pools)")
    ax.set_title("X1 -- the fifth-fault check: what the oracle calibration is "
                 "worth")
    ax.legend(fontsize=8)
    ax.grid(alpha=.3, axis="x")
    _save(fig, "s12_x1_oracle_audit.png")


def main():
    for f in (p_factorial, p_boost, p_tolerance, p_c4b, p_length_boost,
              p_reads, p_licl, p_pspec, p_sobol_coherent, p_oracle):
        try:
            f()
        except Exception as e:                               # noqa: BLE001
            log(f"  plot {f.__name__} skipped: {type(e).__name__}: {e}")
    log("plots12b complete")


if __name__ == "__main__":
    main()
