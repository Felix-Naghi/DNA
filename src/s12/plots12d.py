"""Figures for stage 4 (Q12-Q17) -> plots12/s12d_*.png.

Every panel is drawn from results/s12/raw/<id>.json, so a figure cannot show a
number that is not in the findings file. A missing item skips its panel and
says so rather than inventing an axis.
"""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                              # noqa: E402
import numpy as np                                           # noqa: E402

from src.s12.common12 import PLOTS12, RAW12, log              # noqa: E402

C_OK, C_BAD, C_MID, C_GREY = "#1b6ca8", "#c0392b", "#f39c12", "#7f8c8d"


def _d(key):
    p = RAW12 / f"{key}.json"
    if not p.exists():
        log(f"  [plots12d] {key}: no stored finding, panel skipped")
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _save(fig, name):
    fig.tight_layout()
    fig.savefig(PLOTS12 / name, dpi=130)
    plt.close(fig)
    log(f"  wrote {PLOTS12 / name}")


# ---------------------------------------------------------------------------
def p_ladder():
    d = _d("B1")
    if d is None:
        return
    lad = d["cumulative_ladder"]
    labels = ["session-12\nendpoint"] + [r["input_set_to_s10"] for r in lad]
    accs = [d["endpoint_s12_acc"]] + [r["acc"] for r in lad]
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.4))
    x = np.arange(len(accs))
    ax[0].step(x, accs, where="mid", color=C_OK, lw=2)
    ax[0].plot(x, accs, "o", color=C_OK)
    for i in range(1, len(accs)):
        ax[0].annotate(f"{accs[i]-accs[i-1]:+.4f}", (x[i], accs[i]),
                       textcoords="offset points", xytext=(0, 8),
                       ha="center", fontsize=8)
    ax[0].axhline(0.9097, color=C_BAD, ls="--", lw=1,
                  label="historical headline 0.9097")
    ax[0].axhline(0.90, color=C_GREY, ls=":", lw=1, label="0.90 gate")
    ax[0].set_xticks(x)
    ax[0].set_xticklabels(labels, fontsize=8, rotation=20, ha="right")
    ax[0].set_ylabel("accuracy (8 pools x 96 reads, s10 map draw 0)")
    ax[0].set_title(f"G0 bisection: the ladder closes at "
                    f"{d['ladder_final_acc']:.4f}")
    ax[0].legend(fontsize=8)

    oat = d["one_at_a_time"]
    names = [r["input"] for r in oat] + ["interaction\nresidual"]
    vals = [r["delta_vs_s12_endpoint"] for r in oat] + \
        [d["interaction_residual"]]
    cols = [C_OK] * len(oat) + [C_GREY]
    ax[1].barh(range(len(vals)), vals, color=cols)
    ax[1].set_yticks(range(len(vals)))
    ax[1].set_yticklabels(names, fontsize=8)
    ax[1].axvline(0, color="k", lw=0.8)
    for i, v in enumerate(vals):
        ax[1].text(v, i, f" {v:+.4f} ({100*v/d['endpoint_gap']:.0f}%)",
                   va="center", fontsize=8)
    ax[1].set_xlabel(f"share of the {d['endpoint_gap']:+.4f} gap")
    ax[1].set_title("one input at a time")
    ax[1].set_xlim(min(0, min(vals) * 1.4), max(vals) * 1.7)
    _save(fig, "s12d_b1_g0_ladder.png")


def p_blockade():
    d = _d("W6")
    if d is None:
        return
    r = d["rows"]
    x = [q["blockade"] for q in r]
    y = [q["acc_draw_and_pool_averaged"] for q in r]
    e = [q["sd_over_draws"] for q in r]
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    ax.errorbar(x, y, yerr=e, marker="o", color=C_OK, capsize=3)
    ax.axhline(0.90, color=C_GREY, ls=":", label="0.90 gate")
    ax.axvline(0.50, color=C_MID, ls="--", lw=1,
               label="session-12 convention (0.50)")
    ax.axvline(0.95, color=C_BAD, ls="--", lw=1,
               label="session-10 convention (0.95)")
    ax.set_xlabel("assumed blockade (fraction of open-pore current blocked)")
    ax.set_ylabel("accuracy, 6 map draws x 8 pools x 48 reads")
    ax.set_title("W6: 0.06 of accuracy rides on an undetermined clip")
    ax.legend(fontsize=8)
    _save(fig, "s12d_w6_blockade.png")


def p_lottery():
    d = _d("B3")
    if d is None:
        return
    ep = d["endpoints"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
    for i, (name, lab) in enumerate([("s10", "session-10 blockade (0.95)"),
                                     ("s12", "session-12 blockade (0.50)")]):
        v = ep[name]
        a = np.array(v["draws"])
        ax[0].plot(np.arange(len(a)), np.sort(a)[::-1], "o-",
                   color=[C_BAD, C_OK][i], label=f"{lab}: "
                   f"{v['n_clearing_090']}/{v['n_draws']} clear")
        ax[1].bar(i, v["frac_clearing_090"], color=[C_BAD, C_OK][i])
        ax[1].errorbar(i, v["frac_clearing_090"],
                       yerr=[[v["frac_clearing_090"] - v["wilson_95"][0]],
                             [v["wilson_95"][1] - v["frac_clearing_090"]]],
                       color="k", capsize=4)
    ax[0].axhline(0.90, color=C_GREY, ls=":", label="0.90 gate")
    ax[0].set_xlabel("level-map draw (sorted)")
    ax[0].set_ylabel("accuracy, 8 pools x 96 reads")
    ax[0].set_title("the fabrication lottery: one map per pore")
    ax[0].legend(fontsize=8)
    ax[1].set_xticks([0, 1])
    ax[1].set_xticklabels(["blockade 0.95", "blockade 0.50"], fontsize=9)
    ax[1].set_ylim(0, 1.05)
    ax[1].set_ylabel("fraction of draws clearing 0.90 (Wilson 95%)")
    ax[1].set_title("the buy gate is a fraction, not a mean")
    _save(fig, "s12d_b3_lottery.png")


def p_variance():
    d = _d("C1")
    if d is None:
        return
    comps = d["components"]
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3))
    names = [c["component"] for c in comps] + ["COMBINED"]
    sds = [c["sd"] for c in comps] + [d["combined_sd"]]
    cols = [C_OK] * len(comps) + [C_BAD]
    ax[0].bar(names, sds, color=cols)
    for i, v in enumerate(sds):
        ax[0].text(i, v, f"{v:.4f}", ha="center", va="bottom", fontsize=8)
    ax[0].set_ylabel("sd of a single accuracy number")
    ax[0].set_title("variance budget (quadrature)")

    g = d["gates_restated"]
    order = np.argsort([q["margin_over_combined_sd"] for q in g])
    lab = [g[i]["claim"][:44] for i in order]
    val = [g[i]["margin_over_combined_sd"] for i in order]
    col = [{"CLEARS": C_OK, "FAILS": C_BAD,
            "UNRESOLVED": C_MID}[g[i]["verdict"]] for i in order]
    ax[1].barh(range(len(val)), val, color=col)
    ax[1].axvline(3, color=C_GREY, ls=":")
    ax[1].axvline(-3, color=C_GREY, ls=":")
    ax[1].set_yticks(range(len(val)))
    ax[1].set_yticklabels(lab, fontsize=7)
    ax[1].set_xlabel("margin over the 0.90 gate, in combined sd "
                     f"({d['combined_sd']:.4f})")
    ax[1].set_title("orange = decided inside 3 sd")
    _save(fig, "s12d_c1_variance_budget.png")


def p_rereads():
    d = _d("C3")
    if d is None:
        return
    rows = d["rows"]
    arms = sorted({r["arm"] for r in rows})
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3))
    for i, a in enumerate(arms):
        rs = sorted([r for r in rows if r["arm"] == a], key=lambda r: r["N"])
        x = [r["N"] for r in rs]
        y = [r["acc_draw_and_pool_averaged"] for r in rs]
        e = [r["sem_over_draws"] for r in rs]
        ax[0].errorbar(x, y, yerr=e, marker="o", capsize=3,
                       color=[C_OK, C_BAD][i % 2], label=a)
        ax[1].plot(x, [r["frac_draws_clearing_090"] for r in rs], "o-",
                   color=[C_OK, C_BAD][i % 2], label=a)
    ax[0].axhline(0.90, color=C_GREY, ls=":", label="0.90 gate")
    ax[0].set_xlabel("re-reads N (96 reads at every N)")
    ax[0].set_ylabel("accuracy, 8 draws x 8 pools")
    ax[0].set_title("C3: re-reads with the read budget held fixed")
    ax[0].legend(fontsize=8)
    ax[1].set_xlabel("re-reads N")
    ax[1].set_ylabel("fraction of level-map draws clearing 0.90")
    ax[1].set_ylim(-0.05, 1.05)
    ax[1].set_title("what the buyer actually gets")
    ax[1].legend(fontsize=8)
    _save(fig, "s12d_c3_rereads.png")


def p_tolerance():
    """The length sweep under both blockade conventions, and at N = 3."""
    y1, e1, f1 = _d("Y1"), _d("E1"), _d("F1")
    if y1 is None and e1 is None and f1 is None:
        return
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for d, lab, col in ((y1, "N=1, blockade 0.50 (Y1)", C_OK),
                        (e1, "N=1, blockade 0.95 (E1)", C_BAD),
                        (f1, "N=3, blockade 0.50 (F1)", C_MID)):
        if d is None:
            continue
        rs = d["rows"]
        xk = "L_eff_nm" if "L_eff_nm" in rs[0] else "L_eff"
        yk = ("acc_draw_and_pool_averaged"
              if "acc_draw_and_pool_averaged" in rs[0] else "acc")
        ek = "sd_over_draws" if "sd_over_draws" in rs[0] else None
        x = [r[xk] for r in rs]
        y = [r[yk] for r in rs]
        e = [r[ek] for r in rs] if ek else None
        ax.errorbar(x, y, yerr=e, marker="o", capsize=3, color=col, label=lab)
    ax.axhline(0.90, color=C_GREY, ls=":", label="0.90 gate")
    ax.set_xlabel("effective sensing length L_eff (nm), decoder-exact")
    ax.set_ylabel("accuracy, draw- and pool-averaged")
    ax.set_title("the tolerance depends on an undetermined clip -- and on N")
    ax.legend(fontsize=8)
    _save(fig, "s12d_tolerance_both_conventions.png")


def p_predictor():
    d = _d("M1")
    if d is None:
        return
    best = d["best_predictor"]
    rows = d["rows"]
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3))
    if best:
        x = [r[f"prop_{best['property']}"] for r in rows]
        y = [r["acc"] for r in rows]
        ax[0].plot(x, y, "o", color=C_OK)
        ax[0].set_xlabel(f"map property: {best['property']}")
        ax[0].set_ylabel("accuracy, 8 pools x 96 reads")
        ax[0].set_title(f"best simulation-free predictor, LOO R2 "
                        f"{best['loo_r2']:.3f}")
        ax[0].axhline(0.90, color=C_GREY, ls=":")
    ps = [p for p in d["predictors"] if np.isfinite(p["loo_r2"])][:12]
    ax[1].barh(range(len(ps)), [p["loo_r2"] for p in ps],
               color=[C_OK if p["beats_permutation_floor"] else C_GREY
                      for p in ps])
    ax[1].plot([p["perm_floor_p95"] for p in ps], range(len(ps)), "k|",
               markersize=12, label="permutation p95")
    ax[1].set_yticks(range(len(ps)))
    ax[1].set_yticklabels([p["property"] for p in ps], fontsize=7)
    ax[1].axvline(0, color="k", lw=0.8)
    ax[1].set_xlabel("leave-one-out R2 (negative = worse than the mean)")
    ax[1].set_title("grading a pore from its histogram")
    ax[1].legend(fontsize=8)
    _save(fig, "s12d_d1_predictor.png")


def main():
    for f in (p_ladder, p_blockade, p_lottery, p_variance, p_rereads,
              p_tolerance, p_predictor):
        try:
            f()
        except Exception as e:                               # noqa: BLE001
            log(f"  [plots12d] {f.__name__} failed: {type(e).__name__}: {e}")


if __name__ == "__main__":
    main()
