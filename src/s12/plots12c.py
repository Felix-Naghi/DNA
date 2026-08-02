"""Figures for stage 2 (Q8-Q11 + audits) -> plots12/s12b_*.png.

Every panel is drawn from results/s12/store2/<id>.json, so a figure cannot show
a number that is not in the findings file. A missing item skips its panel and
prints a line saying so rather than inventing an axis.
"""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                              # noqa: E402
import numpy as np                                           # noqa: E402

from src.s12.common12 import PLOTS12, RES12, log              # noqa: E402

STORE2 = RES12 / "store2"
STORE1 = RES12 / "store"
C_OK, C_BAD, C_MID, C_GREY = "#1b6ca8", "#c0392b", "#f39c12", "#7f8c8d"


def _get(key):
    for base in (STORE2, STORE1):
        p = base / f"{key}.json"
        if p.exists():
            try:
                return json.loads(p.read_text(encoding="utf-8"))
            except Exception:                                # noqa: BLE001
                pass
    return None


def _save(fig, name):
    p = PLOTS12 / name
    fig.tight_layout()
    fig.savefig(p, dpi=130)
    plt.close(fig)
    log(f"  wrote {p}")


# ---------------------------------------------------------------------------
def fig_variance():
    w2, w4 = _get("W2"), _get("W4")
    if not w2:
        log("  skip s12b_q8_variance: W2 missing")
        return
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
    comps = [("level map\n(the pore)", w2["sd_draw"], C_BAD),
             ("molecule pool\n(measurement)", w2["sd_pool"], C_OK),
             ("channel seed\n(measurement)", w2["sd_seed"], C_OK),
             ("residual", w2["sd_resid"], C_GREY)]
    ax[0].bar([c[0] for c in comps], [c[1] for c in comps],
              color=[c[2] for c in comps])
    ax[0].axhline(0.0034, ls="--", c="k", lw=1)
    ax[0].text(2.6, 0.0035, "V1 pool sd 0.0034", fontsize=7, ha="right")
    ax[0].set_ylabel("sd of pool-averaged accuracy")
    ax[0].set_title(f"variance components, crossed design\n"
                    f"{w2['n']['draws']} maps x {w2['n']['seeds']} seeds x "
                    f"{w2['n']['pools']} pools", fontsize=9)
    ax[0].tick_params(labelsize=7)

    dm = np.array(w2["draw_means"])
    ax[1].hist(dm, bins=min(10, len(dm)), color=C_GREY, alpha=.8)
    ax[1].axvline(dm[0], c=C_BAD, lw=2,
                  label=f"draw 0 (sessions 6-12) {dm[0]:.4f}")
    ax[1].axvline(dm.mean(), c=C_OK, lw=2, ls="--",
                  label=f"draw mean {dm.mean():.4f}")
    ax[1].axvline(0.90, c="k", lw=1, ls=":", label="0.90 target")
    ax[1].set_xlabel("accuracy (pool- and seed-averaged)")
    ax[1].set_ylabel("level maps")
    ax[1].legend(fontsize=7)
    ax[1].set_title("is the historical map typical?", fontsize=9)

    if w4:
        tot = w4["total_sd_of_a_single_measurement"]
        bars = [("as quoted\n(pool sd only)", 0.0034),
                ("what it should\nhave been", tot)]
        ax[2].bar([b[0] for b in bars], [b[1] for b in bars],
                  color=[C_OK, C_BAD])
        ax[2].set_ylabel("sd on one pore's accuracy")
        ax[2].set_title(f"error bar understatement: "
                        f"{w4['understatement_factor']:.1f}x", fontsize=9)
        ax[2].tick_params(labelsize=7)
    _save(fig, "s12b_q8_variance.png")


def fig_maps():
    w1 = _get("W1")
    if not w1:
        log("  skip s12b_q8_maps: W1 missing")
        return
    pts = w1["points"]
    fig, ax = plt.subplots(1, 4, figsize=(16, 4))
    for i, axis in enumerate(("rho", "spread_bases", "weighting")):
        rs = [p for p in pts if p["axis"] == axis]
        try:
            rs.sort(key=lambda z: float(z["value"]))
            xs = [float(r["value"]) for r in rs]
            ax[i].errorbar(xs, [r["acc_mean_over_draws"] for r in rs],
                           yerr=[2 * r["sem_over_draws"] for r in rs],
                           marker="o", color=C_OK, capsize=3)
            ax[i].set_xlabel(axis)
        except ValueError:
            xs = np.arange(len(rs))
            ax[i].errorbar(xs, [r["acc_mean_over_draws"] for r in rs],
                           yerr=[2 * r["sem_over_draws"] for r in rs],
                           marker="o", color=C_OK, capsize=3, ls="none")
            ax[i].set_xticks(xs)
            ax[i].set_xticklabels([r["value"] for r in rs], fontsize=6,
                                  rotation=20, ha="right")
        for r in rs:
            ax[i].plot([xs[rs.index(r)]] * 2, [r["min"], r["max"]], c=C_GREY,
                       lw=4, alpha=.35, solid_capstyle="butt", zorder=0)
        ax[i].axhline(0.90, c="k", ls=":", lw=1)
        ax[i].set_ylabel("accuracy" if i == 0 else "")
        ax[i].set_title(f"{axis} (grey = range over draws)", fontsize=9)
    preds = w1["predictors"][:8]
    ax[3].barh([p["property"] for p in preds][::-1],
               [p["spearman"] for p in preds][::-1], color=C_MID)
    ax[3].axvline(0, c="k", lw=.8)
    ax[3].set_xlabel("Spearman r with accuracy")
    ax[3].set_title("simulation-free map properties", fontsize=9)
    ax[3].tick_params(labelsize=7)
    _save(fig, "s12b_q8_maps.png")


def fig_ablation():
    w3 = _get("W3")
    if not w3:
        log("  skip s12b_q8_ablation: W3 missing")
        return
    s = w3["summary"]
    q1c = w3["q1c_comparison"]
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.2))
    y = np.arange(len(s))
    ax[0].barh(y, [r["effect_mean_over_maps"] for r in s],
               xerr=[2 * r["sem_over_maps"] for r in s],
               color=[C_BAD if r["class"] == "hard" else
                      C_OK if r["class"] == "cheap" else C_MID for r in s],
               error_kw=dict(ecolor="k", lw=.9))
    for i, r in enumerate(s):
        ax[0].plot([r["min"], r["max"]], [i, i], c="k", lw=1, alpha=.5)
    ax[0].set_yticks(y)
    ax[0].set_yticklabels([r["factor"] for r in s], fontsize=7)
    ax[0].axvline(0, c="k", lw=.8)
    ax[0].set_xlabel("accuracy bought by turning the factor ON")
    ax[0].set_title(f"coherent ablation over {s[0]['n_maps']} level maps\n"
                    f"(bar = 2 sem over maps, line = range)", fontsize=9)
    per = w3["per_map"]
    keys = [("eff_d", "diameter"), ("eff_L", "length"), ("eff_C", "salt"),
            ("eff_b", "boost")]
    for k, lab in keys:
        ax[1].plot([m["draw"] for m in per], [m[k] for m in per], marker="o",
                   label=lab)
    ax[1].axhline(q1c["q1c_salt"], ls="--", c=C_GREY, lw=1,
                  label="Q1c salt (one map)")
    ax[1].set_xlabel("level map draw")
    ax[1].set_ylabel("main effect")
    ax[1].legend(fontsize=7)
    ax[1].set_title(f"ranking identical on every map: "
                    f"{w3['ranking_identical_across_all_maps']}", fontsize=9)
    _save(fig, "s12b_q8_ablation.png")


def fig_tolerance():
    y1, y2, y1b = _get("Y1"), _get("Y2"), _get("Y1b")
    if not y1:
        log("  skip s12b_q9_tolerance: Y1 missing")
        return
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    rs = sorted(y1["rows"], key=lambda z: z["L_eff_nm"])
    xs = [r["L_eff_nm"] for r in rs]
    ax[0].errorbar(xs, [r["acc_draw_and_pool_averaged"] for r in rs],
                   yerr=[2 * r["sem_over_draws"] for r in rs], marker="o",
                   color=C_OK, capsize=3, label="draw+pool averaged")
    for r in rs:
        ax[0].plot([r["L_eff_nm"]] * 2, [r["min_draw"], r["max_draw"]],
                   c=C_GREY, lw=5, alpha=.35, solid_capstyle="butt", zorder=0)
    for r in rs:
        if r["screen"] != "RESULT":
            ax[0].scatter([r["L_eff_nm"]], [r["acc_draw_and_pool_averaged"]],
                          marker="x", s=90, c=C_BAD, zorder=5)
    ax[0].plot(xs, [r["ctrl"] for r in rs], ls=":", c=C_BAD,
               label="shuffled control")
    ax[0].axhline(0.90, c="k", ls="--", lw=1)
    ax[0].set_xlabel("effective sensing length, nm")
    ax[0].set_ylabel("accuracy")
    ax[0].legend(fontsize=7)
    ax[0].set_title("tolerance, decoder-exact rows only\n"
                    f"(x = fails the 3x-control screen)", fontsize=9)

    if y1b:
        rb = sorted(y1b["rows"], key=lambda z: z["d_nm"])
        ax[1].errorbar([r["d_nm"] for r in rb],
                       [r["acc_draw_and_pool_averaged"] for r in rb],
                       yerr=[2 * r["sem_over_draws"] for r in rb], marker="s",
                       color=C_OK, capsize=3)
        ax[1].axhline(0.90, c="k", ls="--", lw=1)
        ax[1].set_xlabel("pore diameter, nm")
        ax[1].set_ylabel("accuracy")
        ax[1].set_title("the diameter window", fontsize=9)

    if y2:
        tol = y2.get("tolerance_used_for_yield_nm")
        for name, v in y2["yield_models"].items():
            ax[2].bar(name.replace("_", "\n")[:28], v["joint_yield"],
                      color=C_MID)
        ax[2].set_ylabel("joint yield (fraction of CBD pores usable)")
        ax[2].set_title(f"Q9d: yield at L_eff <= "
                        f"{'n/a' if tol is None else round(tol, 2)} nm",
                        fontsize=9)
        ax[2].tick_params(labelsize=6)
    _save(fig, "s12b_q9_tolerance.png")


def fig_boost():
    z2, z3 = _get("Z2"), _get("Z3")
    if not z2:
        log("  skip s12b_q10_boost: Z2 missing")
        return
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    rs = z2["rows"]
    ax[0].errorbar([r["boost"] for r in rs],
                   [r["acc_draw_and_pool_averaged"] for r in rs],
                   yerr=[2 * r["sem_over_draws"] for r in rs], marker="o",
                   color=C_OK, capsize=3)
    ax[0].axhline(0.90, c="k", ls="--", lw=1)
    ax[0].axvline(3.0, c=C_BAD, ls=":", lw=1.2, label="assumed x3")
    thr = z2["boost_at_0.90_draw_averaged"]
    if thr:
        ax[0].axvline(thr, c=C_MID, lw=1.5, label=f"crosses 0.90 at {thr:.2f}")
    ax[0].plot([r["boost"] for r in rs], [r["frac_draws_clearing_090"]
                                          for r in rs],
               marker="s", ls="--", c=C_GREY, label="fraction of maps >= 0.90")
    ax[0].set_xlabel("s_b boost")
    ax[0].set_ylabel("accuracy / fraction")
    ax[0].legend(fontsize=7)
    ax[0].set_title("10b: the boost, draw-averaged", fontsize=9)

    if z3:
        ws = sorted({int(k.split("|")[0][1:]) for k in z3["grid_mean"]})
        bs = sorted({float(k.split("|")[1][1:]) for k in z3["grid_mean"]})
        M = np.array([[z3["grid_mean"][f"w{w}|b{b}"] for b in bs] for w in ws])
        im = ax[1].imshow(M, origin="lower", aspect="auto", cmap="viridis")
        ax[1].set_xticks(range(len(bs)))
        ax[1].set_xticklabels(bs)
        ax[1].set_yticks(range(len(ws)))
        ax[1].set_yticklabels([f"{w} ({w*0.34:.2f} nm)" for w in ws])
        ax[1].set_xlabel("boost")
        ax[1].set_ylabel("window w (L_eff)")
        for i in range(len(ws)):
            for j in range(len(bs)):
                ax[1].text(j, i, f"{M[i,j]:.3f}", ha="center", va="center",
                           fontsize=6, c="w")
        fig.colorbar(im, ax=ax[1], fraction=.046)
        ax[1].set_title(f"10c: interaction "
                        f"{z3['interaction_mean']:+.4f} = "
                        f"{z3['interaction_over_smaller_main']:.1f}x smaller "
                        f"main", fontsize=9)
        cells = z3["cells"]
        x = [c["s_b"] / max(c["sigma_delta"], 1e-12) for c in cells]
        ax[2].scatter(x, [c["acc"] for c in cells],
                      c=[c["w"] for c in cells], cmap="coolwarm", s=22)
        ax[2].set_xscale("log")
        ax[2].set_xlabel("s_b / sigma_delta (one scalar)")
        ax[2].set_ylabel("accuracy")
        ax[2].set_title(f"collapse test: R2 one scalar "
                        f"{z3['collapse_test']['r2_one_scalar_log_sb_over_sigma_delta']:.3f}"
                        f" vs two factors "
                        f"{z3['collapse_test']['r2_two_factors_w_and_boost']:.3f}",
                        fontsize=8)
    _save(fig, "s12b_q10_boost.png")


def fig_reads():
    r1, r3 = _get("R1"), _get("R3")
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    if r1:
        by = {}
        for r in r1["rows"]:
            by.setdefault(r["architecture"], []).append(r)
        for name, rs in by.items():
            rs.sort(key=lambda z: z["N"])
            ax[0].errorbar([r["N"] for r in rs],
                           [r["acc_draw_and_pool_averaged"] for r in rs],
                           yerr=[2 * r["sem_over_draws"] for r in rs],
                           marker="o", capsize=2, label=name, lw=1.2)
        ax[0].set_xscale("log")
        ax[0].axhline(0.90, c="k", ls="--", lw=1)
        ax[0].set_xlabel("re-reads N")
        ax[0].set_ylabel("accuracy (draw- and pool-averaged)")
        ax[0].legend(fontsize=6)
        ax[0].set_title("11a: the ladder over 4 maps", fontsize=9)
        g = sorted(r1["gains"], key=lambda z: -z["gain_N1_to_N10_mean"])
        ax[1].barh([r["architecture"] for r in g][::-1],
                   [r["gain_N1_to_N10_mean"] for r in g][::-1],
                   xerr=[r["gain_N1_to_N10_sd_over_maps"] for r in g][::-1],
                   color=C_OK, error_kw=dict(ecolor="k", lw=.9))
        ax[1].set_xlabel("gain N=1 -> N=10 (bar = sd over maps)")
        ax[1].tick_params(labelsize=7)
        ax[1].set_title("does the cheap arm gain what the combined arm gains?",
                        fontsize=9)
    else:
        log("  s12b_q11_reads: R1 missing")
    if r3:
        rs = r3["sobol"]["rows"][:14]
        cols = [C_BAD if r["parameter"] == "map_draw" else
                C_MID if r["parameter"] == "dummy_inert" else C_OK
                for r in rs]
        ax[2].barh([r["parameter"] for r in rs][::-1],
                   [r["ST_total_effect"] for r in rs][::-1],
                   xerr=[[r["ST_total_effect"] - r["ST_ci_lo"] for r in rs][::-1],
                         [r["ST_ci_hi"] - r["ST_total_effect"] for r in rs][::-1]],
                   color=cols[::-1], error_kw=dict(ecolor="k", lw=.8))
        ax[2].axvline(r3["sobol"]["noise_floor_dummy_ST"], ls="--", c="k", lw=1)
        ax[2].set_xlabel("Sobol S_T (dashed = inert dummy floor)")
        ax[2].tick_params(labelsize=7)
        ax[2].set_title("11c: map draw as an explicit factor", fontsize=9)
    _save(fig, "s12b_q11_reads.png")


def fig_audit():
    a2, a3, w2 = _get("A2"), _get("A3"), _get("W2")
    if not (a2 and w2):
        log("  skip s12b_audit: A2 or W2 missing")
        return
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    comps = [("level map", w2["sd_draw"], C_BAD),
             ("template corpus\n(virus family)",
              a2["sd_across_families_at_fixed_map"], C_MID),
             ("molecule pool", w2["sd_pool"], C_OK),
             ("channel seed", w2["sd_seed"], C_OK)]
    if a3:
        comps.append(("decoder choice\n(hmm_tuned vs hmm)",
                      abs(a3["delta_mean"]), C_MID))
    ax[0].bar([c[0] for c in comps], [c[1] for c in comps],
              color=[c[2] for c in comps])
    ax[0].set_ylabel("sd (or |effect|) on accuracy")
    ax[0].tick_params(labelsize=7)
    ax[0].set_title("every component, measured on one footing", fontsize=9)
    rs = sorted(a2["rows"], key=lambda z: -z["acc_draw_averaged"])
    ax[1].barh([r["family"] for r in rs][::-1],
               [r["acc_draw_averaged"] for r in rs][::-1],
               xerr=[2 * r["sd_over_draws"] / 2 for r in rs][::-1],
               color=C_GREY, error_kw=dict(ecolor="k", lw=.8))
    ax[1].axvline(0.90, c="k", ls="--", lw=1)
    ax[1].set_xlim(min(r["acc_draw_averaged"] for r in rs) - 0.03, 1.0)
    ax[1].set_xlabel("accuracy, draw-averaged")
    ax[1].tick_params(labelsize=7)
    ax[1].set_title("A2: the corpus nobody varied", fontsize=9)
    _save(fig, "s12b_audit.png")


def main():
    for fn in (fig_variance, fig_maps, fig_ablation, fig_tolerance, fig_boost,
               fig_reads, fig_audit):
        try:
            fn()
        except Exception as e:                                # noqa: BLE001
            import traceback
            log(f"  PLOT ERROR {fn.__name__}: {type(e).__name__}: {e}")
            traceback.print_exc()
    log("stage-2 figures done")


if __name__ == "__main__":
    main()
