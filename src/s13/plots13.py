"""Session-13 figures -> plots13/.

Every figure is tolerant of a missing input: an item that has not run yet is
skipped with a log line rather than crashing the run. `python -m src.s13.plots13`
is safe to run repeatedly and is re-run at the end of the night.

DESIGN. One axis per figure, never two scales. Categorical hues are assigned in
fixed slot order and never cycled. The palette is the validated five-slot
categorical set (validator: lightness band PASS, chroma floor PASS, CVD
separation PASS worst adjacent dE 9.1 protan, normal-vision floor PASS 19.6,
contrast WARN -> the relief rule applies, so every series carries a direct label
or a legend entry AND the same numbers appear as tables in report13.md).
"""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from src.s13.common13 import PLOTS13, RAW13, log  # noqa: E402

SURFACE = "#fcfcfb"
INK = "#1a1a19"
INK_2 = "#5c5c58"
MUTED = "#8f8f8a"
GRID = "#e3e3df"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]
CRITICAL = "#d03b3b"
GOOD = "#0ca30c"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": INK_2,
    "text.color": INK, "xtick.color": INK_2, "ytick.color": INK_2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "font.size": 10, "axes.titlesize": 11, "figure.dpi": 130,
    "lines.linewidth": 2.0, "lines.markersize": 6,
})


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


def _finish(fig, ax, path, title, sub=None, gate=None):
    if gate is not None:
        ax.axhline(gate, color=CRITICAL, lw=1.4, ls="--", zorder=1)
        ax.text(0.995, gate, f" {gate:g} gate ", transform=ax.get_yaxis_transform(),
                ha="right", va="bottom", fontsize=8, color=CRITICAL)
    ax.set_title(title, loc="left", color=INK, fontweight="bold", pad=10)
    if sub:
        ax.text(0, 1.02, sub, transform=ax.transAxes, fontsize=8.5,
                color=MUTED, va="bottom")
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    log(f"  plot -> {path.name}")


# ---------------------------------------------------------------------------
def p_a2():
    d = _raw("A2")
    if not d:
        return
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ns = [r["N"] for r in d["rows"]]
    ys = [r["acc_draw_and_pool_averaged"] for r in d["rows"]]
    es = [2 * r["sem_over_draws"] for r in d["rows"]]
    ax.errorbar(ns, ys, yerr=es, color=SERIES[0], marker="o", capsize=3,
                label="measured blockade 0.25")
    s12 = d["session12_claim"]["acc"]
    ax.plot([3], [s12], marker="D", ms=8, color=SERIES[1], ls="none",
            label="session 12 claim (blockade 0.50, RETIRED)")
    for n, y in zip(ns, ys):
        ax.annotate(f"{y:.4f}", (n, y), textcoords="offset points",
                    xytext=(0, -14), ha="center", fontsize=8, color=INK_2)
    ax.annotate(f"{s12:.4f}", (3, s12), textcoords="offset points",
                xytext=(0, 9), ha="center", fontsize=8, color=SERIES[1])
    ax.set_xlabel("re-reads N (read budget held at 96)")
    ax.set_ylabel("per-base accuracy, draw- and pool-averaged")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")
    _finish(fig, ax, PLOTS13 / "s13_a2_live_claim.png",
            "A2 - the project's live claim, re-anchored",
            "8 level-map draws x 8 pools x 96 reads; bars are +-2 sem over draws",
            gate=0.90)


def p_a3():
    d = _raw("A3")
    if not d:
        return
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for i, N in enumerate(sorted({r["N"] for r in d["rows"]})):
        rr = [r for r in d["rows"] if r["N"] == N]
        xs = [r["blockade"] for r in rr]
        ys = [r["acc_draw_and_pool_averaged"] for r in rr]
        ax.plot(xs, ys, marker="o", color=SERIES[i], label=f"N = {N}")
        ax.annotate(f"N={N}", (xs[-1], ys[-1]), textcoords="offset points",
                    xytext=(6, 0), fontsize=8.5, color=SERIES[i], va="center")
    ax.axvline(0.25, color=INK_2, lw=1.2, ls=":")
    ax.text(0.25, ax.get_ylim()[0], " measured mean 0.25", fontsize=8,
            color=INK_2, va="bottom")
    ax.set_xlabel("blockade fraction dI_B / I_0  (MEASURED envelope)")
    ax.set_ylabel("per-base accuracy")
    ax.legend(frameon=False, fontsize=8.5)
    _finish(fig, ax, PLOTS13 / "s13_a3_blockade_envelope.png",
            "A3 - accuracy across the MEASURED blockade envelope",
            "Lee et al. 2014: 0.25 +- 0.045; the retired conventions were "
            "0.50 and 0.95", gate=0.90)


def p_a4():
    d = _raw("A4")
    if not d:
        return
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ns = [r["N"] for r in d["rows"]]
    ys = [r["acc_draw_and_pool_averaged"] for r in d["rows"]]
    ax.errorbar(ns, ys, yerr=[2 * r["sem_over_draws"] for r in d["rows"]],
                color=SERIES[0], marker="o", capsize=3, label="measured")
    f = d["fit"]
    xx = np.geomspace(1, max(ns) * 4, 100)
    ax.plot(xx, f["asymptote_A"] - f["B"] * xx ** (-f["p"]), color=SERIES[1],
            ls="--", lw=1.6,
            label=f"fit A - B N^-p  (p={f['p']:.2f}, R2={f['r2']:.3f})")
    ax.axhline(f["asymptote_A"], color=SERIES[1], lw=1.0, ls=":")
    ax.text(xx[-1], f["asymptote_A"], f" ceiling {f['asymptote_A']:.4f}",
            fontsize=8.5, color=SERIES[1], va="bottom", ha="right")
    ax.set_xscale("log")
    ax.set_xlabel("re-reads N (log scale)")
    ax.set_ylabel("per-base accuracy")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")
    _finish(fig, ax, PLOTS13 / "s13_a4_ceiling.png",
            "A4 - the ceiling no number of re-reads passes",
            "re-reads average over the channel realisation, never over the "
            "level-map draw", gate=0.90)


def p_a7():
    d = _raw("A7")
    if not d:
        return
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0))
    rows = d["rows"]
    ax1.scatter([r["snr_model"] for r in rows],
                [r["acc_draw_and_pool_averaged"] for r in rows],
                s=60, color=SERIES[0], zorder=3, edgecolor=SURFACE, lw=1.5)
    ax1.set_xlabel("model SNR (sigma_level / total in-band noise)")
    ax1.set_ylabel("per-base accuracy")
    ax1.set_title(f"SNR does not order accuracy\nSpearman "
                  f"{d['spearman_snr_vs_acc']:+.3f}", loc="left",
                  fontsize=10, color=INK)
    for r in rows:
        ax2.scatter(r["pink_rel"], r["acc_draw_and_pool_averaged"], s=60,
                    color=SERIES[1], zorder=3, edgecolor=SURFACE, lw=1.5)
    ax2.set_xscale("log")
    ax2.set_xlabel("pink (1/f) noise / level spread")
    ax2.set_ylabel("per-base accuracy")
    ax2.set_title(f"the 1/f term does\nSpearman "
                  f"{d['spearman_minus_pink_rel_vs_acc']:+.3f} (negated)",
                  loc="left", fontsize=10, color=INK)
    for a in (ax1, ax2):
        a.set_axisbelow(True)
    fig.suptitle("A7 - the inversion: noise COLOUR, not amplitude, orders "
                 "accuracy", x=0.01, ha="left", fontweight="bold", color=INK)
    fig.tight_layout()
    fig.savefig(PLOTS13 / "s13_a7_noise_colour.png", bbox_inches="tight")
    plt.close(fig)
    log("  plot -> s13_a7_noise_colour.png")


def p_b5():
    d = _raw("B5")
    if not d:
        return
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    rungs = d["rungs"]
    names = [r["rung"] for r in rungs]
    ys = [r["accuracy"] for r in rungs]
    ch = [r["chance"] for r in rungs]
    xs = np.arange(len(rungs))
    ax.bar(xs, ys, width=0.55, color=SERIES[0], zorder=3)
    ax.plot(xs, ch, ls="none", marker="_", ms=26, mew=2.5, color=MUTED,
            label="chance rate")
    for x, y in zip(xs, ys):
        ax.annotate(f"{y:.4f}", (x, y), textcoords="offset points",
                    xytext=(0, 4), ha="center", fontsize=9, color=INK)
    ax.set_xticks(xs)
    ax.set_xticklabels([n.replace(" (", "\n(").replace(", ", "\n")
                        for n in names], fontsize=8.5)
    ax.set_ylabel("accuracy")
    ax.set_ylim(0, 1.05)
    ax.legend(frameon=False, fontsize=8.5, loc="lower left")
    _finish(fig, ax, PLOTS13 / "s13_b5_ladder.png",
            "B5 - from the published experiment to the project's goal",
            "one configuration throughout: the Lee et al. rig at blockade 0.25",
            gate=0.90)


def p_y2():
    d = _raw("Y2")
    if not d:
        return
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    rows = d["rows"]
    xs = [r["L_eff_nm"] for r in rows]
    ys = [r["acc_draw_and_pool_averaged"] for r in rows]
    ax.errorbar(xs, ys, yerr=[2 * r["sem_over_draws"] for r in rows],
                color=SERIES[0], marker="o", capsize=3,
                label="decoder-exact, N = 3")
    for r in rows:
        ax.annotate(f"{r['n_draws_clearing_090']}/{r['n_draws']}",
                    (r["L_eff_nm"], r["acc_draw_and_pool_averaged"]),
                    textcoords="offset points", xytext=(0, -15), ha="center",
                    fontsize=8, color=INK_2)
    for m, lab in ((5.0 * 0.48, "5 nm SiN"), (10.0 * 0.48, "10 nm SiN")):
        if m <= max(xs) * 1.6:
            ax.axvline(m, color=SERIES[1], lw=1.2, ls=":")
            ax.text(m, ax.get_ylim()[1], f" {lab}", fontsize=8,
                    color=SERIES[1], va="top")
    ax.set_xlabel("effective sensing length L_eff (nm)")
    ax.set_ylabel("per-base accuracy")
    ax.legend(frameon=False, fontsize=8.5, loc="lower left")
    _finish(fig, ax, PLOTS13 / "s13_y2_length_window.png",
            "Y2 - the sensing-length window at measured blockade",
            "labels are draws clearing 0.90; dotted lines are the MEASURED "
            "0.48 x membrane thickness", gate=0.90)


def _barrank(d, key_name, key_val, title, sub, path, floor=None,
             floor_label=""):
    if not d:
        return
    rows = d if isinstance(d, list) else d.get("rows", [])
    rows = [r for r in rows if r.get(key_val) is not None]
    if not rows:
        return
    rows = sorted(rows, key=lambda r: -abs(r[key_val]))[:12]
    fig, ax = plt.subplots(figsize=(7.2, 0.42 * len(rows) + 2.0))
    ys = np.arange(len(rows))[::-1]
    vals = [abs(r[key_val]) for r in rows]
    ax.barh(ys, vals, height=0.6, color=SERIES[0], zorder=3)
    for y, v, r in zip(ys, vals, rows):
        ax.annotate(f"{v:.4f}", (v, y), textcoords="offset points",
                    xytext=(4, 0), va="center", fontsize=8.5, color=INK_2)
    ax.set_yticks(ys)
    ax.set_yticklabels([str(r[key_name])[:38] for r in rows], fontsize=8.5)
    if floor is not None:
        ax.axvline(floor, color=CRITICAL, lw=1.4, ls="--")
        ax.text(floor, ys[0] + 0.6, f" {floor_label}", fontsize=8,
                color=CRITICAL, va="bottom")
    ax.grid(axis="y", visible=False)
    ax.set_title(title, loc="left", color=INK, fontweight="bold", pad=10)
    ax.text(0, 1.01, sub, transform=ax.transAxes, fontsize=8.5, color=MUTED,
            va="bottom")
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    log(f"  plot -> {path.name}")


def p_z2():
    d = _raw("Z2")
    from src.s13.common13 import COMBINED_SD
    _barrank(d, "field", "max_abs_delta",
             "Z2 - OAT +-50% influence ranking at the new anchor",
             "|delta accuracy| for a +-50% move in each CHOSEN parameter",
             PLOTS13 / "s13_z2_influence.png", floor=COMBINED_SD,
             floor_label="combined sd 0.00723")


def p_p3():
    d = _raw("P3")
    _barrank(d, "parameter", "EVI",
             "P3 - expected value of information at measured blockade",
             "EVI = E[max_a acc] - max_a E[acc]; zero means knowing it changes "
             "no action", PLOTS13 / "s13_p3_evi.png")


def p_s2():
    d = _raw("S2")
    if not d:
        return
    rows = [r for r in d["indices"] if r.get("ST") is not None]
    if not rows:
        return
    rows = sorted(rows, key=lambda r: -r["ST"])
    fig, ax = plt.subplots(figsize=(7.2, 0.42 * len(rows) + 2.0))
    ys = np.arange(len(rows))[::-1]
    cols = [SERIES[1] if r["factor"] == "DUMMY" else
            (SERIES[2] if "NUISANCE" in (r.get("kind") or "") else SERIES[0])
            for r in rows]
    ax.barh(ys, [r["ST"] for r in rows], height=0.6, color=cols, zorder=3)
    for y, r in zip(ys, rows):
        ax.annotate(f"{r['ST']:.3f}", (r["ST"], y),
                    textcoords="offset points", xytext=(4, 0), va="center",
                    fontsize=8.5, color=INK_2)
    ax.set_yticks(ys)
    ax.set_yticklabels([r["factor"] for r in rows], fontsize=8.5)
    if d.get("dummy_ST") is not None:
        ax.axvline(d["dummy_ST"], color=CRITICAL, lw=1.4, ls="--")
        ax.text(d["dummy_ST"], ys[0] + 0.6, " dummy floor", fontsize=8,
                color=CRITICAL, va="bottom")
    import matplotlib.patches as mp
    ax.legend(handles=[mp.Patch(color=SERIES[0], label="physical factor"),
                       mp.Patch(color=SERIES[2], label="nuisance (explicit)"),
                       mp.Patch(color=SERIES[1], label="DUMMY (never used)")],
              frameon=False, fontsize=8.5, loc="lower right")
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("total-order Sobol index ST")
    _finish(fig, ax, PLOTS13 / "s13_s2_sobol.png",
            "S2 - Sobol total-order indices with the estimator floor",
            "a factor at or below the dummy is not distinguishable from "
            "estimator noise")


def p_s1():
    d = _raw("S1")
    if not d:
        return
    import json as _j
    from src.s13.common13 import RES13
    p = RES13 / "ckpt" / "S1_raw.json"
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    q = d.get("acc_quantiles", {})
    xs = [float(k) for k in q]
    ys = [q[k] for k in q]
    ax.plot(sorted(xs), [q[k] for k in sorted(q, key=float)], marker="o",
            color=SERIES[0], label="accuracy quantile")
    for x, y in zip(sorted(xs), [q[k] for k in sorted(q, key=float)]):
        ax.annotate(f"{y:.3f}", (x, y), textcoords="offset points",
                    xytext=(0, 6), ha="center", fontsize=8, color=INK_2)
    ax.set_xlabel("quantile of the 2000-draw Latin hypercube")
    ax.set_ylabel("per-base accuracy")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")
    _finish(fig, ax, PLOTS13 / "s13_s1_lhs.png",
            "S1 - accuracy over the whole plausible ledger",
            f"{d.get('n_draws')} draws; "
            f"{d.get('frac_reaching_090', 0)*100:.1f}% reach 0.90", gate=0.90)


def p_r1():
    d = _raw("R1")
    if not d:
        return
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for i, route in enumerate(("carrier", "volt")):
        rr = [r for r in d["rows"] if r["route"] == route]
        if not rr:
            continue
        xs = [r["multiplier"] for r in rr]
        ys = [r["acc_draw_and_pool_averaged"] for r in rr]
        lab = ("carrier count (gradient / surface charge / salt)"
               if route == "carrier" else "bias voltage")
        ax.plot(xs, ys, marker="o", color=SERIES[i], label=lab)
        ax.annotate(lab.split(" (")[0], (xs[-1], ys[-1]),
                    textcoords="offset points", xytext=(-4, 8), ha="right",
                    fontsize=8.5, color=SERIES[i])
    ax.set_xscale("log")
    ax.set_xlabel("multiplier on the named term (log scale)")
    ax.set_ylabel("per-base accuracy")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")
    _finish(fig, ax, PLOTS13 / "s13_r1_routes.png",
            "R1 - amplification routes, re-pointed by A7",
            "raising carriers attacks the 1/f term; raising bias scales signal "
            "and multiplicative noise together", gate=0.90)


def p_n():
    ds = [(k, _raw(k)) for k in ("N1", "N2")]
    ds = [(k, d) for k, d in ds if d]
    if not ds:
        return
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    i = 0
    for _, d in ds:
        for s in d["summary"]:
            rr = [r for r in d["rows"] if r["arm"] == s["arm"]]
            xs = [r["N"] for r in rr]
            ys = [r["acc_draw_and_pool_averaged"] for r in rr]
            c = SERIES[i % len(SERIES)]
            ax.plot(xs, ys, marker="o", color=c,
                    label=f"{s['arm'].split(' (')[0]} (${s['extra_usd']})")
            ax.annotate(f"{s['ceiling_A']:.3f}", (xs[-1], ys[-1]),
                        textcoords="offset points", xytext=(6, 0),
                        fontsize=8, color=c, va="center")
            i += 1
    ax.set_xscale("log")
    ax.set_xlabel("re-reads N (log scale)")
    ax.set_ylabel("per-base accuracy")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    _finish(fig, ax, PLOTS13 / "s13_n_architectures.png",
            "N1/N2 - every architecture's re-read ladder and ceiling",
            "right-hand labels are the fitted asymptote A in acc(N)=A-B N^-p",
            gate=0.90)


def main():
    log("plots13: rendering")
    for f in (p_a2, p_a3, p_a4, p_a7, p_b5, p_y2, p_z2, p_p3, p_s2, p_s1,
              p_r1, p_n):
        try:
            f()
        except Exception as e:                               # noqa: BLE001
            log(f"  plot {f.__name__} FAILED: {type(e).__name__}: {e}")
    log("plots13: done")


if __name__ == "__main__":
    main()
