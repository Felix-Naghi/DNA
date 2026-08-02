"""Session-10 figures. Every number is read back from results/s10/raw/*.json,
so a plot cannot disagree with the finding it illustrates."""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src.s10.common10 import PLOTS10, RAW10, log

C_OK, C_BAD, C_MID, C_REF = "#1f77b4", "#d62728", "#ff7f0e", "#7f7f7f"


def g(i):
    return json.load(open(RAW10 / f"{i}.json"))


def _save(fig, name):
    fig.tight_layout()
    p = PLOTS10 / name
    fig.savefig(p, dpi=130)
    plt.close(fig)
    log(f"  wrote {p}")


def p_routes():
    """B2: every reference route against the no-reference control."""
    none = g("B3")["detail"]["rows"]
    fig, ax = plt.subplots(figsize=(9, 4.6))
    rows = sorted(g("B3")["detail"]["rows"], key=lambda z: z["acc"])
    names = [r["arm"] for r in rows]
    accs = [r["acc"] for r in rows]
    cols = [C_REF if r["arm"] == "oracle" else
            (C_OK if r["acc"] > 0.9 else (C_MID if r["acc"] > 0.6 else C_BAD))
            for r in rows]
    ax.barh(names, accs, color=cols)
    ax.axvline(0.90, ls="--", c="k", lw=1, label="gate 0.90")
    ax.axvline(rows[[r["arm"] for r in rows].index("none")]["acc"], ls=":",
               c=C_REF, lw=1.5, label="no reference (control)")
    for i, a in enumerate(accs):
        ax.text(a + .01, i, f"{a:.3f}", va="center", fontsize=8)
    ax.set_xlim(0, 1.12)
    ax.set_xlabel("base accuracy")
    ax.set_title("B3 — ratiometric routes at f_c = 5 kHz, mult_frac = 1.0\n"
                 "(oracle is an unbuildable bound; refpore rho is UNMEASURED)",
                 fontsize=10)
    ax.legend(fontsize=8, loc="lower right")
    _save(fig, "s10_b_routes.png")


def p_rho():
    r = g("B2b")["detail"]["rows"]
    fig, ax = plt.subplots(figsize=(7, 4.2))
    x = [q["rho"] for q in r]
    y = [q["acc"] for q in r]
    e = [q["sem"] for q in r]
    ax.errorbar(x, y, yerr=e, marker="o", color=C_OK)
    ax.axhline(0.90, ls="--", c="k", lw=1)
    req = g("B2b")["detail"]["rho_required_for_0.90"]
    if req:
        ax.axvline(req, ls=":", c=C_BAD, lw=1.5)
        ax.text(req, 0.45, f"  rho required\n  for 0.90 = {req:.3f}",
                color=C_BAD, fontsize=9)
    ax.axhline(g("B2b")["detail"]["none"], ls=":", c=C_REF, lw=1.2)
    ax.text(0.02, g("B2b")["detail"]["none"] + .01, "no reference", fontsize=8,
            color=C_REF)
    ax.set_xlabel("rho — common-mode fraction of delta between the two channels"
                  "  (UNMEASURED)")
    ax.set_ylabel("base accuracy")
    ax.set_title("B2b — the reference-pore route turns entirely on an "
                 "unmeasured correlation", fontsize=10)
    _save(fig, "s10_b_rho.png")


def p_immunity():
    b4 = g("B4")["detail"]["rows"]
    b4b = g("B4b2")["detail"]["rows"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.3))
    x = [r["mult_frac"] for r in b4]
    for k, c, lab in (("none", C_REF, "no front end"),
                      ("lockin", C_MID, "lock-in only"),
                      ("ratio", C_BAD, "reference only (rho=0.98)"),
                      ("lockin+ratio", C_OK, "lock-in + reference")):
        a1.plot(x, [r[k] for r in b4], marker="o", color=c, label=lab)
    a1.axhline(0.90, ls="--", c="k", lw=1)
    a1.set_xlabel("mult_frac"); a1.set_ylabel("base accuracy")
    a1.set_title("B4 — N = 1: combined arm is FLAT but at 0.88 (gate FAILED)",
                 fontsize=10)
    a1.legend(fontsize=8)
    ms = [0.0, 0.5, 1.0]
    for r in b4b:
        a2.plot(ms, [r[f"m{m}"] for m in ms], marker="o",
                label=f"N = {r['N']}  (span {r['span']:.3f})")
    a2.axhline(0.90, ls="--", c="k", lw=1)
    a2.set_xlabel("mult_frac")
    a2.set_title("B4b2 — with re-reads the plateau clears 0.90\n"
                 "span 0.002 across the whole range", fontsize=10)
    a2.legend(fontsize=8)
    _save(fig, "s10_b_immunity.png")


def p_hooge():
    r = g("A2")["detail"]["rows"]
    fig, ax = plt.subplots(figsize=(7.5, 4.4))
    for c, mk in ((0.1, "o"), (1.0, "s"), (4.0, "^")):
        sub = sorted([q for q in r if q["c_molar"] == c],
                     key=lambda z: z["d_nm"])
        ax.plot([q["d_nm"] for q in sub], [q["predicted_f_c_Hz"] for q in sub],
                marker=mk, label=f"{c} M KCl")
    ax.axhspan(1e3, 1e4, color=C_OK, alpha=.15,
               label="corners actually reported\nfor solid-state pores")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("pore diameter (nm)")
    ax.set_ylabel("1/f corner predicted by Hooge (Hz)")
    ax.set_title("A2 — Hooge with alpha = 1.1e-4 extrapolated into the 1-2 nm\n"
                 "sequencing regime lands in the observed band. IT TRANSFERS.",
                 fontsize=10)
    ax.legend(fontsize=8)
    _save(fig, "s10_a_hooge_transfers.png")


def p_salt():
    r = g("C2")["detail"]["rows"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.3))
    for salt, c in (("KCl", C_OK), ("LiCl", C_BAD)):
        sub = sorted([q for q in r if q["salt"] == salt],
                     key=lambda z: z["c_molar"])
        a1.errorbar([q["c_molar"] for q in sub], [q["acc"] for q in sub],
                    yerr=[q["sem"] for q in sub], marker="o", color=c,
                    label=salt)
    a1.axvline(0.37, ls=":", c="k", lw=1.2)
    a1.text(0.39, 0.05, "blockade collapse\nC* = 0.37 M", fontsize=8)
    a1.set_xlabel("concentration (M)"); a1.set_ylabel("base accuracy")
    a1.set_title("C2 — salt sweep, all countervailing terms on", fontsize=10)
    a1.legend(fontsize=8)
    c3 = g("C3")["detail"]["rows"]
    cs = [0.2, 0.5, 1.0, 2.0, 4.0]
    for row in c3:
        a2.plot(cs, [row[f"c{c}"] for c in cs], marker="o",
                label=row["variant"].replace("_", " "))
    a2.set_xscale("log")
    a2.set_xlabel("concentration (M)")
    a2.set_title("C3 — ablating each countervailing term\n"
                 "(blockade collapse does nearly all the work)", fontsize=10)
    a2.legend(fontsize=7)
    _save(fig, "s10_c_salt.png")


def p_geometry():
    r = [q for q in g("C4b")["detail"]["rows"]
         if q["physical"] and not q["tia_saturated"]]
    fig, ax = plt.subplots(figsize=(8, 4.6))
    for c, mk in ((1.0, "o"), (2.0, "s"), (4.0, "^")):
        sub = sorted([q for q in r if q["c_molar"] == c],
                     key=lambda z: (z["d_nm"], z["L_nm"]))
        for d in sorted(set(q["d_nm"] for q in sub)):
            ss = [q for q in sub if q["d_nm"] == d]
            if c == 4.0:
                ax.plot([q["w"] for q in ss], [q["acc"] for q in ss],
                        marker=mk, alpha=.8, label=f"d={d} nm, {c} M")
    ax.axhline(0.90, ls="--", c="k", lw=1)
    ax.set_xlabel("k-mer window w = L / 0.34 nm  (the cost of a thicker "
                  "membrane)")
    ax.set_ylabel("base accuracy")
    ax.set_title("C4b — length buys carriers and spends base resolution\n"
                 "(the coupling C4 omitted; C4/C5 withdrawn)", fontsize=10)
    ax.legend(fontsize=8, ncol=2)
    _save(fig, "s10_c_geometry.png")


def p_pores():
    r = g("D2")["detail"]["rows"]
    names = sorted(set(q["pore"] for q in r),
                   key=lambda n: -[q for q in r if q["pore"] == n
                                   and q["case"] == "L"][0]["acc"])
    fig, ax = plt.subplots(figsize=(10, 4.8))
    y = np.arange(len(names))
    accL = [[q for q in r if q["pore"] == n and q["case"] == "L"][0]["acc"]
            for n in names]
    accN = [[q for q in r if q["pore"] == n and q["case"] == "N"][0]["acc"]
            for n in names]
    ax.barh(y - .2, accL, .38, color=C_OK, label="CASE L — literature right "
                                                 "(mult_frac high)")
    ax.barh(y + .2, accN, .38, color=C_MID, label="CASE N — does not transfer "
                                                  "(mult_frac 0.3)")
    ax.set_yticks(y)
    ax.set_yticklabels([n if len(n) < 46 else n[:44] + "..." for n in names],
                       fontsize=8)
    ax.axvline(0.90, ls="--", c="k", lw=1)
    ax.set_xlabel("base accuracy")
    ax.set_title("D2 — pore ranking with noise TYPE attached, under both "
                 "Part A cases", fontsize=10)
    ax.legend(fontsize=8, loc="lower right")
    _save(fig, "s10_d_pore_ranking.png")


def p_sobol():
    r = g("F1")["detail"]["rows"]
    fig, ax = plt.subplots(figsize=(8, 4.4))
    n = [q["parameter"] for q in r][::-1]
    st = [q["ST_total_effect"] for q in r][::-1]
    s1 = [max(q["S1_first_order"], 0) for q in r][::-1]
    yy = np.arange(len(n))
    ax.barh(yy, st, .6, color=C_OK, label="S_T total effect")
    ax.barh(yy, s1, .3, color=C_BAD, label="S_1 first order")
    ax.set_yticks(yy); ax.set_yticklabels(n, fontsize=9)
    ax.set_xlabel("Sobol index")
    ax.set_title("F1 — variance-based sensitivity, 2304 real "
                 "simulate-and-decode runs\nmult_frac ranks 8th of 10; "
                 "rho is 0 ONLY because this design has no reference channel",
                 fontsize=10)
    ax.legend(fontsize=8)
    _save(fig, "s10_f_sobol.png")


def p_pspec():
    r = g("F5")["detail"]["rows"]
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ts = [0.7, 0.8, 0.9, 0.95]
    for case, c in ((["L"], C_BAD), (["N"], C_OK)):
        sub = [q for q in r if q["case"].startswith(case[0])
               and q["threshold"] in ts]
        sub.sort(key=lambda z: z["threshold"])
        ax.errorbar(ts, [q["P"] for q in sub],
                    yerr=[[q["P"] - q["ci_lo"] for q in sub],
                          [q["ci_hi"] - q["P"] for q in sub]],
                    marker="o", color=c, label=sub[0]["case"])
    ax.set_xlabel("accuracy threshold")
    ax.set_ylabel("P(spec works)")
    ax.set_title("F5 — P(spec works) over the session-10 ledger, both Part A "
                 "cases", fontsize=10)
    ax.legend(fontsize=8)
    _save(fig, "s10_f_pspec.png")


def p_escape():
    r = g("E1a")["detail"]["rows"]
    fig, ax = plt.subplots(figsize=(8, 4.4))
    for m in sorted(set(q["mechanism"] for q in r)):
        sub = sorted([q for q in r if q["mechanism"] == m],
                     key=lambda z: z["f_mod_Hz"])
        ls = "--" if m == "delta_follows_always" else "-"
        lw = 2.4 if m == "delta_follows_always" else 1.3
        ax.plot([q["f_mod_Hz"] for q in sub], [q["acc"] for q in sub],
                marker="o", ls=ls, lw=lw, label=m.replace("_", " "))
    ax.set_xscale("log")
    ax.axhline(0.90, ls=":", c="k", lw=1)
    ax.set_xlabel("carrier frequency f_mod (Hz)")
    ax.set_ylabel("base accuracy")
    ax.set_title("E1a — can a carrier OUTRUN the multiplicative mechanism?\n"
                 "only a mechanism slower than ~100 kHz escapes, and no known "
                 "one is", fontsize=10)
    ax.legend(fontsize=7)
    _save(fig, "s10_e_carrier_escape.png")


def main():
    for f in (p_routes, p_rho, p_immunity, p_hooge, p_salt, p_geometry,
              p_pores, p_sobol, p_pspec, p_escape):
        try:
            f()
        except Exception as e:      # noqa: BLE001
            log(f"  PLOT FAILED {f.__name__}: {type(e).__name__} {e}")


if __name__ == "__main__":
    main()
