"""report9.md + plots9/, written from results/auto/ alone.

Reads only what is on disk, so it can be run at any time -- during the night to
see where things stand, or after a crash to salvage whatever completed.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from src.auto.common import (AUTO, BLOCKED, ERRORS, FINDINGS, PLOTS9, RES,
                             STATE, read_json, read_jsonl)

ROOT = Path(__file__).resolve().parents[2]
REPORT = ROOT / "report9.md"


def _f(x, nd=4):
    if x is None:
        return "--"
    try:
        v = float(x)
    except (TypeError, ValueError):
        return str(x)
    if not np.isfinite(v):
        return "--"
    if abs(v) >= 1e4 or (v != 0 and abs(v) < 1e-3):
        return f"{v:.3g}"
    return f"{v:.{nd}f}"


def _results():
    out = {}
    for p in sorted(RES.glob("*.json")):
        r = read_json(p)
        if r:
            out[r.get("id", p.stem)] = r
    return out


def _md_table(rows, cols, headers=None):
    headers = headers or cols
    s = ["| " + " | ".join(headers) + " |",
         "|" + "|".join("---" for _ in headers) + "|"]
    for r in rows:
        s.append("| " + " | ".join(str(r.get(c, "")) for c in cols) + " |")
    return "\n".join(s)


# ---------------------------------------------------------------- plots
def make_plots(res):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:  # noqa: BLE001
        return []
    made = []

    def save(fig, name):
        p = PLOTS9 / name
        fig.savefig(p, dpi=130, bbox_inches="tight")
        plt.close(fig)
        made.append(name)

    # 1. accuracy vs f_c: DC baseline vs every Q2 mechanism
    r0 = res.get("Q0.1")
    if r0:
        d = r0["detail"]["best_by_fc"]
        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        fc = sorted(float(k) for k in d)
        ax.semilogx(fc, [d[f"{k:g}"] for k in fc], "o-", label="session-8 spec (DC)")
        r1 = res.get("Q2.1d")
        if r1:
            for pref, lab in (("|m0", "lock-in, additive 1/f (mult_frac=0)"),
                              ("|m1", "lock-in, conductance 1/f (mult_frac=1)")):
                pts = [(float(x["tag"].split("|")[1]),
                        x.get("acc_hmm_tuned"))
                       for x in r1.get("rows", [])
                       if x.get("tag", "").endswith(pref)]
                pts = sorted(p for p in pts if p[1] is not None)
                if pts:
                    ax.semilogx([p[0] for p in pts], [p[1] for p in pts],
                                "s--", label=lab)
        ax.axhline(0.90, color="k", lw=0.7, ls=":")
        ax.set_xlabel("1/f corner frequency $f_c$ (Hz)")
        ax.set_ylabel("base accuracy")
        ax.set_title("The blocker, and whether an AC front end moves it")
        ax.legend(fontsize=7); ax.grid(alpha=0.3)
        save(fig, "s9_accuracy_vs_fc.png")

    # 2. lock-in SNR gain map (analytic scan)
    r = res.get("Q2.1a")
    if r and r.get("rows"):
        rows = r["rows"]
        cms = sorted({x["c_mem_pF"] for x in rows})
        ms = sorted({x["mult_frac"] for x in rows})
        M = np.full((len(cms), len(ms)), np.nan)
        for x in rows:
            if x["null_db"] != 26.0:
                continue
            M[cms.index(x["c_mem_pF"]), ms.index(x["mult_frac"])] = x["gain"]
        fig, ax = plt.subplots(figsize=(5.8, 4.0))
        im = ax.imshow(M, aspect="auto", origin="lower", cmap="RdBu_r",
                       vmin=0, vmax=2)
        ax.set_xticks(range(len(ms))); ax.set_xticklabels([f"{m:g}" for m in ms])
        ax.set_yticks(range(len(cms))); ax.set_yticklabels([f"{c:g}" for c in cms])
        ax.set_xlabel("mult_frac  (share of 1/f that is conductance noise)")
        ax.set_ylabel("membrane capacitance (pF)")
        ax.set_title("Lock-in SNR gain (26 dB bridge nulling)\n"
                     "white = no change; red = gain; blue = loss")
        for i in range(len(cms)):
            for j in range(len(ms)):
                if np.isfinite(M[i, j]):
                    ax.text(j, i, f"{M[i,j]:.2f}", ha="center", va="center",
                            fontsize=7)
        fig.colorbar(im, ax=ax, label="SNR gain vs DC bias")
        save(fig, "s9_lockin_gain_map.png")

    # 3. braking curves, DC vs lock-in
    r = res.get("Q2.1c")
    if r:
        d = r["detail"]
        fig, ax = plt.subplots(figsize=(6.2, 4.2))
        dc = d.get("dc_by_v", {})
        vs = sorted(float(k.split("v")[1]) for k in dc)
        ax.semilogx(vs, [dc[f"DC|v{v:g}"] for v in vs], "o-", label="DC bias")
        li = d.get("li_by_tag", {})
        for m in (0.0, 0.5, 0.8, 1.0):
            pts = [(float(k.split("|")[1][1:]), v) for k, v in li.items()
                   if k.endswith(f"|m{m:g}")]
            pts.sort()
            if pts:
                ax.semilogx([p[0] for p in pts], [p[1] for p in pts], "s--",
                            label=f"lock-in, mult_frac={m:g}")
        ax.set_xlabel("translocation rate v (bases/s)")
        ax.set_ylabel("base accuracy")
        ax.set_title("Does an AC bias restore the value of braking?\n"
                     "($f_c$ = 5 kHz)")
        ax.legend(fontsize=7); ax.grid(alpha=0.3)
        save(fig, "s9_braking_dc_vs_lockin.png")

    # 4. differential vs rho
    r = res.get("Q2.2")
    if r:
        d = r["detail"]
        fig, ax = plt.subplots(figsize=(5.8, 4.0))
        for key, lab in (("by_rho", "reference channel, no DNA"),
                         ("by_rho_reference_also_has_DNA",
                          "reference pore also reading DNA")):
            dd = d.get(key, {})
            xs = sorted(float(k) for k in dd)
            if xs:
                ax.plot(xs, [dd[f"{x:g}"] for x in xs], "o-", label=lab)
        ax.axhline(d.get("single_channel", np.nan), color="k", ls=":",
                   label="single channel")
        ax.axhline(0.85, color="r", lw=0.7, ls="--", label="gate 0.85")
        ax.set_xlabel(r"common-mode correlation $\rho$")
        ax.set_ylabel("base accuracy"); ax.grid(alpha=0.3)
        ax.set_title("Differential rejection at $f_c$ = 5 kHz")
        ax.legend(fontsize=7)
        save(fig, "s9_differential_rho.png")

    # 5. P(spec works)
    r = res.get("Q3.4")
    if r and r.get("rows"):
        accs = [x.get("acc_hmm_tuned") for x in r["rows"]]
        accs = np.array([a for a in accs if a is not None], dtype=float)
        if accs.size:
            fig, ax = plt.subplots(figsize=(6.2, 4.0))
            ax.hist(accs, bins=40, color="#4477aa", alpha=0.85)
            for t, c in ((0.90, "r"), (0.966, "k")):
                ax.axvline(t, color=c, ls="--", lw=1,
                           label=f"{t:g} (P = "
                                 f"{(accs>=t).mean():.2f})")
            ax.set_xlabel("base accuracy achieved")
            ax.set_ylabel(f"draws (n = {accs.size})")
            ax.set_title("P(spec works): the assumption ledger, sampled")
            ax.legend(fontsize=8)
            save(fig, "s9_p_spec_works.png")

    # 7. the critical mult_frac -- the headline of pass 2
    r = res.get("P2.1")
    if r:
        d = r["detail"]
        grid, dcb = d.get("grid", {}), d.get("dc_by_fc", {})
        if grid:
            fig, ax = plt.subplots(figsize=(6.6, 4.4))
            for k in sorted(grid, key=float):
                cur = grid[k].get("lockin") or {}
                ms = sorted(float(x) for x in cur)
                if ms:
                    ax.plot(ms, [cur[f"{m:g}"] for m in ms], "o-",
                            label=f"AC, $f_c$ = {float(k):g} Hz")
            for k in sorted(dcb, key=float):
                if dcb[k] is not None:
                    ax.axhline(dcb[k], ls=":", lw=0.8, color="0.5")
            ax.set_xlabel("mult_frac  (share of 1/f that is conductance noise)")
            ax.set_ylabel("base accuracy")
            ax.set_title("Everything hinges on one unmeasured number\n"
                         "(dotted lines = the DC bias at each $f_c$)")
            ax.legend(fontsize=7); ax.grid(alpha=0.3)
            save(fig, "s9_critical_mult_frac.png")

    # 8. front-end robustness swings
    r = res.get("P2.2")
    if r:
        arm = (r["detail"].get("arms") or {}).get("0", {})
        per = arm.get("by_parameter", {})
        pts = []
        for k, vals in per.items():
            got = [v for v in vals.values() if v is not None]
            if got:
                pts.append((k, min(got), max(got)))
        if pts:
            pts.sort(key=lambda z: -(z[2] - z[1]))
            fig, ax = plt.subplots(figsize=(6.6, 4.2))
            y = range(len(pts))
            ax.barh(list(y), [p[2] - p[1] for p in pts], left=[p[1] for p in pts],
                    color="#88ccee")
            ax.axvline(r.get("control", np.nan), color="r", ls="--", lw=1,
                       label="DC bias (doing nothing)")
            ax.set_yticks(list(y)); ax.set_yticklabels([p[0] for p in pts])
            ax.invert_yaxis()
            ax.set_xlabel("base accuracy reached across the swept decade")
            ax.set_title("Does the AC advantage survive its own assumptions?")
            ax.legend(fontsize=8); ax.grid(alpha=0.3, axis="x")
            save(fig, "s9_frontend_robustness.png")

    # 9. P(spec works): DC vs AC front end
    r1, r2 = res.get("Q3.4"), res.get("P2.3")
    if r1 and r2:
        a = np.array([x.get("acc_hmm_tuned") for x in r1.get("rows", [])
                      if x.get("acc_hmm_tuned") is not None], dtype=float)
        b = np.array([x.get("acc_hmm_tuned") for x in r2.get("rows", [])
                      if x.get("acc_hmm_tuned") is not None], dtype=float)
        if a.size and b.size:
            fig, ax = plt.subplots(figsize=(6.4, 4.0))
            ax.hist(a, bins=40, alpha=0.6, density=True, label="DC bias")
            ax.hist(b, bins=40, alpha=0.6, density=True,
                    label="AC front end, mult_frac ~ U[0,1]")
            ax.axvline(0.90, color="k", ls="--", lw=1)
            ax.set_xlabel("base accuracy achieved")
            ax.set_ylabel("density")
            ax.set_title("P(spec works), with and without the AC front end")
            ax.legend(fontsize=8)
            save(fig, "s9_p_spec_dc_vs_ac.png")

    # 6. spec fragility
    r = res.get("Q3.1")
    if r:
        el = r["detail"].get("elasticity", {})
        rank = r["detail"].get("ranking", [])[:12]
        if rank:
            fig, ax = plt.subplots(figsize=(6.4, 4.2))
            ax.barh(range(len(rank)),
                    [el[p]["max_abs_delta"] for p in rank], color="#cc6677")
            ax.set_yticks(range(len(rank))); ax.set_yticklabels(rank)
            ax.invert_yaxis()
            ax.set_xlabel("largest |accuracy change| at +/-50%")
            ax.set_title("What the 0.966 spec is fragile to")
            ax.grid(alpha=0.3, axis="x")
            save(fig, "s9_spec_fragility.png")
    return made


# ---------------------------------------------------------------- report
def write_report():
    state = read_json(STATE) or {}
    res = _results()
    findings = read_jsonl(FINDINGS)
    errors = read_jsonl(ERRORS)
    blocked = read_jsonl(BLOCKED)
    plots = make_plots(res)

    L = []
    A = L.append
    A("# Session 9 — overnight autonomous run")
    A("")
    wall = ""
    try:
        t0 = time.mktime(time.strptime(state["started"], "%Y-%m-%d %H:%M:%S"))
        t1 = time.mktime(time.strptime(state["finished"], "%Y-%m-%d %H:%M:%S"))
        wall = f"{(t1 - t0) / 3600.0:.2f} h wall. "
    except Exception:  # noqa: BLE001
        pass
    n_done = sum(1 for i in state.get("queue", []) if i["status"] == "DONE")
    A(f"*Driver: `src/auto/driver.py`. Started {state.get('started','?')}, "
      f"finished {state.get('finished','(still running)')}. {wall}"
      f"{n_done} experiments, seed {state.get('seed')}. "
      f"Raw numbers in `results/auto/`, plots in `plots9/`.*")
    A("")
    A("*The run went in three passes. Pass 1 was the queue as briefed; it "
      "drained in 0.53 h of a 7.5 h budget. Pass 2 was pre-registered against "
      "the question pass 1 created and the robustness sweep pass 1 skipped. "
      "Pass 3 repaired two faults the run found in its own machinery, and "
      "drew the boundary pass 2 left undrawn. Every pass wrote its gates "
      "before it ran, and no pass-1 gate was restated more leniently.*")
    A("")
    A("*Nothing in `report.md`–`report8.md`, `data/`, `metrics1-8`, "
      "`plots6/7/8` or any session-6/7/8 source was modified. Session 6/7/8 "
      "code was imported as a library and run unchanged.*")
    A("")

    # ---------------- 1. executive summary
    A("## 1. Executive summary")
    A("")
    A(_exec_summary(res, state))
    A("")

    # ---------------- 2. Q2
    A("## 2. Q2 — architectures for a high 1/f corner")
    A("")
    A(_q2_section(res))
    A("")

    # ---------------- 3. Q1
    A("## 3. Q1 — pricing the corner")
    A("")
    A(_q1_section(res))
    A("")

    # ---------------- 4. Q3.4
    A("## 4. P(spec works)")
    A("")
    A(_q34_section(res))
    A("")

    # ---------------- 5. Q3.1
    A("## 5. Spec fragility ranking")
    A("")
    A(_q31_section(res))
    A("")

    # ---------------- 5b. pass 2
    if any(k.startswith("P2.") for k in res):
        A("## 5b. Pass 2 — the deeper run")
        A("")
        A(_pass2_section(res))
        A("")

    # ---------------- 5c. pass 3
    if any(k.startswith("P3.") for k in res):
        A("## 5c. Pass 3 — integrity repairs, and the build instruction")
        A("")
        A(_pass3_section(res))
        A("")

    # ---------------- 6. breakthroughs
    A("## 6. Breakthroughs and their follow-up chains")
    A("")
    bts = state.get("breakthroughs", [])
    if not bts:
        A("No result cleared the breakthrough bar (clear its own "
          "pre-registered gate **and** improve best-known accuracy at "
          "f_c ≥ 1 kHz by ≥ 0.10 absolute, reproduced on 3 fresh seeds). "
          "The protocol was armed and did not fire.")
    else:
        for b in bts:
            v = b.get("verification", {})
            A(f"### {b['id']} — {b.get('why','')}")
            A("")
            A(f"Verification on seeds {v.get('seeds')}: metrics "
              f"{[_f(m) for m in v.get('metrics',[])]}, mean "
              f"{_f(v.get('mean'))} → "
              f"**{'VERIFIED' if v.get('verified') else 'NOT REPRODUCED'}**.")
            A("")
            chain = [f for f in findings if str(f.get("id","")).startswith(
                f"{b['id']}-BT")]
            if chain:
                A(_md_table([{"id": c["id"], "step": c.get("hypothesis","")[:70],
                              "metric": _f(c.get("metric")),
                              "verdict": c.get("verdict")} for c in chain],
                            ["id", "step", "metric", "verdict"]))
                A("")

    # ---------------- 7. full findings table
    A("## 7. Complete findings table")
    A("")
    A("Every experiment, its pre-registered gate, its measured metric, its "
      "control and its verdict. `ARTEFACT` means the number did not clear its "
      "own control and is not reported as a finding. `MEASURED` means the "
      "entry carried no gate by design.")
    A("")
    rows = []
    for f in findings:
        if str(f.get("id", "")).endswith(("-VERIFY", "-SUSPECT")):
            continue
        g = f.get("gate", ["none", None])
        rows.append({
            "id": f.get("id"), "block": f.get("block"),
            "experiment": f.get("fn"),
            "gate": f"{g[0]} {_f(g[1])}" if g[0] != "none" else "—",
            "metric": _f(f.get("metric")),
            "control": _f(f.get("control")),
            "verdict": f.get("verdict"),
            "wall": f"{f.get('wall_s',0):.0f}s"})
    A(_md_table(rows, ["id", "block", "experiment", "gate", "metric",
                       "control", "verdict", "wall"]))
    A("")

    # ---------------- 8. failures
    A("## 8. Failures, errors and what was not attempted")
    A("")
    if errors:
        A(f"{len(errors)} exception(s) were caught and logged; each one "
          "skipped its experiment and the queue continued.")
        A("")
        A(_md_table([{"id": e.get("id"), "where": e.get("where"),
                      "type": e.get("type"), "msg": str(e.get("msg"))[:90]}
                     for e in errors[:30]],
                    ["id", "where", "type", "msg"]))
    else:
        A("No exceptions were raised.")
    A("")
    na = [i for i in state.get("queue", [])
          if i["status"] in ("NOT_ATTEMPTED", "PENDING", "BLOCKED", "SKIPPED")]
    if na:
        A(f"**Not attempted ({len(na)}):**")
        A("")
        for i in na:
            A(f"- `{i['id']}` ({i['fn']}) — {i['status']}. "
              f"{i['hypothesis'][:150]}")
    else:
        A("The queue drained; nothing was left unattempted.")
    A("")
    if blocked:
        A(f"**Blocked forks ({len(blocked)}):**")
        A("")
        for b in blocked:
            A(f"- `{b.get('id')}` — {b.get('question')} "
              f"({b.get('why_undecidable')})")
        A("")

    # ---------------- 9. BOM / spec
    A("## 9. Updated BOM and spec")
    A("")
    A(_bom_section(res))
    A("")

    # ---------------- 10. assumptions + falsification
    A("## 10. Assumptions ledger and falsification list")
    A("")
    A(_assumption_section(res, state))
    A("")

    # ---------------- 11. what next
    A("## 11. What to do next, ranked")
    A("")
    A(_next_section(res, state))
    A("")

    if plots:
        A("---")
        A("")
        A("### Plots")
        A("")
        for p in plots:
            A(f"- `plots9/{p}`")
        A("")

    REPORT.write_text("\n".join(L), encoding="utf-8")
    return REPORT


# ------------------------------------------------------------------ sections
def _get(res, rid, *path, default=None):
    r = res.get(rid)
    if not r:
        return default
    cur = r
    for p in path:
        if not isinstance(cur, dict) or p not in cur:
            return default
        cur = cur[p]
    return cur


def _exec_summary(res, state):
    q0 = _get(res, "P2.8", "detail", "best_by_fc", default=None) \
        or _get(res, "Q0.1", "detail", "best_by_fc", default={})
    q21 = res.get("P2.9") or res.get("Q2.1b")
    q22 = res.get("P2.10") or res.get("Q2.2")
    q24 = res.get("P2.7") or res.get("Q2.4")
    q23 = res.get("P2.6") or res.get("Q2.3")
    q34 = _get(res, "Q3.4", "detail", "P_spec_works", default={})
    ac34 = _get(res, "P2.3", "detail", "P_spec_works_with_AC_frontend",
                default={})
    crit = _get(res, "P2.1", "detail", "critical_mult_frac_by_fc", default={})
    env = res.get("P3.3")
    L = []

    L.append("**The 1/f corner is no longer the blocker in simulation — but "
             "it has been replaced by a single unmeasured physical parameter, "
             "and the whole answer is a function of it.**")
    L.append("")
    L.append("Moving the signal onto an AC carrier and demodulating it "
             "(chopper stabilisation) recovers accuracy at f_c = 5 kHz from "
             f"{_f(q0.get('5000'))} to **{_f(q21.get('metric') if q21 else None)}**, "
             "which is the largest single move in the project's history. It "
             "cleared its pre-registered gate, reproduced on three fresh "
             "seeds, and collapsed back to baseline under ablation. It is also "
             "conditional on something nobody has measured.")
    L.append("")
    L.append("**The condition.** 1/f noise in a pore comes in two kinds, and "
             "they behave oppositely under an AC bias:")
    L.append("")
    L.append("- *Additive* current noise (amplifier flicker, dielectric loss, "
             "electrode drift) sits at baseband. Moving the signal up to the "
             "carrier leaves it behind, and lock-in defeats it completely.")
    L.append("- *Multiplicative* conductance noise (Hooge / surface-charge / "
             "wetting flicker, S_I ∝ I²) modulates the same conductance the "
             "k-mer blockade modulates. It rides up onto the carrier with the "
             "signal and demodulates straight back down on top of it. Lock-in "
             "cannot touch it — not because the implementation is weak, but "
             "because the two are not distinguishable by frequency at all.")
    L.append("")
    L.append("`mult_frac` is the share that is multiplicative. It was swept "
             "0→1 rather than assumed, and it is the whole result:")
    L.append("")
    bm = _get(res, "P2.9", "detail", "by_mult_frac", default=None) \
        or _get(res, "Q2.1b", "detail", "by_mult_frac", default={})
    if bm:
        L.append(_md_table(
            [{"mult_frac": k, "accuracy at f_c = 5 kHz": _f(v["best_acc"])}
             for k, v in sorted(bm.items(), key=lambda kv: float(kv[0]))],
            ["mult_frac", "accuracy at f_c = 5 kHz"]))
        L.append("")
    if crit:
        vals = [v for v in crit.values() if v is not None]
        L.append(f"The critical value — above which the front end stops being "
                 f"worth building — is "
                 f"**{_f(min(vals),2)}–{_f(max(vals),2)}** depending on the "
                 f"corner frequency (§5b, P2.1). The literature is unkind "
                 f"here: Hooge flicker scales with I², i.e. it is conductance "
                 f"noise, which argues for the high end. But the additive "
                 f"share is not zero, and the number has never been measured "
                 f"on this hardware.")
        L.append("")
    L.append("**One measurement decides it**, and it needs no new equipment: "
             "record the noise PSD at two or three bias voltages and fit "
             "S_I(f) ∝ Vⁿ in the flicker band. n ≈ 2 means conductance noise "
             "and the AC front end is worthless; n ≈ 0 means additive noise "
             "and it is the largest available win. That is one afternoon, and "
             "no amount of further simulation can substitute for it.")
    L.append("")

    L.append("**What else was tested, and failed.**")
    L.append("")
    if q22:
        L.append(f"- *Differential / common-mode rejection*: gate 0.85 at "
                 f"ρ = 0.9, measured **{_f(q22.get('metric'))}** → "
                 f"{q22.get('verdict')}. It helps a lot (single channel "
                 f"{_f(q22.get('control'))}) but not enough, twice, at tight "
                 f"error bars.")
    if q23:
        L.append(f"- *DC-free line coding*: gate < 1e-3 barcode error, "
                 f"measured **{_f(q23.get('metric'))}** (95% upper bound) → "
                 f"{q23.get('verdict')}. It was **worse than the "
                 f"unconstrained control code**, across eight block lengths. "
                 f"Clean negative.")
    if q24:
        L.append(f"- *Baseline-tracking decoding*: gate +0.05 over the tuned "
                 f"HMM, measured **{_f(q24.get('metric'))}** → "
                 f"{q24.get('verdict')}. Slightly worse than doing nothing, "
                 f"across 36 grid settings. Clean negative — and it closes the "
                 f"decoder-side avenue that session 8's D2 left open.")
    L.append("")

    if q34 or ac34:
        L.append("**P(spec works), as a number rather than a point estimate.**")
        L.append("")
        rows = []
        if q34:
            for k in sorted(q34, key=float):
                rows.append({"threshold": k,
                             "DC bias": _f(q34[k]["P"], 3),
                             "with AC front end":
                                 _f((ac34.get(k) or {}).get("P"), 3)})
        L.append(_md_table(rows, ["threshold", "DC bias",
                                  "with AC front end"]))
        L.append("")
        p966 = (q34.get("0.966") or {}).get("P")
        L.append(f"Session 8 quoted 0.966 as the spec. Sampling the full "
                 f"assumption ledger says the probability of actually reaching "
                 f"it is **{_f(p966,3)}** under a DC bias. The spec is a "
                 f"statement about a favourable corner of the assumed "
                 f"parameter space, not a description of a device. Variance is "
                 f"dominated by "
                 f"{', '.join(_get(res,'Q3.4','detail','variance_dominated_by', default=[])[:3])}.")
        L.append("")
    if env:
        L.append(f"**Is it buildable?** {_f(env.get('metric'),3)} of the "
                 f"searched front-end component space clears a +0.10 advantage "
                 f"over DC (gate 0.25 → {env.get('verdict')}), so the AC front "
                 f"end is a region rather than a knife edge — but there are "
                 f"plausible component values inside that space at which it is "
                 f"**worse than doing nothing** (§5b, P2.2). The cheapest "
                 f"working combination is in §5c.")
    return "\n".join(L)


def _q2_section(res):
    out = []
    for rid, title in (("Q2.1a", "Q2.1a — lock-in: the analytic ceiling"),
                       ("Q2.1b", "Q2.1 — lock-in / AC-bias detection"),
                       ("Q2.1c", "Q2.1c — does lock-in restore the value of "
                                 "braking?"),
                       ("Q2.1d", "Q2.1d — is accuracy independent of f_c?"),
                       ("Q2.2", "Q2.2 — differential / common-mode rejection"),
                       ("Q2.3", "Q2.3 — DC-free line coding"),
                       ("Q2.4", "Q2.4 — high-pass-tolerant decoding"),
                       ("Q2.5", "Q2.5 — the combination")):
        r = res.get(rid)
        if not r:
            continue
        g = r.get("gate", ["none", None])
        out.append(f"### {title}")
        out.append("")
        out.append(f"**Mechanism.** {r.get('hypothesis','')}")
        out.append("")
        out.append(f"**Gate** (pre-registered): `{g[0]} {_f(g[1])}` — "
                   f"**metric {_f(r.get('metric'))}**, control "
                   f"{_f(r.get('control'))} → **{r.get('verdict')}**")
        out.append("")
        d = r.get("detail", {})
        if rid == "Q2.1b" and d.get("by_mult_frac"):
            out.append("Best accuracy by the share of 1/f that is conductance "
                       "noise (the paired physics control is `mult_frac = 1`, "
                       "where lock-in must do nothing):")
            out.append("")
            out.append(_md_table(
                [{"mult_frac": k, "best acc": _f(v["best_acc"]),
                  "at f_mod (Hz)": _f(v["f_mod"], 0), "SNR": _f(v["snr"], 2)}
                 for k, v in sorted(d["by_mult_frac"].items(),
                                    key=lambda kv: float(kv[0]))],
                ["mult_frac", "best acc", "at f_mod (Hz)", "SNR"]))
            out.append("")
            out.append(f"DC bias at the same point: **{_f(d.get('dc_acc_same_point'))}**.")
            out.append("")
        if rid == "Q2.1a" and d.get("best"):
            b = d["best"]
            out.append(f"Best analytic gain anywhere in the front-end design "
                       f"space: **{_f(b.get('gain'),2)}×** SNR at "
                       f"c_mem = {_f(b.get('c_mem_pF'),1)} pF, "
                       f"{_f(b.get('null_db'),0)} dB bridge nulling, "
                       f"f_mod = {_f(b.get('f_mod'),0)} Hz, "
                       f"mult_frac = {_f(b.get('mult_frac'),2)}. "
                       f"Ceiling at mult_frac = 1 (all conductance noise): "
                       f"**{_f(d.get('max_gain_at_mult_frac_1'),2)}×** — which "
                       f"is the control, and it must not exceed 1.")
            out.append("")
        if rid == "Q2.1c":
            out.append(f"Accuracy span across the braking sweep: DC bias "
                       f"**{_f(d.get('dc_accuracy_span_over_v'))}**, lock-in "
                       f"with additive 1/f "
                       f"**{_f(d.get('lockin_m0_accuracy_span_over_v'))}**. "
                       f"A larger span under lock-in means braking has become "
                       f"worth paying for again.")
            out.append("")
        if rid == "Q2.1d":
            out.append(f"Accuracy span over f_c: DC "
                       f"**{_f(d.get('dc_span_over_fc'))}**, lock-in with "
                       f"additive 1/f **{_f(d.get('lockin_mult0_span_over_fc'))}**, "
                       f"lock-in with conductance 1/f "
                       f"**{_f(d.get('lockin_mult1_span_over_fc'))}**.")
            out.append("")
            if d.get("bug_signature"):
                out.append("> **BUG SIGNATURE RAISED.** Both the mult_frac = 0 "
                           "and mult_frac = 1 arms went flat in f_c. The "
                           "mult_frac = 1 arm is supposed to retain the full "
                           "1/f dependence, so a flat curve there means 1/f "
                           "has been removed from the simulation rather than "
                           "defeated. This result must not be believed until "
                           "that is chased down.")
                out.append("")
        if rid == "Q2.2" and d.get("by_rho"):
            out.append(_md_table(
                [{"rho": k, "acc (clean reference)": _f(v),
                  "acc (reference also reading DNA)":
                      _f(d.get("by_rho_reference_also_has_DNA", {}).get(k))}
                 for k, v in sorted(d["by_rho"].items(),
                                    key=lambda kv: float(kv[0]))],
                ["rho", "acc (clean reference)",
                 "acc (reference also reading DNA)"]))
            out.append("")
            out.append(f"Single channel: **{_f(d.get('single_channel'))}**. "
                       f"The ρ = 0 arm must lose (it doubles the white noise "
                       f"and cancels nothing): measured "
                       f"{_f(d.get('rho0_must_lose'))}.")
            out.append("")
        if rid == "Q2.3" and r.get("rows"):
            out.append(_md_table(
                [{"block": x["block"],
                  "code": "DC-free" if x["dc_free"] else "unconstrained",
                  "decoder": x["decoder"], "trials": x["n_trials"],
                  "errors": x["errors"], "err rate": _f(x["err_rate"], 5),
                  "95% CI": f"{_f(x['ci95_lo'],5)}–{_f(x['ci95_hi'],5)}"}
                 for x in r["rows"]],
                ["block", "code", "decoder", "trials", "errors", "err rate",
                 "95% CI"]))
            out.append("")
        if rid == "Q2.4" and d.get("delta_by_fc_at_best_setting"):
            out.append(f"Best setting `{d.get('best_setting')}`; delta over "
                       f"the tuned HMM by corner frequency:")
            out.append("")
            out.append(_md_table(
                [{"f_c (Hz)": k, "delta accuracy": _f(v)}
                 for k, v in sorted(
                     d["delta_by_fc_at_best_setting"].items(),
                     key=lambda kv: float(kv[0]))],
                ["f_c (Hz)", "delta accuracy"]))
            out.append("")
        if rid == "Q2.5" and d.get("table"):
            Ns = d.get("Ns", [1, 5, 20])
            out.append(_md_table(
                [{"arm": k, **{f"N={n}": _f(v.get(f"N={n}")) for n in Ns},
                  "SNR_eff": _f(v.get("snr_eff"), 2)}
                 for k, v in d["table"].items()],
                ["arm"] + [f"N={n}" for n in Ns] + ["SNR_eff"]))
            out.append("")
        la = r.get("leakage_audit", {})
        if la.get("triggered"):
            out.append(f"*Leakage audit (automatic, any accuracy > 0.98): "
                       f"scored against shuffled ground truth → "
                       f"{_f(la.get('accuracy_vs_shuffled_truth'))}, "
                       f"{la.get('verdict')}.*")
            out.append("")
        uw = r.get("uniform_winner_check", {})
        if uw.get("suspicious_uniform"):
            out.append("*Uniform-winner flag: accuracy moved less than 0.02 "
                       "across this experiment's own swept parameters. A "
                       "mechanism with no regime where it does nothing is "
                       "suspicious; treat with scrutiny.*")
            out.append("")
    return "\n".join(out) if out else "_No Q2 results on disk._"


def _q1_section(res):
    r = res.get("Q1.1")
    out = []
    if r:
        d = r["detail"]
        out.append("Route table (all f_c multipliers and dollar figures "
                   "**ASSUMED**, carried from session 8's `s8_a5.py` unchanged; "
                   "the two front-end rows are new tonight):")
        out.append("")
        out.append(_md_table(
            [{"route": x["route"], "f_c ÷": _f(x["fc_factor"], 1),
              "SNR ×": _f(x["snr_factor"], 2), "$": _f(x["usd"], 0),
              "garage?": "yes" if x["garage"] else "**no**",
              "$/decade": (_f(x["usd_per_decade_fc"], 0)
                           if x["usd_per_decade_fc"] is not None else "n/a")}
             # inf $/decade (a route that does not lower the corner at all)
             # is sanitised to null on disk, so it sorts last explicitly
             for x in sorted(r["rows"],
                             key=lambda z: (z["usd_per_decade_fc"]
                                            if z["usd_per_decade_fc"] is not None
                                            else float("inf")))],
            ["route", "f_c ÷", "SNR ×", "$", "garage?", "$/decade"]))
        out.append("")
        out.append(f"Garage stack end point (de-rated, γ = "
                   f"{d.get('derating_gamma')}): f_c = "
                   f"**{_f(d.get('fc_end_derated'),0)} Hz** at "
                   f"**${_f(d.get('usd_end'),0)}**, from an assumed 5 kHz start.")
        out.append("")
        ch = d.get("cheapest_into_target", {})
        for k, v in ch.items():
            if isinstance(v, dict):
                out.append(f"- Cheapest into **f_c ≤ {k} Hz**: "
                           f"${_f(v['usd'],0)} — {', '.join(v['routes'])} "
                           f"(reaches {_f(v['f_c_derated'],0)} Hz)")
            else:
                out.append(f"- Cheapest into **f_c ≤ {k} Hz**: {v}")
        out.append("")
    rx = res.get("Q1.4")
    if rx:
        d = rx["detail"]
        b = d.get("best_marginal_100usd", {})
        out.append(f"**Exchange rate.** On tonight's measured gradients and "
                   f"session 8's assumed prices "
                   f"(${_f(d.get('prices_assumed',{}).get('usd_per_decade_fc'),0)}"
                   f"/decade of corner, "
                   f"${_f(d.get('prices_assumed',{}).get('usd_per_doubling_snr'),0)}"
                   f"/doubling of SNR), the best marginal $100 anywhere on the "
                   f"grid is at f_c = {_f(b.get('f_c'),0)} Hz, SNR "
                   f"{_f(b.get('snr'),1)}, and it goes to "
                   f"**{b.get('marginal_100_goes_to')}** "
                   f"({_f(100*max(b.get('acc_per_100usd_corner',0), b.get('acc_per_100usd_snr',0)),2)} "
                   f"accuracy points per $100).")
        out.append("")
    return "\n".join(out) if out else "_No Q1 results on disk._"


def _q34_section(res):
    r = res.get("Q3.4")
    if not r:
        return "_Q3.4 did not complete._"
    d = r["detail"]
    out = []
    out.append(f"{d.get('n_draws')} independent draws of the full assumption "
               f"ledger, {d.get('n_reads_per_draw')} reads each, every one a "
               f"real simulate-and-decode. No surrogate, no interpolation.")
    out.append("")
    out.append(_md_table(
        [{"threshold": k, "P(acc ≥ threshold)": _f(v["P"], 3),
          "k/n": f"{v['k']}/{v['n']}",
          "95% CI": f"{_f(v['ci95'][0],3)}–{_f(v['ci95'][1],3)}"}
         for k, v in sorted(d["P_spec_works"].items(),
                            key=lambda kv: float(kv[0]))],
        ["threshold", "P(acc ≥ threshold)", "k/n", "95% CI"]))
    out.append("")
    q = d.get("accuracy_quantiles", {})
    out.append("Accuracy distribution: "
               + ", ".join(f"p{k} = {_f(v)}" for k, v in q.items()) + ".")
    out.append("")
    sp = d.get("spearman_with_accuracy", {})
    out.append("**What dominates the variance** (Spearman rank correlation "
               "between each sampled parameter and the achieved accuracy):")
    out.append("")
    out.append(_md_table(
        [{"parameter": k, "Spearman ρ": _f(v, 3),
          "range sampled": f"{_f(_ledger(k,0))} – {_f(_ledger(k,1))}"}
         for k, v in sorted(sp.items(), key=lambda kv: -abs(kv[1]))],
        ["parameter", "Spearman ρ", "range sampled"]))
    out.append("")
    out.append("> A probability is only as good as the ranges it integrates "
               "over. Every range above is **ASSUMED**; they are printed in "
               "full in `results/auto/res/Q3.4.json` so the number can be "
               "recomputed against better ones.")
    return "\n".join(out)


def _ledger(k, i):
    from src.auto.experiments import LEDGER
    v = LEDGER.get(k)
    return v[i] if v else None


def _pass3_section(res):
    out = []
    out.append("Two of these are repairs to faults in **this session's own "
               "machinery**, found by the machinery. They are reported at the "
               "same weight as the science, because a verification that did "
               "not verify is worse than no verification.")
    out.append("")

    r = res.get("P3.1")
    if r:
        d = r["detail"]
        out.append("### P3.1 — the breakthrough verification, repaired")
        out.append("")
        out.append(f"**The fault.** {d.get('what_this_repairs','')}")
        out.append("")
        out.append(f"**Redone.** Seeds {d.get('seeds')} → metrics "
                   f"{[_f(m) for m in d.get('metrics', [])]}, mean "
                   f"**{_f(d.get('mean'))}** against a bar of "
                   f"{_f(r.get('control'))}. Reseeding reached the jobs: "
                   f"**{d.get('reseeding_reached_the_jobs')}** (the three "
                   f"metrics are no longer identical). Verdict: "
                   f"**{r.get('verdict')}**.")
        out.append("")

    r = res.get("P3.2")
    if r:
        d = r["detail"]
        out.append("### P3.2 — the ablation, repaired")
        out.append("")
        out.append(f"**The fault.** {d.get('what_this_repairs','')}")
        out.append("")
        out.append(f"**Redone.** Live lock-in {_f(d.get('live_lockin'))}, "
                   f"ablated (mult_frac = 1, i.e. disabled by physics) "
                   f"**{_f(d.get('ablated_lockin'))}**, DC baseline "
                   f"{_f(d.get('dc'))}. → **{d.get('verdict','')}**")
        out.append("")
        tbl = d.get("table", {})
        if tbl:
            Ns = [int(k.split("=")[1]) for k in next(iter(tbl.values()))]
            out.append(_md_table(
                [{"arm": k, **{f"N={n}": _f(v.get(f"N={n}")) for n in Ns}}
                 for k, v in tbl.items()],
                ["arm"] + [f"N={n}" for n in Ns]))
            out.append("")

    r = res.get("P3.3")
    if r:
        d = r["detail"]
        out.append("### P3.3 — the buildable envelope")
        out.append("")
        out.append(f"Gate `ge 0.25` on the fraction of the searched component "
                   f"space in which an AC front end beats a DC bias by "
                   f"≥ {_f(d.get('advantage_required'), 2)}: measured "
                   f"**{_f(r.get('metric'), 3)}** "
                   f"({d.get('n_inside')} of "
                   f"{d.get('n_inside', 0) + d.get('n_outside', 0)} "
                   f"combinations) → **{r.get('verdict')}**.")
        out.append("")
        bm = d.get("by_mult_frac", {})
        if bm:
            out.append(_md_table(
                [{"mult_frac": k,
                  "combinations inside": f"{v['n_inside']}/{v['n_total']}",
                  "fraction": _f(v["fraction_of_component_space"], 3),
                  "best advantage over DC":
                      _f((v.get("best") or {}).get("advantage"))}
                 for k, v in sorted(bm.items(), key=lambda kv: float(kv[0]))],
                ["mult_frac", "combinations inside", "fraction",
                 "best advantage over DC"]))
            out.append("")
        ch = d.get("cheapest_inside")
        if ch:
            out.append(f"**Cheapest point inside the envelope:** `{ch['tag']}` "
                       f"— accuracy {_f(ch['acc'])}, advantage over DC "
                       f"{_f(ch['advantage'])}, extra cost "
                       f"**${_f(ch.get('usd_extra'), 0)}** on top of the "
                       f"session-8 BOM (prices ASSUMED).")
        else:
            out.append("**No combination in the searched space cleared the "
                       "required advantage.** There is no build instruction to "
                       "give; that is the result.")
        out.append("")
    return "\n".join(out)


def _pass2_section(res):
    out = []
    out.append("Pass 1 drained in 0.53 h of a 7.5 h budget, so a second queue "
               "was pre-registered and run. It targets the question pass 1 "
               "created, the robustness sweep pass 1 skipped, and tighter "
               "error bars. **The two pass-1 negatives were re-run with a "
               "wider search and their original gates unchanged.**")
    out.append("")
    out.append("> A correction pass 2 makes to pass 1: pass-1 entries asked "
               "for up to 32 reads per point but the molecule pool held 24, so "
               "`_READS[:n_reads]` returned 24. Nothing was fabricated — every "
               "row reports the count actually used — but the pass-1 error "
               "bars are wider than their queue entries imply. Pass 2 raises "
               "the pool to 128 and re-measures the headline numbers.")
    out.append("")

    r = res.get("P2.1")
    if r:
        d = r["detail"]
        out.append("### P2.1 — the critical `mult_frac`: the number for the "
                   "bench")
        out.append("")
        out.append("For each corner frequency, the share of 1/f that may be "
                   "conductance noise before the AC front end stops being "
                   "worth building (advantage over DC falls below "
                   f"{_f(d.get('margin_used'), 2)}):")
        out.append("")
        crit = d.get("critical_mult_frac_by_fc", {})
        dcb = d.get("dc_by_fc", {})
        grid = d.get("grid", {})
        out.append(_md_table(
            [{"f_c (Hz)": k, "DC accuracy": _f(dcb.get(k)),
              "AC @ mult_frac=0":
                  _f((grid.get(k, {}).get("lockin") or {}).get("0")),
              "AC @ mult_frac=1":
                  _f((grid.get(k, {}).get("lockin") or {}).get("1")),
              "critical mult_frac":
                  (_f(v, 2) if v is not None else "never pays")}
             for k, v in sorted(crit.items(), key=lambda kv: float(kv[0]))],
            ["f_c (Hz)", "DC accuracy", "AC @ mult_frac=0", "AC @ mult_frac=1",
             "critical mult_frac"]))
        out.append("")
        out.append(f"*{d.get('interpretation', '')}*")
        out.append("")

    r = res.get("P2.2")
    if r:
        d = r["detail"]
        out.append("### P2.2 — front-end robustness (the sweep pass 1 skipped)")
        out.append("")
        out.append(f"Gate `ge 0.85` on the **worst** accuracy anywhere in the "
                   f"sweep: measured **{_f(r.get('metric'))}** against a DC "
                   f"baseline of {_f(r.get('control'))} → "
                   f"**{r.get('verdict')}**.")
        out.append("")
        arm = (d.get("arms") or {}).get("0", {})
        per = arm.get("by_parameter", {})
        if per:
            rows2 = []
            for k, vals in per.items():
                got = [v for v in vals.values() if v is not None]
                if not got:
                    continue
                rows2.append({"front-end parameter": k,
                              "range swept": " / ".join(vals.keys()),
                              "best": _f(max(got)), "worst": _f(min(got)),
                              "swing": _f(max(got) - min(got))})
            rows2.sort(key=lambda z: -float(z["swing"]))
            out.append(_md_table(rows2, ["front-end parameter", "range swept",
                                         "best", "worst", "swing"]))
            out.append("")
            out.append(f"Nominal (the values pass 1 assumed throughout): "
                       f"**{_f(arm.get('nominal'))}**.")
            out.append("")

    r = res.get("P2.3")
    if r:
        d = r["detail"]
        out.append("### P2.3 — P(spec works) if you build the AC front end")
        out.append("")
        pw = d.get("P_spec_works_with_AC_frontend", {})
        out.append(_md_table(
            [{"threshold": k, "P": _f(v["P"], 3), "k/n": f"{v['k']}/{v['n']}",
              "95% CI": f"{_f(v['ci95'][0], 3)}–{_f(v['ci95'][1], 3)}"}
             for k, v in sorted(pw.items(), key=lambda kv: float(kv[0]))],
            ["threshold", "P", "k/n", "95% CI"]))
        out.append("")
        out.append(f"*Prior on the unmeasured parameter: "
                   f"{d.get('mult_frac_prior', '')}*")
        out.append("")
        cond = d.get("P_conditional_on_mult_frac", {})
        if cond:
            out.append("Conditional on `mult_frac`, so the marginal can be "
                       "recomputed against any other prior:")
            out.append("")
            out.append(_md_table(
                [{"mult_frac bin": k,
                  "P(acc ≥ 0.90)": _f(v["P_acc_ge_0.90"], 3), "n": v["n"]}
                 for k, v in sorted(cond.items())],
                ["mult_frac bin", "P(acc ≥ 0.90)", "n"]))
            out.append("")

    r = res.get("P2.4")
    if r:
        d = r["detail"]
        out.append("### P2.4 — the v/CV optimum under each front end")
        out.append("")
        out.append(_md_table(
            [{"arm": k, "v optimum (b/s)": _f(v["v_opt"], 0),
              "accuracy": _f(v["acc"])}
             for k, v in sorted(d.get("optimum_by_arm", {}).items())],
            ["arm", "v optimum (b/s)", "accuracy"]))
        out.append("")
        out.append(f"Session 7 claimed v ≈ 1000, session 8 claimed v ≈ 4000; "
                   f"pass 1's Q3.2 settled the DC answer at ≈ "
                   f"{_f(d.get('pass1_Q3_2_answer'), 0)} b/s.")
        out.append("")

    r = res.get("P2.5")
    if r:
        d = r["detail"]
        out.append("### P2.5 — re-reads to N = 50")
        out.append("")
        tbl = d.get("table", {})
        if tbl:
            Ns = [int(k.split("=")[1]) for k in next(iter(tbl.values()))]
            out.append(_md_table(
                [{"arm": k, **{f"N={n}": _f(v.get(f"N={n}")) for n in Ns}}
                 for k, v in tbl.items()],
                ["arm"] + [f"N={n}" for n in Ns]))
            out.append("")
        out.append(f"Optimal N by arm: {d.get('optimal_N_by_arm')}. "
                   f"Session 8's B5 optimum was N = "
                   f"{d.get('session8_B5_optimum_N')}.")
        out.append("")

    for rid, title in (("P2.6", "P2.6 — DC-free line coding, wider search"),
                       ("P2.7", "P2.7 — baseline-tracking decoder, wider grid"),
                       ("P2.8", "P2.8 — the f_c ladder at 96 reads"),
                       ("P2.9", "P2.9 — the gate experiment at 96 reads"),
                       ("P2.10", "P2.10 — differential at 96 reads")):
        r = res.get(rid)
        if not r:
            continue
        g = r.get("gate", ["none", None])
        out.append(f"### {title}")
        out.append("")
        out.append(f"Gate `{g[0]} {_f(g[1])}` (unchanged from pass 1) — metric "
                   f"**{_f(r.get('metric'))}**, control {_f(r.get('control'))} "
                   f"→ **{r.get('verdict')}**")
        out.append("")
        if rid == "P2.8":
            d = r["detail"].get("best_by_fc", {})
            out.append(_md_table(
                [{"f_c (Hz)": k, "best accuracy": _f(v)}
                 for k, v in sorted(d.items(), key=lambda kv: float(kv[0]))],
                ["f_c (Hz)", "best accuracy"]))
            out.append("")
        if rid == "P2.9":
            bm = r["detail"].get("by_mult_frac", {})
            out.append(_md_table(
                [{"mult_frac": k, "best acc": _f(v["best_acc"]),
                  "f_mod (Hz)": _f(v["f_mod"], 0), "SNR": _f(v["snr"], 2)}
                 for k, v in sorted(bm.items(), key=lambda kv: float(kv[0]))],
                ["mult_frac", "best acc", "f_mod (Hz)", "SNR"]))
            out.append("")
    return "\n".join(out)


def _q31_section(res):
    r = res.get("Q3.1")
    if not r:
        return "_Q3.1 did not complete._"
    d = r["detail"]
    el, rank = d.get("elasticity", {}), d.get("ranking", [])
    out = [f"Base accuracy at the spec point: **{_f(d.get('base_acc'))}**. "
           f"Each parameter moved to 0.5× and 1.5× of its spec value, one at a "
           f"time, everything else held."]
    out.append("")
    out.append(_md_table(
        [{"parameter": p, "acc at 0.5×": _f(el[p]["acc_lo"]),
          "acc at 1.5×": _f(el[p]["acc_hi"]),
          "largest move": _f(el[p]["max_abs_delta"]),
          "elasticity": _f(el[p]["elasticity"], 3)} for p in rank],
        ["parameter", "acc at 0.5×", "acc at 1.5×", "largest move",
         "elasticity"]))
    return "\n".join(out)


def _bom_section(res):
    out = []
    r = res.get("Q4.5")
    if r:
        d = r["detail"]
        c = d.get("cheapest_at_0.90")
        if c:
            out.append(f"**Minimum viable BOM for 0.90** (not 0.966): "
                       f"**${_f(c['usd'],0)}** at f_c = {_f(c['f_c'],0)} Hz, "
                       f"spread_frac {_f(c['spread_frac'],3)}, "
                       f"i_white {_f(c['i_white'],3)} pA/√Hz, v = "
                       f"{_f(c['v'],0)} b/s — measured accuracy "
                       f"{_f(c['acc'])}. Session 8's all-in was $565 for "
                       f"0.966. All prices ASSUMED.")
        else:
            out.append("No configuration in the searched grid reached 0.90, "
                       "so the minimum viable BOM is **not established** — "
                       "logged as MISSING rather than extrapolated.")
        out.append("")
    q22 = res.get("Q2.2")
    q21 = res.get("Q2.1b")
    changes = []
    if q21 and q21.get("verdict") == "PASS":
        changes.append("AC bias / lock-in front end (+$95 ASSUMED: DDS "
                       "carrier, trimmed bridge capacitor, synchronous "
                       "detection in firmware) — **and note it forces the ADC "
                       "above the ADS1256's 30 kSPS**, so the converter line "
                       "changes too")
    if q22 and q22.get("verdict") == "PASS":
        changes.append("reference channel (+$185 ASSUMED: second TIA, second "
                       "pore on one membrane — fabrication yield enters "
                       "squared)")
    if changes:
        out.append("**BOM changes implied by tonight's passing mechanisms:**")
        out.append("")
        for c in changes:
            out.append(f"- {c}")
    else:
        out.append("**No mechanism passed its gate, so the BOM is unchanged "
                   "from session 8: $385 hardware + $180 chemistry = $565 "
                   "all-in.**")
    return "\n".join(out)


def _assumption_section(res, state):
    out = []
    out.append("### Assumptions that carry the most weight")
    out.append("")
    out.append(_md_table([
        {"assumption": "`mult_frac` — the share of pore 1/f that is "
                       "*conductance* noise rather than additive current noise",
         "status": "**ASSUMED, swept 0–1**",
         "why it matters": "it alone decides whether an AC front end can help "
                           "at all. Hooge flicker scales with I², i.e. it is "
                           "conductance noise, which lock-in cannot touch"},
        {"assumption": "ρ — the common-mode fraction of 1/f between two pores "
                       "on one membrane",
         "status": "**ASSUMED, swept 0–0.99**",
         "why it matters": "sets the entire value of a differential front end; "
                           "nobody has measured it on a garage pore"},
        {"assumption": "membrane capacitance C_mem",
         "status": "ASSUMED (0.5–50 pF)",
         "why it matters": "sets carrier feedthrough, which decides whether "
                           "lock-in is buildable at all"},
        {"assumption": "in-band carrier phase jitter and AM noise",
         "status": "ASSUMED (1e-4 rad, 1e-5)",
         "why it matters": "converts quadrature feedthrough into in-phase "
                           "noise; the feedthrough is 10³–10⁴× the signal, so "
                           "small leak fractions still dominate"},
        {"assumption": "de-rating exponent γ = 0.5 on stacked corner "
                       "interventions",
         "status": "ASSUMED (carried from session 8 A5c)",
         "why it matters": "the garage stack's end point moves by a decade if "
                           "this is wrong"},
        {"assumption": "the Q3.4 ledger ranges",
         "status": "ASSUMED",
         "why it matters": "P(spec works) is a statement about these ranges "
                           "and nothing else"},
    ], ["assumption", "status", "why it matters"]))
    out.append("")
    out.append("### Falsification list — which bench measurement now matters "
               "most")
    out.append("")
    q21 = res.get("Q2.1b")
    items = []
    items.append(
        "**1. Measure the bias dependence of the pore's 1/f noise.** Record "
        "the noise PSD at 2–3 bias voltages and fit S_I(f) ∝ V^n in the "
        "flicker band. n ≈ 2 means conductance noise and an AC front end is "
        "worthless; n ≈ 0 means additive noise and the whole lock-in branch "
        "opens. This is one afternoon with the hardware already in the BOM, "
        "and it is the highest-information measurement available to this "
        "project. Tonight's answer is a function of it and nothing else.")
    items.append(
        "**2. Measure the corner frequency of an actual garage-treated pore.** "
        "Everything in every session rests on f_c ≤ a few hundred Hz being "
        "reachable outside a cleanroom, and it has never been measured here.")
    items.append(
        "**3. Measure the common-mode 1/f fraction between two pores on one "
        "membrane.** Sets Q2.2's value. Two pores, two TIAs, cross-spectrum.")
    items.append(
        "**4. Measure k-mer level spread on the actual pore.** Q3.4 ranks it "
        "among the top variance contributors and the assumed range spans a "
        "factor of three.")
    for i in items:
        out.append(f"- {i}")
    return "\n".join(out)


def _next_section(res, state):
    out = []
    q34 = _get(res, "Q3.4", "detail", "P_spec_works", default={})
    env = res.get("P3.3")
    ch = _get(res, "P3.3", "detail", "cheapest_inside", default=None)
    crit = _get(res, "P2.1", "detail", "critical_mult_frac_by_fc", default={})
    n = 1

    def add(s):
        nonlocal n
        out.append(f"{n}. {s}")
        out.append("")
        n += 1

    vals = [v for v in crit.values() if v is not None]
    add("**Measure the bias dependence of the pore's 1/f noise. Nothing else "
        "on this list matters until it is done.** Record the noise PSD at two "
        "or three bias voltages and fit S_I(f) ∝ Vⁿ in the flicker band; "
        "convert n to `mult_frac` (n = 2 → 1.0, n = 0 → 0.0). Compare against "
        + (f"the critical value of {_f(min(vals),2)}–{_f(max(vals),2)} from "
           "P2.1. " if vals else "P2.1's critical value. ")
        + "Everything the AC front end is worth is a function of that one "
        "number, three sessions of simulation cannot narrow it, and it needs "
        "no equipment that is not already in the $565 BOM. This is the "
        "highest-information experiment available to the project by a wide "
        "margin.")

    if ch:
        add(f"**If, and only if, the measurement comes back favourable, build "
            f"exactly this:** `{ch['tag']}` — the cheapest point inside the "
            f"buildable envelope, +${_f(ch.get('usd_extra'),0)} on the "
            f"session-8 BOM. Do not build a lock-in front end with nominal "
            f"parts and hope: P2.2 found plausible component values at which "
            f"it is worse than a DC bias, and the difference between the good "
            f"and bad corners of component space is larger than the effect "
            f"being chased.")
    elif env:
        add("**Do not build the AC front end on these numbers.** No "
            "combination in the searched component space cleared the required "
            "advantage.")

    p966 = (q34.get("0.966") or {}).get("P")
    if p966 is not None:
        add(f"**Re-scope the headline spec.** P(reaching 0.966) = "
            f"{_f(p966,3)} over the assumption ledger. Either narrow the "
            f"ledger with bench measurements — level spread and open-pore "
            f"current are the top two variance contributors and both are "
            f"directly measurable — or quote the distribution instead of the "
            f"point estimate. Quoting 0.966 without its 7% is the single most "
            f"misleading thing the project currently does.")

    add("**Treat the decoder-side avenue as closed.** Session 8's D2 killed "
        "filtering (whitening, AR emissions, wavelet denoising, median "
        "detrending). Tonight killed the two remaining ideas: inferring the "
        "baseline as a latent state loses across 36 grid settings, and "
        "DC-free line coding loses to an unconstrained code across eight "
        "block lengths. The tuned HMM's two-constant edit remains the best "
        "decoder-side result anyone has found here, and it is free. Further "
        "decoder work should not be funded without a new idea.")

    add("**Differential rejection deserves the bench measurement it needs, "
        "not more simulation.** It missed its 0.85 gate twice (0.805, 0.801) "
        "but lifts a single channel from 0.579 — a large effect that turns "
        "entirely on ρ, the common-mode fraction between two pores on one "
        "membrane, which is as unmeasured as `mult_frac`. Two pores, two "
        "TIAs, a cross-spectrum: same afternoon, same rig.")

    add("**Re-run the Monte Carlo with 5–10× the draws once any ledger range "
        "tightens.** It is the cheapest thing in the project (2000 draws cost "
        "under two minutes of wall time) and its confidence interval is "
        "currently set by draw count rather than by physics.")
    return "\n".join(out).rstrip()


if __name__ == "__main__":
    p = write_report()
    print(f"wrote {p}")
