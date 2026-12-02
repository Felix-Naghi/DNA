"""A1 analysis and report (PLAN_xreader.md QUEUE 3, row XR7). Reads results/xr/a1/*.json; writes results/xr/a1_summary.json and PROTEIN_PATH_A1.md.
Every definition is the registered one; nothing is tuned. Usage: python -m src.xr.a1_analyze"""
import json, sys, glob
import numpy as np
sys.dont_write_bytecode = True
from src.xr.xr_common import ROOT, RESXR

A1DIR = RESXR / "a1"
LO, HI = 0.0833, 0.1500
MID = float(np.sqrt(LO * HI))
SB = (LO, MID, HI)
AMPS = (0.0023, 0.015, 0.020, 0.030)
MOTORS = ("motor_live_spec", "motor_ont")
COVS = (1, 5, 20, 50)
LB_MIN = {"10 min": 10, "1 h": 60, "6 h": 360, "24 h": 1440}
KCAP = (0.001, 0.01, 0.1)       # events / s / nM, ASSUMED for a motor-loaded complex
CONC_NM = 10.0
V_BASES = {"motor_ont": 400.0, "motor_live_spec": 1000.0, "no_motor_1e4": 1.0e4}
FRAG = 200.0


def fit_asymptote(cov, acc):
    """acc(c) = A - K c^-p, p on a grid, (A, K) by least squares (the Q52B / Q45C estimator, copied)."""
    c = np.asarray(cov, float); a = np.asarray(acc, float)
    best = None
    for p in np.linspace(0.2, 2.0, 91):
        X = np.column_stack([np.ones_like(c), -c ** (-p)])
        coef, *_ = np.linalg.lstsq(X, a, rcond=None)
        res = float(np.sqrt(np.mean((X @ coef - a) ** 2)))
        if best is None or res < best[0]:
            best = (res, float(p), float(coef[0]), float(coef[1]))
    res, p, A, K = best
    return dict(A=float(min(A, 1.0)), p=p, K=K, rms=res)


def load():
    rows = {}
    for f in glob.glob(str(A1DIR / "*.json")):
        r = json.load(open(f))
        if "_c2U_" in r["key"] or "_c2M_" in r["key"] or "_c2F_" in r["key"]:      # C2 (XR14) rows live in the same directory; A1's own analysis excludes them
            continue
        rows[r["key"]] = r
    return rows


def dn(rows, amp, sb, arm, c, tag=""):
    from src.xr.a1_protein import key_of
    return rows.get(key_of("dn", amp, sb, arm, c, tag))


def vf(rows, amp, sb, arm, c, tag=""):
    from src.xr.a1_protein import key_of
    return rows.get(key_of("vf", amp, sb, arm, c, tag))


def analyse():
    rows = load()
    S = dict(n_rows=len(rows))
    # ---------------- de novo table and ceilings
    curves = {}
    for amp in AMPS:
        for sb in SB:
            for arm in MOTORS + ("no_motor_1e4",):
                pts = [(c, dn(rows, amp, sb, arm, c)) for c in COVS]
                pts = [(c, r) for c, r in pts if r]
                if not pts:
                    continue
                k = f"{amp:g}|{sb:.4f}|{arm}"
                accs = [r["acc"] for c, r in pts]
                cs = [c for c, r in pts]
                pas = [c for c, r in pts if r["row_pass"]]
                d = dict(amp=amp, s_b=sb, arm=arm, coverages=cs, acc=accs, ctrl=[r["ctrl"] for c, r in pts], single_read_acc=pts[0][1]["single_read_acc"],
                         draws=[r["n_draws_clearing_090"] for c, r in pts], row_pass=[r["row_pass"] for c, r in pts],
                         min_passing_coverage=(min(pas) if pas else None),
                         best_acc=float(max(accs)), best_cov=cs[int(np.argmax(accs))])
                if len(cs) >= 4:
                    non_mono = bool(accs[3] < accs[2] - 1e-9)
                    use = [i for i in range(len(cs)) if not (non_mono and cs[i] == 50)]
                    f = fit_asymptote([cs[i] for i in use], [accs[i] for i in use])
                    d["fit"] = f
                    d["accuracy_falls_20_to_50"] = non_mono
                    d["systematic_fraction"] = float((1 - f["A"]) / max(1 - accs[0], 1e-9))
                    d["deepest_measured"] = dict(coverage=cs[-1], accuracy=accs[-1])
                curves[k] = d
    S["curves"] = curves
    # ---------------- GATE at amp 0.0023, de novo, motor arms
    gate = {}
    for sb in SB:
        gate[f"{sb:.4f}"] = {arm: curves.get(f"0.0023|{sb:.4f}|{arm}", {}).get("min_passing_coverage") for arm in MOTORS}
    pass_low = any(gate[f"{LO:.4f}"][a] is not None for a in MOTORS)
    pass_any = any(gate[f"{sb:.4f}"][a] is not None for sb in SB for a in MOTORS)
    pass_mid_hi = any(gate[f"{sb:.4f}"][a] is not None for sb in SB[1:] for a in MOTORS)
    S["gate_min_passing_coverage"] = gate
    S["gate_verdict"] = "PASS" if pass_low else ("CONDITIONAL" if pass_mid_hi else "KILL")
    S["gate_statement"] = ("PASS: a motor arm clears 0.90 with >= 6/8 draws at the LOW end of the bracket (s_b 0.0833) at amp 0.0023."
                           if pass_low else
                           "CONDITIONAL: only at s_b >= 0.1118." if pass_mid_hi else
                           "KILL: if it fails at 0.0023 with a motor, no reachable amplifier opens single-base resolution and the central question is answered negatively.")
    # ---------------- amplifier scan: lowest-cost amplifier that passes at each s_b
    amp_scan = {}
    for sb in SB:
        for arm in MOTORS:
            for amp in AMPS:
                c = curves.get(f"{amp:g}|{sb:.4f}|{arm}")
                amp_scan[f"{amp:g}|{sb:.4f}|{arm}"] = dict(acc_c20=(c["acc"][c["coverages"].index(20)] if c and 20 in c["coverages"] else None),
                                                           best_acc=c["best_acc"] if c else None, min_passing_coverage=c["min_passing_coverage"] if c else None)
    S["amp_scan"] = amp_scan
    # ---------------- cost
    Y = json.load(open(RESXR / "y0_bom.json"))["headlines"]
    cost = dict(BOM_SiN=Y["sin_total"], BOM_PROTEIN=Y["protein_total"], delta=Y["delta_point"], delta_low=Y["delta_low"], delta_high=Y["delta_high"])
    price = {0.030: Y["sin_total"], 0.020: Y["protein_total"], 0.015: Y["protein_total"], 0.0023: Y["protein_total"]}
    S["cost"] = cost
    gain = {}
    for sb in SB:
        for arm in MOTORS:
            a_hi = amp_scan.get(f"0.0023|{sb:.4f}|{arm}", {}).get("acc_c20")
            a_lo = amp_scan.get(f"0.03|{sb:.4f}|{arm}", {}).get("acc_c20")
            if a_hi is not None and a_lo is not None:
                g = a_hi - a_lo
                gain[f"{sb:.4f}|{arm}"] = dict(acc_0p0023=a_hi, acc_0p030=a_lo, gain=g, gain_per_1000usd=g / (cost["delta"] / 1000.0),
                                              usd_per_0p1=(cost["delta"] / max(g, 1e-9) * 0.1 if g > 0 else None),
                                              usd_per_0p1_range=[cost["delta_low"] / max(g, 1e-9) * 0.1 if g > 0 else None, cost["delta_high"] / max(g, 1e-9) * 0.1 if g > 0 else None])
    S["gain_0p030_to_0p0023_c20"] = gain
    S["price_by_amp"] = {f"{a:g}": price[a] for a in AMPS}
    # ---------------- bilayer / capture overlay
    bil = {}
    for key, d in curves.items():
        if d["min_passing_coverage"] is None:
            continue
        creq = d["min_passing_coverage"]
        arm = d["arm"]
        for kc in KCAP:
            wait = 1.0 / (kc * CONC_NM)
            tev = FRAG / V_BASES[arm] + wait
            R_min = creq * tev / 60.0
            bil[f"{key}|kcap{kc:g}"] = dict(c_required=creq, t_event_s=tev, run_required_min=R_min,
                                            feasible={lb: bool(R_min <= m) for lb, m in LB_MIN.items()},
                                            c_max={lb: int(m * 60.0 // tev) for lb, m in LB_MIN.items()})
    S["bilayer"] = bil
    # ---------------- variants
    var = {}
    for sb in (LO, HI):
        base = dn(rows, 0.0023, sb, "motor_live_spec", 20)
        for tag in ("fc100", "fc1000", "bl0.55", "bl0.75", "skip0", "skip0.09"):
            r = dn(rows, 0.0023, sb, "motor_live_spec", 20, tag)
            if r and base:
                var[f"{sb:.4f}|{tag}"] = dict(acc=r["acc"], base=base["acc"], delta=r["acc"] - base["acc"], draws=r["n_draws_clearing_090"], row_pass=r["row_pass"])
    S["variants_denovo"] = var
    rat = {}
    for r in rows.values():
        if r["task"] == "denovo" and r["tag"].startswith("ratchet"):
            rat.setdefault(f"{r['amp']:g}|{r['s_b']:.4f}|{r['tag']}", {})[r["c"]] = dict(acc=r["acc"], single=r["single_read_acc"], draws=r["n_draws_clearing_090"], row_pass=r["row_pass"])
    S["ratchet_denovo"] = rat
    ratv = {}
    for r in rows.values():
        if r["task"] == "verification" and r["tag"].startswith("ratchet"):
            ratv.setdefault(f"{r['amp']:g}|{r['s_b']:.4f}|{r['tag']}", {})[r["c"]] = dict(a_pos=r["a_pos"], eer=[r["N1"]["eer"], r["N2"]["eer"], r["N3"]["eer"]], a_neg=[r["N1"]["a_neg"], r["N2"]["a_neg"], r["N3"]["a_neg"]], passes=r["pass_eer_le_0.05_all"])
    S["ratchet_verification"] = ratv
    # ---------------- verification
    ver = {}
    for r in rows.values():
        if r["task"] == "verification":
            ver[r["key"]] = r
    S["verification"] = ver
    vsum = {}
    for r in ver.values():
        if r["tag"]:
            continue
        k = f"{r['amp']:g}|{r['s_b']:.4f}|{r['arm']}"
        v = vsum.setdefault(k, dict(amp=r["amp"], s_b=r["s_b"], arm=r["arm"], by_c={}))
        v["by_c"][r["c"]] = dict(a_pos=r["a_pos"], eer=[r["N1"]["eer"], r["N2"]["eer"], r["N3"]["eer"]], a_neg=[r["N1"]["a_neg"], r["N2"]["a_neg"], r["N3"]["a_neg"]],
                                 auc=[r["N1"]["auc"], r["N2"]["auc"], r["N3"]["auc"]], passes=r["pass_eer_le_0.05_all"])
    for v in vsum.values():
        pc = [c for c, x in v["by_c"].items() if x["passes"]]
        v["min_passing_c"] = min(pc) if pc else None
    S["verification_summary"] = vsum
    S = json.loads(json.dumps(S))
    json.dump(S, open(RESXR / "a1_summary.json", "w"), indent=1)
    return S


def f4(x):
    return "n/a" if x is None else f"{x:.4f}"


def block(S):
    L = []
    L.append("# A1: the protein path end to end, with the amplifier as a cost")
    L.append("")
    L.append("*Generated by `python -m src.xr.a1_analyze` and `python -m src.xr.a1_report` from `results/xr/a1/*.json`; registered in `PLAN_xreader.md` (A1, row XR7) before the grid ran; the checker recomputes the gate and the tables. Written 2026-11-28.*")
    L.append("")
    L.append("## 1. The gate, in the registered words")
    L.append(f"**{S['gate_verdict']}.** {S['gate_statement']}")
    g = S["gate_min_passing_coverage"]
    L.append("Smallest passing coverage at amp 0.0023 (de novo; pass = mean accuracy >= 0.90 AND >= 6 of 8 level-map draws clear; None = no coverage up to 50 passes):")
    L.append("| s_b | motor_live_spec | motor_ont |")
    L.append("|---|---|---|")
    for sb in SB:
        L.append(f"| {sb:.4f} | {g[f'{sb:.4f}']['motor_live_spec']} | {g[f'{sb:.4f}']['motor_ont']} |")
    L.append("")
    L.append("## 2. De novo accuracy, all rows (accuracy / draws clearing 0.90 of 8; `*` = row passes)")
    L.append("| amp | arm | s_b | c=1 | c=5 | c=20 | c=50 | fitted asymptote | systematic fraction | accuracy falls 20 -> 50 |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for k, d in sorted(S["curves"].items(), key=lambda kv: (kv[1]["amp"], kv[1]["arm"], kv[1]["s_b"])):
        cells = []
        for c in COVS:
            if c in d["coverages"]:
                i = d["coverages"].index(c)
                cells.append(f"{d['acc'][i]:.3f} / {d['draws'][i]}{'*' if d['row_pass'][i] else ''}")
            else:
                cells.append("-")
        fit = d.get("fit")
        L.append(f"| {d['amp']:g} | {d['arm']} | {d['s_b']:.4f} | " + " | ".join(cells) + f" | {('%.3f' % fit['A']) if fit else '-'} | {('%.2f' % d['systematic_fraction']) if fit else '-'} | {d.get('accuracy_falls_20_to_50', '-')} |")
    L.append("")
    L.append("The harness check inside the grid: `amp 0.020, s_b 0.1118, motor_live_spec, c=20` is Q55F's `amp_0.02` row (stored 0.7982); see the checker.")
    L.append("")
    L.append("## 3. What the motor buys (unbraked control) and what the amplifier buys")
    L.append("Unbraked control (`no_motor_1e4`, 1e4 b/s, free dwells) at amp 0.0023 and 0.030:")
    L.append("| amp | s_b | c=1 | c=5 | c=20 | c=50 |")
    L.append("|---|---|---|---|---|---|")
    for k, d in sorted(S["curves"].items(), key=lambda kv: (kv[1]["amp"], kv[1]["s_b"])):
        if d["arm"] == "no_motor_1e4":
            L.append(f"| {d['amp']:g} | {d['s_b']:.4f} | " + " | ".join(f"{a:.3f}" for a in d["acc"]) + " |")
    L.append("")
    c2p = A1DIR.parent / "c2_summary.json"
    if c2p.exists():
        C2 = json.load(open(c2p))
        t1e5 = [t for t in C2["table"] if t["kind"] == "U" and t["v"] == 1e5 and t["fs"] == 16000.0 and abs(t["s_b"] - 0.0833) < 1e-6][0]
        L.append("**C2 amendment (XR14, 2026-12-02; the table above is unchanged).** The control above is a free-dwell transit at 1e4 b/s, 1.6 samples/base, the SLOWEST point of the project's own unbraked range (1e4-1e9 b/s; EXTERNAL EVIDENCE RANGE ONLY): it is not 'unretarded'. "
                 f"Run at an unretarded 1e5 b/s (0.16 samples/base) the same arm reaches {t1e5['best_acc']} at best (coverage {t1e5['best_c']}, s_b 0.0833; accuracy by coverage {t1e5['acc_by_c']}) and does not pass; **the claim 'a motor is not needed' is withdrawn**. "
                 f"The braked arm passes up to {C2['v_max_motor_low_end']:g} b/s ({C2['spb_at_v_max']:.1f} samples/base at 16 kS/s) and fails at 3e4 b/s. Full table: `results/xr/c2_summary.json`.")
        L.append("")
    L.append("## 4. Accuracy per dollar (amplifier + DAQ side only; pore, bilayer chamber and motor are NOT PRICED anywhere in the project)")
    c = S["cost"]
    L.append(f"BOM-SiN (built front end, the Q75C 0.030 ceiling) **${c['BOM_SiN']:,.2f}**; BOM-PROTEIN (purchased Axopatch-class; delivers 0.0023, and is also the only identified route to 0.015 and 0.020) **${c['BOM_PROTEIN']:,.2f}**; delta **${c['delta']:,.2f}** (range ${c['delta_low']:,.2f}-${c['delta_high']:,.2f}). Prices per `build/BOM_Y0.md` with the Raspberry Pi owned; only the amplifier asking price is MEASURED. Amplifiers 0.015 and 0.020 share the $5,857 price because no cheaper route to them has been identified, so the cost axis has two points, not four.")
    L.append("| s_b | arm | accuracy c=20 at 0.030 ($703) | at 0.020 | at 0.015 | at 0.0023 ($5,857) | gain 0.030 -> 0.0023 | gain per $1,000 of delta | dollars per +0.1 (range) |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for sb in SB:
        for arm in MOTORS:
            sc = lambda amp: S["amp_scan"].get(f"{amp:g}|{sb:.4f}|{arm}", {}).get("acc_c20")
            gg = S["gain_0p030_to_0p0023_c20"].get(f"{sb:.4f}|{arm}")
            L.append(f"| {sb:.4f} | {arm} | {f4(sc(0.030))} | {f4(sc(0.020))} | {f4(sc(0.015))} | {f4(sc(0.0023))} | " + (f"{gg['gain']:+.3f} | {gg['gain_per_1000usd']:+.3f} | ${gg['usd_per_0p1']:,.0f} (${gg['usd_per_0p1_range'][0]:,.0f}-${gg['usd_per_0p1_range'][1]:,.0f}) |" if gg and gg['gain'] > 0 else "n/a | n/a | n/a |"))
    L.append("Cheapest identified price at which a row passes (motor arms, coverage <= 50, per s_b): ")
    for sb in SB:
        best = None
        for amp in (0.030, 0.020, 0.015, 0.0023):
            for arm in MOTORS:
                d = S["curves"].get(f"{amp:g}|{sb:.4f}|{arm}")
                if d and d["min_passing_coverage"] is not None:
                    pr = S["price_by_amp"][f"{amp:g}"]
                    if best is None or pr < best[0]:
                        best = (pr, amp, arm, d["min_passing_coverage"])
        L.append(f"* s_b {sb:.4f}: " + (f"amp {best[1]:g} with {best[2]} at coverage {best[3]}, ${best[0]:,.2f}" if best else "no amplifier in the sweep passes"))
    L.append("")
    L.append("## 5. Bilayer lifetime: run length achievable against required (ASSUMED inputs)")
    L.append("Capture wait = 1/(k_cap x 10 nM); t_event = 200 bases / v + wait; required run = (smallest passing coverage) x t_event; feasible iff required <= bilayer lifetime. k_cap is the capture rate constant of a motor-loaded complex in events/s/nM (ASSUMED 0.001-0.1; the bare-DNA band of X2 is not used). Shown for the passing motor rows at amp 0.0023.")
    L.append("| row | c required | k_cap | t_event (s) | run required (min) | feasible at 10 min / 1 h / 6 h / 24 h |")
    L.append("|---|---|---|---|---|---|")
    for k, b in S["bilayer"].items():
        if k.startswith("0.0023|") and "no_motor" not in k:
            L.append(f"| {k.rsplit('|', 1)[0]} | {b['c_required']} | {k.rsplit('kcap', 1)[1]} | {b['t_event_s']:.1f} | {b['run_required_min']:.1f} | " + " / ".join('yes' if b['feasible'][lb] else 'no' for lb in LB_MIN) + " |")
    L.append("")
    L.append("## 6. Verification of an OWW-2 window on the protein path (slip-and-hopping motion model of the simulator)")
    L.append("EER of the reference-guided consensus accuracy for the true window against N1 (shifted), N2 (other genome), N3 (GC-matched shuffle of the target); 120 trials per class; pass = EER <= 0.05 on all three. `a_neg(N3)` is the measured agreement of a mismatched molecule with the claim (X2 had to assume it).")
    ref = S["verification"].get("vf_a0.0023_sb0.1500_motor_live_spec_c20")
    if ref:
        n1 = np.array(ref["raw"]["N1"]); ps = np.array(ref["raw"]["pos"])
        L.append(f"**Why N1 fails (not isolated).** At amp 0.0023, s_b 0.1500, c = 20 the positives all score at least {ps.min():.3f}, yet {float((n1 > 0.9).mean()):.1%} of the N1 negatives (same genome, claim shifted by 10 to L/2 bases) score above 0.9. Shifts of up to 60 bases are about 10% of the registered |d| range and leave most of the claimed target inside the read, which fits this but was not tested here; N2 and N3 are separated almost perfectly (EER near 0) at every row. The same N1 failure appears for SiN (A6) and under every motion, so it belongs to the statistic and the registered N1 definition, not to the amplifier or the motor.")
    L.append("| amp | s_b | arm | c | a_pos | a_neg N1 / N2 / N3 | EER N1 / N2 / N3 | pass |")
    L.append("|---|---|---|---|---|---|---|---|")
    for k, v in sorted(S["verification_summary"].items(), key=lambda kv: (kv[1]["amp"], kv[1]["arm"], kv[1]["s_b"])):
        for c, x in sorted(v["by_c"].items(), key=lambda kv: int(kv[0])):
            L.append(f"| {v['amp']:g} | {v['s_b']:.4f} | {v['arm']} | {c} | {x['a_pos']:.3f} | " + " / ".join(f"{a:.3f}" for a in x["a_neg"]) + " | " + " / ".join(f"{e:.3f}" for e in x["eer"]) + f" | {x['passes']} |")
    L.append("")
    L.append("## 7. Variants at amp 0.0023, motor_live_spec, c=20 (de novo; against the baseline row)")
    L.append("**Premise correction A1-1:** `skip0` and `skip0.09` are bit-identical to the baseline BY CONSTRUCTION: in the braked motion only dwell times are random and the base index advances by exactly +1; `p_stay`/`p_skip`/`p_back` are read only by the `ratchet` motion. The registered A1 rows therefore contain dwell jitter but no slips or hops. Section 7b carries the slip-and-hopping reading.")
    L.append("| s_b | variant | accuracy | baseline | delta | draws >= 0.90 | row passes |")
    L.append("|---|---|---|---|---|---|---|")
    for k, v in S["variants_denovo"].items():
        sb, tag = k.split("|")
        L.append(f"| {sb} | {tag} | {v['acc']:.3f} | {v['base']:.3f} | {v['delta']:+.3f} | {v['draws']}/8 | {v['row_pass']} |")
    vv = [r for r in S["verification"].values() if r["tag"] and not r["tag"].startswith("ratchet")]
    if vv:
        L.append("")
        L.append("Verification variants (c=20):")
        L.append("| s_b | variant | a_pos | EER N1 / N2 / N3 | pass |")
        L.append("|---|---|---|---|---|")
        for r in sorted(vv, key=lambda r: (r["s_b"], r["tag"])):
            L.append(f"| {r['s_b']:.4f} | {r['tag']} | {r['a_pos']:.3f} | {r['N1']['eer']:.3f} / {r['N2']['eer']:.3f} / {r['N3']['eer']:.3f} | {r['pass_eer_le_0.05_all']} |")
    L.append("")
    if S.get("ratchet_denovo"):
        L.append("## 7b. Ratchet motion (slips and hops), A1-1: motor_live_spec kinetics, de novo (accuracy / draws >= 0.90 of 8, `*` = row passes) and verification")
        L.append("| amp | s_b | motion | c=1 | c=5 | c=20 | c=50 |")
        L.append("|---|---|---|---|---|---|---|")
        for k, v in sorted(S["ratchet_denovo"].items()):
            amp, sb, tag = k.split("|")
            L.append(f"| {amp} | {sb} | {tag} | " + " | ".join((f"{v[str(c)]['acc']:.3f} / {v[str(c)]['draws']}{'*' if v[str(c)]['row_pass'] else ''}" if str(c) in v else "-") for c in COVS) + " |")
        L.append("Verification under ratchet motion (a_pos; EER N1 / N2 / N3; a_neg N3):")
        L.append("| amp | s_b | motion | c | a_pos | EER N1 / N2 / N3 | a_neg N3 | pass |")
        L.append("|---|---|---|---|---|---|---|---|")
        for k, v in sorted(S["ratchet_verification"].items()):
            amp, sb, tag = k.split("|")
            for c, x in sorted(v.items(), key=lambda kv: int(kv[0])):
                L.append(f"| {amp} | {sb} | {tag} | {c} | {x['a_pos']:.3f} | " + " / ".join(f"{e:.3f}" for e in x["eer"]) + f" | {x['a_neg'][2]:.3f} | {x['passes']} |")
        L.append("")
    L.append("## 8. Reading and limits")
    L.append("Every protein-pore number (open current, blockade, 1/f corner, s_b bracket) is ASSUMED or an external range; the decoder is the session-8 HMM; accuracies are simulated end to end. The amplifier delta is a floor on the cost of the protein route: the pore, bilayer, chamber and enzyme motor are not priced. A pass here says the model clears 0.90; it is not a bench result and the s_b of any protein pore in a home lab is unmeasured.")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    S = analyse()
    (ROOT / "PROTEIN_PATH_A1.md").write_text(block(S), encoding="utf-8")
    print("rows", S["n_rows"], "gate", S["gate_verdict"])
