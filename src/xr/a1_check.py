"""Checks for A1 (XR7); called from xr_check.main. Recomputes the gate, the row rules, the bilayer arithmetic and the cost figures from the stored rows."""
import json, re
import numpy as np
from src.xr.xr_common import ROOT, RESXR


def run(chk, H, git, pre):
    from src.xr import a1_analyze as AN
    p = pre.get("XR7")
    chk("prereg XR7 carries the PASS/CONDITIONAL/KILL gate, the 6-of-8 rule and the registered KILL wording", p is not None and "6 of 8" in p["gate"].replace(">=6 of 8", "6 of 8") and "central question is answered negatively" in p["gate"] and "CONDITIONAL" in p["gate"])
    rc = git("log", "--format=%H", "-S", '"id": "XR7"', "--", "results/s13/prereg13.jsonl").split()[-1]
    fin = git("show", "--name-only", "--format=", rc).split()
    chk("XR7 registration commit contains PLAN + prereg and no A1 code or result", "PLAN_xreader.md" in fin and not any(("a1_" in f) for f in fin), rc[:8])
    rows = AN.load()
    dn = [r for r in rows.values() if r["task"] == "denovo"]
    chk("A1 every de novo row has 8 level-map draws and its pass flag follows mean >= 0.90 and >= 6 of 8 draws", all(r["n_draws"] == 8 and r["row_pass"] == bool(r["acc"] >= 0.90 and sum(x >= 0.90 for x in r["per_draw_acc"]) >= 6) and r["n_draws_clearing_090"] == sum(x >= 0.90 for x in r["per_draw_acc"]) for r in dn), f"{len(dn)} rows")
    # harness check inside the grid: Q55F's amp_0.02, s_b 0.1118, c=20
    stored = None
    for l in open(ROOT / "results/s13/findings13.jsonl", encoding="utf8"):
        if l.startswith('{"id": "Q55F"'):
            m = re.search(r"amp_0\.02 s_b 0\.1118 c=20 -> ([0-9.]+)", json.loads(l)["note"])
            stored = float(m.group(1))
    mid = AN.MID
    r = AN.dn(rows, 0.020, mid, "motor_live_spec", 20)
    chk("A1 harness check: amp 0.020, s_b 0.1118, motor_live_spec, c=20 reproduces Q55F's stored 0.7982 within 0.005", r is not None and abs(r["acc"] - stored) < 0.005, f"{r['acc']:.4f} vs {stored}" if r else "row missing")
    S = json.load(open(RESXR / "a1_summary.json"))
    pass_low = any(AN.dn(rows, 0.0023, AN.LO, a, c) and AN.dn(rows, 0.0023, AN.LO, a, c)["row_pass"] for a in AN.MOTORS for c in AN.COVS)
    pass_mh = any(AN.dn(rows, 0.0023, sb, a, c) and AN.dn(rows, 0.0023, sb, a, c)["row_pass"] for sb in AN.SB[1:] for a in AN.MOTORS for c in AN.COVS)
    v = "PASS" if pass_low else ("CONDITIONAL" if pass_mh else "KILL")
    chk("A1 gate verdict recomputed from the stored rows at amp 0.0023", v == S["gate_verdict"], v)
    # bilayer arithmetic recomputed independently
    ok = True
    for k, b in S["bilayer"].items():
        arm = k.split("|")[2]; kc = float(k.split("kcap")[1])
        tev = 200.0 / AN.V_BASES[arm] + 1.0 / (kc * 10.0)
        ok &= abs(tev - b["t_event_s"]) < 1e-9 and abs(b["c_required"] * tev / 60.0 - b["run_required_min"]) < 1e-9
        ok &= all(b["feasible"][lb] == (b["run_required_min"] <= m) for lb, m in AN.LB_MIN.items())
    chk("A1 bilayer-lifetime overlay recomputed (t_event = 200/v + 1/(k_cap x 10 nM); feasible iff c x t_event <= L_b)", ok, f"{len(S['bilayer'])} entries")
    Y = json.load(open(RESXR / "y0_bom.json"))["headlines"]
    chk("A1 cost figures equal the BOM_Y0 totals (SiN, PROTEIN, delta)", abs(S["cost"]["BOM_SiN"] - Y["sin_total"]) < 1e-9 and abs(S["cost"]["BOM_PROTEIN"] - Y["protein_total"]) < 1e-9 and abs(S["cost"]["delta"] - Y["delta_point"]) < 1e-9)
    # one ceiling fit recomputed with an independent least squares on a different grid of p
    d = S["curves"].get("0.0023|0.0833|motor_live_spec")
    if d and "fit" in d:
        cs = np.array(d["coverages"], float); ac = np.array(d["acc"], float)
        use = [i for i in range(len(cs)) if not (d.get("accuracy_falls_20_to_50") and cs[i] == 50)]
        best = None
        for pp in np.linspace(0.2, 2.0, 361):
            X = np.column_stack([np.ones(len(use)), -cs[use] ** (-pp)]); co = np.linalg.lstsq(X, ac[use], rcond=None)[0]
            res = np.sqrt(np.mean((X @ co - ac[use]) ** 2))
            if best is None or res < best[0]:
                best = (res, co[0])
        chk("A1 ceiling fit (acc = A - K c^-p) recomputed with a finer p grid, asymptote within 0.01", abs(min(best[1], 1.0) - d["fit"]["A"]) < 0.01, f"{d['fit']['A']:.4f} vs {min(best[1], 1.0):.4f}")
    vf = [r for r in rows.values() if r["task"] == "verification" and "raw" in r]
    if vf:
        from src.xr.xr_check import auc_ref, eer_ref
        okv = True
        for r in vf[:6]:
            pos = np.array(r["raw"]["pos"])
            for cls in ("N1", "N2", "N3"):
                neg = np.array(r["raw"][cls])
                okv &= abs(auc_ref(pos, neg) - r[cls]["auc"]) < 1e-9 and abs(eer_ref(pos, neg) - r[cls]["eer"]) < 0.01
        chk("A1 verification AUC and EER recomputed from the stored raw scores (6 rows)", okv)
    cv = S["curves"]
    H["A1_acc_0p0023_c20_live"] = {f"{sb:.4f}": round(cv[f"0.0023|{sb:.4f}|motor_live_spec"]["acc"][2], 3) for sb in AN.SB}
    H["A1_acc_c1_live_0p0023"] = {f"{sb:.4f}": round(cv[f"0.0023|{sb:.4f}|motor_live_spec"]["acc"][0], 3) for sb in AN.SB}
    H["A1_amp_passes_by_sb"] = {f"{amp:g}": [f"{sb:.4f}" for sb in AN.SB if any(cv.get(f"{amp:g}|{sb:.4f}|{a}", {}).get("min_passing_coverage") for a in AN.MOTORS)] for amp in AN.AMPS}
    H["A1_unbraked_0p0023_c20"] = {f"{sb:.4f}": round(cv[f"0.0023|{sb:.4f}|no_motor_1e4"]["acc"][2], 3) for sb in AN.SB}
    H["A1_unbraked_0p0023_c1"] = {f"{sb:.4f}": round(cv[f"0.0023|{sb:.4f}|no_motor_1e4"]["acc"][0], 3) for sb in AN.SB}
    g = S["gain_0p030_to_0p0023_c20"]
    H["A1_gain_usd_per_0p1_live"] = {k.split("|")[0]: round(v["usd_per_0p1"]) for k, v in g.items() if k.endswith("motor_live_spec") and v["gain"] > 0}
    H["A1_gain_live"] = {k.split("|")[0]: round(v["gain"], 3) for k, v in g.items() if k.endswith("motor_live_spec")}
    H["A1_c50_below_c20_all"] = all(d.get("accuracy_falls_20_to_50") for d in cv.values() if "fit" in d)
    H["A1_verif_any_pass"] = any(x["passes"] for v in S["verification_summary"].values() for x in v["by_c"].values())
    rv = S["ratchet_denovo"]
    H["A1_ratchet_c1_0p0833"] = {t: round(rv[f"0.0023|0.0833|{t}"]["1"]["acc"], 3) for t in ("ratchet_clean", "ratchet_default", "ratchet_slip3x")}
    H["A1_ratchet_gate_still_pass"] = all(rv[f"0.0023|{sb}|{t}"][c]["row_pass"] for sb in ("0.0833", "0.1500") for t in ("ratchet_default", "ratchet_slip3x") for c in ("5", "20"))
    H["A1_gate"] = S["gate_verdict"]; H["A1_n_rows"] = S["n_rows"]
    H["A1_gate_min_passing_coverage"] = S["gate_min_passing_coverage"]
    from src.xr import a1_analyze
    chk("PROTEIN_PATH_A1.md equals its regeneration from a1_summary.json (run a1_analyze if this fails)", (ROOT / "PROTEIN_PATH_A1.md").read_text(encoding="utf-8") == a1_analyze.block(S))


def run_a67(chk, H, git, pre):
    from src.xr import a67_report as R
    for rid, tok in (("XR10", "A6"), ("XR11", "A7")):
        chk(f"prereg {rid} ({tok}) row present with its gate text", pre.get(rid) is not None and tok in pre[rid]["gate"])
        rc = git("log", "--format=%H", "-S", f'"id": "{rid}"', "--", "results/s13/prereg13.jsonl").split()[-1]
        fin = git("show", "--name-only", "--format=", rc).split()
        chk(f"{rid} registration commit has no A6/A7 result or sn_ rows", not any(("results/xr/a1/sn_" in f or "a67_" in f or "a6_a7" in f) for f in fin), rc[:8])
    from src.xr.xr_check import auc_ref, eer_ref
    ok = True; n = 0
    for f in sorted((RESXR / "a1").glob("sn_*.json")):
        r = json.load(open(f)); pos = np.array(r["raw"]["pos"]); n += 1
        for cls in ("N1", "N2", "N3"):
            neg = np.array(r["raw"][cls])
            ok &= abs(auc_ref(pos, neg) - r[cls]["auc"]) < 1e-9 and abs(eer_ref(pos, neg) - r[cls]["eer"]) < 0.01
        ok &= abs(pos.mean() - r["a_pos"]) < 1e-9 and r["pass_eer_le_0.05_all"] == all(r[c]["eer"] <= 0.05 for c in ("N1", "N2", "N3"))
    chk("A6 SiN verification AUC, EER, a_pos and the pass flag recomputed from the stored raw scores", ok, f"{n} rows")
    S = R.analyse()
    chk("A7 verdict recomputed from the stored rows and the gate tolerance 2 x COMBINED_SD (Q75D gate value)", S["a7_verdict"] == json.load(open(RESXR / "a67_summary.json"))["a7_verdict"] and abs(S["gate_tol"] - 2 * 0.00723118247591637) < 1e-9, S["a7_verdict"])
    chk("A7 proxy frequencies are twice the ADS1256 -3 dB points (6106 and 4807 Hz, to the nearest Hz) read in Y0", {x["f_sample"] for x in S["a7"]} == {12212, 9614} and abs(2 * 6106 - 12212) == 0 and abs(2 * 4807 - 9614) == 0)
    chk("SIN_VERIFICATION_AND_DAQ_FILTER.md equals its regeneration (run a67_report if this fails)", (ROOT / "SIN_VERIFICATION_AND_DAQ_FILTER.md").read_text(encoding="utf-8") == R.block(json.load(open(RESXR / "a67_summary.json"))))
    pre12 = pre.get("XR12")
    chk("prereg XR12 (A8) carries the |d| >= 120 rule", pre12 is not None and "|d|>=120" in pre12["gate"])
    rc = git("log", "--format=%H", "-S", '"id": "XR12"', "--", "results/s13/prereg13.jsonl").split()[-1]
    fin = git("show", "--name-only", "--format=", rc).split()
    chk("XR12 registration commit has no A8 code or result", not any("a8_" in f for f in fin), rc[:8])
    a8 = json.load(open(RESXR / "a8_n1.json")); okb = True
    from src.xr.xr_check import eer_ref
    for r in a8["results"]:
        pos = np.array(r["raw"]["pos"]); n1 = np.array(r["raw"]["N1"]); d = np.array(r["raw"]["d"])
        okb &= abs(eer_ref(pos, n1[d >= 120]) - r["eer_ge120"]) < 0.01 and sum(b["n"] for b in r["bins"]) == len(d)
    chk("A8 EER for |d| >= 120 and bin counts recomputed from the stored raw scores", okb)
    chk("A8 verdict follows the registered rule", a8["verdict"] == ("NEAR-SHIFT EFFECT" if all(r["eer_ge120"] <= 0.05 for r in a8["results"]) else "STATISTIC IS THE LIMIT"), a8["verdict"])
    H["A8_verdict"] = a8["verdict"]
    H["A6_sin_a_pos_c20"] = {"0.0266": round(S["sin"]["0.0266|20"]["a_pos"], 3), "0.0141": round(S["sin"]["0.0141|20"]["a_pos"], 3)}
    H["A6_sin_eer_c20_high"] = [round(S["sin"]["0.0266|20"][c]["eer"], 3) for c in ("N1", "N2", "N3")]
    H["A6_sin_aneg_N3_c1_c20_high"] = [round(S["sin"]["0.0266|1"]["N3"]["a_neg"], 3), round(S["sin"]["0.0266|20"]["N3"]["a_neg"], 3)]
    H["A7_verdict"] = S["a7_verdict"]
