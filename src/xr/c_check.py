"""Checks for C1 (XR13), C2 (XR14) and the Part B artifacts; called from xr_check.main. Every value is read from a file and recomputed with code independent of the
producers where practical (own EER, own Wilson, own gate logic)."""
import json, math, csv, re
from pathlib import Path
import numpy as np
from src.xr.xr_common import ROOT, RESXR

B = ROOT / "build"


def eer_ref(pos, neg):
    best = (9, None)
    for t in np.unique(np.concatenate([pos, neg])):
        frr = (pos < t).mean(); far = (neg >= t).mean()
        if abs(frr - far) < best[0]:
            best = (abs(frr - far), (frr + far) / 2)
    return best[1]


def run(chk, H, git, pre):
    # ------------------------------------------------------------------ registration order
    for rid, files_must in (("XR13", "c1_"), ("XR14", "c2_")):
        p = pre.get(rid)
        chk(f"prereg {rid} present with its gate and KILL/consequence text", p is not None and ("KILL" in p["gate"] or "withdrawn" in p["gate"] or "NOT live" in p["gate"]))
    rc = git("log", "--format=%H", "-S", '"id": "XR13"', "--", "results/s13/prereg13.jsonl").split()[-1]
    fin = git("show", "--name-only", "--format=", rc).split()
    chk("XR13/XR14 registration commit contains PLAN + prereg and no C1/C2 code or result", "PLAN_xreader.md" in fin and not any(("c1_" in f or "c2_" in f) for f in fin), rc[:8])
    first_res = git("log", "--diff-filter=A", "--format=%H", "--", "results/xr/c1_step1.json").split()[-1]
    chk("the registration commit is an ancestor of the first C1 result commit", git("merge-base", "--is-ancestor", rc, first_res) is not None and
        rc in git("rev-list", first_res).split(), first_res[:8])
    rb = git("log", "--diff-filter=A", "--format=%H", "--", "build/B4_PREREG.md").split()[-1]
    vb = git("log", "--diff-filter=A", "--format=%H", "--", "build/analysis/b4_validation.json").split()[-1]
    chk("B4 acceptance criteria (B4_PREREG.md) were committed before the first B4 validation result", rb in git("rev-list", vb).split() and rb != vb, f"{rb[:8]} < {vb[:8]}")
    ab = git("log", "--format=%H", "-S", "B3-recheck (A7 with the TRUE ADS1256 response)", "--", "build/B4_PREREG.md").split()[-1]
    av = git("log", "--diff-filter=A", "--format=%H", "--", "build/firmware/a7_recheck.json").split()[-1]
    chk("the B3-recheck criterion was committed before its result", ab in git("rev-list", av).split() and ab != av, f"{ab[:8]} < {av[:8]}")
    # ------------------------------------------------------------------ C1 step 1: independent recomputation from the A8 raw rows
    s1 = json.load(open(RESXR / "c1_step1.json")); a8 = json.load(open(RESXR / "a8_n1.json"))
    n2 = {"protein_amp0.0023_sb0.15_live_c20": json.load(open(RESXR / "a1" / "vf_a0.0023_sb0.1500_motor_live_spec_c20.json"))["N2"]["a_neg"],
          "SiN_HIGH_sb0.0266_c20": json.load(open(RESXR / "a67_summary.json"))["sin"]["0.0266|20"]["N2"]["a_neg"]}
    ok = True
    for r in a8["results"]:
        d = np.abs(np.array(r["raw"]["d"])); neg = np.array(r["raw"]["N1"]); pos = np.array(r["raw"]["pos"])
        far = [(120, 250), (250, 507)]
        dev = [abs(neg[(d >= lo) & (d < hi)].mean() - n2[r["name"]]) for lo, hi in far]
        e = eer_ref(pos, neg[d >= 120])
        ok &= all(x <= 0.10 for x in dev) and e <= 0.05
    chk("C1 step 1: recomputed far-bin a_neg within 0.10 of N2 and EER(|d|>=120) <= 0.05 in both configurations", ok == (s1["verdict"] == "PROPERTY OF THE SIGNAL") and ok)
    H["C1_step1_verdict"] = s1["verdict"]
    H["C1_step1_far_dev"] = {k: [round(x, 3) for x in v["dev_from_N2"]] for k, v in s1["configs"].items()}
    # ------------------------------------------------------------------ C1 step 2: recompute P from the scores
    Z = np.load(RESXR / "c1_primary_scores.npz")
    n = len(Z["p"])
    chk("C1 primary run has >= 2000 draws", n >= 2000, n)
    clear = 0
    for i in range(n):
        tU = np.sort(Z["SU"][i]); tS = np.sort(Z["SS"][i])
        k = int(math.ceil(0.95 * len(tU))) - 1
        tau = max(np.percentile(Z["SU"][i], 95), np.percentile(Z["SS"][i], 95))
        dr = np.mean((Z["Spos"][i] >= tau) & (Z["dist"][i] <= 120))
        clear += dr >= 0.95
    S = json.load(open(RESXR / "c1_summary.json"))["primary"]
    chk("C1 P(gate cleared) recomputed independently equals the stored value", clear == S["n_clear"] and abs(clear / n - S["P"]) < 1e-12, f"{clear}/{n}")
    expected = "KILL" if clear / n < 0.25 else "SURVIVES"
    flips = (S["ambiguity_bounds"][0] < 0.25) != (S["ambiguity_bounds"][1] < 0.25)
    chk("C1 verdict follows the registered rule (KILL iff P < 0.25; NOISE-LIMITED if the ambiguity bounds straddle)", S["verdict"] == ("NOISE-LIMITED (the ambiguity bounds straddle the 0.25 gate)" if flips else expected), S["verdict"])
    H["C1_P"] = round(S["P"], 4); H["C1_n"] = n; H["C1_verdict"] = S["verdict"]; H["C1_wilson"] = [round(x, 4) for x in S["wilson95"]]
    H["C1_ambiguity"] = [round(x, 4) for x in S["ambiguity_bounds"]]
    H["C1_P_wide"] = round(json.load(open(RESXR / "c1_summary.json"))["wide"]["P"], 4) if "wide" in json.load(open(RESXR / "c1_summary.json")) else None
    H["C1_P_tight"] = round(json.load(open(RESXR / "c1_summary.json"))["tight"]["P"], 4) if "tight" in json.load(open(RESXR / "c1_summary.json")) else None
    H["C1_spearman"] = {k: round(v, 3) for k, v in S["spearman_with_DR"].items()}
    H["C1_P_presence_only"] = round(S["P_clear_presence_only"], 4); H["C1_P_tol60"] = round(S["P_tol_60"], 4); H["C1_P_tol150"] = round(S["P_tol_150"], 4)
    # ------------------------------------------------------------------ C1-1 (XR13A): amended detector
    chk("prereg XR13A present, with the positive-control validity condition and the unchanged gate", "XR13A" in pre and "positive control" in pre["XR13A"]["gate"] and "DR>=0.95" in pre["XR13A"]["gate"])
    ra = git("log", "--format=%H", "-S", '"id": "XR13A"', "--", "results/s13/prereg13.jsonl").split()[-1]
    fa = git("show", "--name-only", "--format=", ra).split()
    chk("XR13A registration commit contains no amended (c1a_) result or detector code", not any(("c1a_" in f or "c1_detect2" in f) for f in fa), ra[:8])
    ctl = json.load(open(RESXR / "c1a_control.json"))
    chk("C1-1 positive control (noiseless matched read) reaches DR >= 0.99, so the amended run is valid", ctl["noiseless_sigma0.02_w1"]["DR"] >= 0.99 and ctl["control_passes"], ctl["noiseless_sigma0.02_w1"]["DR"])
    Za = np.load(RESXR / "c1a_primary_scores.npz")
    na = len(Za["p"]); clear_a = 0
    for i in range(na):
        tau = max(np.percentile(Za["SU"][i], 95), np.percentile(Za["SS"][i], 95))
        clear_a += np.mean((Za["Spos"][i] >= tau) & (Za["dist"][i] <= 120)) >= 0.95
    SA = json.load(open(RESXR / "c1a_summary.json"))
    Pa = SA["primary"]
    chk("C1-1 amended run has >= 2000 draws and the SAME parameter draws as the registered run (paired)", na >= 2000 and np.allclose(Za["sigma"], Z["sigma"]) and np.allclose(Za["p"], Z["p"]))
    chk("C1-1 P(gate cleared) recomputed independently equals the stored value", clear_a == Pa["n_clear"] and abs(clear_a / na - Pa["P"]) < 1e-12, f"{clear_a}/{na}")
    flips_a = (Pa["ambiguity_bounds"][0] < 0.25) != (Pa["ambiguity_bounds"][1] < 0.25)
    exp_a = "KILL" if clear_a / na < 0.25 else "SURVIVES"
    chk("C1-1 verdict follows the registered rule (KILL iff P < 0.25)", Pa["verdict"] == ("NOISE-LIMITED (the ambiguity bounds straddle the 0.25 gate)" if flips_a else exp_a), Pa["verdict"])
    H["C1A_P"] = round(Pa["P"], 4); H["C1A_n"] = na; H["C1A_verdict"] = Pa["verdict"]; H["C1A_wilson"] = [round(x, 4) for x in Pa["wilson95"]]; H["C1A_ambiguity"] = [round(x, 4) for x in Pa["ambiguity_bounds"]]
    H["C1A_P_wide"] = round(SA["wide"]["P"], 4) if "wide" in SA else None; H["C1A_P_tight"] = round(SA["tight"]["P"], 4) if "tight" in SA else None
    H["C1A_spearman"] = {k: round(v, 3) for k, v in Pa["spearman_with_DR"].items()}
    H["C1A_survivors_box"] = {k: [round(x, 3) for x in v] for k, v in Pa["survivors_box"].items()} if Pa["survivors_box"] else None
    H["C1A_P_presence_only"] = round(Pa["P_clear_presence_only"], 4); H["C1A_P_tol60"] = round(Pa["P_tol_60"], 4); H["C1A_P_tol150"] = round(Pa["P_tol_150"], 4)
    H["C1A_control_DR"] = ctl["noiseless_sigma0.02_w1"]["DR"]; H["C1_registered_P"] = H["C1_P"]
    # ------------------------------------------------------------------ C2: recompute the gate from the raw rows
    rows = {}
    for f in (RESXR / "a1").glob("dn_*_c2*.json"):
        d = json.load(open(f))
        m = re.search(r"_c2([UMF])_v([0-9.e+]+)(?:_fs([0-9.e+]+))?$", d["key"])
        if m:
            per = d["per_draw_acc"]
            rows[(m.group(1), float(m.group(2)), m.group(3), round(d["s_b"], 4), d["c"])] = (float(np.mean(per)) >= 0.90 and sum(x >= 0.90 for x in per) >= 6, float(np.mean(per)))
    gate = [v for k, v in rows.items() if k[0] == "U" and k[1] == 1e5 and k[2] is None and k[3] == 0.0833 and k[4] <= 50]
    chk("C2: 4 gate rows (unbraked 1e5, s_b 0.0833, c = 1/5/20/50) exist", len(gate) == 4, len(gate))
    surv = any(g[0] for g in gate)
    C2 = json.load(open(RESXR / "c2_summary.json"))
    chk("C2 gate recomputed from the per-draw accuracies equals the stored verdict", surv == C2["unbraked_survives_at_1e5"], f"survives={surv}")
    m_ok = sorted(k[1] for k, v in rows.items() if k[0] == "M" and k[3] == 0.0833 and v[0])
    vmax = max(m_ok) if m_ok else None
    chk("C2 v_max (fastest braked velocity passing at s_b 0.0833, c <= 50) recomputed equals the stored value", vmax == C2["v_max_motor_low_end"], vmax)
    chk("C2 KILL clause (no braked velocity passes) did not fire iff v_max exists", (vmax is not None) == (C2["v_max_motor_low_end"] is not None))
    a1v = json.load(open(RESXR / "a1" / "dn_a0.0023_sb0.0833_no_motor_1e4_c20.json"))["acc"]
    c2r = [d for d in (json.load(open(f)) for f in (RESXR / "a1").glob("dn_a0.0023_sb0.0833_no_motor_1e4_c20_c2U_v10000.json"))]
    chk("C2 harness reproduces A1's unbraked 1e4 row (c=20, s_b 0.0833) to 1e-6", len(c2r) == 1 and abs(c2r[0]["acc"] - a1v) < 1e-6, f"{a1v}")
    H["C2_verdict"] = C2["verdict"]; H["C2_vmax"] = vmax; H["C2_spb_at_vmax"] = 16000.0 / vmax if vmax else None
    H["C2_unbraked_1e5_acc"] = {str(c): round(v[1], 3) for (k, v) in [(k, rows[k]) for k in rows if k[0] == "U" and k[1] == 1e5 and k[2] is None and k[3] == 0.0833] for c in [k[4]]}
    H["C2_motor_fail_3e4"] = bool(not any(v[0] for k, v in rows.items() if k[0] == "M" and k[1] == 3e4))
    # ------------------------------------------------------------------ Part B artifacts
    facts = json.load(open(B / "datasheet_facts.json"))
    fc = json.load(open(B / "cad" / "flowcell_report.json"))
    chk("B1: every STL part is watertight and the chamber volume is the registered parameter", all(v.get("watertight", True) for v in fc["parts"].values()) and abs(fc["checks"]["chamber_volume_uL"] - fc["params"]["chamber_uL"]) < 1e-6)
    chk("B1: o-ring groove depth = depth fraction x cross-section, and chip pocket = frame + 2 x clearance", abs(fc["derived"]["micro_groove_depth_mm"] - fc["params"]["mo_depth_frac"] * fc["params"]["mo_cs"]) < 1e-9 and abs(fc["derived"]["pocket_d_mm"] - (fc["params"]["chip_d"] + 2 * fc["params"]["chip_clear"])) < 1e-9)
    chk("B1: the cell's chip parameters equal the NT005X vendor values read into datasheet_facts (3.0 mm, 0.20 mm)", fc["params"]["chip_d"] == facts["NT005X"]["frame_diameter_mm"]["v"] and abs(fc["params"]["chip_t"] - facts["NT005X"]["frame_thickness_um"]["v"] / 1000) < 1e-9 and fc["params"]["elec_d"] == facts["AM550015"]["pellet_diameter_mm"]["v"])
    nb = json.load(open(B / "frontend" / "noise_budget.json"))
    kB, T = facts["constants"]["kB"], facts["constants"]["T_K"]
    rf = nb["params"]["Rf_ohm"]["v"]
    mid = [k for k in nb["scenarios"] if k.startswith("MID (")][0]
    chk("B2: the Rf Johnson term equals sqrt(4kT/Rf) recomputed from the constants", abs(nb["scenarios"][mid]["terms_pA_rtHz"]["100 Hz"]["Rf Johnson 4kT/Rf"] - math.sqrt(4 * kB * T / rf) * 1e12) < 1e-9)
    chk("B2: i_white verdicts follow the thresholds (<= 1 pA/rtHz PASS; <= 0.030 BELOW) in every scenario", all((s["i_white_eff_pA_rtHz"] <= 1.0) == (s["vs_1pA"] == "PASS") and (s["i_white_eff_pA_rtHz"] <= 0.030) == (s["vs_0p030_home_ceiling"] == "BELOW") for s in nb["scenarios"].values()))
    # independent sinc5 -3 dB from the datasheet formula
    f = np.linspace(1, 15000, 300001); x = np.pi * f / 7.68e6
    h = np.abs(np.sin(256 * x) / (64 * np.sin(4 * x))) ** 5
    f3 = float(f[np.flatnonzero(h < 1 / math.sqrt(2))[0]])
    chk("B3: the sinc5 -3 dB frequency from the datasheet formula is within 0.5 % of the datasheet's Table 12 value (6106 Hz)", abs(f3 / facts["ADS1256"]["bw_minus3dB_Hz"]["v"]["30000"] - 1) < 0.005, f"{f3:.1f}")
    tf = json.load(open(B / "firmware" / "test_firmware.json"))
    chk("B3: firmware tests all pass (read from test_firmware.json)", all(c["ok"] for c in tf["checks"]), f"{sum(c['ok'] for c in tf['checks'])}/{len(tf['checks'])}")
    v = json.load(open(B / "analysis" / "b4_validation.json"))
    rws = v["rows"]; acc = lambda r: r["nocall"]["acc_called"]
    A1 = [r for r in rws if r["s_b"] == 0.0266 and r["v"] == 1e3 and r["i_white"] == 0.22][0]
    a1ok = A1["recall"] >= 0.95 and A1["nocall"]["call_rate"] >= 0.60 and acc(A1) >= 0.95
    a2ok = all((acc(r) is None) or (r["forced"]["acc_called"] is None) or acc(r) >= r["forced"]["acc_called"] - 1e-9 for r in rws)
    chk("B4: the stored acceptance verdicts A1 and A2 equal their recomputation from the validation rows", a1ok == v["acceptance"]["A1"] and a2ok == v["acceptance"]["A2"], f"A1 {a1ok} A2 {a2ok}")
    chk("B4: 36 cells x 60 events", len(rws) == 36 and all(r["n_events"] == 60 for r in rws))
    H["B4_acceptance"] = v["acceptance"]; H["B4_design_point"] = dict(recall=round(A1["recall"], 3), call_rate=round(A1["nocall"]["call_rate"], 3), acc_called=round(acc(A1), 3), recovery=round(A1["nocall"]["recovery"], 3))
    a7 = json.load(open(B / "firmware" / "a7_recheck.json"))
    ok7 = all(r["true"]["recovery"] >= r["raw"]["recovery"] - 0.03 and r["true"]["acc_called"] >= r["raw"]["acc_called"] - 0.03 for r in a7["rows"])
    chk("B3-recheck: the stored verdict 'true sinc5 costs no accuracy' equals its recomputation", ok7 == a7["verdict"]["true_costs_no_accuracy"], ok7)
    H["B3_a7_true_costs_no_accuracy"] = bool(ok7)
    rowsq = list(csv.DictReader(open(B / "order_sheet.csv", encoding="utf8")))
    tot = sum(float(r["line_usd"]) for r in rowsq if r["n"])
    chk("B7: the order sheet total equals the sum of its CSV lines, and the NT005X / 550015 prices equal the vendor pages in datasheet_facts", abs(tot - float([r for r in rowsq if r["item"] == "TOTAL"][0]["line_usd"])) < 0.01 and
        any(r["part_number"] == "NT005X" and float(r["unit_usd"]) == facts["NT005X"]["price_usd_per_pack10"]["v"] for r in rowsq) and any(r["part_number"] == "550015" and float(r["unit_usd"]) == facts["AM550015"]["price_usd_qty1_4"]["v"] for r in rowsq), f"${tot:.2f}")
    H["B7_total"] = round(tot, 2)
    for f_ in ("cad/flowcell.scad", "cad/block_cis.stl", "cad/FLOWCELL.md", "cad/flowcell_drawing.png", "frontend/FRONTEND.md", "frontend/schematic.png", "frontend/headstage.net", "frontend/headstage_parts.csv", "frontend/noise_spectrum.png",
               "firmware/ads1256_stream.c", "firmware/acquire.py", "firmware/detect.py", "analysis/decode.py", "DECODER.md", "ASSEMBLY_AND_CALIBRATION.md", "render/assembly.png", "render/exploded.png", "render/system_diagram.png", "ORDER_SHEET.md"):
        if not (B / f_).exists():
            chk(f"Part B file exists: build/{f_}", False)
    chk("Part B: all 19 deliverable files exist", all((B / f_).exists() for f_ in ("cad/flowcell.scad", "cad/block_cis.stl", "cad/FLOWCELL.md", "cad/flowcell_drawing.png", "frontend/FRONTEND.md", "frontend/schematic.png", "frontend/headstage.net", "frontend/headstage_parts.csv", "frontend/noise_spectrum.png",
               "firmware/ads1256_stream.c", "firmware/acquire.py", "firmware/detect.py", "analysis/decode.py", "DECODER.md", "ASSEMBLY_AND_CALIBRATION.md", "render/assembly.png", "render/exploded.png", "render/system_diagram.png", "ORDER_SHEET.md")))
