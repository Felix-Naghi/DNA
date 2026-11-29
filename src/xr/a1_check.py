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
    H["A1_gate"] = S["gate_verdict"]; H["A1_n_rows"] = S["n_rows"]
    H["A1_gate_min_passing_coverage"] = S["gate_min_passing_coverage"]
    from src.xr import a1_analyze
    chk("PROTEIN_PATH_A1.md equals its regeneration from a1_summary.json (run a1_analyze if this fails)", (ROOT / "PROTEIN_PATH_A1.md").read_text(encoding="utf-8") == a1_analyze.block(S))
