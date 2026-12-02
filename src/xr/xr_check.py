"""Consistency checker for the obelisk x Reader work. Recomputes headlines from PRIMARY tables
(results/xr/*.npz, *.csv, *.json + the genomes), with code independent of the producers where practical,
asserts they equal the stored derived tables, writes results/xr/headlines.json. Nothing is typed in."""
import sys, json, re, subprocess, itertools, math
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from scipy.stats import rankdata, norm
from scipy.sparse.csgraph import connected_components
import RNA
from src.xr.xr_common import *

OK, BAD = [], []


def chk(name, cond, detail=""):
    (OK if cond else BAD).append(name)
    print(("PASS " if cond else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


def auc_ref(pos, neg):
    r = rankdata(np.concatenate([pos, neg]))
    return (r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def eer_ref(pos, neg):
    best = (9, None)
    for t in np.unique(np.concatenate([pos, neg])):
        frr = (pos < t).mean(); far = (neg >= t).mean()
        if abs(frr - far) < best[0]:
            best = (abs(frr - far), (frr + far) / 2)
    return best[1]


def git(*a):
    return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True).stdout


def main():
    H = {}
    # ---- registration constants match the registered text
    pre = {json.loads(l)["id"]: json.loads(l) for l in open(ROOT / "results/s13/prereg13.jsonl", encoding="utf8") if '"XR' in l[:12]}
    gate = pre["XR1"]["gate"]
    chk("prereg XR1 text carries op point w=5 sigma=1.0 e=0.1", "w=5,sigma=1.0,e=0.1" in gate and OP == (5, 1.0, 0.1))
    chk("prereg XR1 EER<=0.05 and AUC<0.75", "EER<=0.05" in gate and "AUC(N3)<0.75" in gate)
    chk("prereg XR1 eps 0.01", pre["XR1"]["param_marks"]["eps"].startswith("CHOSEN 0.01") and EPS == 0.01)
    # ---- registration precedes results in git
    first = git("log", "--diff-filter=A", "--format=%H", "--", "results/s13/prereg13.jsonl").split()
    reg_commit = git("log", "--format=%H", "-S", '"id": "XR1"', "--", "results/s13/prereg13.jsonl").split()[-1]
    files_in_reg = git("show", "--name-only", "--format=", reg_commit).split()
    chk("registration commit contains PLAN + prereg and NO results/xr", "PLAN_xreader.md" in files_in_reg and not any(f.startswith("results/xr/") for f in files_in_reg), reg_commit[:8])
    # ---- Q1 from scores
    Z = np.load(RESXR / "xr1_q12_scores.npz")
    gj = json.load(open(RESXR / "xr1_q1_gate.json"))
    w, s, e = OP
    q1 = {}
    for g in ("OWW-2", "OWW-1"):
        for cls in ("N1", "N2", "N3", "N4"):
            pos = Z[f"q1|{g}|{w}|{s}|{e}|ordered|pos"].astype(float); neg = Z[f"q1|{g}|{w}|{s}|{e}|ordered|{cls}"].astype(float)
            q1[(g, cls)] = (auc_ref(pos, neg), eer_ref(pos, neg))
            chk(f"Q1 {g} {cls} AUC/EER = stored gate file", abs(q1[(g, cls)][0] - gj["OWW2" if g == "OWW-2" else "OWW1"][cls][0]) < 1e-3
                and abs(q1[(g, cls)][1] - gj["OWW2" if g == "OWW-2" else "OWW1"][cls][1]) < 2e-3, f"{q1[(g, cls)][0]:.4f}/{q1[(g, cls)][1]:.4f}")
    passed = all(q1[("OWW-2", c)][1] <= 0.05 for c in ("N1", "N2", "N3"))
    killed = q1[("OWW-2", "N3")][0] < 0.75 and q1[("OWW-1", "N3")][0] < 0.75
    verdict = "PASS" if passed else ("KILL" if killed else "PARTIAL")
    chk("Q1 verdict recomputed = stored", verdict == gj["verdict"], verdict)
    H["Q1_verdict"] = verdict
    for g in ("OWW-2", "OWW-1"):
        for arm in ("ordered", "dcblind", "count"):
            pos = Z[f"q1|{g}|{w}|{s}|{e}|{arm}|pos"].astype(float); neg = Z[f"q1|{g}|{w}|{s}|{e}|{arm}|N3"].astype(float)
            H[f"Q1_{g}_N3_auc_{arm}"] = round(auc_ref(pos, neg), 4)
        H[f"Q1_{g}_N3_eer_ordered"] = round(q1[(g, "N3")][1], 4)
    # grid: smallest-noise cells where the PASS criterion holds for OWW-2 (e=0.1 and e=0)
    passing = []
    for (w_, s_, e_) in itertools.product(W_GRID, SIGMA_GRID, E_GRID):
        ok = all(eer_ref(Z[f"q1|OWW-2|{w_}|{s_}|{e_}|ordered|pos"].astype(float), Z[f"q1|OWW-2|{w_}|{s_}|{e_}|ordered|{c}"].astype(float)) <= 0.05 for c in ("N1", "N2", "N3"))
        if ok:
            passing.append([w_, s_, e_])
    H["Q1_grid_cells_passing_OWW2"] = passing
    # ---- Q2 from scores
    q2t = pd.read_csv(RESXR / "xr1_q2_table.csv", keep_default_na=False)
    for g in ("OWW-2", "OWW-1"):
        L = len(oww()[g])
        for tag, arm in itertools.product(("real", "null"), ("ordered", "dcblind", "count")):
            err = Z[f"q2|{g}|{w}|{s}|{e}|{tag}|{arm}|err"].astype(int)
            row = q2t[(q2t.genome == g) & (q2t.w == w) & (q2t.sigma == s) & (q2t.e == e) & (q2t.src == tag) & (q2t.arm == arm)].iloc[0]
            chk(f"Q2 {g} {tag} {arm} p25/median = table", abs((err <= 25).mean() - row.p25) < 1e-9 and abs(np.median(err) - row["median"]) < 1e-9)
            H[f"Q2_{g}_{tag}_{arm}_p25"] = round(float((err <= 25).mean()), 4)
            H[f"Q2_{g}_{tag}_{arm}_median"] = float(np.median(err))
        H[f"Q2_{g}_chance_p25"] = round(51 / L, 4)
    nulls = q2t[q2t.src == "null"]
    dn = nulls[nulls.arm == "dcblind"]
    H["Q2_null_dcblind_p25_range"] = [round(float(dn.p25.min()), 4), round(float(dn.p25.max()), 4)]
    H["Q2_null_count_p25_max"] = round(float(nulls[nulls.arm == "count"].p25.max()), 4)
    H["Q2_null_ordered_p25_max"] = round(float(nulls[nulls.arm == "ordered"].p25.max()), 4)
    chk("Q2 DC-blind null stays within +0.02 of analytic chance over the whole grid (A1-1)",
        bool(((dn.p25 - dn.chance_p25) <= 0.02).all()), f"max excess {(dn.p25 - dn.chance_p25).max():.3f}")
    chk("Q2 count-only null EXCEEDS chance by construction (GC-matched shuffle keeps the count), A1-1",
        bool((nulls[nulls.arm == "count"].p25 - nulls[nulls.arm == "count"].chance_p25).max() > 0.02))
    # ---- Q3 from D matrices
    D = np.load(RESXR / "xr1_q3_D.npz"); gid, off = D["gid"], D["off"]
    q3t = pd.read_csv(RESXR / "xr1_q3_table.csv", keep_default_na=False)
    Ls = {0: 1012, 1: 898}
    z = norm.isf(EPS)
    for (w_, s_, e_), arm, panel in itertools.product([(5, 1.0, 0.0), (3, 1.0, 0.0), (10, 0.5, 0.0)], ("ordered", "dcblind", "count"), ("OWW-2", "OWW-1", "pooled")):
        sel = {"OWW-2": gid == 0, "OWW-1": gid == 1, "pooled": gid >= 0}[panel]
        idx = np.where(sel)[0]
        d = D[f"D|{w_}|{arm}"].astype(float)[np.ix_(idx, idx)]
        gg, oo = gid[idx], off[idx]
        n = len(idx); conf = tot = 0
        for i in range(n):
            for j in range(i + 1, n):
                if gg[i] == gg[j]:
                    dd = abs(oo[i] - oo[j]); dd = min(dd, Ls[gg[i]] - dd)
                    if dd < WIN:
                        continue
                tot += 1
                conf += d[i, j] < 2 * np.sqrt(s_ ** 2 + e_ / w_) * z
        row = q3t[(q3t.panel == panel) & (q3t.w == w_) & (q3t.sigma == s_) & (q3t.e == e_) & (q3t.arm == arm)].iloc[0]
        chk(f"Q3 H3a {panel} {arm} w={w_} s={s_} e={e_} recomputed = table", tot == row.pairs and conf == row.confusable, f"{conf}/{tot}")
        if (w_, s_, e_) == (5, 1.0, 0.0):
            H[f"Q3_H3a_{panel}_{arm}"] = round(conf / tot, 4)
    mc = pd.read_csv(RESXR / "xr1_q3_mc.csv")
    opmc = mc[(mc.w == w) & (mc.sigma == s) & (mc.e == e)].set_index("arm")
    for arm in ("ordered", "dcblind", "count"):
        H[f"Q3_MC_top1_{arm}"] = round(float(opmc.loc[arm, "acc_top1"]), 3)
    H["Q3_MC_chance"] = round(float(opmc.loc["ordered", "chance"]), 4)
    chk("Q3 analytic rows exist for e=0 ONLY (A1-2: formula fails validation at e>0)", sorted(q3t.e.unique()) == [0.0])
    pw = json.load(open(RESXR / "xr1_q3_pairwise_check.json"))
    e0 = [r for r in pw if r["e"] == 0.0]; e1 = [r for r in pw if r["e"] > 0]
    chk("pairwise formula matches simulation at e=0 (max gap < 0.02, checker tolerance CHOSEN)", max(r["max_abs_gap"] for r in e0) < 0.02,
        f"max gap {max(r['max_abs_gap'] for r in e0):.4f}")
    chk("pairwise formula FAILS at e>0 (simulated mean error > 1.5x predicted) which is why those rows were deleted (A1-2)",
        all(r["mean_sim"] > 1.5 * r["mean_pred"] for r in e1), f"ratios {[round(r['mean_sim'] / r['mean_pred'], 2) for r in e1]}")
    H["Q3_pairwise_formula_e0_max_gap"] = round(max(r["max_abs_gap"] for r in e0), 4)
    H["Q3_pairwise_formula_e0.1_sim_over_pred"] = round(float(np.mean([r["mean_sim"] / r["mean_pred"] for r in e1])), 2)
    # transition cells where H3a(dcblind, OWW-2) is strictly between 0.05 and 0.95
    cells = q3t[(q3t.panel == "OWW-2") & (q3t.arm == "dcblind")]
    H["Q3_H3a_dcblind_OWW2_zero_cells"] = [[int(r.w), r.sigma, r.e] for r in cells.itertuples() if r.H3a == 0.0]
    H["Q3_H3a_dcblind_OWW2_intermediate_cells"] = [[int(r.w), r.sigma, r.e, round(r.H3a, 3)] for r in cells.itertuples() if 0.05 < r.H3a < 0.95]
    deg = json.load(open(RESXR / "xr1_q3_degeneracy.json"))
    H["Q3_degeneracy_spearman_energy_w3"] = round(deg["w3_s1.0_e0.0"]["spearman_conf_vs_signal_energy"][0], 3)
    # ---- 2a: re-fold and compare
    r2 = json.load(open(RESXR / "xr2a_rod.json")); en = json.load(open(RESXR / "xr2a_ensemble.json"))
    g = oww()
    ms = open(OBELISK / "NEW_FILE_FINDINGS/manuscript_layer1.md", encoding="utf8").read()
    m = re.search(r"pairing fractions of ([0-9.]+) and ([0-9.]+)", ms)
    manu = sorted(float(x.rstrip(".")) for x in m.groups())
    mine = []
    for name, ea in (("OWW-2", 258), ("OWW-1", 208)):
        md = RNA.md(); md.circ = 1
        db, mfe = RNA.fold_compound(g[name].replace("T", "U"), md).mfe()
        R = r2[f"{name}|37.0"]
        chk(f"2a {name} re-fold MFE/structure = stored", abs(mfe - R["circ_mfe"]) < 1e-6 and db == R["structure"], f"{mfe:.2f}")
        pf = 2 * db.count("(") / len(db); mine.append(round(pf, 3))
        chk(f"2a {name} ORF length = MEASURED external_lookups value", R["orf"]["matches_measured_length"] and R["orf"]["aa_len"] == ea)
        H[f"2a_{name}_mfe_kcal"] = round(mfe, 1); H[f"2a_{name}_total_kT_37C"] = round(-mfe / (0.0019872041 * 310.15), 1)
        H[f"2a_{name}_total_kT_25C"] = round(r2[f"{name}|25.0"]["total_kT_circ"], 1)
        H[f"2a_{name}_multiloops"] = R["n_multiloops"]; H[f"2a_{name}_hairpin_loops"] = R["n_hairpin_loops"]
        H[f"2a_{name}_unbranched_MFE"] = R["unbranched_rod"]
        H[f"2a_{name}_ensemble_frac_unbranched"] = en[name]["frac_unbranched"]
        H[f"2a_{name}_axis_fraction"] = round(en[name]["mfe_axis"]["axis_fraction"], 3)
        H[f"2a_{name}_orf_fraction_of_genome"] = round(R["orf_fraction_of_genome"], 3)
        H[f"2a_{name}_n_accessible_hairpin_loops_dd8_le5"] = sum(1 for sx in R["cut_sites"] if sx["kind"] == "hairpin" and sx["dd_w8"] <= 5.0)
        chk(f"2a {name} no landscape computed because branched (registered rule)", (not R["unbranched_rod"]) and R["landscapes"] == [])
    chk("2a paired fractions reproduce the obelisk manuscript's reported pair (0.655, 0.656)", sorted(mine) == manu, f"mine={mine} manuscript={manu}")
    H["2a_verdict"] = "DEAD (single-hairpin geometry)" if all(en[n]["frac_unbranched"] < 0.01 for n in en) else ("PARTIAL" if any(en[n]["frac_unbranched"] >= 0.10 for n in en) else "UNRESOLVED")
    chk("2a ensemble rule: both genomes < 1% unbranched", all(en[n]["frac_unbranched"] < 0.01 for n in en), str({n: en[n]["frac_unbranched"] for n in en}))
    # ---- 2b-main-axis (XR2BM): recompute from the primary per-position table with an independent implementation
    L2 = json.load(open(RESXR / "xr2bm_landscape.json"))["results"]
    P = L2["OWW-2|A_to_B"]
    tab = pd.read_csv(RESXR / "xr2bm_OWW-2_A_to_B_primary.csv")
    G0 = tab["G0_kcal"].to_numpy(); xx = tab["x_nm"].to_numpy(); Mm = len(G0) - 1
    KTc = 0.0019872041 * 310.15; C = 0.14393
    def b_ref(G0, xx, h, W):
        Bv = np.zeros(len(G0)); fv = np.zeros(len(G0))
        for m in range(len(G0)):
            lo, hi = max(0, m - h), min(len(G0) - 1, m + h)
            dxx = xx[hi] - xx[lo]
            fv[m] = ((G0[hi] - G0[lo]) / C) / dxx if dxx > 1e-9 else ((G0[-1] / C) / xx[-1])
            w0, w1 = max(0, m - W), min(len(G0) - 1, m + W)
            F = (G0[w0:w1 + 1] - fv[m] * C * xx[w0:w1 + 1]) / KTc
            pos = m - w0; best = 0.0
            for k in np.where((F[1:-1] > F[:-2]) & (F[1:-1] >= F[2:]))[0] + 1:
                left = F[:k + 1][::-1]; right = F[k:]
                a = k - (int(np.argmax(left[1:] > left[:-1])) if np.any(left[1:] > left[:-1]) else len(left) - 1)
                bb = k + (int(np.argmax(right[1:] > right[:-1])) if np.any(right[1:] > right[:-1]) else len(right) - 1)
                if a <= pos <= bb:
                    best = max(best, F[k] - min(F[a], F[bb]))
            Bv[m] = best
        return fv, Bv
    fr, Br = b_ref(G0, xx, 5, 10)
    chk("XR2BM B_loc recomputed independently from G0 and x columns = stored", float(np.abs(Br - tab["B_loc_kT"].to_numpy()).max()) < 1e-6 and float(np.abs(fr - tab["f_m_pN"].to_numpy()).max()) < 1e-6)
    frac = float((Br <= 3.0).mean())
    chk("XR2BM frac_ok recomputed = stored", abs(frac - P["frac_ok"]) < 1e-12, f"{frac:.4f}")
    chk("XR2BM verdict recomputed from the registered 0.60 rule", ("PASS" if frac >= 0.60 else "KILL") == P["verdict"] == "KILL")
    chk("XR2BM every pair opened exactly once (order covers all pairs)", tab["pair_old"].iloc[:-1].nunique() == Mm and Mm == 332)
    prem = json.load(open(RESXR / "xr2bm_premise.json"))
    chk("XR2BM premise: axis pairs 285/332 (OWW-2) and 176/294 (OWW-1), brute force = ensemble code", prem["OWW-2"]["axis_pairs"] == 285 and prem["OWW-1"]["axis_pairs"] == 176 and all(v["matches_stored"] for v in prem.values()))
    ctl = json.load(open(RESXR / "xr2bm_control.json"))
    chk("XR2BM metric CAN pass (uniform helix frac_ok = 1) and CAN fail (5-pair AU/GC blocks < 0.6)", ctl["uniform_helix"]["frac_ok"] == 1.0 and ctl["AU_GC_blocks_5pair"]["frac_ok"] < 0.6)
    chk("XR2BM every sensitivity setting also KILLs (no flip)", (not P["fragile"]) and P["sens_frac_range"][1] < 0.60, f"sens range {P['sens_frac_range']}")
    pre2 = pre["XR2BM"]["gate"]
    chk("prereg XR2BM carries 0.60 / 3 kT / RECONSTRUCTED text", "frac_ok>=0.60" in pre2 and "3 kT" in pre2 and "RECONSTRUCTED" in pre2 and "never relaxed" in pre2)
    rc = git("log", "--format=%H", "-S", '"id": "XR2BM"', "--", "results/s13/prereg13.jsonl").split()[-1]
    fin = git("show", "--name-only", "--format=", rc).split()
    chk("XR2BM registration commit contains no landscape result (premise json only)", not any("xr2bm_landscape" in f or "_primary.csv" in f or "xr2bm_control" in f for f in fin), rc[:8])
    H["XR2BM_verdict"] = P["verdict"]; H["XR2BM_frac_ok_OWW2"] = round(frac, 4)
    H["XR2BM_sens_frac_range"] = [round(v, 4) for v in P["sens_frac_range"]]
    H["XR2BM_f_bar_pN"] = round(P["f_bar_pN"], 2)
    H["XR2BM_f_m_p5_p95"] = [round(P["f_m"]["p5"], 2), round(P["f_m"]["p95"], 2)]
    H["XR2BM_B_loc_median_p90_max"] = [round(float(np.median(Br)), 1), round(float(np.percentile(Br, 90)), 1), round(float(Br.max()), 1)]
    H["XR2BM_top5_in_orf"] = [P["top5_in_orf"]["k"], P["top5_in_orf"]["of"], round(P["top5_in_orf"]["orf_fraction_of_genome"], 3)]
    H["XR2BM_branch_points_B_loc"] = [round(b["B_loc_kT"], 1) for b in P["branch_points"]]
    H["XR2BM_control"] = {k: round(v["frac_ok"], 3) for k, v in ctl.items()}
    H["XR2BM_OWW1_ungated_frac_ok"] = {k: round(v["frac_ok"], 3) for k, v in L2.items() if k.startswith("OWW-1")}
    H["XR2BM_OWW2_other_direction_frac_ok_ineligible"] = round(L2["OWW-2|B_to_A"]["frac_ok"], 3)
    H["XR2BM_cut_loop_dd_w8"] = round(P["cut_loop"]["dd_w8"], 2)
    H["2b_full_rod_run"] = False
    # ---- X1 (XR3): slip + hopping. Recompute from the primary score files with an independent EER.
    def eer_fast(pos, neg):
        t = np.unique(np.concatenate([pos, neg]))
        frr = (pos[None, :] < t[:, None]).mean(1); far = (neg[None, :] >= t[:, None]).mean(1)
        i = np.argmin(np.abs(frr - far)); return float((frr[i] + far[i]) / 2)
    pre3 = pre["XR3"]
    chk("prereg XR3 carries realistic point 0.01/1.0, WA verdict, N1-N3 EER<=0.05 text",
        "p_slip=0.01" in pre3["gate"] and "s_hop=1.0" in pre3["gate"] and "WA decoder" in pre3["gate"] and "EER<=0.05" in pre3["gate"])
    rc3 = git("log", "--format=%H", "-S", '"id": "XR3"', "--", "results/s13/prereg13.jsonl").split()[-1]
    fin3 = git("show", "--name-only", "--format=", rc3).split()
    chk("XR3 registration commit contains no X1 result or code", not any(("x1_" in f) or ("results/xr/" in f) for f in fin3), rc3[:8])
    RZ = np.load(RESXR / "x1_scores_p0.01_h1.0_point.npz"); NZ = np.load(RESXR / "x1_scores_p0.0_h0.0_point.npz")
    x1t = pd.read_csv(RESXR / "x1_table.csv")
    surv = {"WA": [], "MM": []}; gap = 0.0
    for (w_, s_, e_) in itertools.product(W_GRID, SIGMA_GRID, E_GRID):
        for dec in ("WA", "MM"):
            ee = {}
            for c in ("N1", "N2", "N3"):
                pos = RZ[f"OWW-2|{w_}|{s_}|{e_}|{dec}|pos"].astype(float); neg = RZ[f"OWW-2|{w_}|{s_}|{e_}|{dec}|{c}"].astype(float)
                ee[c] = eer_fast(pos, neg)
                row = x1t[(x1t.genome == "OWW-2") & (x1t.w == w_) & (x1t.sigma == s_) & (x1t.e == e_) & (x1t.p_slip == 0.01) & (x1t.s_hop == 1.0) & (x1t.n == 4000) & (x1t.decoder == dec) & (x1t.cls == c)].iloc[0]
                gap = max(gap, abs(row.eer - ee[c]))
            if all(v <= 0.05 for v in ee.values()):
                surv[dec].append([w_, s_, e_])
    chk("X1 realistic-point EERs recomputed independently = stored table (every cell, both decoders)", gap < 2e-3, f"max gap {gap:.5f}")
    X1S = json.load(open(RESXR / "x1_summary.json"))
    chk("X1 verdict recomputed from the registered rule (WA, any cell EER<=0.05 on N1,N2,N3)", ("SURVIVES" if surv["WA"] else "KILL") == X1S["realistic_verdict"], str(surv["WA"]))
    chk("X1 survivors WA/MM recomputed = stored summary", surv["WA"] == X1S["realistic_WA_survivors"] and surv["MM"] == X1S["realistic_MM_survivors"])
    cgap = 0.0
    for (w_, s_, e_) in itertools.product(W_GRID, SIGMA_GRID, E_GRID):
        for g_ in ("OWW-2", "OWW-1"):
            for c in ("N1", "N2", "N3"):
                for dec in ("MM", "WA"):
                    n0 = eer_fast(NZ[f"{g_}|{w_}|{s_}|{e_}|{dec}|pos"].astype(float), NZ[f"{g_}|{w_}|{s_}|{e_}|{dec}|{c}"].astype(float))
                    old = eer_fast(Z[f"q1|{g_}|{w_}|{s_}|{e_}|ordered|pos"].astype(float), Z[f"q1|{g_}|{w_}|{s_}|{e_}|ordered|{c}"].astype(float))
                    cgap = max(cgap, abs(n0 - old))
    chk("X1 control: p=0,s_hop=0 reproduces Task 1 EER within 0.02 in all 24 cells x 2 genomes x N1-N3 x 2 decoders (registered tolerance)", cgap < 0.02, f"max gap {cgap:.4f}")
    H["X1_control_max_gap"] = round(cgap, 4)
    chk("X1 WA and MM are identical at p=0 (registered by construction)", bool(np.allclose(NZ["OWW-2|5|1.0|0.1|WA|N3"], NZ["OWW-2|5|1.0|0.1|MM|N3"], atol=1e-3)))
    for g_ in ("OWW-2", "OWW-1"):
        for dec, key in (("WA", "ordered_WA"), ("MM", "ordered_MM"), ("WA_dc", "dcblind_WA"), ("MM_dc", "dcblind_MM"), ("count", "count")):
            pos = RZ[f"{g_}|5|1.0|0.1|{dec}|pos"].astype(float); neg = RZ[f"{g_}|5|1.0|0.1|{dec}|N3"].astype(float)
            H[f"X1_{g_}_N3_auc_{key}"] = round(auc_ref(pos, neg), 4)
            H[f"X1_{g_}_N3_eer_{key}"] = round(eer_fast(pos, neg), 4)
    H["X1_verdict"] = X1S["realistic_verdict"]
    H["X1_survivors_WA"] = surv["WA"]; H["X1_survivors_MM"] = surv["MM"]
    H["X1_n_cells_WA"] = len(surv["WA"])
    tm = X1S["tolerance_map"]
    H["X1_tolerance_WA"] = {k.split("|", 1)[1]: max(v, key=lambda t: (t[0], t[1])) if v else None for k, v in tm.items() if k.startswith("WA") and k.split("|", 1)[1] in ("3|0.5|0.0", "5|0.5|0.0")}
    # tolerance of the two survivors: largest slip with hop 1.0, and largest hop with slip 0.01
    H["X1_survivor_tolerance"] = {c: {"max_hop_at_slip_0.01": max([t[1] for t in tm["WA|" + c] if t[0] == 0.01] or [None]),
                                      "max_slip_at_hop_1.0": max([t[0] for t in tm["WA|" + c] if t[1] == 1.0] or [None])}
                                  for c in ("3|0.5|0.0", "5|0.5|0.0")}
    H["X1_realistic_point"] = [0.01, 1.0]
    H["X1_survivor_N_eer_worst"] = {f"{c['w']}|{c['sigma']}|{c['e']}": round(max(c['eer'].values()), 4) for c in X1S["realistic_cells_WA"] if c["clears"]}
    # ---- X2 (XR4): matched-task comparison
    from math import comb
    pre4 = pre["XR4"]
    chk("prereg XR4 carries the registered metric (reads per verified claim, EER<=0.05) and 'NONE (comparison, not a gate)'", "reads per verified claim" in pre4["gate"] and "EER<=0.05" in pre4["gate"] and "NONE" in pre4["gate"])
    rc4 = git("log", "--format=%H", "-S", '"id": "XR4"', "--", "results/s13/prereg13.jsonl").split()[-1]
    fin4 = git("show", "--name-only", "--format=", rc4).split()
    chk("XR4 registration commit contains no X2 result or code", not any(("x2_" in f) for f in fin4), rc4[:8])
    X2S = json.load(open(RESXR / "x2_summary.json")); X2Z = np.load(RESXR / "x2_fork_scores.npz"); x2m = json.load(open(RESXR / "x2_fork_meta.json"))
    ks_re = {}
    for (w_, s_, e_) in [tuple(c) for c in x2m["CELLS"]]:
        for dec in ("WA", "MM"):
            ks_re[f"{w_}|{s_}|{e_}|{dec}"] = None
            for k in x2m["KS"]:
                pos = X2Z[f"{w_}|{s_}|{e_}|{k}|{dec}|pos"].astype(float)
                if all(eer_fast(pos, X2Z[f"{w_}|{s_}|{e_}|{k}|{dec}|{c}"].astype(float)) <= 0.05 for c in ("N1", "N2", "N3")):
                    ks_re[f"{w_}|{s_}|{e_}|{dec}"] = k; break
    chk("X2 K* recomputed independently from the score file = stored summary (all 5 cells x 2 decoders)", ks_re == X2S["kstar"], str({k: v for k, v in ks_re.items() if k.endswith("WA")}))
    chk("X2 channel was the registered REALISTIC POINT (0.01, 1.0)", x2m["realistic"] == [0.01, 1.0])
    # SiN: independent binomial EER and a_pos*; Tier 2 endpoints read from findings13.jsonl (not typed)
    q53 = [json.loads(l) for l in open(ROOT / "results/s13/findings13.jsonl", encoding="utf8") if '"id": "Q53B"' in l[:20]][0]
    mm_ = re.search(r"Reference-guided at coverage 20: \[([0-9.]+), ([0-9.]+)\]", q53["note"])
    lo_t, hi_t = float(mm_.group(1)), float(mm_.group(2))
    chk("X2 Tier 2 endpoints in the derivation = Q53B interval in findings13.jsonl", abs(lo_t - 0.2776) < 1e-4 and abs(hi_t - 0.9882) < 1e-4, f"[{lo_t}, {hi_t}]")
    def eerb(ap, an, n=150):
        pm_p = np.array([comb(n, k) * ap ** k * (1 - ap) ** (n - k) for k in range(n + 1)]); pm_n = np.array([comb(n, k) * an ** k * (1 - an) ** (n - k) for k in range(n + 1)])
        frr = np.concatenate([[0], np.cumsum(pm_p)]); far = np.concatenate([[1], 1 - np.cumsum(pm_n)])
        i = np.argmin(np.abs(frr - far)); return float((frr[i] + far[i]) / 2)
    gg = oww()["OWW-2"]; chance_re = sum((gg.count(c) / len(gg)) ** 2 for c in "ACGT")
    anegs = {"chance": chance_re, "0.35": 0.35, "0.50": 0.50}
    sres = X2S["sin"]; ok_star = True
    for an, v in anegs.items():
        a = np.arange(0.20, 1.0005, 0.001); first = next(float(x) for x in a if eerb(float(x), v) <= 0.05)
        ok_star &= abs(first - sres["a_pos_star"][an]) < 0.0025
    chk("X2 SiN a_pos* (smallest Tier 2 accuracy giving EER<=0.05) recomputed independently for each a_neg", ok_star, str({k: round(v, 3) for k, v in sres["a_pos_star"].items()}))
    chk("X2 SiN LOW-end EER at chance a_neg recomputed", abs(eerb(lo_t, chance_re) - sres["ends"]["LOW (s_b 0.0141, boost 0.2962)"]["chance"]) < 5e-3)
    chk("X2 verdict string follows the registered rule (parameters unmeasured, common units available)", X2S["verdict"] == "CONDITIONALLY COMPARABLE" and not all(v for k, v in X2S["flags"].items() if k.endswith("measured")))
    H["X2_verdict"] = X2S["verdict"]; H["X2_kstar_WA"] = {k.rsplit("|", 1)[0]: v for k, v in ks_re.items() if k.endswith("WA")}
    H["X2_kstar_MM"] = {k.rsplit("|", 1)[0]: v for k, v in ks_re.items() if k.endswith("MM")}
    H["X2_a_pos_star"] = {k: round(v, 3) for k, v in sres["a_pos_star"].items()}
    H["X2_sin_low_end_eer"] = {k: round(v, 3) for k, v in sres["ends"]["LOW (s_b 0.0141, boost 0.2962)"].items()}
    H["X2_tier2_interval"] = [lo_t, hi_t]
    H["X2_budget_op"] = {k: round(v, 3) for k, v in X2S["error_budget_op_cell_N3_WA"].items()}
    H["X2_budget_survivor"] = {k: round(v, 3) for k, v in X2S["error_budget_survivor_w3_s0p5_e0_N3_WA"].items()}
    H["X2_wall"] = dict(fork_serial_min_op=X2S["wall"]["fork_serial_min"]["5|1.0|0.1|WA"], fork_parallel_min=X2S["wall"]["fork_parallel_min"], sin_capture_s=X2S["wall"]["sin_capture_s_range"])
    # ---- X3 (XR5): sourcing
    pre5 = pre["XR5"]
    chk("prereg XR5 carries 0.015, $5000 and the SOURCEABLE (price ASSUMED) rule", "0.015" in pre5["gate"] and "5000" in pre5["gate"] and "SOURCEABLE (price ASSUMED)" in pre5["gate"])
    rc5 = git("log", "--format=%H", "-S", '"id": "XR5"', "--", "results/s13/prereg13.jsonl").split()[-1]
    fin5 = git("show", "--name-only", "--format=", rc5).split()
    chk("XR5 registration commit contains no X3 result or code", not any(("x3_" in f) for f in fin5), rc5[:8])
    X3 = json.load(open(RESXR / "x3_sourcing.json"))
    import math
    bad3 = 0
    for r in X3["rows"]:
        if r.get("rms_pA"):
            dw = r["rms_pA"] / math.sqrt(r["B_Hz"]); de = math.sqrt(3) * dw
            bad3 += not (abs(dw - r["d_white"]) < 1e-9 and abs(de - r["d_edge"]) < 1e-9 and (de <= 0.015) == r["meets_density"])
    chk("X3 d_white and d_edge recomputed from rms and bandwidth; meets-density flags consistent", bad3 == 0)
    pas = [r for r in X3["rows"] if r["meets_density"] and ((r["price_usd"] if isinstance(r["price_usd"], (int, float)) else (min(r["price_usd"]) if r["price_usd"] else 1e9)) <= 5000)]
    v3 = "KILL" if not pas else ("SOURCEABLE" if any(r["price_mark"] == "MEASURED" for r in pas) else "SOURCEABLE (price ASSUMED)")
    chk("X3 verdict recomputed from the registered rule", v3 == X3["verdict"], v3)
    chk("X3 no price is marked MEASURED (no price page was readable; 403 / quote-only)", all(r["price_mark"] != "MEASURED" for r in X3["rows"]))
    ax = [r for r in X3["rows"] if r["cfg"].startswith("used Axopatch")][0]; e16 = [r for r in X3["rows"] if "e16" in r["cfg"]][0]
    H["X3_verdict"] = v3; H["X3_axopatch_d_edge"] = round(ax["d_edge"], 5); H["X3_axopatch_margin_x"] = round(0.015 / ax["d_edge"], 1)
    H["X3_e16_d_edge"] = round(e16["d_edge"], 4); H["X3_density_pass"] = X3["density_only_pass"]
    H["X3_cmos_d_edge"] = round([r for r in X3["rows"] if "CMOS" in r["cfg"]][0]["d_edge"], 3)
    # ---- A2 (XR6): Latin-hypercube test of the X1 survival
    from src.xr import a2_check
    a2_check.run(chk, H, git, pre)
    from src.xr import a1_check
    a1_check.run(chk, H, git, pre)
    a1_check.run_a67(chk, H, git, pre)
    from src.xr import a3_check
    a3_check.run(chk, H, git, pre)
    from src.xr import a4_check
    a4_check.run(chk, H, git, pre)
    from src.xr import c_check
    c_check.run(chk, H, git, pre)
    # ---- Y0: honest BOM re-price (two paths) + DAQ spec test
    pre_y = None
    for l in open(ROOT / "results/s13/prereg13.jsonl", encoding="utf8"):
        if l.startswith('{"id": "Y0"'):
            pre_y = json.loads(l)
    chk("prereg Y0 row carries the registered gate, the DC-coupling clause and the 16 kS/s basis", pre_y is not None and "DC-coupled" in pre_y["gate"] and "16kS_8kHz" in str(pre_y["param_marks"]) and "NOT AVAILABLE" in str(pre_y["param_marks"]))
    rcy = git("log", "--format=%H", "-S", '"id": "Y0"', "--", "results/s13/prereg13.jsonl").split()[-1]
    finy = git("show", "--name-only", "--format=", rcy).split()
    chk("Y0 registration commit contains PLAN + prereg and no Y0 code, result or BOM_Y0", "PLAN_xreader.md" in finy and not any(("y0_" in f.lower() or "bom_y0" in f.lower()) for f in finy), rcy[:8])
    Y = json.load(open(RESXR / "y0_bom.json"))
    def tot(lines):
        return {k: sum(l["qty"] * l[k] for l in lines) for k in ("low", "point", "high")}, sum(l["qty"] * l["point"] for l in lines if l["mark"] == "MEASURED")
    okt = True
    for cls in ("sin", "protein"):
        t, mp = tot(Y["paths"][cls]["lines"])
        okt &= all(abs(t[k] - Y["paths"][cls]["totals"][k]) < 1e-6 for k in t) and abs(mp - Y["paths"][cls]["totals"]["measured_point"]) < 1e-6
    chk("Y0 path totals recomputed from the stored lines (independent sum)", okt)
    ts, tp = tot(Y["paths"]["sin"]["lines"])[0], tot(Y["paths"]["protein"]["lines"])[0]
    chk("Y0 delta = PROTEIN - SiN at low, point and high", all(abs((tp[k] - ts[k]) - Y["delta"][k]) < 1e-6 for k in ts))
    chk("Y0 every line carries a mark in {MEASURED, ASSUMED, NOT AVAILABLE}", all(l["mark"] in ("MEASURED", "ASSUMED", "NOT AVAILABLE") for c in ("sin", "protein") for l in Y["paths"][c]["lines"]))
    meas = [l for c in ("sin", "protein") for l in Y["paths"][c]["lines"] if l["mark"] == "MEASURED"]
    chk("Y0 every MEASURED line cites a URL and a read date", len(meas) >= 2 and all("http" in l["src"] and "read 2026-11-28" in l["src"] for l in meas), f"{len(meas)} lines")
    chk("Y0 low <= point <= high on every line", all(l["low"] <= l["point"] <= l["high"] for c in ("sin", "protein") for l in Y["paths"][c]["lines"]))
    chk("Y0 lines 7 and 8 are no longer priced $0 'owned': both paths carry a front end and a DAQ row", all(any(l["id"].startswith(("s7", "p7")) for l in Y["paths"][c]["lines"]) and any(l["id"] == "daq" for l in Y["paths"][c]["lines"]) for c in ("sin", "protein")))
    chk("Y0 original total recorded as 455 and both new totals exceed it", Y["original_total"] == 455 and ts["point"] > 455 and tp["point"] > ts["point"])
    c50 = (ROOT / "src/s13/cell50.py").read_text(encoding="utf-8")
    chk("Y0 passing-cell acquisition: SOLID_STATE f_sample 16000 and protein_pore_kw inherits it", re.search(r'SOLID_STATE = \{.*?"f_sample": 16000\.0', c50, flags=re.S) is not None and 'SOLID_STATE["f_sample"] if f_sample is None' in c50 and Y["fs_req"] == 16000.0)
    badq = 0
    for cls in ("sin", "protein"):
        mn = Y["model"][cls]["min_total_pA"]; io = Y["model"][cls]["i_open_pA"]
        badq += abs(min(r["total_pA"] for r in Y["model"][cls]["rows"]) - mn) > 1e-9
        for c in Y["paths"][cls]["daq_all"]:
            e = c["eval"]; lim = math.sqrt(1.05 ** 2 - 1) * mn
            badq += abs(e["limit_pA"] - lim) > 1e-9 or abs(e["span_I_pA"] - 4 * io) > 1e-6
            if e["adc_noise_pA"] is not None and e["noise_basis"] == "ideal q/sqrt(12)":
                bits = int(re.search(r"(\d+)-bit", c["name"]).group(1))
                badq += abs(e["adc_noise_pA"] - 4 * io / 2 ** bits / math.sqrt(12)) > 1e-9
            if e["adc_noise_pA"] is not None:
                badq += (e["adc_noise_pA"] <= lim) != e["c_quant"]
    chk("Y0 DAQ noise limit (<=5% in quadrature), full scale (+-2x open current) and quantisation noise recomputed", badq == 0)
    v_ok = True
    for cls in ("sin", "protein"):
        for c in Y["paths"][cls]["daq_all"]:
            e = c["eval"]
            if not e["b_dc"]:
                exp = "FAILS (b: AC-coupled)"
            elif e["c_quant"] is None:
                exp = "UNDETERMINED (c: noise spec unreadable); a, b, d met"
            else:
                exp = "MEETS" if (e["a_fs"] and e["c_quant"]) else None
            v_ok &= (exp is not None and e["verdict"] == exp) or (exp is None and e["verdict"].startswith("FAILS"))
    chk("Y0 DAQ verdicts recomputed from the four clauses", v_ok)
    gen = [c for c in Y["paths"]["sin"]["daq_all"] if c["name"].startswith("generic")][0]
    chk("Y0 a generic AC-coupled audio ADC FAILS on DC coupling although it meets the sample rate", gen["eval"]["a_fs"] and not gen["eval"]["b_dc"] and gen["eval"]["verdict"].startswith("FAILS (b"))
    chk("Y0 ADS1256 numbers carried from the datasheet text read (10.728 uV rms noise; -3 dB 6106 Hz at 30 kSPS)", any(c["name"].startswith("Waveshare") and "10.728" in c["noise_note"] and "6106" in c["noise_note"] for c in Y["paths"]["sin"]["daq_all"]))
    from src.xr import y0_bom
    md_y, q_y = y0_bom.render(Y)
    chk("build/BOM_Y0.md and QUOTE_REQUESTS_Y0.md equal their regeneration from y0_bom.json", (ROOT / "build/BOM_Y0.md").read_text(encoding="utf-8") == md_y and (ROOT / "build/QUOTE_REQUESTS_Y0.md").read_text(encoding="utf-8") == q_y)
    bomt = (ROOT / "build/BOM.md").read_text(encoding="utf-8")
    chk("build/BOM.md carries the erratum, marks lines 7 and 8 NOT OWNED and quotes the corrected totals",
        "ERRATUM (Y0" in bomt and bomt.count("NOT OWNED") >= 2 and f"~${round(Y['headlines']['sin_total']):,}" in bomt and f"~${round(Y['headlines']['protein_total']):,}" in bomt)
    for fn in ("DECISION_PACKAGE_instrument.md", "HANDOFF_COMBINED.md", "build/README.md"):
        chk(f"{fn} points to BOM_Y0 beside the $455", "BOM_Y0" in (ROOT / fn).read_text(encoding="utf-8"))
    chk("Y0 unobtainable quotes are marked NOT AVAILABLE, never given a number", all((q["mark"] == "NOT AVAILABLE") != bool(q.get("price")) for q in Y["other_quotes"]) and sum(q["mark"] == "NOT AVAILABLE" for q in Y["other_quotes"]) == 3)
    for k, v in Y["headlines"].items():
        H["Y0_" + k] = v
    # ---- the prose documents quote what the tables say
    pkg =(ROOT / "DECISION_PACKAGE_instrument.md").read_text(encoding="utf-8")
    need = {"EER": f"{round(H['Q1_OWW-2_N3_eer_ordered'], 3):.3f}", "AUC ordered": f"{round(H['Q1_OWW-2_N3_auc_ordered'], 3):.3f}",
            "AUC dcblind": f"{round(H['Q1_OWW-2_N3_auc_dcblind'], 3):.3f}", "AUC count": f"{round(H['Q1_OWW-2_N3_auc_count'], 3):.3f}",
            "Q2 p25": f"{round(H['Q2_OWW-2_real_dcblind_p25'], 3):.3f}", "Q2 chance": f"{round(H['Q2_OWW-2_chance_p25'], 3):.3f}",
            "Q3 top1": f"{round(H['Q3_MC_top1_dcblind'], 3):.3f}", "cells": f"{len(H['Q1_grid_cells_passing_OWW2'])} of 24", "XR2BM frac": f"{round(H['XR2BM_frac_ok_OWW2'], 3):.3f}", "X1 EER": f"EER {H['X1_OWW-2_N3_eer_ordered_WA']:.3f}", "X1 AUC": f"AUC {H['X1_OWW-2_N3_auc_ordered_WA']:.3f}", "X1 dcblind": f"DC-blind AUC {H['X1_OWW-2_N3_auc_dcblind_WA']:.3f}", "X1 count": f"count-only {H['X1_OWW-2_N3_auc_count']:.3f}", "X1 cells": f"passes in {H['X1_n_cells_WA']} of 24", "X2 K*": f"K*={H['X2_kstar_WA']['5|1.0|0.1']} re-reads", "X2 wall": f"{H['X2_wall']['fork_serial_min_op']:.0f} min", "X2 a* lo": f"{H['X2_a_pos_star']['chance']:.3f}", "X2 a* hi": f"{H['X2_a_pos_star']['0.50']:.3f}", "X3 margin": f"~{H['X3_axopatch_margin_x']}x", "P12 interval": "[0.2776, 0.9882]", "XR2BM sens n": f"{len(json.load(open(RESXR / 'xr2bm_landscape.json'))['results']['OWW-2|A_to_B']['sens'])} other sensitivity"}
    for k, v in need.items():
        chk(f"DECISION_PACKAGE quotes {k} = {v}", v in pkg)
    from src.xr import xr_report
    comb = (ROOT / "HANDOFF_COMBINED.md").read_text(encoding="utf-8")
    m = re.search(r"<!-- XR-BEGIN -->.*?<!-- XR-END -->", comb, flags=re.S)
    H["n_checks"] = len(OK) + len(BAD) + 3
    chk("HANDOFF_COMBINED section 7 equals the regeneration from headlines (run xr_report if this fails)",
        bool(m) and m.group(0) == xr_report.block(H))
    from src.xr import a5_writeup
    a5 = (ROOT / "OBELISK_RESULTS_FOR_REPO.md").read_text(encoding="utf-8")
    chk("OBELISK_RESULTS_FOR_REPO.md equals its regeneration from the primary tables (run a5_writeup if this fails)", a5 == a5_writeup.block())
    chk("A5 write-up states the unbranched counts, both genomes' loop counts, kT totals and the 11.4-13.0 kT branch-point range from the headlines",
        f"**{round(H['2a_OWW-2_ensemble_frac_unbranched']*1000)} of 1000 (OWW-2) and {round(H['2a_OWW-1_ensemble_frac_unbranched']*1000)} of 1000 (OWW-1)" in a5
        and f"{H['2a_OWW-2_total_kT_37C']:.1f}" in a5 and f"{H['2a_OWW-1_total_kT_37C']:.1f}" in a5
        and f"{min(H['XR2BM_branch_points_B_loc']):.1f}-{max(H['XR2BM_branch_points_B_loc']):.1f} kT" in a5
        and f"{H['2a_OWW-2_multiloops']} multiloops and {H['2a_OWW-2_hairpin_loops']} hairpin loops" in a5)
    from src.xr import xr_final
    chk("OBELISK_X_READER.md equals its regeneration from headlines and HANDOFF.md (run xr_final if this fails)",
        (ROOT / "OBELISK_X_READER.md").read_text(encoding="utf-8") == xr_final.block(H, (ROOT / "HANDOFF.md").read_text(encoding="utf-8")))
    ho = (ROOT / "HANDOFF.md").read_text(encoding="utf-8")
    chk("HANDOFF.md section 9 carries this checker's verdict strings", f"Q1 (verification) {H['Q1_verdict']}" in ho and f"Task 2a: {H['2a_verdict']}" in ho)
    json.dump(H, open(RESXR / "headlines.json", "w"), indent=1)
    print(f"\n{len(OK)}/{len(OK) + len(BAD)} checks passed")
    if BAD:
        print("FAILED:", BAD)
        sys.exit(1)


if __name__ == "__main__":
    main()
