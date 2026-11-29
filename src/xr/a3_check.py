"""Checks for A3 (XR8), A3-1, A3-2; called from xr_check.main."""
import json
import numpy as np
from src.xr.xr_common import ROOT, RESXR


def run(chk, H, git, pre):
    p = pre.get("XR8")
    chk("prereg XR8 carries the 5% EXCLUDES rule, the 10 kHz low-pass addition and both K1 readings", p is not None and "<=5%" in p["gate"] and "low-pass" in p["gate"] and "A: >3 nm/frame" in p["gate"] and "B: >=500 fps" in p["gate"])
    rc = git("log", "--format=%H", "-S", '"id": "XR8"', "--", "results/s13/prereg13.jsonl").split()[-1]
    fin = git("show", "--name-only", "--format=", rc).split()
    chk("XR8 registration commit contains PLAN + prereg and no A3 code or result", "PLAN_xreader.md" in fin and not any("a3_" in f for f in fin), rc[:8])
    ra = git("log", "--format=%H", "-S", "A3-1 and A3-2 (2026-11-28, POST HOC", "--", "PLAN_xreader.md").split()[-1]
    fa = git("show", "--name-only", "--format=", ra).split()
    chk("A3-2 amendment commit precedes the 200 ms-gap result (it does not contain a3_m34gap.json)", not any("a3_m34gap" in f for f in fa), ra[:8])
    # determinism: re-run two M1 hypotheses and one K1 hypothesis with the registered seeds
    from src.xr import a3_bench as B
    m1 = json.load(open(RESXR / "a3_m1.json"))
    ok = True
    for hi, hyp in enumerate(("H1a", "H1b", "H1c", "H1d", "H1e")):
        if hyp not in ("H1a", "H1d"):
            continue
        rng = np.random.default_rng(B.SEED + 1000 * hi + 5000)
        nn = np.array([B.m1_session(rng, hyp, 1135.0, 5000.0)[0] for _ in range(200)])
        st = m1["corner_5000Hz"]["hypotheses"][hyp]["n"]
        ok &= abs(np.median(nn) - st["median"]) < 1e-9 and abs(np.percentile(nn, 2.5) - st["lo"]) < 1e-9
    chk("A3 M1 hypotheses H1a and H1d re-simulated with the registered seeds equal the stored distributions", ok)
    k1 = json.load(open(RESXR / "a3_k1.json"))
    rng = np.random.default_rng(B.SEED + 4000 + 3)
    sd = [float(B.k1_record(rng, "Ka", 3.0).std(ddof=1)) for _ in range(200)]
    chk("A3 K1 Ka_3 per-frame sd re-simulated equals the stored median", abs(np.median(sd) - k1["hypotheses"]["Ka_3"]["per_frame_sd_nm"]["median"]) < 1e-9)
    # M3/M4 summaries recomputed from the stored sessions
    S = json.load(open(RESXR / "a3_m34_sessions.json"))["sessions"]
    m34 = json.load(open(RESXR / "a3_m34.json"))
    bad = 0
    for k, v in m34["per_hypothesis"].items():
        x = [r["s_b_est"] for r in S if r["key"] == k and r.get("s_b_est") is not None]
        if v["s_b_est"].get("n"):
            bad += abs(float(np.median(x)) - v["s_b_est"]["median"]) > 1e-12
    chk("A3 M3 s_b medians recomputed from the stored sessions for every hypothesis", bad == 0)
    chk("A3 M3/M4: 100 sessions per hypothesis; the filter is the registered 4-pole Bessel at 10 kHz", all(v["n_sessions"] == 100 for v in m34["per_hypothesis"].values()) and abs(float(B.signal.bessel(4, 10000.0, "low", fs=B.FHI, output="sos", norm="mag")[0][0]) - float(B.SOS[0][0])) < 1e-15)
    # K1 arithmetic
    th = k1["thermal_bead_side_calculation"]["rows"]
    kT = 4.114; gam = 6 * np.pi * 1e-3 * 0.5e-6
    ok = True
    for r in th:
        s = np.sqrt(kT * r["L_um"] * 1000.0 / r["F_pN"]); tau = gam * r["L_um"] * 1e-6 / (r["F_pN"] * 1e-12)
        ok &= abs(s - r["sigma_th_nm"]) < 1e-9 and abs(2 * tau * (s / 0.5) ** 2 - r["seconds_to_average_to_0p5nm"]) < 1e-9
    chk("A3 K1 thermal-bead side calculation recomputed (sigma_th = sqrt(kT L/F), T = 2 tau (sigma_th/0.5 nm)^2)", ok)
    cells = [0.5, 0.5, 1.0, 1.0, 0.5, 0.5, 0.5]
    ok = all(r["idealised_cells_excluded"] == sum(r["sigma_z_nm"] / r["c_nm_per_base"] > c for c in cells) for r in k1["consequence_table"])
    chk("A3 K1 consequence table: cells excluded recomputed from the seven registered cell sigmas", ok)
    row3 = [r for r in k1["consequence_table"] if r["c_nm_per_base"] == 1.0 and r["sigma_z_nm"] == 3.0][0]
    chk("A3 K1 at c = 1 nm the 3 nm threshold excludes all seven idealised cells and the A2 survivor box (registered claim)", row3["idealised_cells_excluded"] == 7 and row3["A2_survivor_box_excluded"] and row3["reading_A"] == "PASS")
    from src.xr import a3_report
    chk("BENCH_PREDICTIONS.md equals its regeneration from the a3_*.json files (run a3_report if this fails)", (ROOT / "BENCH_PREDICTIONS.md").read_text(encoding="utf-8") == a3_report.block())
    ctl = json.load(open(RESXR / "a3_m1_control.json"))
    H["A3_m1_n_by_record_s"] = {k: round(v["mean"], 3) for k, v in ctl.items()}
    H["A3_m1_registered_control_inside_of_10"] = m1["control_file_level"]["n_inside"]
    ph = m34["per_hypothesis"]
    H["A3_m4_bps_ratio_at_sb0.10_0.15_v1e4"] = [round(ph["sb0.1_v10000"]["bases_per_s_est"]["median"] / 1e4, 2), round(ph["sb0.15_v10000"]["bases_per_s_est"]["median"] / 1e4, 2)]
    H["A3_m3_reads_for_true_0.15_at_1e4_1e5"] = [round(ph["sb0.15_v10000"]["s_b_est"]["median"], 4), round(ph["sb0.15_v100000"]["s_b_est"]["median"], 4)]
