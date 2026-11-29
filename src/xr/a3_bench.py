"""A3 (PLAN_xreader.md QUEUE 3, row XR8): predicted bench-measurement distributions per hypothesis, through the project's own analysis code.
Registered before this code ran. Usage: python -m src.xr.a3_bench m1|m34|k1
"""
import json, sys, time, tempfile, shutil
from pathlib import Path
import numpy as np
from scipy import signal
from multiprocessing import Pool
from src.xr.xr_common import ROOT, RESXR

sys.path.insert(0, str(ROOT / "build" / "analysis"))
import fit_psd, fit_levels, fit_dwell, synth  # noqa: E402

SEED = 20261129
FS = 100_000.0
EXCL = 0.05          # CHOSEN: EXCLUDES iff best-threshold misclassification <= 5%


def best_threshold_err(a, b):
    """Balanced misclassification of the best single threshold between two 1-D samples (either orientation)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < 5 or len(b) < 5:
        return 0.5
    allv = np.unique(np.concatenate([a, b]))
    thr = np.concatenate([[allv[0] - 1], (allv[:-1] + allv[1:]) / 2, [allv[-1] + 1]])
    fa = np.searchsorted(np.sort(a), thr, side="right") / len(a)      # a <= thr
    fb = np.searchsorted(np.sort(b), thr, side="right") / len(b)
    err = 0.5 * (fa + (1 - fb))                                       # call a below thr, b above
    return float(min(err.min(), (1 - err).min()))


def matrix(samples):
    keys = list(samples)
    M = {}
    for i, x in enumerate(keys):
        for y in keys[i + 1:]:
            e = best_threshold_err(samples[x], samples[y])
            M[f"{x} | {y}"] = dict(misclass=round(e, 4), verdict="EXCLUDES" if e <= EXCL else "CANNOT")
    return M


def q(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return dict(n=int(len(x)), median=float(np.median(x)), lo=float(np.percentile(x, 2.5)), hi=float(np.percentile(x, 97.5))) if len(x) else dict(n=0)


# ------------------------------------------------------------------ M1
def m1_spectrum(hyp, V, corner_hz, f):
    W = synth.I_WHITE ** 2
    a100 = W * corner_hz
    v = abs(V) / 100.0
    A = dict(H1a=a100 * v ** 2, H1b=a100 + 0 * v, H1c=0.5 * a100 * v ** 2 + 0.5 * a100,
             H1d=a100 * v ** 2 + 0.3 * a100, H1e=a100 * v)[hyp]
    S = np.full_like(f, W)
    S[1:] += A / f[1:]
    return S


def m1_session(rng, hyp, K, corner_hz, bias=(25, 50, 75, 100, 125, 150, 175, 200)):
    nper = int(FS // 10)
    f = np.fft.rfftfreq(nper, 1.0 / FS)
    rows = []
    for V in bias:
        for pol in (1, -1):
            Vs = pol * V
            So = m1_spectrum(hyp, Vs, corner_hz, f)
            Ss = np.full_like(f, synth.I_WHITE ** 2)
            Po = So * rng.gamma(K, 1.0 / K, f.shape)
            Ps = Ss * rng.gamma(K, 1.0 / K, f.shape)
            fit = fit_psd.fit_one(f, Po - Ps)
            if fit:
                rows.append((abs(Vs), fit["A"], fit["beta"]))
    Vv = np.array([r[0] for r in rows]); Aa = np.array([r[1] for r in rows]); Bb = np.array([r[2] for r in rows])
    ok = (Vv > 0) & (Aa > 0)
    if ok.sum() < 3:
        return np.nan, np.nan
    n, _ = np.polyfit(np.log(Vv[ok]), np.log(Aa[ok]), 1)
    return float(n), float(np.mean(Bb))


def verdict_n(n):
    return "MULTIPLICATIVE" if abs(n - 2) <= 0.3 else ("ADDITIVE" if abs(n) <= 0.3 else "MIXED")


def run_m1(reps=200):
    out = {}
    Kfull = 1135.0
    for corner in (5000.0, 500.0):
        res = {}
        samples = {}
        for hi, hyp in enumerate(("H1a", "H1b", "H1c", "H1d", "H1e")):
            rng = np.random.default_rng(SEED + 1000 * hi + int(corner))
            r = [m1_session(rng, hyp, Kfull, corner) for _ in range(reps)]
            nn = np.array([x[0] for x in r]); bb = np.array([x[1] for x in r])
            samples[hyp] = nn
            vc = {k: float(np.mean([verdict_n(x) == k for x in nn])) for k in ("MULTIPLICATIVE", "ADDITIVE", "MIXED")}
            res[hyp] = dict(n=q(nn), beta=q(bb), protocol_verdict_fraction=vc)
        out[f"corner_{int(corner)}Hz"] = dict(hypotheses=res, matrix=matrix(samples))
    # control: file-level replicates through synth.py + fit_psd.main, compared with the PSD-level distribution at the same K
    K_file = (int(2 * FS) - int(FS // 10)) / (int(FS // 10) // 2) + 1
    K_file = K_file / 1.056
    rng = np.random.default_rng(SEED + 77)
    ref = np.array([m1_session(rng, "H1a", K_file, 5000.0)[0] for _ in range(400)])
    lo, hi = np.percentile(ref, [0.5, 99.5])
    fns = []
    for i in range(10):
        d = Path(tempfile.mkdtemp(prefix="a3m1_"))
        synth.write_suite(d, seed=SEED + 500 + i)
        fns.append(fit_psd.main(d)["noise_exponent_n"])
        shutil.rmtree(d, ignore_errors=True)
    out["control_file_level"] = dict(K_eff_2s=float(K_file), psd_level_n_99pct=[float(lo), float(hi)], file_level_n=fns,
                                     n_inside=int(sum(lo <= x <= hi for x in fns)), note="synth.py spectrum has a different 1/f amplitude and corner; only n is compared")
    json.dump(out, open(RESXR / "a3_m1.json", "w"), indent=1)
    return out


# ------------------------------------------------------------------ M3 / M4
FHI = 400_000.0
DEC = int(FHI // FS)
SOS = signal.bessel(4, 10_000.0, "low", fs=FHI, output="sos", norm="mag")
G_NS = synth.conductance_nS(2.5, 2.4)
V_MV = 150.0
I_OPEN = G_NS * V_MV
N_BASES = 40


def _filt(x, base):
    zi = signal.sosfilt_zi(SOS) * base
    y, _ = signal.sosfilt(SOS, x, zi=zi)
    return y


def make_record(rng, n_events, s_b, v_bps, homopolymer, blockade=0.25, noise_scale=1.0, bimodal=False, dwell_gsd=1.6, gap_s=0.02):
    """Events at 400 kHz, 4-pole Bessel 10 kHz low-pass, sampled at 100 kHz. Same event model as synth.make_events plus the filter."""
    sd_hi = synth.I_WHITE * np.sqrt(FHI / 2.0) * noise_scale
    gap = int(FHI * gap_s)
    segs = []
    for _ in range(n_events):
        if bimodal and rng.random() < 0.3:
            med, ev_v = 1e-4, None
        else:
            med = N_BASES / v_bps
        dur = float(np.exp(rng.normal(np.log(med), np.log(dwell_gsd))))
        m = max(2, int(round(FHI * dur)))
        base = I_OPEN * (1.0 - blockade) * (1.0 + rng.normal(0, 0.030))
        if homopolymer:
            lvl = np.full(m, base)
        else:
            z = rng.normal(0, 1, N_BASES)
            idx = np.minimum((np.arange(m) * N_BASES) // m, N_BASES - 1)
            lvl = base * (1.0 + s_b * z[idx])
        lead = int(FHI * 0.002)
        x = np.concatenate([np.full(lead, I_OPEN), lvl, np.full(lead + gap, I_OPEN)])
        x = x + rng.normal(0, sd_hi, x.shape)
        y = _filt(x, I_OPEN)
        segs.append(y[::DEC])
    return np.concatenate(segs).astype(np.float32)


def session_files(args):
    key, s_b, v, kind, seed = args
    rng = np.random.default_rng(seed)
    d = Path(tempfile.mkdtemp(prefix="a3m3_"))
    ns_poly, bl_poly = 1.0, 0.25
    if kind == "drift_plus":
        ns_poly = np.sqrt(1.05)
    elif kind == "drift_minus":
        ns_poly = np.sqrt(0.95)
    elif kind == "deeper":
        bl_poly = 0.275
    bim = kind == "bimodal"
    gap_s = 0.2 if kind == "gap200" else 0.02
    n_ev = 100
    xp = make_record(rng, n_ev, s_b, v, True, blockade=bl_poly, noise_scale=ns_poly, bimodal=False, gap_s=gap_s)
    xm = make_record(rng, n_ev, s_b, v, False, blockade=0.25, bimodal=bim, gap_s=gap_s)
    for lab, x in (("polyA", xp), ("mixed", xm)):
        np.savez(d / f"{lab}_V150.npz", current_pA=x, fs_Hz=FS, V_mV=V_MV, label=lab)
    L = fit_levels.main(str(d))
    D = fit_dwell.main(str(d))
    shutil.rmtree(d, ignore_errors=True)
    out = dict(key=key, s_b_true=s_b, v_true=v, kind=kind)
    if L.get("ok"):
        out.update(s_b_est=L["s_b"], verdict=L["verdict"].split(" --")[0], n_mixed=L["n_events_mixed"], n_polyA=L["n_events_polyA"], blockade=L["blockade"])
    else:
        out.update(s_b_est=None, verdict="NO ESTIMATE", n_mixed=L.get("per_label", {}).get("mixed", {}).get("n_events", 0))
    if D.get("ok"):
        out.update(bps_est=D["bases_per_s"], dwell_verdict=D["verdict"].split(" --")[0], n_dwell=D["n_events"], median_dwell=D["median_dwell_s"])
    else:
        out.update(bps_est=None, dwell_verdict="NO EVENTS", n_dwell=D.get("n_events", 0))
    return out


def run_m34(reps=100, procs=5):
    jobs = []
    for sb in (0.0141, 0.0266, 0.06, 0.10, 0.15):
        for v in (1e3, 1e4, 1e5):
            for r in range(reps):
                jobs.append((f"sb{sb}_v{v:g}", sb, v, "plain", SEED + int(sb * 1e5) + int(v) + r))
    for kind in ("drift_plus", "drift_minus", "deeper"):
        for r in range(reps):
            jobs.append((f"H3_{kind}", 0.0266, 1e4, kind, SEED + 9000 + r + {"drift_plus": 0, "drift_minus": 1000, "deeper": 2000}[kind]))
    for r in range(reps):
        jobs.append(("v1e6", 0.0266, 1e6, "plain", SEED + 31000 + r))
        jobs.append(("H4b_bimodal", 0.0266, 1e4, "bimodal", SEED + 32000 + r))
    t0 = time.time(); res = []
    with Pool(procs) as pool:
        for i, r in enumerate(pool.imap_unordered(session_files, jobs, chunksize=2)):
            res.append(r)
            if i % 100 == 0:
                print("m34", i, "/", len(jobs), round(time.time() - t0), "s", flush=True)
    json.dump(dict(reps=reps, sessions=res), open(RESXR / "a3_m34_sessions.json", "w"))
    return summarise_m34(res)


def summarise_m34(res):
    by = {}
    for r in res:
        by.setdefault(r["key"], []).append(r)
    S = {}
    sb_samples = {}; v_samples = {}
    for k, rs in by.items():
        sb = [r["s_b_est"] for r in rs if r.get("s_b_est") is not None]
        bp = [r["bps_est"] for r in rs if r.get("bps_est") is not None]
        verd = {}
        for r in rs:
            verd[r["verdict"]] = verd.get(r["verdict"], 0) + 1
        dv = {}
        for r in rs:
            dv[r["dwell_verdict"]] = dv.get(r["dwell_verdict"], 0) + 1
        S[k] = dict(s_b_true=rs[0]["s_b_true"], v_true=rs[0]["v_true"], kind=rs[0]["kind"], n_sessions=len(rs),
                    s_b_est=q(sb), frac_s_b_no_estimate=1 - len(sb) / len(rs), s_b_verdicts=verd,
                    bases_per_s_est=q(bp), frac_dwell_no_events=1 - len(bp) / len(rs), dwell_verdicts=dv,
                    median_events_detected_mixed=float(np.median([r.get("n_mixed", 0) for r in rs])))
        sb_samples[k] = np.array(sb if sb else [np.nan])
        v_samples[k] = np.array(bp if bp else [np.nan])
    # (s_b, v) pairs the single s_b_est separates, for the plain grid
    plain = {k: v for k, v in sb_samples.items() if k.startswith("sb")}
    M3 = matrix(plain)
    # the registered claim: can M3 exclude s_b >= 0.10 ? split by v
    claims = {}
    for v in (1e3, 1e4, 1e5):
        hi_ = np.concatenate([sb_samples[f"sb{s}_v{v:g}"] for s in (0.10, 0.15)])
        lo_ = np.concatenate([sb_samples[f"sb{s}_v{v:g}"] for s in (0.0141, 0.0266)])
        claims[f"v={v:g}"] = dict(misclass_s_b_ge_0p10_vs_le_0p0266=round(best_threshold_err(lo_, hi_), 4),
                                   verdict="EXCLUDES" if best_threshold_err(lo_, hi_) <= EXCL else "CANNOT",
                                   frac_of_true_s_b_0p15_reading_below_0p10=float(np.mean(sb_samples[f"sb0.15_v{v:g}"] < 0.10)))
    plainv = {f"v{v:g}": np.concatenate([v_samples[f"sb0.0266_v{v:g}"]]) for v in (1e3, 1e4, 1e5)}
    plainv["v1e6"] = v_samples["v1e6"]
    M4 = matrix(plainv)
    out = dict(per_hypothesis=S, M3_matrix_plain_grid=M3, M3_claim_by_speed=claims, M4_matrix=M4)
    json.dump(out, open(RESXR / "a3_m34.json", "w"), indent=1)
    return out


# ------------------------------------------------------------------ K1
def adev(x, taus_ms, fs=1000.0):
    out = {}
    for t in taus_ms:
        m = int(round(t * fs / 1000.0))
        n = len(x) // m
        if n < 3:
            out[t] = np.nan
            continue
        b = x[:n * m].reshape(n, m).mean(1)
        out[t] = float(np.sqrt(0.5 * np.mean(np.diff(b) ** 2)))
    return out


def k1_record(rng, hyp, sw=None, T=60.0, fs=1000.0):
    n = int(T * fs); t = np.arange(n) / fs
    if hyp == "Ka":
        x = rng.normal(0, sw, n)
    elif hyp == "Kb":
        x = rng.normal(0, 1.5, n) + np.cumsum(rng.normal(0, 0.5 * np.sqrt(1 / fs), n))
    else:
        x = rng.normal(0, 1.5, n) + 2.0 * np.sin(2 * np.pi * 50.0 * t + rng.uniform(0, 2 * np.pi))
    return x - x.mean()


def run_k1(reps=200):
    taus = (1, 10, 100, 1000)
    hyps = [("Ka_0.5", "Ka", 0.5), ("Ka_1", "Ka", 1.0), ("Ka_2", "Ka", 2.0), ("Ka_3", "Ka", 3.0), ("Ka_5", "Ka", 5.0), ("Kb_white1.5+drift", "Kb", None), ("Kc_white1.5+50Hz", "Kc", None)]
    res = {}; sd_s = {}; ad_s = {}
    for hi, (name, h, sw) in enumerate(hyps):
        rng = np.random.default_rng(SEED + 4000 + hi)
        sd = []; ad = {t: [] for t in taus}
        for _ in range(reps):
            x = k1_record(rng, h, sw)
            sd.append(float(x.std(ddof=1)))
            a = adev(x, taus)
            for t in taus:
                ad[t].append(a[t])
        sd_s[name] = np.array(sd); ad_s[name] = {t: np.array(v) for t, v in ad.items()}
        res[name] = dict(per_frame_sd_nm=q(sd), adev_nm={str(t): q(ad[t]) for t in taus},
                         reading_A=("KILL" if np.median(sd) > 3.0 else "PASS"), reading_B="PASS (500 fps+; 1 kHz here)",
                         frac_sessions_sd_gt_3nm=float(np.mean(np.array(sd) > 3.0)))
    names = [h[0] for h in hyps]
    mat_sd, mat_both = {}, {}
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            e_sd = best_threshold_err(sd_s[a], sd_s[b])
            e_ad = min(best_threshold_err(ad_s[a][t], ad_s[b][t]) for t in taus)
            # ratio statistic: Allan deviation at 1000 ms over 1 ms (shape, not level)
            ra = ad_s[a][1000] / ad_s[a][1]; rb = ad_s[b][1000] / ad_s[b][1]
            e_rat = best_threshold_err(ra, rb)
            e_both = min(e_sd, e_ad, e_rat)
            mat_sd[f"{a} | {b}"] = dict(misclass=round(e_sd, 4), verdict="EXCLUDES" if e_sd <= EXCL else "CANNOT")
            mat_both[f"{a} | {b}"] = dict(misclass=round(e_both, 4), verdict="EXCLUDES" if e_both <= EXCL else "CANNOT")
    # consequence table (c nm per base ASSUMED)
    cells = [[1, 0.5, 0.0], [1, 0.5, 0.1], [1, 1.0, 0.0], [1, 1.0, 0.1], [3, 0.5, 0.0], [3, 0.5, 0.1], [5, 0.5, 0.0]]
    cons = []
    for c in (0.5, 1.0, 2.0):
        for sz in (0.5, 1.0, 1.5, 2.0, 3.0, 5.0):
            sig = sz / c
            cons.append(dict(c_nm_per_base=c, sigma_z_nm=sz, sigma_model=sig, reading_A=("KILL" if sz > 3.0 else "PASS"),
                             idealised_cells_excluded=int(sum(sig > cl[1] for cl in cells)), of=len(cells),
                             A2_survivor_box_excluded=bool(sig > 1.40), frames_to_average_for_sigma_0p5=float(np.ceil((sig / 0.5) ** 2)) if sig > 0.5 else 1.0))
    # thermal bead noise side calculation (ASSUMED parameters)
    kT = 4.114  # pN nm at 298 K
    gam = 6 * np.pi * 1e-3 * 0.5e-6                    # N s / m, bead radius 0.5 um in water (no wall correction)
    th = []
    for L_um in (1.0, 2.0, 3.0):
        for F in (3.8, 7.5, 15.0):
            sth = np.sqrt(kT * L_um * 1000.0 / F)             # nm
            tau = gam * (L_um * 1e-6) / (F * 1e-12)            # s
            T05 = 2 * tau * (sth / 0.5) ** 2
            th.append(dict(L_um=L_um, F_pN=F, sigma_th_nm=float(sth), tau_c_ms=float(tau * 1e3), corner_Hz=float(1 / (2 * np.pi * tau)), seconds_to_average_to_0p5nm=float(T05)))
    out = dict(hypotheses=res, matrix_per_frame_sd_only=mat_sd, matrix_with_allan_deviation=mat_both, consequence_table=cons, thermal_bead_side_calculation=dict(ASSUMED=True, rows=th))
    json.dump(out, open(RESXR / "a3_k1.json", "w"), indent=1)
    return out


def run_m34gap(reps=100, procs=5):
    jobs = []
    for sb in (0.0141, 0.0266, 0.06, 0.10, 0.15):
        for v in (1e3, 1e4):
            for r in range(reps):
                jobs.append((f"gap200_sb{sb}_v{v:g}", sb, v, "gap200", SEED + 50000 + int(sb * 1e5) + int(v) + r))
    res = []; t0 = time.time()
    with Pool(procs) as pool:
        for i, r in enumerate(pool.imap_unordered(session_files, jobs, chunksize=2)):
            res.append(r)
            if i % 100 == 0:
                print("m34gap", i, "/", len(jobs), round(time.time() - t0), "s", flush=True)
    json.dump(dict(reps=reps, sessions=res), open(RESXR / "a3_m34gap_sessions.json", "w"))
    by = {}
    for r in res:
        by.setdefault(r["key"], []).append(r)
    S = {}
    for k, rs in by.items():
        sb = [r["s_b_est"] for r in rs if r.get("s_b_est") is not None]
        bp = [r["bps_est"] for r in rs if r.get("bps_est") is not None]
        verd = {}
        for r in rs:
            verd[r["verdict"]] = verd.get(r["verdict"], 0) + 1
        S[k] = dict(s_b_true=rs[0]["s_b_true"], v_true=rs[0]["v_true"], n_sessions=len(rs), s_b_est=q(sb), frac_s_b_no_estimate=1 - len(sb) / len(rs), s_b_verdicts=verd,
                    bases_per_s_est=q(bp), frac_dwell_no_events=1 - len(bp) / len(rs), median_events_detected_mixed=float(np.median([r.get("n_mixed", 0) for r in rs])))
    json.dump(S, open(RESXR / "a3_m34gap.json", "w"), indent=1)
    return S


if __name__ == "__main__":
    w = sys.argv[1]
    if w == "m1":
        run_m1()
    elif w == "m34":
        run_m34(reps=int(sys.argv[2]) if len(sys.argv) > 2 else 100)
    elif w == "m34gap":
        run_m34gap()
    elif w == "k1":
        run_k1()
    print("done", w)
