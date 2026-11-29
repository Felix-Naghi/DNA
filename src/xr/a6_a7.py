"""A6 (XR10) SiN verification simulated and A7 (XR11) ADS1256 filter proxy. Registered in PLAN_xreader.md before this ran.
Usage: python -m src.xr.a6_a7 a6|a7   (resumable; rows in results/xr/a1/ with prefixes sn_ and dn_..._fs*)"""
import json, sys, time
import numpy as np
from multiprocessing import Pool
from src.xr import a1_protein as A
from src.xr.xr_common import auc_eer

SBS = (0.0141, 0.0266)


def sn_spec(sb, f_sample=None):
    ov = {}
    if f_sample:
        ov["f_sample"] = float(f_sample)
    return dict(pore_class="solid_state", s_b=float(sb), override=ov)


def sn_key(sb, c, fs):
    return f"sn_sb{sb:.4f}_c{c}{('_fs%g' % fs) if fs else ''}"


def run_sn(sb, c, fs=None, n_trials=120):
    k = sn_key(sb, c, fs)
    if A.done(k):
        return
    t0 = time.time()
    spec = sn_spec(sb, fs)
    seed0 = 41_000_000 + 1000 * int(round(sb * 1e4)) + 13 * c + (7 if fs else 0)
    jobs = [dict(spec=spec, c=c, trial=i, seed=seed0 + i) for i in range(n_trials)]
    with Pool(A.WORKERS, initializer=A._initv) as pool:
        res = pool.map(A._vtrial, jobs, chunksize=2)
    pos = np.array([r["pos"] for r in res])
    row = dict(key=k, task="sin_verification", s_b=sb, c=int(c), f_sample=fs or 16000.0, n_trials=n_trials, a_pos=float(pos.mean()),
               raw={cls: [float(r[cls]) for r in res] for cls in ("pos", "N1", "N2", "N3")})
    ok = True
    for cls in ("N1", "N2", "N3"):
        neg = np.array([r[cls] for r in res])
        auc, eer = auc_eer(pos, neg)
        row[cls] = dict(a_neg=float(neg.mean()), auc=float(auc), eer=float(eer))
        ok &= eer <= 0.05
    row["pass_eer_le_0.05_all"] = bool(ok); row["secs"] = time.time() - t0
    json.dump(row, open(A.A1DIR / f"{k}.json", "w"))
    print(f"[A6] {k} a_pos {row['a_pos']:.3f} EER {row['N1']['eer']:.3f}/{row['N2']['eer']:.3f}/{row['N3']['eer']:.3f} a_neg(N3) {row['N3']['a_neg']:.3f} pass {ok}", flush=True)


def run_a6():
    for sb in (SBS[1], SBS[0]):
        for c in (1, 5, 20):
            run_sn(sb, c)


def run_a7():
    for amp in (0.0023, 0.020):
        for sb in A.SB:
            for fs in (12212.0, 9614.0):
                A.run_denovo_row(amp, sb, "motor_live_spec", 20, tag=f"fs{fs:g}", override_extra=dict(f_sample=fs))
    for sb in (SBS[1], SBS[0]):
        for fs in (12212.0, 9614.0):
            run_sn(sb, 20, fs)


if __name__ == "__main__":
    {"a6": run_a6, "a7": run_a7}[sys.argv[1]]()
    print("done", sys.argv[1])
