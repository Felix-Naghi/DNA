"""A8 (XR12): verification EER of N1 by shift size. Registered before this ran. Usage: python -m src.xr.a8_n1"""
import json, time
import numpy as np
from multiprocessing import Pool
from src.xr import a1_protein as A
from src.xr.a6_a7 import sn_spec
from src.xr.xr_common import RESXR, auc_eer

BINS = [(10, 30), (30, 60), (60, 120), (120, 250), (250, 507)]
N = 480


def run(name, spec, seed0):
    jobs = [dict(spec=spec, c=20, trial=i, seed=seed0 + i) for i in range(N)]
    with Pool(A.WORKERS, initializer=A._initv) as pool:
        res = pool.map(A._vtrial, jobs, chunksize=2)
    pos = np.array([r["pos"] for r in res]); n1 = np.array([r["N1"] for r in res]); d = np.abs(np.array([r["d"] for r in res]))
    out = dict(name=name, n=N, pos_min=float(pos.min()), pos_mean=float(pos.mean()), bins=[])
    for lo, hi in BINS:
        m = (d >= lo) & (d < hi)
        a, e = auc_eer(pos, n1[m]) if m.sum() >= 5 else (None, None)
        out["bins"].append(dict(lo=lo, hi=hi, n=int(m.sum()), eer=e, auc=a, a_neg=float(n1[m].mean()) if m.any() else None, frac_gt_0p9=float((n1[m] > 0.9).mean()) if m.any() else None))
    m = d >= 120
    out["eer_ge120"] = auc_eer(pos, n1[m])[1]
    out["raw"] = dict(pos=pos.tolist(), N1=n1.tolist(), d=d.tolist())
    print(name, [(b["lo"], b["n"], None if b["eer"] is None else round(b["eer"], 3), round(b["frac_gt_0p9"], 3)) for b in out["bins"]], "EER>=120", round(out["eer_ge120"], 4), flush=True)
    return out


def main():
    res = [run("protein_amp0.0023_sb0.15_live_c20", A.spec_for(0.0023, 0.15, "motor_live_spec"), 61_000_000),
           run("SiN_HIGH_sb0.0266_c20", sn_spec(0.0266), 62_000_000)]
    near = all(r["eer_ge120"] is not None and r["eer_ge120"] <= 0.05 for r in res)
    json.dump(dict(results=res, verdict="NEAR-SHIFT EFFECT" if near else "STATISTIC IS THE LIMIT"), open(RESXR / "a8_n1.json", "w"))
    print("verdict", "NEAR-SHIFT EFFECT" if near else "STATISTIC IS THE LIMIT")


if __name__ == "__main__":
    main()
