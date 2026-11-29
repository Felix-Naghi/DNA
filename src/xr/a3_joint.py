"""A3-1 (post hoc): joint reading of (s_b_est, bases/s est) from the existing M3/M4 sessions. Nearest centroid in (log s_b_est, log bps_est), 5-fold CV."""
import json
import numpy as np
from src.xr.xr_common import RESXR


def main():
    S = json.load(open(RESXR / "a3_m34_sessions.json"))["sessions"]
    cls = lambda sb: "LOW" if sb <= 0.0266 else ("MID" if sb < 0.1 else "HIGH")
    rows = [r for r in S if r["kind"] == "plain" and r["v_true"] in (1e4, 1e5) and r.get("s_b_est") and r.get("bps_est") and r["s_b_est"] > 0]
    X = np.array([[np.log(r["s_b_est"]), np.log(r["bps_est"])] for r in rows]); y = np.array([cls(r["s_b_true"]) for r in rows])
    rng = np.random.default_rng(7)
    idx = rng.permutation(len(rows)); folds = np.array_split(idx, 5)
    labs = ["LOW", "MID", "HIGH"]; conf = {a: {b: 0 for b in labs} for a in labs}
    for f in folds:
        tr = np.setdiff1d(idx, f)
        mu = {l: X[tr][y[tr] == l].mean(0) for l in labs}
        sd = X[tr].std(0)
        for i in f:
            p = min(labs, key=lambda l: float((((X[i] - mu[l]) / sd) ** 2).sum()))
            conf[y[i]][p] += 1
    # protocol-verdict view: fraction of HIGH-true sessions whose verdict is REOPEN, by v
    reopen = {}
    for v in (1e4, 1e5):
        for sb in (0.10, 0.15):
            rs = [r for r in S if r["kind"] == "plain" and r["v_true"] == v and r["s_b_true"] == sb and r.get("verdict")]
            reopen[f"s_b={sb} v={v:g}"] = float(np.mean([r["verdict"].startswith("REOPEN") for r in rs]))
    out = dict(n=len(rows), confusion_true_to_predicted=conf, accuracy=float(sum(conf[a][a] for a in labs) / len(rows)),
               high_pore_reopen_fraction=reopen,
               note="v=1e3 sessions are excluded (NO ESTIMATE for low s_b under synth.py's 20 ms gap); classes LOW <=0.0266, MID 0.06, HIGH >=0.10")
    json.dump(out, open(RESXR / "a3_joint.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
