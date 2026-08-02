"""M2: open-pore conductance and its linearity in V.

    python fit_conductance.py <record_dir>

Reads every record labelled `open`, fits I = G*V, and reports G in nS, the
linearity R^2, and the L_eff implied by G at an assumed diameter.
"""
import json
import sys
from pathlib import Path

import numpy as np

SIGMA = 10.5          # S/m, 1 M KCl at 25 C  (EXTERNAL EVIDENCE)


def L_from_G(G_nS, d_nm, sigma=SIGMA):
    """Invert the access-corrected cylinder. Returns L in nm (can be < 0 if
    the measured G exceeds the access-limited maximum, which is reported)."""
    d = d_nm * 1e-9
    R = 1e9 / max(G_nS, 1e-12)
    R_acc = 1.0 / (sigma * d)
    return float((R - R_acc) * sigma * np.pi * d ** 2 / 4.0 * 1e9)


def main(d):
    d = Path(d)
    V, I = [], []
    for f in sorted(d.glob("open_*.npz")):
        z = np.load(f, allow_pickle=True)
        V.append(float(z["V_mV"]))
        I.append(float(np.median(z["current_pA"])))
    if len(V) < 3:
        return {"ok": False, "why": f"{len(V)} open records, need 3"}
    V = np.asarray(V)
    I = np.asarray(I)
    G = float(np.sum(V * I) / max(np.sum(V * V), 1e-12))     # pA/mV = nS
    pred = G * V
    ss = float(1.0 - np.sum((I - pred) ** 2)
               / max(np.sum((I - I.mean()) ** 2), 1e-12))
    per = {float(v): float(i / v) for v, i in zip(V, I) if abs(v) > 1e-9}
    return {"ok": True, "conductance_nS": G, "linearity_R2": ss,
            "n_points": len(V),
            "per_point_G_nS": per,
            "G_spread_frac": float((max(per.values()) - min(per.values()))
                                   / max(abs(G), 1e-12)),
            "L_eff_nm_at_d_2p5": L_from_G(G, 2.5),
            "L_eff_nm_at_d_2p0": L_from_G(G, 2.0),
            "the_degeneracy": "conductance alone cannot separate d from L. "
                              "Both inversions are printed; they differ, and "
                              "that difference is the measurement's limit."}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
