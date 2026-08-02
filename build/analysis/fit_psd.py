"""M1: noise PSD vs bias. Fits S_I = A/f^beta + B per bias, then A ~ V^n.

    python fit_psd.py <record_dir>

The sealed-chip records at each bias are subtracted as the control. Without
them this script reports the amplifier, not the pore.
"""
import json
import sys
from pathlib import Path

import numpy as np


def welch(x, fs, nper=None):
    """Welch PSD. The segment length is fs/10 rather than fs: a 1 s record at
    fs = 1e5 gives ONE segment at nper = fs, and a one-segment periodogram has
    100% variance per bin, which is what makes an exponent fit meaningless."""
    n = int(nper or max(256, fs // 10))
    if x.shape[0] < n:
        n = max(256, x.shape[0] // 2)
    step = n // 2
    w = np.hanning(n)
    segs = [x[i:i + n] * w for i in range(0, x.shape[0] - n + 1, step)]
    if not segs:
        return np.zeros(0), np.zeros(0)
    P = np.mean([np.abs(np.fft.rfft(s)) ** 2 for s in segs], axis=0)
    P *= 2.0 / (fs * np.sum(w ** 2))
    return np.fft.rfftfreq(n, 1.0 / fs), P


def fit_one(f, P, fmin=20.0, fmax=2000.0):
    """S = A/f^beta + B.

    The white floor B is estimated from the TOP of the spectrum (above 30% of
    Nyquist), where 1/f is negligible, and NOT from the top of the fit band --
    at 2 kHz the 1/f term is still the dominant one, so subtracting a floor
    measured there removes the signal being fitted.
    """
    fny = float(f[-1]) if f.shape[0] else 1.0
    hi = f > 0.30 * fny
    B = float(np.median(P[hi])) if hi.sum() >= 8 else 0.0
    m = (f >= fmin) & (f <= fmax) & np.isfinite(P) & ((P - B) > 0)
    if m.sum() < 8:
        m = (f >= fmin) & (f <= fmax) & np.isfinite(P) & (P > 0)
        B = 0.0
        if m.sum() < 8:
            return None
    y = P[m] - B
    A_, beta = np.polyfit(np.log(f[m]), np.log(y), 1)[::-1]
    return {"A": float(np.exp(A_)), "beta": float(-beta), "B": float(B)}


def main(d):
    d = Path(d)
    rows = []
    for f in sorted(d.glob("open_*.npz")):
        z = np.load(f, allow_pickle=True)
        V = float(z["V_mV"])
        fs = float(z["fs_Hz"])
        fr, P = welch(np.asarray(z["current_pA"], dtype=np.float64), fs)
        sealed = d / f.name.replace("open_", "sealed_")
        Ps = None
        if sealed.exists():
            zs = np.load(sealed, allow_pickle=True)
            _frs, Ps = welch(np.asarray(zs["current_pA"], dtype=np.float64),
                             float(zs["fs_Hz"]))
        Pc = P - Ps if (Ps is not None and Ps.shape == P.shape) else P
        fit = fit_one(fr, Pc)
        if fit:
            rows.append({"V_mV": V, "control_subtracted": Ps is not None,
                         **fit})
    if len(rows) < 3:
        return {"ok": False, "why": f"{len(rows)} usable bias points"}
    V = np.array([abs(r["V_mV"]) for r in rows])
    A = np.array([r["A"] for r in rows])
    ok = (V > 0) & (A > 0)
    n, _c = np.polyfit(np.log(V[ok]), np.log(A[ok]), 1)
    return {"ok": True, "noise_exponent_n": float(n),
            "mean_beta": float(np.mean([r["beta"] for r in rows])),
            "n_bias_points": len(rows),
            "control_subtracted_everywhere": all(r["control_subtracted"]
                                                 for r in rows),
            "verdict": ("MULTIPLICATIVE (n=2, ledger confirmed)"
                        if abs(n - 2.0) <= 0.3 else
                        "ADDITIVE (n=0, every accuracy curve needs re-measuring)"
                        if abs(n) <= 0.3 else
                        f"MIXED (n={n:.2f}); carry the fitted n as MEASURED"),
            "rows": rows}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
