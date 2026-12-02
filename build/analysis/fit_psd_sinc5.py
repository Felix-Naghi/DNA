"""M1 with the ADS1256's true sinc5 response divided out (new file; fit_psd.py is untouched because the A3 tables are regenerated from it).

    python fit_psd_sinc5.py <record_dir>

fit_psd.fit_one was written for a flat-passband record. A trace that has passed through the ADS1256 digital filter has its PSD multiplied by
|H(f)|^2 (datasheet Eq. 2, build/firmware/sinc5.py), so (i) the 'white floor from the top of the spectrum' is read where the filter has already rolled off
and (ii) the 20 Hz-2 kHz power-law fit is tilted by the filter. Without a sealed control (i) is a bias of tens of percent; WITH the control the white term
cancels but the tilt remains. This wrapper deconvolves |H|^2 below `fmax_corr` (|H|^2 > 0.3) and then calls the unchanged fit_one / n-fit.
"""
import json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "firmware"))
import fit_psd                      # noqa: E402
import sinc5                        # noqa: E402


def main(d, fmax_corr=None):
    d = Path(d); rows = []
    for f in sorted(d.glob("open_*.npz")):
        z = np.load(f, allow_pickle=True)
        V, fs = float(z["V_mV"]), float(z["fs_Hz"])
        fr, P = fit_psd.welch(np.asarray(z["current_pA"], dtype=np.float64), fs)
        Ps = None
        sp = d / f.name.replace("open_", "sealed_")
        if sp.exists():
            zs = np.load(sp, allow_pickle=True)
            _f, Ps = fit_psd.welch(np.asarray(zs["current_pA"], dtype=np.float64), float(zs["fs_Hz"]))
        h2 = sinc5.response(fr) ** 2
        keep = h2 > 0.3 if fmax_corr is None else (fr <= fmax_corr)
        Pc = (P - Ps if Ps is not None and Ps.shape == P.shape else P) / np.where(h2 > 1e-9, h2, 1.0)
        fit = fit_psd.fit_one(fr[keep], Pc[keep])
        if fit:
            rows.append({"V_mV": V, "control_subtracted": Ps is not None, **fit})
    if len(rows) < 3:
        return {"ok": False, "why": f"{len(rows)} usable bias points"}
    V = np.array([abs(r["V_mV"]) for r in rows]); A = np.array([r["A"] for r in rows]); ok = (V > 0) & (A > 0)
    n, _ = np.polyfit(np.log(V[ok]), np.log(A[ok]), 1)
    return {"ok": True, "noise_exponent_n": float(n), "mean_beta": float(np.mean([r["beta"] for r in rows])), "n_bias_points": len(rows), "rows": rows,
            "note": "sinc5-corrected (datasheet Eq. 2)"}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
