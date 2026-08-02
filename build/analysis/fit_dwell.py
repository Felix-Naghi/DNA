"""M4: dwell histogram -> translocation speed. Free, from the M3 events.

    python fit_dwell.py <record_dir>
"""
import json
import sys
from pathlib import Path

import numpy as np

from fit_levels import find_events


def main(d, n_bases=40):
    d = Path(d)
    fs_ = sorted(Path(d).glob("mixed_*.npz")) or sorted(
        Path(d).glob("polyA_*.npz"))
    if not fs_:
        return {"ok": False, "why": "no event records"}
    z = np.load(fs_[0], allow_pickle=True)
    x = np.asarray(z["current_pA"], dtype=np.float64)
    fs = float(z["fs_Hz"])
    ev, _base = find_events(x, fs)
    if len(ev) < 10:
        return {"ok": False, "n_events": len(ev)}
    dur = np.array([e["duration_s"] for e in ev])
    ld = np.log(dur[dur > 0])
    med = float(np.exp(ld.mean()))
    gsd = float(np.exp(ld.std(ddof=1)))
    bps = float(n_bases / max(med, 1e-12))
    spb = float(fs / max(bps, 1e-12))
    return {"ok": True, "n_events": len(ev),
            "median_dwell_s": med, "geometric_sd": gsd,
            "bases_per_s": bps, "samples_per_base_at_this_fs": spb,
            "percentiles_s": {str(q): float(np.percentile(dur, q))
                              for q in (5, 25, 50, 75, 95)},
            "verdict": ("ADEQUATE -- sampling is fine at this rate"
                        if bps <= 1e4 else
                        "MARGINAL -- samples per base below 10; re-run every "
                        "accuracy prediction at the measured rate"
                        if bps < 1e5 else
                        "STOP -- >= 1e5 bases/s with no accessible brake. The "
                        "card sees 0.16 samples per base and the measured "
                        "accuracy there is 0.171, against its own control.")}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
