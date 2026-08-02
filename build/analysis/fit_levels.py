"""M3: blocked-level histogram -> s_b, with the poly-dA control subtracted.

    python fit_levels.py <record_dir>

    s_b^2 = (sd_mixed^2 - sd_homopolymer^2) / mean_blocked^2

The poly-dA control carries the event-to-event scatter with no sequence
content. Without it this script would report event scatter as contrast, which
is the single easiest way to fake a good pore.
"""
import json
import sys
from pathlib import Path

import numpy as np


def find_events(x, fs, lo=0.15, hi=0.40, min_samples=8, smooth_us=100.0):
    """Blockades between `lo` and `hi` of the open-pore level.

    Three things that are not optional and were each found by a fitter that
    failed its own synthetic ground truth:

      1. SMOOTH FIRST. At 100 kHz an 11 pA RMS white floor crosses any fixed
         threshold hundreds of times inside one event, so an unsmoothed
         detector fragments a 2 ms event into forty 50 us ones and reports a
         translocation rate nearly 40x too fast.
      2. HYSTERESIS. Enter on a deep threshold, leave on a shallow one, so a
         single noisy sample near the boundary does not split an event.
      3. RUN DETECTION BY GAPS, not by edge parity. Parity-based edge pairing
         is wrong whenever the record starts or ends inside an event.
    """
    x = np.asarray(x, dtype=np.float64)
    k = max(1, int(fs * smooth_us * 1e-6))
    xs = (np.convolve(x, np.ones(k) / k, mode="same") if k > 1 else x)
    base = float(np.median(xs))
    sgn = 1.0 if base >= 0 else -1.0
    xs, x = xs * sgn, x * sgn
    base = abs(base)
    if base <= 0:
        return [], base
    enter = base * (1.0 - lo)
    leave = base * (1.0 - 0.6 * lo)
    inev = xs < enter
    idx = np.flatnonzero(inev)
    if idx.size == 0:
        return [], base
    gaps = np.flatnonzero(np.diff(idx) > 1)
    starts = np.r_[idx[0], idx[gaps + 1]]
    ends = np.r_[idx[gaps] + 1, idx[-1] + 1]
    out = []
    for s0, e0 in zip(starts, ends):
        # extend outwards to the shallower `leave` threshold
        while s0 > 0 and xs[s0 - 1] < leave:
            s0 -= 1
        while e0 < xs.shape[0] and xs[e0] < leave:
            e0 += 1
        if e0 - s0 < min_samples:
            continue
        seg = x[s0:e0]
        m = float(seg.mean())
        b = 1.0 - m / base
        if not (lo <= b <= hi):
            continue
        if out and s0 <= out[-1]["end"]:          # merged by the extension
            continue
        out.append({"start": int(s0), "end": int(e0),
                    "duration_s": float((e0 - s0) / fs),
                    "mean_pA": m, "sd_pA": float(seg.std()),
                    "blockade": float(b)})
    return out, base


def main(d):
    d = Path(d)
    res = {}
    for label in ("polyA", "mixed"):
        fs_ = sorted(d.glob(f"{label}_*.npz"))
        if not fs_:
            continue
        z = np.load(fs_[0], allow_pickle=True)
        x = np.asarray(z["current_pA"], dtype=np.float64)
        fs = float(z["fs_Hz"])
        ev, base = find_events(x, fs)
        if len(ev) < 10:
            res[label] = {"ok": False, "n_events": len(ev)}
            continue
        sgn = 1.0 if np.median(x) >= 0 else -1.0
        means = np.array([e["mean_pA"] for e in ev])
        # THE WITHIN-EVENT VARIANCE IS THE ONE THAT CARRIES s_b.
        # The sequence-dependent level changes 40 times INSIDE one event, so
        # the event MEAN averages it away by a factor of sqrt(40) and an
        # estimator built on the spread of event means under-reports s_b by
        # about that factor. Trimming the first and last 10% of each event
        # removes the capture and release transients, which are not sequence.
        wv = []
        for e in ev:
            seg = sgn * x[e["start"]:e["end"]]
            m = max(2, int(0.10 * seg.shape[0]))
            core = seg[m:-m] if seg.shape[0] > 2 * m + 4 else seg
            wv.append(float(core.var(ddof=1)))
        res[label] = {"ok": True, "n_events": len(ev),
                      "open_pore_pA": base,
                      "mean_blocked_pA": float(means.mean()),
                      "sd_of_event_means_pA": float(means.std(ddof=1)),
                      "mean_within_event_var_pA2": float(np.mean(wv)),
                      "blockade": float(np.mean([e["blockade"] for e in ev])),
                      "blockade_sd": float(np.std([e["blockade"]
                                                   for e in ev], ddof=1)),
                      "durations_s": [e["duration_s"] for e in ev]}
    if not (res.get("polyA", {}).get("ok") and res.get("mixed", {}).get("ok")):
        return {"ok": False, "why": "need both a poly-dA control and a mixed "
                                    "template with >= 10 events each",
                "per_label": res}
    vm = res["mixed"]["mean_within_event_var_pA2"]
    vh = res["polyA"]["mean_within_event_var_pA2"]
    mb = res["mixed"]["mean_blocked_pA"]
    var = vm - vh
    s_b = float(np.sqrt(max(var, 0.0)) / max(abs(mb), 1e-12))
    n = min(res["mixed"]["n_events"], res["polyA"]["n_events"])
    rel = float(1.0 / np.sqrt(2.0 * max(n - 1, 1)))
    # the event-to-event term, reported separately: it is NOT s_b, and
    # reporting it as s_b is the single easiest way to fake a good pore
    sm = res["mixed"]["sd_of_event_means_pA"]
    sh = res["polyA"]["sd_of_event_means_pA"]
    e2e = float(np.sqrt(max(sm ** 2 - sh ** 2, 0.0)) / max(abs(mb), 1e-12))
    return {"ok": True, "s_b": s_b,
            "s_b_sem_approx": float(s_b * rel * 2.0),
            "estimator": "within-event variance, poly-dA control subtracted: "
                         "s_b^2 = (var_within_mixed - var_within_polyA) "
                         "/ mean_blocked^2",
            "variance_was_negative": bool(var < 0),
            "event_to_event_term_NOT_s_b": e2e,
            "blockade": res["mixed"]["blockade"],
            "blockade_sd": res["mixed"]["blockade_sd"],
            "n_events_mixed": res["mixed"]["n_events"],
            "n_events_polyA": res["polyA"]["n_events"],
            "verdict": ("SOLID-STATE KILL STANDS -- build the barcode reader"
                        if s_b <= 0.03 else
                        "PARTIAL -- re-run the accuracy surface at this s_b"
                        if s_b < 0.10 else
                        "REOPEN EVERYTHING -- s_b >= 0.10 is 3.8x the highest "
                        "bench-measured solid-state endpoint"),
            "per_label": {k: {kk: vv for kk, vv in v.items()
                              if kk != "durations_s"}
                          for k, v in res.items()}}


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
