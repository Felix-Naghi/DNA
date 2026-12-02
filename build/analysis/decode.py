"""B4 decoder: raw trace -> events -> levels -> calls, with the NO-CALL rule as code.

    from decode import decode_trace
    res = decode_trace(x, fs, n_symbols=8)

Pipeline (every threshold is a named, CHOSEN parameter in Params; all are printed in the output):
  1. EVENTS   build/firmware/detect.OnlineEventDetector (the same detector the acquisition host runs): 15-40 % blockade, hysteresis, 8-sample minimum.
  2. NOISE    sigma and the autocorrelation inflation kappa = 1 + 2 sum_k rho_k from the OPEN-POOL samples (outside every event): the ADS1256 sinc5 makes
              the noise correlated over ~5 samples, so a mean of n samples has variance sigma^2 kappa / n, not sigma^2 / n.
  3. LEVELS   binary segmentation of each event's raw samples: split where the mean-change statistic dSSE / (sigma^2 kappa) exceeds `split_thr`,
              minimum segment `min_seg` samples. Output: (start, end, mean, n) per level.
  4. CALLS    two-class barcode alphabet. The event's two class levels are the two ends of its own level distribution (duration-weighted 2-means on the
              segment levels); a segment is H or L by the nearer class; the symbol string of length n_symbols is obtained by allocating symbols to runs of equal class in proportion to duration
              (largest remainder).  A call is made ONLY if it passes the NO-CALL rule below; otherwise the symbol is 'N'.

NO-CALL RULE (code: nocall_reasons). A symbol is 'N' if ANY holds:
  R1 event-level: truncated, flagged noisy, blockade outside [0.15, 0.40], duration outside [dur_lo, dur_hi] seconds, or it overlaps an acquisition gap;
  R2 record-level: the resolvability test fails: median segment separation Delta / (sigma sqrt(kappa / n_med)) < `res_min` (the pore does not resolve the two classes at this
     noise and dwell: say so instead of calling coin flips);
  R3 segment-level: the segment has fewer than `n_min` samples, or its distance from the decision threshold (midpoint of the class levels), in standard errors, is below `z_min`
     (the level sits too close to the decision threshold, the midpoint of the two class levels), or the two class levels of the event are closer than `sep_min` standard errors (one-class event: nothing to decide);
  R4 symbol-level: the symbol was allocated by time proportion to a run whose length rounds to 0 or whose allocation is ambiguous (fractional part within 0.2 of 0.5).
`decode_trace` returns, for every event, the symbol string, the reasons, and the per-segment levels, so every N can be audited.
C1 (coarse detection of a known circular RNA) is wired in ONLY if it survived its registered gate: the hook `detector_hook` (default None) receives each event's
level trace; see build/DECODER.md for the status. It is None because C1's status is recorded there."""
import sys
from dataclasses import dataclass, asdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "firmware"))
from detect import OnlineEventDetector     # noqa: E402


@dataclass
class Params:
    split_thr: float = 12.0        # CHOSEN: dSSE / (sigma^2 kappa) needed to accept a split (about 3.5 sigma on a mean change)
    min_seg: int = 6               # samples
    n_min: int = 8                 # R3 minimum samples for a call
    z_min: float = 2.5             # R3 distance to the nearer class level, standard errors
    sep_min: float = 3.0           # R3 minimum class separation of the event, standard errors of a median segment
    res_min: float = 2.0           # R2 record-level resolvability
    dur_lo: float = 0.003          # R1 s
    dur_hi: float = 5.0            # R1 s
    lo: float = 0.15
    hi: float = 0.40
    frac_ambig: float = 0.2
    edge_trim: int = 3             # samples dropped at each end of an event (the detector's smoothing lag puts open-pool samples at the edges)


def noise_from_open_pool(x, fs, events, guard=30, maxlag=12):
    """sigma and kappa from the samples outside every event (and a guard around them)."""
    m = np.ones(len(x), bool)
    for e in events:
        m[max(0, e.start - guard):e.end + guard] = False
    y = x[m].astype(np.float64)
    if len(y) < 2000:
        return None, None
    # use contiguous stretches only: detrend by a running median (open-pore drift) then take the autocorrelation inside runs
    k = 301
    c = np.cumsum(np.concatenate([[0.0], y])); loc = (c[k:] - c[:-k]) / k
    yy = y[k // 2:k // 2 + len(loc)] - loc
    sigma = float(1.4826 * np.median(np.abs(yy - np.median(yy))))
    yy = yy - yy.mean()
    var = float(np.mean(yy ** 2))
    rho = np.array([np.mean(yy[:-l] * yy[l:]) / var for l in range(1, maxlag + 1)])
    kappa = float(1.0 + 2.0 * np.sum(np.clip(rho, 0, None)))
    return sigma, kappa


def segment(y, sigma2k, split_thr, min_seg):
    """Binary segmentation of a 1-D array into piecewise-constant pieces. Returns a sorted list of (start, end) half-open."""
    out = []

    def rec(a, b):
        n = b - a
        if n < 2 * min_seg:
            out.append((a, b)); return
        c = np.cumsum(np.concatenate([[0.0], y[a:b]]))
        i = np.arange(min_seg, n - min_seg + 1)
        m1 = c[i] / i; m2 = (c[n] - c[i]) / (n - i)
        stat = (i * (n - i) / n) * (m1 - m2) ** 2
        j = int(np.argmax(stat))
        if stat[j] / sigma2k < split_thr:
            out.append((a, b)); return
        cut = a + int(i[j])
        rec(a, cut); rec(cut, b)
    rec(0, len(y))
    return sorted(out)


def two_means(levels, weights, iters=30):
    lv = np.asarray(levels, float); w = np.asarray(weights, float)
    lo, hi = float(lv.min()), float(lv.max())
    for _ in range(iters):
        a = np.abs(lv - lo) <= np.abs(lv - hi)
        if a.all() or (~a).all():
            break
        lo = float(np.average(lv[a], weights=w[a])); hi = float(np.average(lv[~a], weights=w[~a]))
    return lo, hi


def alloc(durs, n_sym, frac_ambig):
    """Largest-remainder allocation of n_sym symbols to runs in proportion to duration; returns counts and an ambiguity flag per run."""
    d = np.asarray(durs, float); q = d / d.sum() * n_sym
    cnt = np.floor(q).astype(int); rem = n_sym - cnt.sum()
    order = np.argsort(-(q - cnt))
    cnt[order[:rem]] += 1
    amb = np.abs((q - np.floor(q)) - 0.5) < frac_ambig / 2 * 0 + 1e-12      # exact ties only here; the soft test is below
    amb = np.abs((q % 1.0) - 0.5) < frac_ambig
    return cnt, amb, q


def nocall_reasons(ev, sigma, kappa, P: Params, resolvable, gaps=(), noisy=False):
    r = []
    if noisy: r.append("R1:noisy-record")
    if ev.truncated: r.append("R1:truncated")
    if not (P.lo <= ev.blockade <= P.hi): r.append("R1:blockade")
    if not (P.dur_lo <= ev.duration_s <= P.dur_hi): r.append("R1:duration")
    if any(g[0] <= ev.end and g[1] >= ev.start for g in gaps): r.append("R1:gap")
    if not resolvable: r.append("R2:unresolvable")
    return r


def decode_trace(x, fs, n_symbols=8, P: Params = None, gaps=(), detector_hook=None):
    P = P or Params()
    x = np.asarray(x, dtype=np.float64)
    det = OnlineEventDetector(fs, lo=P.lo, hi=P.hi)
    det.feed(x); det.flush()
    events = det.events
    sigma, kappa = noise_from_open_pool(x, fs, events)
    res = dict(params=asdict(P), fs=fs, n_events=len(events), sigma_pA=sigma, kappa=kappa, noisy=bool(det.noisy), baseline_pA=float(det.base) * det.sgn if det.base else None, events=[])
    if sigma is None:
        res["record_verdict"] = "NO-CALL: too little open-pool signal to estimate the noise"
        return res
    s2k = sigma ** 2 * kappa
    segs_all = []
    for e in events:
        a0, b0 = e.start + P.edge_trim, e.end - P.edge_trim
        seg = x[a0:b0] if b0 - a0 >= 2 * P.min_seg else x[e.start:e.end]
        pieces = segment(seg, s2k, P.split_thr, P.min_seg)
        # segments shorter than n_min carry no usable level (transition residue): they are kept out of the class clustering and the run structure
        segs_all.append([(a, b, float(seg[a:b].mean()), b - a) for a, b in pieces if b - a >= P.n_min] or [(a, b, float(seg[a:b].mean()), b - a) for a, b in pieces])
    # R2 record-level resolvability: the class separation of the median event against the standard error of its median segment
    seps, nmeds = [], []
    for sl in segs_all:
        if len(sl) >= 2:
            lv = [s[2] for s in sl]; w = [s[3] for s in sl]
            lo, hi = two_means(lv, w)
            seps.append(hi - lo); nmeds.append(np.median(w))
    if seps:
        se = sigma * np.sqrt(kappa / np.median(nmeds))
        res["resolvability"] = float(np.median(seps) / se)
        resolvable = res["resolvability"] >= P.res_min
    else:
        res["resolvability"] = 0.0; resolvable = False
    for e, sl in zip(events, segs_all):
        off = e.start + (P.edge_trim if (e.end - e.start - 2 * P.edge_trim) >= 2 * P.min_seg else 0)
        rec = dict(start=e.start, end=e.end, duration_s=e.duration_s, blockade=e.blockade, n_levels=len(sl), levels=[dict(start=off + a, end=off + b, mean=m, n=n) for a, b, m, n in sl])
        reasons = nocall_reasons(e, sigma, kappa, P, resolvable, gaps, noisy=bool(det.noisy))
        lv = np.array([s[2] for s in sl]); nn = np.array([s[3] for s in sl], float)
        lo, hi = two_means(lv, nn) if len(sl) >= 2 else (lv[0], lv[0])
        se_med = sigma * np.sqrt(kappa / max(np.median(nn), 1.0))
        if hi - lo < P.sep_min * se_med:
            reasons.append("R3:one-class event")
        cls = np.where(np.abs(lv - hi) < np.abs(lv - lo), "H", "L")
        z = np.abs(lv - 0.5 * (lo + hi)) / (sigma * np.sqrt(kappa / nn))      # distance from the decision threshold (midpoint), in standard errors
        # merge adjacent equal-class segments into runs
        runs = []
        for c, zz, n_, s_ in zip(cls, z, nn, sl):
            if runs and runs[-1]["c"] == c:
                runs[-1]["n"] += n_; runs[-1]["z"] = min(runs[-1]["z"], zz); runs[-1]["segs"] += 1
            else:
                runs.append(dict(c=c, n=n_, z=float(zz), segs=1))
        syms = ""
        why_sym = []
        if runs and not any(r_.startswith("R1") or r_.startswith("R2") or r_.startswith("R3:one") for r_ in reasons):
            cnt, amb, q = alloc([r_["n"] for r_ in runs], n_symbols, P.frac_ambig)
            for r_, c_, a_ in zip(runs, cnt, amb):
                bad = []
                if r_["n"] < P.n_min: bad.append("R3:short")
                if r_["z"] < P.z_min: bad.append("R3:between-classes")
                if c_ == 0 or a_: bad.append("R4:allocation")
                syms += (("N" if bad else r_["c"]) * int(max(c_, 0)))
                why_sym += bad
            syms = (syms + "N" * n_symbols)[:n_symbols]
        else:
            syms = "N" * n_symbols
        rec.update(symbols=syms, reasons=sorted(set(reasons + why_sym)), class_levels=[float(lo), float(hi)],
                   hook=detector_hook(rec) if detector_hook else None)
        res["events"].append(rec)
    return res
