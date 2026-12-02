"""On-the-fly event detection for a DC-coupled trace, chunk by chunk. Same event definition as build/analysis/fit_levels.find_events (15-40 % blockade,
hysteresis, 8-sample minimum) but streaming: the answer must not depend on how the stream is chunked (tested in test_firmware.py).

THRESHOLD RULE (stated, all CHOSEN unless noted):
  smoothing : boxcar of `smooth_us` microseconds (default 100 us = 3 samples at 30 kS/s)
  baseline  : the open-pore level b, an EWMA (time constant tau_s = 1 s) updated ONLY from samples outside events and outside a guard of `guard`
              samples around them; seeded with the median of the first `seed_s` seconds. The sign of the current is taken from the seed.
  enter     : smoothed < b - depth_enter, with depth_enter = max(lo * |b|, nsig * sigma_s)   (lo = 0.15 of the open level; nsig = 5)
  leave     : smoothed > b - 0.6 * depth_enter  (hysteresis)
  accept    : duration >= min_samples (8) and 0.15 <= blockade <= 0.40, where blockade = 1 - mean(event) / b
  sigma_s   : robust sd (1.4826 MAD) of the smoothed baseline samples, tracked with the same EWMA; so the 5 sigma floor protects a noisy record
              from firing on noise while the 15 % rule dominates on a quiet one. A record where 5 sigma_s > 0.15 |b| is flagged NOISY (no
              reliable detection) rather than silently thresholded.
Events are emitted when the trace has left them (so latency = event length + one chunk). Open events at the end of the stream are flushed with flag
'truncated'.  DC coupling is required: with AC coupling a held level decays, 0 % of a 150 ms level survives a 20 Hz corner (39 % at 1 Hz).
"""
from dataclasses import dataclass, field
import numpy as np


@dataclass
class Event:
    start: int
    end: int
    duration_s: float
    mean_pA: float
    sd_pA: float
    blockade: float
    baseline_pA: float
    truncated: bool = False

    def as_dict(self):
        return dict(start=self.start, end=self.end, duration_s=self.duration_s, mean_pA=self.mean_pA, sd_pA=self.sd_pA, blockade=self.blockade,
                    baseline_pA=self.baseline_pA, truncated=self.truncated)


class OnlineEventDetector:
    def __init__(self, fs, lo=0.15, hi=0.40, nsig=5.0, smooth_us=100.0, min_samples=8, tau_s=1.0, seed_s=0.2, guard=8):
        self.fs, self.lo, self.hi, self.nsig, self.min_samples, self.guard = float(fs), lo, hi, nsig, int(min_samples), int(guard)
        self.k = max(1, int(round(fs * smooth_us * 1e-6)))
        self.alpha_chunk_tau = tau_s
        self.seed_n = int(seed_s * fs)
        self.reset()

    def reset(self):
        self.n_seen = 0                  # absolute index of the first sample of the next chunk
        self.tail = np.zeros(0)          # last k-1 raw samples (for the boxcar across chunk boundaries)
        self.seed_buf, self.base, self.sig, self.sgn = [], None, None, 1.0
        self.in_event, self.ev_start, self.ev_buf = False, 0, []
        self.events, self.noisy = [], False
        self._pending = []               # (first index, raw, smoothed) chunks awaiting classification until the baseline is seeded

    # ---- helpers
    def _smooth(self, x):
        z = np.concatenate([self.tail, x])
        if self.k > 1:
            c = np.cumsum(np.concatenate([[0.0], z]))
            s = (c[self.k:] - c[:-self.k]) / self.k              # trailing mean over k samples, valid mode
        else:
            s = z.copy()
        self.tail = z[-(self.k - 1):] if self.k > 1 else np.zeros(0)
        return s                                                  # len(s) == len(x) once the tail is full; shorter on the first chunk

    def feed(self, x):
        """x: float array of raw current samples (pA). Returns the list of Events completed by this chunk."""
        x = np.asarray(x, dtype=np.float64)
        done = []
        base0 = self.n_seen
        s = self._smooth(x)
        off = len(x) - len(s)                                      # first chunk: k-1 samples have no full window yet
        if off:
            s = np.concatenate([np.full(off, np.nan), s])
        self.n_seen += len(x)
        if self.base is None:
            self.seed_buf.append(x)
            have = sum(len(b) for b in self.seed_buf)
            if have < self.seed_n:
                self._pending.append((base0, x, s))
                return done
            seed = np.concatenate(self.seed_buf)
            med = float(np.median(seed))
            self.sgn = 1.0 if med >= 0 else -1.0
            self.base = abs(med)
            ss = self.sgn * np.concatenate([p[2] for p in self._pending] + [s])
            ss = ss[np.isfinite(ss)]
            self.sig = float(1.4826 * np.median(np.abs(ss - np.median(ss))))
            pend = self._pending + []
            self._pending = []
            self.seed_buf = []
            for b0, xx, sm in pend + [(base0, x, s)]:
                done += self._classify(b0, xx, sm)
            return done
        return self._classify(base0, x, s)

    def _classify(self, base0, x, s):
        done = []
        sg = self.sgn
        xs, xr = sg * s, sg * x
        depth = max(self.lo * self.base, self.nsig * self.sig)
        self.noisy = self.nsig * self.sig > self.lo * self.base
        enter_thr, leave_thr = self.base - depth, self.base - 0.6 * depth
        valid = np.isfinite(xs)
        ent = valid & (xs < enter_thr)
        lev = valid & (xs > leave_thr)
        n = len(xs)
        idx = np.arange(n)
        # hysteresis state at each sample: the most recent of {last enter, last leave}; carried state before the chunk
        last_ent = np.maximum.accumulate(np.where(ent, idx, -1))
        last_lev = np.maximum.accumulate(np.where(lev, idx, -1))
        st = last_ent > last_lev
        no_new = (last_ent < 0) & (last_lev < 0)
        st = np.where(no_new, self.in_event, st)
        # state transitions: pad with the carried state, then a +1 in the difference is an event start, a -1 an event end
        d = np.diff(np.concatenate([[int(self.in_event)], st.astype(int)]))
        starts = list(np.flatnonzero(d == 1))
        ends = list(np.flatnonzero(d == -1))
        evs = []
        if self.in_event:
            if ends and (not starts or ends[0] < starts[0]):
                e = ends.pop(0)
                evs.append((self.ev_start, base0 + e, np.concatenate(self.ev_buf + [xr[:e]])))
                self.in_event, self.ev_buf = False, []
            else:
                self.ev_buf.append(xr)                                  # still inside the carried event (no end in this chunk)
        for s0 in starts:
            nxt = [e for e in ends if e > s0]
            if nxt:
                evs.append((base0 + s0, base0 + nxt[0], xr[s0:nxt[0]]))
            else:
                self.in_event, self.ev_start, self.ev_buf = True, base0 + s0, [xr[s0:]]
        # baseline update from samples outside events (and a guard around them)
        outside = valid & ~st
        if self.guard:
            kern = np.ones(2 * self.guard + 1)
            near = np.convolve(st.astype(float), kern)[self.guard:self.guard + n] > 0
            outside &= ~near
        if outside.any():
            a = 1.0 - np.exp(-(outside.sum() / self.fs) / self.alpha_chunk_tau)
            self.base = (1 - a) * self.base + a * float(np.median(xr[outside]))
            sd = float(1.4826 * np.median(np.abs(xs[outside] - np.median(xs[outside]))))
            self.sig = (1 - a) * self.sig + a * sd
        for s0, e0, seg in evs:
            ev = self._make(s0, e0, seg)
            if ev is not None:
                done.append(ev)
        self.events += done
        return done

    def _make(self, s0, e0, seg, truncated=False):
        if e0 - s0 < self.min_samples:
            return None
        m = float(np.mean(seg))
        b = 1.0 - m / self.base
        if not (self.lo <= b <= self.hi):
            return None
        return Event(int(s0), int(e0), (e0 - s0) / self.fs, self.sgn * m, float(np.std(seg)), float(b), self.sgn * self.base, truncated)

    def flush(self):
        """End of stream: emit an event still open, marked truncated."""
        done = []
        if self.in_event and self.ev_buf:
            seg = np.concatenate(self.ev_buf)
            ev = self._make(self.ev_start, self.ev_start + len(seg), seg, truncated=True)
            if ev is not None:
                done.append(ev); self.events.append(ev)
        self.in_event, self.ev_buf = False, []
        return done


def detect_offline(x, fs, **kw):
    """Whole-record convenience: the streaming detector fed in one piece (the streaming and offline answers are the same code)."""
    d = OnlineEventDetector(fs, **kw)
    d.feed(x)
    d.flush()
    return d.events, d.base, d.noisy
