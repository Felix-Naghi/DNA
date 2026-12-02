"""Simulated pore + front end + ADS1256, with KNOWN ground truth. Used by the firmware tests, the decoder validation and the A7 re-check.
The pore current is generated at osr x 30 kHz, filtered by the TRUE ADS1256 sinc5 (sinc5.apply) and decimated to 30 kS/s, exactly the order of the real chain.
Independent of the project's HMM simulator (src/reg) on purpose: same idea as build/analysis/synth.py.
Marks: every default is ASSUMED unless noted. The 2-level barcode alphabet (level = base * (1 +- s_b)) is a CHOSEN simplification of 'designed barcode'."""
from dataclasses import dataclass, field
import numpy as np
import sinc5

FS = sinc5.F_DATA


@dataclass
class SimConfig:
    G_nS: float = 6.1               # 5 nm pore in 30 nm SiN, 1 M KCl (noise_budget: DERIVED)
    V_mV: float = 150.0
    blockade: float = 0.25          # Lee 2014 anchor used throughout the project
    s_b: float = 0.0266             # top of the measured solid-state bracket (project MEASURED bracket 0.0141-0.0266)
    bases_per_s: float = 1.0e3
    n_blocks: int = 8
    k_per_block: int = 5            # 40-mer like synth.py
    dwell_cv: float = 0.75          # live-spec dwell CV (ASSUMED)
    i_white: float = 0.22           # pA/rtHz, effective flat density (noise_budget MID scenario)
    e2e: float = 0.03               # event-to-event scale sd (synth.py)
    gap_s: float = 0.2              # open-pore time between events (A3-2: 200 ms removes the duty-cycle failure)
    osr: int = 16
    pink_amp: float = 0.0           # 1/f noise rms (pA, at |V| = 100 mV, full hi-rate band), 0 = off
    pink_n: float = 2.0             # exponent: amplitude ~ |V|^(n/2), i.e. PSD ~ V^n (multiplicative n = 2)


class SimSession:
    def __init__(self, cfg: SimConfig, seed=1):
        self.cfg, self.rng = cfg, np.random.default_rng(seed)
        self.fs_hi = FS * cfg.osr
        self.i_open = cfg.G_nS * cfg.V_mV
        self.delay = (len(sinc5.kernel(cfg.osr)) - 1) / 2.0 / cfg.osr        # group delay of the filter, in output samples

    def _noise(self, n, V_mV=None):
        c = self.cfg
        V = c.V_mV if V_mV is None else V_mV
        x = self.rng.normal(0.0, c.i_white * np.sqrt(self.fs_hi / 2.0), n)
        if c.pink_amp > 0:
            f = np.fft.rfftfreq(n, 1.0 / self.fs_hi); sp = np.zeros_like(f); sp[1:] = 1 / np.sqrt(f[1:])
            ph = self.rng.normal(0, 1, f.size) + 1j * self.rng.normal(0, 1, f.size)
            p = np.fft.irfft(ph * sp, n); x += c.pink_amp * (abs(V) / 100.0) ** (c.pink_n / 2.0) * p / (p.std() + 1e-12)
        return x

    def event(self, barcode=None):
        """Returns (clean hi-rate level trace, truth dict)."""
        c, r = self.cfg, self.rng
        if barcode is None:
            barcode = r.integers(0, 2, c.n_blocks)
        base = self.i_open * (1 - c.blockade) * (1 + r.normal(0, c.e2e))
        shape = 1.0 / c.dwell_cv ** 2
        segs, bounds, levels = [], [], []
        t_hi = 0
        for b in barcode:
            dwell = r.gamma(shape * c.k_per_block, 1.0 / (c.bases_per_s * shape), 1).sum()      # sum of k gamma dwells (same CV per base)
            n = max(1, int(round(dwell * self.fs_hi)))
            lvl = base * (1 + c.s_b * (1 if b else -1))
            segs.append(np.full(n, lvl)); bounds.append((t_hi, t_hi + n)); levels.append(lvl); t_hi += n
        truth = dict(barcode=[int(b) for b in barcode], levels_pA=levels, bounds_hi=bounds, base_pA=base, dur_s=t_hi / self.fs_hi)
        return np.concatenate(segs), truth

    def trace(self, n_events, barcodes=None, lead_s=0.3, return_hi=False):
        """Open-pore lead, then n_events separated by gap_s. Returns x30k (float32 pA), events truth with out-sample indices."""
        c = self.cfg
        parts, evs = [], []
        pos = 0
        n0 = int(lead_s * self.fs_hi); parts.append(np.full(n0, self.i_open)); pos += n0
        for i in range(n_events):
            lv, tr = self.event(None if barcodes is None else barcodes[i])
            parts.append(lv)
            tr["start_hi"] = pos; tr["end_hi"] = pos + len(lv)
            tr["bounds_out"] = [((pos + a) / c.osr + self.delay, (pos + b) / c.osr + self.delay) for a, b in tr["bounds_hi"]]
            tr["start_out"] = (pos) / c.osr + self.delay; tr["end_out"] = (pos + len(lv)) / c.osr + self.delay
            pos += len(lv); evs.append(tr)
            g = int(self.rng.exponential(c.gap_s) * self.fs_hi) + int(0.05 * self.fs_hi)
            parts.append(np.full(g, self.i_open)); pos += g
        clean = np.concatenate(parts)
        x = clean + self._noise(len(clean))
        y = sinc5.apply(x, c.osr)
        if return_hi:
            return y.astype(np.float32), evs, x
        return y.astype(np.float32), evs

    def open_record(self, secs, V_mV=None, sealed=False):
        c = self.cfg
        n = int(secs * self.fs_hi)
        i0 = 0.0 if sealed else self.cfg.G_nS * (V_mV if V_mV is not None else c.V_mV)
        x = i0 + self._noise(n, 0.0 if sealed else (V_mV if V_mV is not None else c.V_mV))
        return sinc5.apply(x, c.osr).astype(np.float32)
