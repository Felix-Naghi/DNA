"""The ADS1256's TRUE digital-filter response (datasheet SBAS288K Eq. 2 and Table 12), not a sampling-rate proxy.

fixed filter : sinc^5, decimation 64 on the modulator stream (f_mod = fCLKIN/4 = 1.92 MHz), output fCLKIN/256 = 30 kHz
programmable : moving average of Num_Ave outputs (DRATE 0xF0 -> 1 ... 0xE0 -> 2, 0xD0 -> 4, ...), 1st-order sinc

response(f)    : the datasheet formula
apply(x_hi)    : the same filter in the time domain on a trace sampled at `osr` x 30 kHz (osr = 64 reproduces the chip exactly; osr = 16 is
                 indistinguishable below ~100 kHz), then decimated to 30 kS/s.  This is what the simulation backend and the A7 re-check use.
"""
import math
import numpy as np

FCLK = 7.68e6
F_MOD = FCLK / 4.0
F_DATA = FCLK / 256.0            # 30,000 SPS
DRATE_NUM_AVE = {0xF0: 1, 0xE0: 2, 0xD0: 4, 0xC0: 8, 0xB0: 15, 0xA1: 30, 0x92: 60, 0x82: 300}   # Table 11


def response(f, num_ave=1, fclk=FCLK):
    """|H(f)| = |sinc5(f)| * |averager(f)|  (datasheet Equation 2)."""
    f = np.asarray(f, dtype=float)
    x = np.pi * f / fclk
    with np.errstate(divide="ignore", invalid="ignore"):
        s5 = np.abs(np.sin(256 * x) / (64 * np.sin(4 * x))) ** 5
        av = np.abs(np.sin(256 * num_ave * x) / (num_ave * np.sin(256 * x))) if num_ave > 1 else 1.0
    s5 = np.where(np.isfinite(s5), s5, 1.0)
    if num_ave > 1:
        av = np.where(np.isfinite(av), av, 1.0)
    return s5 * av


def minus3dB(num_ave=1):
    f = np.linspace(1.0, F_DATA / num_ave * 0.9, 200001)
    h = response(f, num_ave)
    return float(f[np.flatnonzero(h < 1 / math.sqrt(2))[0]])


def kernel(osr=16):
    """FIR taps at the oversampled rate (osr samples per output sample): box(osr) convolved 5 times (sinc5), unit DC gain."""
    box = np.ones(osr) / osr
    k = box
    for _ in range(4):
        k = np.convolve(k, box)
    return k


def apply(x_hi, osr=16, num_ave=1):
    """Filter an oversampled trace (fs = osr * 30 kHz) with the sinc5 FIR, decimate by osr; optional averager. Returns the 30 kS/s trace
    (length floor((len - len(kernel)) / osr) + 1). The first output sample is the first full-kernel window."""
    k = kernel(osr)
    y = np.convolve(np.asarray(x_hi, dtype=np.float64), k, mode="valid")[::osr]
    if num_ave > 1:
        y = np.convolve(y, np.ones(num_ave) / num_ave, mode="valid")[::1]
    return y


def fir_response(osr=16, f=None):
    """Frequency response of the FIR above at output-rate frequencies f (Hz), for the check against `response`."""
    k = kernel(osr); fs = osr * F_DATA
    f = np.asarray(f, dtype=float)
    n = np.arange(len(k))
    return np.abs(np.exp(-2j * np.pi * f[:, None] * n[None, :] / fs) @ k)


def noise_equivalent_bw(num_ave=1):
    f = np.linspace(0, F_DATA / 2, 40001)
    return float(np.trapezoid(response(f, num_ave) ** 2, f))


if __name__ == "__main__":
    print("-3 dB (computed from Eq. 2):", round(minus3dB(), 1), "Hz; datasheet Table 12: 6106 Hz")
    for na, ds in ((2, 4807), (4, 3003), (8, 1615)):
        print(f"Num_Ave {na}: {minus3dB(na):.1f} Hz; datasheet {ds}")
    f = np.array([100, 1000, 3000, 6106, 10000, 15000, 24000])
    print("FIR(osr 16) vs Eq. 2 max abs diff:", float(np.max(np.abs(fir_response(16, f) - response(f)))))
    print("noise-equivalent bandwidth:", round(noise_equivalent_bw(), 1), "Hz")
