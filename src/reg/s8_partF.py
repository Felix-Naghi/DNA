"""SESSION 8 -- PART F: the updated spec, measured end-to-end.

F1 the cheapest configuration reaching 90% and 95%, as buildable parameters
F2 is cheap nucleotide base resolution achievable, and under what conditions
F3 the falsification list

Nothing here is asserted: each candidate spec is SIMULATED end to end through
session 7's channel with the Part D' decoder and the Part B consensus, at the
exact parameters quoted.

Run:  python -m src.reg.s8_partF
"""
from __future__ import annotations

from multiprocessing import Pool

import numpy as np

from .align import error_profile
from .channel7 import Channel7
from .common import SEED, stable_hash
from .s8_common import log, save_ckpt8, tab
from .s8_grid import build_reads8
from .s8_partB import _reread_job

READ_LEN = 200

# Candidate specs. Pore parameters are ASSUMED (see D4); the motion, rate,
# ADC rate, decoder and re-read count are the design variables.
SPECS = {
    "S1 cheapest plausible": dict(
        f_c=100.0, spread_frac=0.030, i_open=1500.0, i_white=0.060,
        v_bases=1.0e3, f_sample=16.0e3, motion="braked", dwell_cv=0.75,
        note="treated low-capacitance SiN, garage stack; 16 kSPS on an "
             "ADS1256; tuned HMM"),
    "S2 + faster, higher V": dict(
        f_c=100.0, spread_frac=0.030, i_open=1500.0, i_white=0.060,
        v_bases=4.0e3, f_sample=30.0e3, motion="braked", dwell_cv=0.75,
        note="C3's voltage optimum: 4x the throughput at 7.5 samples/base"),
    "S3 protein pore": dict(
        f_c=50.0, spread_frac=0.050, i_open=200.0, i_white=0.050,
        v_bases=425.0, f_sample=4.5e3, motion="braked", dwell_cv=0.75,
        note="ONT-class pore, enzyme replaced by a regularised brake"),
    "S4 untreated SiN": dict(
        f_c=5.0e3, spread_frac=0.020, i_open=1500.0, i_white=0.100,
        v_bases=1.0e3, f_sample=16.0e3, motion="braked", dwell_cv=0.75,
        note="no surface chemistry at all -- the $0 pore"),
    "S5 S1 but CV 1.5": dict(
        f_c=100.0, spread_frac=0.030, i_open=1500.0, i_white=0.060,
        v_bases=1.0e3, f_sample=16.0e3, motion="braked", dwell_cv=1.5,
        note="control: what an unregularised brake costs"),
}

BOM = {
    "SiN chip (TEM window, 20 nm)": 45.0,
    "CBD / bias circuit (op-amp, DAC, relays)": 35.0,
    "TIA front end + guarding + shielded box": 150.0,
    "ADS1256 24-bit ADC board": 25.0,
    "flow cell, tubing, Ag/AgCl electrodes": 40.0,
    "buffers, KCl, lipids, PDMS, ethanol": 60.0,
    "MCU + power (battery)": 30.0,
}


def run(n_mol=8, Ns=(1, 5, 20)):
    log("=" * 78)
    log("SESSION 8 -- PART F: the updated spec, measured end to end")
    log("=" * 78)
    reads, _ = build_reads8(n_mol, READ_LEN, "s8F")
    jobs = []
    for tag, sp in SPECS.items():
        kw = {k: v for k, v in sp.items()
              if k in Channel7.__dataclass_fields__}
        for i, b in enumerate(reads):
            jobs.append((tag, kw, b, max(Ns),
                         SEED + 7919 * i + stable_hash(tag, 9999), list(Ns)))
    log(f"  {len(jobs)} molecules x {max(Ns)} passes")
    with Pool(16) as p:
        rows = p.map(_reread_job, jobs, chunksize=1)

    tbl = []
    for tag, sp in SPECS.items():
        m = [r for r in rows if r["tag"] == tag]
        c = Channel7(**{k: v for k, v in sp.items()
                        if k in Channel7.__dataclass_fields__})
        rec = {"spec": tag, "f_c": c.f_c, "SNR_raw": c.snr(READ_LEN),
               "spb": c.samples_per_base(),
               "kSPS": c.f_sample / 1e3,
               "sigma_lvl_pA": c.sigma_level()}
        for N in Ns:
            rec[f"N={N}"] = float(np.mean([r[f"N{N}"] for r in m]))
        tbl.append(rec)
    cols = ["spec", "f_c", "SNR_raw", "spb", "kSPS", "sigma_lvl_pA"] + \
        [f"N={N}" for N in Ns]
    log("\n" + tab(tbl, cols, [24, 8, 8, 6, 7, 12] + [9] * len(Ns),
                   {"f_c": "%g", "SNR_raw": "%.2f", "spb": "%.1f",
                    "kSPS": "%.1f", "sigma_lvl_pA": "%.1f"} |
                   {f"N={N}": "%.4f" for N in Ns}))
    for tag, sp in SPECS.items():
        log(f"  {tag}: {sp['note']}")

    total = sum(BOM.values())
    log(f"\n-- BOM (ASSUMED prices, one device) --")
    for k, v in BOM.items():
        log(f"    {k:48s} ${v:7.0f}")
    log(f"    {'TOTAL':48s} ${total:7.0f}")
    log(f"    + consumable garage surface-chemistry stack (A5c)      $   180")
    log(f"    = {'ALL-IN':46s} ${total+180:7.0f}")
    save_ckpt8("s8_partF", {"rows": rows, "table": tbl, "bom": BOM,
                            "bom_total": total, "specs":
                            {k: {kk: vv for kk, vv in v.items()}
                             for k, v in SPECS.items()}})
    log("\nsaved -> results/ckpt8/s8_partF.json")
    return tbl


if __name__ == "__main__":
    run()
