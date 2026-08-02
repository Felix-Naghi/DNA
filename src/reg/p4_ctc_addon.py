"""Add the trained CTC decoder to the Part 4 sweep and to RO1, without
re-running the expensive Part 4c genome-scale experiment."""
from __future__ import annotations

import numpy as np

from .common import load_ckpt, log, save_ckpt
from .ctc import train_ctc
from .grid import build_reads
from .p4_decoders import V_LIST, SNRS, _ctc_sweep, min_slowdown


def main():
    p4 = load_ckpt("p4_decoders")
    if not p4 or "sweep" not in p4:
        raise SystemExit("Part 4 has not been run yet -- run src.reg.p4_decoders first.")
    net, dev = train_ctc(tag="v3", n_train=30000, n_val=1200, epochs=140,
                         batch=128, lr=2.5e-3, hidden=128, read_len=120)
    reads, _ = build_reads(8, 200, seed_tag="p4")
    log("  evaluating the CTC net across the Part 4 grid ...")
    p4["sweep"].update(_ctc_sweep(reads, (net, dev)))

    tags = ["threshold", "hmm", "hmm+prior", "ctc"]
    for target in (0.80, 0.90):
        for snr in SNRS:
            for t in tags:
                p4["trade"][f"t{target}|{t}|snr{snr:g}"] = min_slowdown(
                    p4["sweep"], t, snr, target)
    log("\n  base accuracy by decoder (30 kSPS, w=4, braked)")
    for snr in SNRS:
        log(f"  SNR {snr:g}:")
        log(f"  {'decoder':12s} " + " ".join(f"v={v:g}".rjust(8) for v in V_LIST))
        for t in tags:
            cells = [f"{p4['sweep'][f'{t}|v{v:g}|snr{snr:g}']:8.3f}"
                     if f"{t}|v{v:g}|snr{snr:g}" in p4["sweep"] else "       -"
                     for v in V_LIST]
            log(f"  {t:12s} " + " ".join(cells))
    log("\n  min slowdown for 80% / 90% base accuracy")
    for target in (0.80, 0.90):
        for snr in SNRS:
            cells = []
            for t in tags:
                s = p4["trade"].get(f"t{target}|{t}|snr{snr:g}")
                cells.append(f"{t}={'%.0fx' % s if s else 'n/a'}")
            log(f"    target {target:.0%} SNR {snr:g}: " + "  ".join(cells))
    save_ckpt("p4_decoders", p4)

    # ---- RO1 with the CTC decoder ----
    from .p8_outlets import PREREG, ro1
    out = load_ckpt("p8_outlets") or {}
    log("\n--- RO1 (with CTC): PASSIVE BRAKING SUFFICIENCY ---")
    log(f"    GATE (pre-registered): {PREREG['RO1']['gate']}")
    r = ro1(ctc=(net, dev))
    r["prereg"] = PREREG["RO1"]
    out["RO1"] = r
    log(f"    HMM consensus by N: {r['acc_by_N']}")
    if "ctc_acc_by_N" in r:
        log(f"    CTC consensus by N: {r['ctc_acc_by_N']}")
    log(f"    -> {'PASS' if r['passed'] else 'MISS'}")
    save_ckpt("p8_outlets", out)


if __name__ == "__main__":
    main()
