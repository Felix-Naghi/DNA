"""Assemble results/metrics8.json from the ckpt8 checkpoints.

Nothing here recomputes anything: it collects the numbers already measured by
the part scripts into one machine-readable file, alongside the environment and
the ASSUMPTIONS ledger.
"""
from __future__ import annotations

import json

from .s8_common import CKPT8, METRICS8, env_info8, log

PARTS = {
    "partV": "s8_partV",
    "part0": "s8_part0",
    "dprime": "s8_dprime",
    "a5": "s8_a5",
    "partB": "s8_partB",
    "partC": "s8_partC",
    "ctc": "s8_ctc",
    "partF": "s8_partF",
}

ASSUMPTIONS = {
    "ONT anchors (Part V)": {
        "values": "translocation 400-450 b/s; 4-5 kSPS; f_c 10-100 Hz; "
                  "I_open 150-250 pA; k-mer level std 8-12 pA; i_w 0.04-0.07 "
                  "pA/rtHz; w 4-6; real simplex accuracy 0.95-0.99",
        "provenance": "ASSUMED, from memory, not read from a datasheet or "
                      "paper during this session",
        "depends_on_it": "the SIZE of the Part V gap (+0.29). NOT the "
                         "decomposition: perfect clock beats the iid HMM by "
                         "0.24-0.40 at every point in the anchor box."},
    "pore parameter table (Part D4)": {
        "values": "f_c, spread_frac, i_white and I_open for 6 pore types",
        "provenance": "ASSUMED",
        "depends_on_it": "which pore type wins in D4, and therefore the "
                         "recommended pore in Part F. The most load-bearing "
                         "single number is f_c = 100 Hz for a treated "
                         "low-capacitance SiN pore."},
    "A5 route table": {
        "values": "f_c reduction factor, SNR factor and USD for 9 "
                  "interventions",
        "provenance": "ASSUMED",
        "depends_on_it": "every dollar figure in A5c and A5d. The measured "
                         "accuracy GRADIENTS are unaffected."},
    "A5 de-rating exponent GAMMA = 0.5": {
        "values": "combined f_c reduction = (product of factors) ** 0.5",
        "provenance": "ASSUMED -- a guess about mechanism overlap",
        "depends_on_it": "the garage stack's end point (139 Hz de-rated vs "
                         "4 Hz naive) and hence whether $180 of chemistry "
                         "reaches f_c <= 300 Hz."},
    "C3 voltage scaling": {
        "values": "v ~ V and dwell CV ~ 1/sqrt(V)",
        "provenance": "ASSUMED",
        "depends_on_it": "the C3 conclusion that the joint optimum sits at "
                         "v ~ 4000 b/s rather than 1000. The underlying "
                         "measured statement -- 'target dwell CV ~ 0.75' -- "
                         "does not depend on it."},
    "C4 drag scaling": {
        "values": "v ~ 1/L and dwell CV ~ 1/sqrt(L)",
        "provenance": "ASSUMED",
        "depends_on_it": "the C4 optimum L = 4."},
    "dwell variance is thermal": {
        "values": "gamma_dwells() draws dwell times independently of sequence",
        "provenance": "ASSUMED -- built into session 6's motion model",
        "depends_on_it": "Part C2 cannot be answered inside the model. The "
                         "prize is bounded by the perfect-clock gap."},
    "pooled_sd lag truncation": {
        "values": "noise autocorrelation truncated at 64 lags",
        "provenance": "ASSUMED adequate",
        "depends_on_it": "the event-decoder emission variance only; that "
                         "decoder lost anyway."},
    "oracle calibration": {
        "values": "sigma, scale and shift fitted against the simulator's clean "
                  "signal; AR coefficients and noise ACF likewise",
        "provenance": "an idealisation inherited from session 6, applied "
                      "identically to every decoder compared",
        "depends_on_it": "absolute accuracy levels, not the RANKING of "
                         "decoders, which is what this session concludes on."},
    "ADS1256 input-referred noise": {
        "values": "not modelled",
        "provenance": "unknown -- a datasheet/bench question",
        "depends_on_it": "the ADS1256 verdict is about SAMPLE RATE only. "
                         "Its noise at the gain needed for a 10-45 pA level "
                         "spread is on the falsification list."},
}


def run():
    out = {"session": 8, "seed": 1337, "env": env_info8(),
           "assumptions": ASSUMPTIONS, "parts": {}}
    for key, name in PARTS.items():
        p = CKPT8 / f"{name}.json"
        if p.exists():
            out["parts"][key] = json.loads(p.read_text())
            log(f"  + {key} <- {p.name}")
        else:
            log(f"  - {key} MISSING ({p.name})")
    METRICS8.write_text(json.dumps(out, indent=1))
    log(f"\nwrote {METRICS8}  ({METRICS8.stat().st_size/1e6:.2f} MB)")
    return out


if __name__ == "__main__":
    run()
