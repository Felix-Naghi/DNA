"""SESSION 8 -- PART A5: price the corner, and price it against SNR.

A5a  enumerate the physical routes to a lower 1/f corner in a solid-state pore
A5b  cost and difficulty of each, including whether it needs a real lab
A5c  the cheapest route into Part A's box, and into the box Part D3 redraws
A5d  dollars per DECADE of corner frequency vs dollars per DOUBLING of SNR,
     and where a marginal $100 goes at each point in the phase diagram

EVERY f_c reduction factor and every dollar figure in ROUTES is **ASSUMED**.
They are my estimates of what these interventions do and cost at garage scale.
The accuracy gradients they are multiplied by are MEASURED (Part 0b and D3).
So the exchange rate is (measured gradient) / (assumed price), and the
ASSUMPTIONS ledger records exactly which conclusions move if a price is wrong.

Run:  python -m src.reg.s8_a5
"""
from __future__ import annotations

import numpy as np

from .s8_common import load_ckpt8, log, save_ckpt8, tab

# ---------------------------------------------------------------------------
# A5a / A5b.  ROUTES.  All numbers ASSUMED.
#   fc_factor : multiplicative reduction in corner frequency (2.0 = halves it)
#   snr_factor: multiplicative change in SNR_raw from the same intervention
#   usd       : one-off cost at garage scale, USD
#   garage    : can it be done without equipment outside a garage
# ---------------------------------------------------------------------------
ROUTES = {
    "membrane area / capacitance reduction": dict(
        fc_factor=5.0, snr_factor=1.0, usd=25.0, garage=True,
        how="paint the chip down to a small exposed window with PDMS or "
            "Apiezon wax; C_mem falls, and the flicker that couples through "
            "the capacitance falls with it",
        risk="mechanical; easy to kill the membrane"),
    "thicker / better dielectric": dict(
        fc_factor=2.5, snr_factor=0.85, usd=350.0, garage=False,
        how="add SiO2 or Al2O3 over the SiN; needs PECVD or ALD, so in "
            "practice this means BUYING pre-coated chips",
        risk="lowers modulation slightly (thicker sensing volume)"),
    "surface passivation / coating (lipid)": dict(
        fc_factor=10.0, snr_factor=1.0, usd=60.0, garage=True,
        how="fluid lipid bilayer coating over the SiN surface; the "
            "literature's largest reported flicker reduction, and it is "
            "kitchen-chemistry cheap",
        risk="coating stability; may narrow or clog the pore"),
    "surface passivation / coating (ALD/silane)": dict(
        fc_factor=6.0, snr_factor=0.95, usd=400.0, garage=False,
        how="ALD Al2O3 or covalent silane chemistry",
        risk="needs a real fume hood or an ALD tool"),
    "wetting quality / nanobubble suppression": dict(
        fc_factor=4.0, snr_factor=1.05, usd=30.0, garage=True,
        how="ethanol/water wetting, degassed buffer, vacuum soak, and "
            "high-voltage conditioning pulses to clear trapped gas",
        risk="piranha cleaning is genuinely dangerous -- ethanol wetting "
             "achieves most of it without piranha"),
    "salt concentration and pH": dict(
        fc_factor=2.5, snr_factor=1.3, usd=10.0, garage=True,
        how="raise KCl (more current, more signal) and move pH away from "
            "SiN's isoelectric point so surface-charge fluctuation falls",
        risk="high salt reduces Debye screening length and can reduce "
             "the modulation of a large pore"),
    "pore diameter reduction": dict(
        fc_factor=1.3, snr_factor=1.8, usd=40.0, garage=True,
        how="controlled dielectric breakdown with a slow ramp and tight "
            "current cutoff makes a smaller pore; relative k-mer modulation "
            "rises roughly as 1/d^2 while flicker scales with I^2 so the "
            "ratio improves",
        risk="CBD pore size is stochastic; yield is the cost"),
    "post-fabrication annealing / conditioning": dict(
        fc_factor=2.0, snr_factor=1.0, usd=15.0, garage=True,
        how="repeated wet/dry cycles, voltage conditioning, or a bake",
        risk="modest and unreliable"),
    "lower-noise front end (TIA, guarding, shielding)": dict(
        fc_factor=1.0, snr_factor=2.0, usd=150.0, garage=True,
        how="this is the SNR axis, not the corner axis: better TIA, "
            "guard rings, a metal box, short leads, battery power",
        risk="does nothing at all to a flicker-dominated pore"),
}

GARAGE_STACK = ["wetting quality / nanobubble suppression",
                "salt concentration and pH",
                "membrane area / capacitance reduction",
                "post-fabrication annealing / conditioning",
                "surface passivation / coating (lipid)",
                "pore diameter reduction"]


def a5ab():
    log("\n=== A5a/A5b. ROUTES TO A LOWER 1/f CORNER (all values ASSUMED) ===")
    rows = [{"route": k, "f_c /=": v["fc_factor"], "SNR x": v["snr_factor"],
             "USD": v["usd"], "garage?": "yes" if v["garage"] else "NO",
             "USD per decade of f_c":
                 v["usd"] / max(np.log10(v["fc_factor"]), 1e-9)
                 if v["fc_factor"] > 1.0 else float("inf")}
            for k, v in ROUTES.items()]
    rows.sort(key=lambda r: r["USD per decade of f_c"])
    log(tab(rows, ["route", "f_c /=", "SNR x", "USD", "garage?",
                   "USD per decade of f_c"],
            [44, 8, 8, 8, 8, 22],
            {"f_c /=": "%.1f", "SNR x": "%.2f", "USD": "%.0f",
             "USD per decade of f_c": "%.0f"}))
    for k, v in ROUTES.items():
        log(f"\n  {k}\n    how : {v['how']}\n    risk: {v['risk']}")
    return rows


def a5c():
    log("\n=== A5c. CHEAPEST ROUTE INTO EACH BOX ===")
    log("  starting point: an untreated SiN pore. ASSUMED f_c = 5 000 Hz,")
    log("  spread_frac 0.020 on a 1 500 pA open pore, i_w 0.10 pA/rtHz")
    log("  -> SNR_raw 1.28 at v = 1 000 b/s / 30 kSPS (MEASURED in D4).")
    log("\n  DE-RATING [ASSUMED]: these interventions act on OVERLAPPING")
    log("  mechanisms -- wetting, surface charge and capacitance all feed the")
    log("  same flicker term -- so their reduction factors do not multiply")
    log("  independently. The naive product is reported alongside a de-rated")
    log("  combination, product ** GAMMA with GAMMA = 0.5. The de-rated column")
    log("  is the one used for every conclusion. GAMMA is a guess and it is on")
    log("  the falsification list.")
    GAMMA = 0.5
    FC0, SNR0 = 5000.0, 1.28
    prod, snr, usd = 1.0, SNR0, 0.0
    steps = []
    for name in GARAGE_STACK:
        r = ROUTES[name]
        prod *= r["fc_factor"]
        snr *= r["snr_factor"]
        usd += r["usd"]
        steps.append({"step": name, "f_c naive": FC0 / prod,
                      "f_c de-rated": FC0 / prod ** GAMMA,
                      "SNR_raw": snr, "cum USD": usd,
                      "garage": "yes" if r["garage"] else "NO"})
    log(tab(steps, ["step", "f_c naive", "f_c de-rated", "SNR_raw", "cum USD",
                    "garage"],
            [44, 11, 13, 9, 9, 7],
            {"f_c naive": "%.0f", "f_c de-rated": "%.0f", "SNR_raw": "%.2f",
             "cum USD": "%.0f"}))
    fc = FC0 / prod ** GAMMA
    log(f"\n  GARAGE STACK END POINT (de-rated): f_c = {fc:.0f} Hz, "
        f"SNR_raw = {snr:.2f}, ${usd:.0f}"
        f"   [naive would be {FC0/prod:.0f} Hz]")
    fe = ROUTES["lower-noise front end (TIA, guarding, shielding)"]
    log("\n  -- into PART A's box (f_c <= 300 Hz AND SNR_raw >= 14) --")
    doub = np.log2(14.0 / snr)
    log(f"     corner: {'REACHED' if fc <= 300 else 'NOT reached'} "
        f"({fc:.0f} Hz vs 300 Hz)")
    log(f"     SNR:    needs {doub:.2f} further doublings "
        f"({snr:.2f} -> 14). At ${fe['usd']:.0f} per doubling that is "
        f"${doub*fe['usd']:.0f}.")
    log(f"     TOTAL:  ${usd + doub*fe['usd']:.0f}  -- and this is the box that")
    log("             Part V showed to be unphysical: SNR_raw 14 at v=1000")
    log("             demands a k-mer level spread of 92 pA on a 150 pA open")
    log("             pore. No amount of front-end money buys that; it is a")
    log("             property of the pore geometry.")
    log("\n  -- into the box PART D3 REDRAWS --")
    for lab, need_fc, need_snr in (
            ("tuned HMM (a free software change)", 300.0, 9.9),
            ("clock recovery solved", 300.0, 3.4),
            ("clock recovery solved, no corner work at all", 1.0e5, 7.9)):
        d = max(0.0, np.log2(need_snr / snr))
        extra = d * fe["usd"]
        ok = fc <= need_fc
        log(f"     {lab}")
        log(f"       needs f_c <= {need_fc:g} Hz ({'MET' if ok else 'NOT met'} "
            f"at {fc:.0f} Hz) and SNR >= {need_snr:g} "
            f"({d:.2f} doublings = ${extra:.0f})")
        log(f"       TOTAL ${usd + extra:.0f}"
            + ("" if ok else "   [corner not met -- more corner work needed]"))
    log("\n  The third row is the point of the session: with clock recovery")
    log("  solved, SNR 7.9 suffices at f_c = 100 kHz. An UNTREATED pore needs")
    log(f"  only {np.log2(7.9/1.28):.2f} SNR doublings = "
        f"${np.log2(7.9/1.28)*fe['usd']:.0f} of front end and $0 of surface")
    log("  chemistry. Software is cheaper than chemistry.")
    return {"garage_stack": steps, "fc_end": fc, "snr_end": snr,
            "usd_end": usd}


def a5d():
    log("\n=== A5d. THE EXCHANGE RATE: $/decade of f_c vs $/doubling of SNR ===")
    d = load_ckpt8("s8_dprime")
    ph = d["d3_v1000"]
    FC = sorted({float(r["tag"].split("|")[1]) for r in ph["rows"]})
    SN = sorted({float(r["tag"].split("|")[2]) for r in ph["rows"]})
    G = {(float(r["tag"].split("|")[1]), float(r["tag"].split("|")[2])): r
         for r in ph["rows"]}
    # ASSUMED prices, from the garage stack above
    USD_DECADE_FC = 120.0     # first decade, garage routes
    USD_DOUBLE_SNR = 150.0    # front end, session 6's own figure
    log(f"  ASSUMED: $ {USD_DECADE_FC:.0f} per decade of f_c (garage stack: "
        f"wetting + salt + area + conditioning)")
    log(f"  ASSUMED: $ {USD_DOUBLE_SNR:.0f} per doubling of SNR (lower-noise "
        f"front end)")
    log("  MEASURED: the accuracy gradients, from the D3 grid.")
    out = []
    for key, dec in (("acc_hmm", "iid HMM"), ("acc_hmm_tuned", "tuned HMM"),
                     ("acc_oracle_clock", "perfect clock")):
        M = np.array([[G[(f, s)].get(key, np.nan) for s in SN] for f in FC])
        # d(acc)/d(decade of f_c): f_c DECREASING is the purchase
        gfc = -np.gradient(M, np.log10(FC), axis=0)
        gsn = np.gradient(M, np.log2(SN), axis=1)
        for i, f in enumerate(FC):
            for j, s in enumerate(SN):
                a = 100.0 * gfc[i, j] / USD_DECADE_FC
                b = 100.0 * gsn[i, j] / USD_DOUBLE_SNR
                out.append({"decoder": dec, "f_c": f, "SNR": s,
                            "acc": M[i, j],
                            "acc/$100 corner": a, "acc/$100 SNR": b,
                            "marginal $100 goes to":
                                ("corner" if a > b else "SNR")
                                if max(a, b) > 0.002 else "neither (saturated)"})
    for dec in ("iid HMM", "tuned HMM", "perfect clock"):
        log(f"\n-- {dec}: where does a marginal $100 go? --")
        log("  f_c \\ SNR   " + " ".join(f"{s:>8g}" for s in SN))
        for f in FC:
            cells = []
            for s in SN:
                r = next(x for x in out if x["decoder"] == dec
                         and x["f_c"] == f and x["SNR"] == s)
                cells.append({"corner": " CORNER ", "SNR": "   SNR  ",
                              "neither (saturated)": "  sat.  "}[
                                  r["marginal $100 goes to"]])
            log(f"  {f:>9g}   " + " ".join(cells))
        best = max((x for x in out if x["decoder"] == dec),
                   key=lambda x: max(x["acc/$100 corner"], x["acc/$100 SNR"]))
        log(f"  best marginal $100 anywhere: {best['f_c']:g} Hz, SNR "
            f"{best['SNR']:g} -> "
            f"{max(best['acc/$100 corner'], best['acc/$100 SNR'])*100:.2f} "
            f"accuracy points per $100 "
            f"({'corner' if best['acc/$100 corner'] > best['acc/$100 SNR'] else 'SNR'})")
    log("\n  EXCHANGE RATE, stated plainly (MEASURED gradients / ASSUMED prices):")
    for dec in ("iid HMM", "tuned HMM", "perfect clock"):
        sub = [x for x in out if x["decoder"] == dec and np.isfinite(x["acc"])]
        mc = float(np.nanmean([x["acc/$100 corner"] for x in sub]))
        ms = float(np.nanmean([x["acc/$100 SNR"] for x in sub]))
        log(f"    {dec:16s} mean {mc*100:+.2f} acc-points/$100 on the corner, "
            f"{ms*100:+.2f} on SNR   -> ratio {mc/max(ms,1e-9):.2f}")
    log("\n  And the decoder, for comparison: the tuned-HMM change is a")
    log("  ONE-LINE edit to two constants. It buys +0.043 to +0.107 accuracy")
    log("  and >= 4.3x effective SNR at the A-optimum point, for $0.")
    log("  There is no point on the phase diagram where $100 of hardware beats")
    log("  it, because it is not $100 -- it is free.")
    return out


def run():
    log("=" * 78)
    log("SESSION 8 -- PART A5: price the corner")
    log("=" * 78)
    out = {"routes": a5ab(), "cheapest": a5c(), "exchange": a5d()}
    save_ckpt8("s8_a5", out)
    log("\nsaved -> results/ckpt8/s8_a5.json")
    return out


if __name__ == "__main__":
    run()
