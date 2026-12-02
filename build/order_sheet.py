"""B7: the order sheet, generated -> build/ORDER_SHEET.md and build/order_sheet.csv. Run: python build/order_sheet.py
Prices: MEASURED only where read on a vendor page (build/datasheet_facts.json, or BOM_Y0 for the Waveshare board); every other price is ASSUMED (BOM_Y0's carried
ASSUMED values or this work's estimates) and must be checked before you pay. Lead times are ASSUMED (typical, not quoted)."""
import csv, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
F = json.load(open(HERE / "datasheet_facts.json"))
Y0 = json.load(open(ROOT / "results" / "xr" / "y0_bom.json"))["headlines"]
NBJ = json.load(open(HERE / "frontend" / "noise_budget.json"))["scenarios"]
IW = NBJ[[k for k in NBJ if k.startswith("MID (")][0]]["i_white_eff_pA_rtHz"]
NT, EL, WS, AD = F["NT005X"], F["AM550015"], F["WAVESHARE_ADDA"], F["ADA4530-1"]

# (tier, needed_by_step, item, vendor, part_number, qty, unit_usd, mark, lead, note)
L = [
    # ---- T1: long-lead, order first
    (1, "8", "Si3N4 chips, 30 nm membrane, 50 um window, 3.0 mm round frame (10 per pack)", "Norcada", "NT005X", 1, NT["price_usd_per_pack10"]["v"], "MEASURED", "LONG (ASSUMED 2-4 wk)", "the consumable: expect 3-10 chips per working pore; NOT the 5 nm part BOM c1 priced ($120 for 5, ASSUMED)"),
    (1, "7-8", "Waveshare High-Precision AD/DA board (ADS1256 + DAC8552)", "RobotShop", "Waveshare High-Precision AD/DA", 1, WS["price_usd"]["v"], "MEASURED", "LONG (backorder at the Y0 read)", "price read in Y0; pinout NOT read: check the silkscreen before wiring"),
    (1, "4", "ADA4530-1ARZ electrometer op amp (1 + 1 spare)", "Digi-Key / Mouser", "ADA4530-1ARZ", 2, AD["price_usd"]["v"], "ASSUMED", "medium (stock varies)", "BOM_Y0 s7.1 snippet price; datasheet specs MEASURED"),
    (1, "2", "Ag/AgCl pellet electrodes, 2.0 x 4.0 mm, 70 mm wire", "A-M Systems", "550015", 2, EL["price_usd_qty1_4"]["v"], "MEASURED", "medium", "$34.20 each at qty 5+; BOM c3 carried $18 ASSUMED each"),
    (1, "1", "Resin printing of the 2 chip-cartridge pucks (x2 spare sets) + PETG half-cells x2", "print service or own printer", "build/cad/*.stl", 1, 40.0, "ASSUMED", "medium (1-2 wk)", "BOM c2 carried $45 ASSUMED for a PTFE/PEEK cell"),
    (1, "9", "Pore-forming (CBD) station: 0-30 V current-limited bench supply + reed relay + 1 Mohm sense resistors", "any", "generic", 1, 80.0, "ASSUMED", "short", "NOT in BOM_Y0: the headstage cannot form a pore (+-200 mV bias, TIA saturates at ~4 nA)"),
    # ---- T2: needed by the headstage build
    (2, "4-5", "1 GOhm and 100 MOhm high-value resistors, 1 %, 2 each", "Mouser / Digi-Key", "Ohmite MOX-series (MPN TO CONFIRM)", 4, 6.0, "ASSUMED", "short", "BOM s7.2 ($24 for 4)"),
    (2, "4", "OPA2192IDR dual op amp x2, REF5025AIDR, LT3045EMSE, LT3094EMSE", "Digi-Key", "OPA2192IDR, REF5025AIDR, LT3045EMSE, LT3094EMSE", 1, 4.5 * 2 + 5.5 + 6.5 + 7.5, "ASSUMED", "short", "headstage_parts.csv rows U2-U5"),
    (2, "4", "C0G/film capacitors, thin-film resistors 0.1 %, jumpers, trimmers, PTFE standoffs/turrets, hook-up wire", "Digi-Key", "per headstage_parts.csv", 1, 30.0, "ASSUMED", "short", "BOM s7.6 'misc $40'"),
    (2, "4", "Hammond 1590B die-cast enclosure + conductive gasket tape", "Digi-Key / Mouser", "1590B", 1, 14.0, "ASSUMED", "short", "BOM s7.5 (2 boxes, $28)"),
    (2, "4", "9 V batteries x2 + holders, DPDT switch, 2 BNC jacks", "Digi-Key", "generic", 1, 19.0, "ASSUMED", "short", "BOM s7.6"),
    (2, "7", "330 pF C0G + 100 Mohm 1 % (dummy cell)", "Digi-Key", "generic", 1, 5.0, "ASSUMED", "short", ""),
    # ---- T3: reagents and consumables for the first session
    (3, "3", "KCl ACS 500 g", "Sigma / Fisher", "ACS grade", 1, 32.0, "ASSUMED", "short", "BOM c4"),
    (3, "3", "HEPES 25 g", "Sigma / Fisher", "BioPerformance", 1, 28.0, "ASSUMED", "short", "BOM c5"),
    (3, "3", "EDTA disodium 100 g", "Sigma / Fisher", "ACS grade", 1, 22.0, "ASSUMED", "short", "BOM c6"),
    (3, "8", "Syringes, 1/16 in PTFE tubing, 0.2 um filters, fittings", "McMaster / Fisher", "generic", 1, 12.0, "ASSUMED", "short", "BOM c11"),
    (3, "1", "FKM o-rings: metric 1.0 x 0.5 mm (assortment) and AS568-109 (pack)", "McMaster / Marco Rubber", "1.0 x 0.5 mm FKM; AS568-109", 1, 23.0, "ASSUMED", "short", "sizes ASSUMED from standard tables: confirm the 1.0 x 0.5 mm part exists before printing"),
    (3, "5-8", "IPA, DI water, gloves, non-magnetic tweezers", "any", "generic", 1, 25.0, "ASSUMED", "short", "not in BOM_Y0"),
    # ---- T4: for the first molecules
    (4, "M3", "poly-dA 40-mer, HPLC", "IDT or similar", "custom", 1, 60.0, "ASSUMED", "medium (3-5 d)", "BOM c12"),
    (4, "M3", "defined mixed 40-mer, HPLC", "IDT or similar", "custom", 1, 60.0, "ASSUMED", "medium (3-5 d)", "BOM c13"),
    (4, "5-9", "Faraday cage (grounded Al or copper-clad box) + feet", "any", "generic", 1, 25.0, "ASSUMED", "short", "BOM c9"),
    (4, "5-9", "Vibration isolation (paving slab + foam feet)", "any", "generic", 1, 15.0, "ASSUMED", "short", "BOM c10"),
]
OPT = [("PCB: 2-layer guard-ring board, 5 minimum", "JLCPCB", "custom", 30.0, "ASSUMED", "NOT ORDERED: no board layout exists (none was produced). Build the input stage point-to-point on PTFE standoffs, the usual practice for fA work; order only after a layout is made and reviewed."),
       ("Second pack of NT005X", "Norcada", "NT005X", 190.0, "MEASURED", "if the first pack yields no pore in 10 tries"),
       ("Used Axopatch-class amplifier (protein path only)", "see QUOTE_REQUESTS_Y0.md", "-", 3850.0, "MEASURED asking price", "NOT part of SiN-BARCODE; single-base needs buying, A1: not part of this order")]

total = sum(r[5] * r[6] for r in L)
by_mark = {}
for r in L:
    by_mark[r[7]] = by_mark.get(r[7], 0) + r[5] * r[6]
rows = ["| # | tier | by step | item | vendor | part number | qty | unit $ | line $ | mark | lead | note |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
for i, r in enumerate(L, 1):
    rows.append(f"| {i} | {r[0]} | {r[1]} | {r[2]} | {r[3]} | {r[4]} | {r[5]} | {r[6]:.2f} | {r[5] * r[6]:.2f} | {r[7]} | {r[8]} | {r[9]} |")
with open(HERE / "order_sheet.csv", "w", newline="", encoding="utf8") as f:
    w = csv.writer(f); w.writerow(["n", "tier", "needed_by_step", "item", "vendor", "part_number", "qty", "unit_usd", "line_usd", "mark", "lead", "note"])
    for i, r in enumerate(L, 1):
        w.writerow([i, r[0], r[1], r[2], r[3], r[4], r[5], f"{r[6]:.2f}", f"{r[5] * r[6]:.2f}", r[7], r[8], r[9]])
    w.writerow(["", "", "", "TOTAL", "", "", "", "", f"{total:.2f}", "", "", ""])
txt = f"""# ORDER SHEET: BOM-SiN as designed (B7)

*Generated by `python build/order_sheet.py` (`build/order_sheet.csv` has the same rows). 2026-12-02. **MEASURED** = price read on a vendor page (Norcada, A-M Systems this session; Waveshare in Y0). **ASSUMED** = carried from `BOM_Y0.md` or estimated here: check every ASSUMED price and every unconfirmed part number before you pay. Lead times are ASSUMED. Nothing has been ordered or quoted. The Raspberry Pi is owned (Y0-1) and not on this sheet.*

## Total: **${total:,.2f}**
Of which MEASURED lines: ${by_mark.get('MEASURED', 0):,.2f} ({100 * by_mark.get('MEASURED', 0) / total:.0f} %); ASSUMED lines: ${by_mark.get('ASSUMED', 0):,.2f}. Compare `BOM_Y0.md`: BOM-SiN ${Y0['sin_total']:,.2f} (range ${Y0['sin_low']:,.0f}-${Y0['sin_high']:,.0f}). **The designed rig is ${total - Y0['sin_total']:,.2f} above it.** What changed: the chip is the 30 nm NT005X at $190 per pack of 10 (BOM c1 was $120 for five 5 nm-class chips, ASSUMED); the electrodes are $36 each (BOM c3 $18, ASSUMED); a pore-forming station (about $80, ASSUMED) was missing from every earlier BOM; the headstage is itemised (U1-U5 and the rest).

## Long-lead items (order these first; the schedule is set by them)
1. **Norcada NT005X (10-pack)**: lead time not quoted (ASSUMED 2-4 weeks); needed at assembly step 8. 2. **Waveshare AD/DA**: backorder when last read. 3. **ADA4530-1ARZ**: stock varies. 4. **Resin-printed cartridge pucks**: print-service queue.
Everything else ships in days. IDT oligos are needed only for M3.

## Order, in the order things must arrive
{chr(10).join(rows)}

## Not ordered (and why)
""" + "\n".join(f"* **{a}** ({b}, {c}), ${d:,.2f} {e}: {g}" for a, b, c, d, e, g in OPT) + f"""

## Premises to know before paying
* NT005X is a **30 nm** membrane with a 50 um window and no pore (Norcada page, MEASURED). The project's solid-state s_b bracket and the M2 prediction were anchored on 5 nm-class membranes: see `ASSEMBLY_AND_CALIBRATION.md` warning 4. If you want the thin membrane, the nearest part on the same Norcada page is NBPX5000.5Z-HR (12 nm, 5 x 5 um window, 5 x 5 mm frame, $260 per 5, MEASURED): the cartridge has a square-pocket option (`chip_shape = 1`).
* The predicted front-end floor is {IW:.2f} pA/rtHz (model chip, ASSUMED capacitance): inside the 1 pA/rtHz SiN requirement, above Q75's 0.030 (`frontend/FRONTEND.md`). This front end does not open single-base: that needs the purchased amplifier, which is not on this sheet.
* No ADS1256 or ADA4530-1 board has been built or tested; the firmware has only run against a simulated ADC.
"""
(HERE / "ORDER_SHEET.md").write_text(txt, encoding="utf8")
print("wrote ORDER_SHEET.md total", round(total, 2), "measured", round(by_mark.get("MEASURED", 0), 2))
