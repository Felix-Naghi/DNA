"""B2: the headstage + interface as ONE data structure -> netlist (headstage.net), parts list (headstage_parts.csv), schematic (schematic.png).
Run: python build/frontend/headstage_spec.py
Marks: MEASURED = price or spec read from a vendor page/datasheet this session (build/datasheet_facts.json); ASSUMED = remembered or estimated, VERIFY the MPN and price before ordering.
Nets: AGND analog ground (star point at U1), GUARD driven by the ADA4530-1 guard buffer, IN = electrode node (inverting input), V+ = +5 V, V- = -5 V."""
import csv, json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon

HERE = Path(__file__).resolve().parent
F = json.load(open(HERE.parent / "datasheet_facts.json"))

# ref, description, value/MPN, nodes (netlist order), vendor, qty, unit_price, mark, note
PARTS = [
    # ---- stage 1: transimpedance, in the guarded headstage box
    ("U1", "electrometer op amp, SOIC-8 (pin1 +IN, 2 GRD, 3 IC->V-, 4 V-, 5 V+, 6 OUT, 7 GRD, 8 -IN)", "ADA4530-1ARZ", "AGND GUARD V- V- V+ OUT1 GUARD IN", "Digi-Key / Mouser", 2, F["ADA4530-1"]["price_usd"]["v"], "ASSUMED", "price from a BOM_Y0 search snippet; 2 = one spare. Datasheet specs MEASURED (Rev. B)"),
    ("R1", "feedback resistor 1 GOhm, high-value axial/SMD, 1 %, mounted on PTFE standoffs, guard-ringed", "Ohmite MOX-series 1 GOhm (MPN to confirm)", "IN OUT1", "Mouser / Digi-Key", 2, 7.5, "ASSUMED", "MPN not verified: confirm voltage coefficient < 100 ppm/V and body capacitance <= 0.25 pF"),
    ("R1B", "alternate feedback 100 MOhm (jumper JP1 selects R1 or R1B) for fast events", "Ohmite MOX-series 100 MOhm (MPN to confirm)", "IN OUT1", "Mouser / Digi-Key", 2, 5.0, "ASSUMED", "same body size: parasitic Cf similar, corner moves 10x up"),
    ("C1", "feedback capacitance: parasitic only (no part); guard layout keeps it at 0.15 pF (ASSUMED)", "-", "IN OUT1", "-", 0, 0.0, "ASSUMED", "do not add a discrete Cf; compensation is done in stage 2"),
    ("C2", "supply decoupling at U1 V+ : 100 nF C0G 0805 + 10 uF tantalum", "C0G/NP0 0805 100 nF 50 V; 10 uF 16 V tantalum", "V+ AGND", "Digi-Key", 4, 0.6, "ASSUMED", "C0G/film only near U1: no X7R piezo noise, no leakage"),
    ("C3", "supply decoupling at U1 V- : same", "C0G/NP0 0805 100 nF 50 V; 10 uF 16 V tantalum", "V- AGND", "Digi-Key", 4, 0.6, "ASSUMED", ""),
    # ---- stage 2: inverting stage with lead compensation, level shift to the ADC
    ("U2", "dual precision op amp (stage 2 = U2A, bias path = U2B), SOIC-8", "OPA2192IDR", "see netlist", "Digi-Key / Mouser", 2, 4.5, "ASSUMED", "36 V, 10 nV/rtHz class; verify en and Ib at order time"),
    ("R2", "stage-2 input resistor 10 kOhm 0.1 %", "thin film 0805", "OUT1 N2", "Digi-Key", 2, 0.8, "ASSUMED", ""),
    ("CL", "lead capacitor across R2 (zero ~ 1/(2 pi R2 CL)): 10 nF / 22 nF / 33 nF by jumper JP2", "C0G 1206 or film", "OUT1 N2", "Digi-Key", 3, 1.5, "ASSUMED", "tuned in B5 step 7 with the 100 MOhm dummy cell"),
    ("R3", "stage-2 feedback 10 kOhm 0.1 %", "thin film 0805", "N2 OUT2", "Digi-Key", 2, 0.8, "ASSUMED", ""),
    ("C4", "pole capacitor across R3: 1.0 / 2.2 nF by jumper JP3 (pole ~ 7-16 kHz)", "C0G 0805", "N2 OUT2", "Digi-Key", 2, 0.5, "ASSUMED", "limits noise gain above the useful band"),
    ("R4,R5", "ADC divider 24 kOhm / 10 kOhm (ratio 3.4) to VCM 1.5 V", "thin film 0805 0.1 %", "OUT2 AIN0 VCM", "Digi-Key", 2, 1.6, "ASSUMED", "buffer-on input range of the ADS1256 is 0.1-3.0 V"),
    ("U3", "2.5 V reference for VCM (divided to 1.5 V) and bias offset", "REF5025AIDR", "V+ AGND VREF", "Digi-Key", 1, 5.5, "ASSUMED", ""),
    # ---- bias path
    ("R6,R7", "bias summing: V_bias = (V_DAC - 2.5 V) / 12.5, + RC filter 16 kOhm x 100 nF (100 Hz)", "thin film 0805 0.1 %", "DAC_IN U2B BIAS", "Digi-Key", 4, 0.8, "ASSUMED", "DAC8552 on the Waveshare board supplies V_DAC; board output range ASSUMED 0-5 V: VERIFY"),
    ("R8", "1 kOhm series resistor to the trans electrode (limits fault current and capacitance coupling)", "thin film 0805", "BIAS TRANS_EL", "Digi-Key", 2, 0.4, "ASSUMED", ""),
    # ---- power
    ("U4", "ultra-low-noise positive LDO, +5 V", "LT3045EMSE", "VBAT+ V+", "Digi-Key / Mouser", 1, 6.5, "ASSUMED", ""),
    ("U5", "ultra-low-noise negative LDO, -5 V", "LT3094EMSE", "VBAT- V-", "Digi-Key / Mouser", 1, 7.5, "ASSUMED", ""),
    ("BT1,BT2", "9 V battery x 2 (battery power: no mains in the headstage) + holders", "9 V alkaline x 2", "-", "any", 2, 4.0, "ASSUMED", ""),
    ("SW1", "DPDT toggle power switch", "generic", "-", "Digi-Key", 1, 3.0, "ASSUMED", ""),
    # ---- mechanics, connectors
    ("ENC1", "die-cast aluminium enclosure 112 x 60 x 31 mm (headstage box, grounded, lid with conductive gasket)", "Hammond 1590B", "-", "Digi-Key / Mouser", 1, 14.0, "ASSUMED", "the BOM_Y0 'enclosure' rows"),
    ("J1,J2", "BNC chassis jacks: OUT (to the DAQ board) and BIAS_IN", "BNC jack, panel mount", "OUT2 AGND / DAC_IN AGND", "Digi-Key", 2, 4.0, "ASSUMED", ""),
    ("TP1", "PTFE (Teflon) turret terminals / standoffs for the IN node and R1 (air-wired, never touching FR-4)", "PTFE standoffs", "IN", "Digi-Key / McMaster", 6, 1.5, "ASSUMED", ""),
    ("PCB1", "2-layer board, no solder mask over the guard ring, ENIG, cleaned (IPA + bake) after assembly", "custom", "-", "JLCPCB / OSH Park", 1, 30.0, "ASSUMED", "5 boards minimum order (BOM_Y0 row s7.4)"),
    ("W1", "electrode lead: PTFE-insulated silver-plated 30 AWG, 50 mm, from the 550015 pellet wire to TP1", "PTFE hook-up wire", "TP1 EL_CIS", "Digi-Key", 1, 3.0, "ASSUMED", ""),
    ("DAQ1", "Waveshare High-Precision AD/DA board (ADS1256 + DAC8552) on the owned Raspberry Pi", "Waveshare High-Precision AD/DA", "OUT2 -> AIN0, VCM -> AIN1", "RobotShop", 1, F["WAVESHARE_ADDA"]["price_usd"]["v"], "MEASURED", "price read in Y0 (backorder then); pinout not read"),
    ("EL1,EL2", "Ag/AgCl pellet electrodes 2.0 x 4.0 mm, 70 mm wire", "A-M Systems 550015", "-", "A-M Systems", 2, F["AM550015"]["price_usd_qty1_4"]["v"], "MEASURED", "$36.00 each for qty 1-4, $34.20 at qty 5+ (vendor page)"),
]

NETLIST = """* SiN-BARCODE headstage, schematic-level netlist (generated by headstage_spec.py; not a SPICE deck: ADA4530-1 / OPA2192 models are not in this repo)
* nodes: AGND(0 V, star point at U1)  GUARD(driven by U1 guard buffer, follows +IN)  IN(electrode node)  OUT1(stage-1 output)  N2(stage-2 summing node)
*        OUT2(stage-2 output, +-4.4 V)  VCM(1.5 V)  AIN0/AIN1(ADS1256 differential input)  BIAS(trans electrode drive)  DAC_IN(0-5 V from DAC8552)
U1   ADA4530-1ARZ  +IN=AGND GRD(2)=GUARD IC(3)=V- V-(4)=V- V+(5)=V+ OUT(6)=OUT1 GRD(7)=GUARD -IN(8)=IN
R1   IN OUT1  1G        ; guarded, on PTFE standoffs; JP1 selects R1B 100M instead
C1   IN OUT1  0.15p     ; PARASITIC (ASSUMED), not a part
EL_CIS IN  W1  ; Ag/AgCl pellet (cis chamber) -> 50 mm PTFE wire -> TP1 (node IN)
U2A  OPA2192  +IN=AGND -IN=N2 OUT=OUT2
R2   OUT1 N2  10k   ; CL = 10n/22n/33n across R2 (JP2)
R3   N2 OUT2  10k   ; C4 = 1.0n/2.2n across R3 (JP3)
R4   OUT2 AIN0 24k
R5   AIN0 VCM  10k
R9   VCM AGND 15k ; with U3 2.5 V ref via 10k: VCM = 1.5 V   (R10 10k from VREF to VCM)
AIN1 = VCM
U2B  OPA2192  bias: +IN=AGND(through summing) -IN=NB OUT=BIAS ; V_bias = (V_DAC - 2.5 V)/12.5 ; RC 16k x 100n
R8   BIAS TRANS_EL 1k    ; Ag/AgCl pellet (trans chamber)
U4   LT3045 VBAT+ -> V+ (+5 V)    U5  LT3094 VBAT- -> V- (-5 V)
C2/C3 decoupling at U1: 100n C0G + 10u tantalum to AGND
* guard: copper pour around pins 7-8-1-2 of U1, the IN turret and R1, connected to pin 2 and 7 only.
"""


def write_files():
    with open(HERE / "headstage_parts.csv", "w", newline="", encoding="utf8") as f:
        w = csv.writer(f)
        w.writerow(["ref", "description", "value_or_MPN", "nodes", "vendor", "qty", "unit_price_usd", "line_total_usd", "mark", "note"])
        tot = 0.0
        for r in PARTS:
            ref, desc, val, nodes, vend, qty, unit, mark, note = r
            w.writerow([ref, desc, val, nodes, vend, qty, f"{unit:.2f}", f"{qty * unit:.2f}", mark, note]); tot += qty * unit
        w.writerow(["TOTAL", "", "", "", "", "", "", f"{tot:.2f}", "", "headstage + DAQ + electrodes (not the flow cell, chips or reagents)"])
    (HERE / "headstage.net").write_text(NETLIST, encoding="utf8")
    return tot


def res(ax, x, y, w=1.2, h=0.35, label=""):
    ax.add_patch(Rectangle((x, y - h / 2), w, h, fc="white", ec="k", lw=1)); ax.text(x + w / 2, y + 0.38, label, ha="center", fontsize=7)


def opamp(ax, x, y, label, size=1.6):
    ax.add_patch(Polygon([[x, y - size / 2], [x, y + size / 2], [x + size * 1.1, y]], fc="#eef", ec="k", lw=1.2)); ax.text(x + 0.45, y, label, fontsize=7, va="center")


def schematic():
    fig, ax = plt.subplots(figsize=(15, 8.5)); ax.set_xlim(0, 30); ax.set_ylim(0, 17); ax.axis("off")
    # guard box
    ax.add_patch(Rectangle((1.3, 8.2), 11.6, 7.4, fc="#fff7e0", ec="darkorange", lw=1.5, ls="--")); ax.text(1.5, 15.2, "GUARD ring / shield (driven by U1 guard buffer, follows +IN)", color="darkorange", fontsize=8)
    ax.add_patch(Rectangle((0.2, 0.3), 29.4, 16.2, fc="none", ec="gray", lw=1, ls=":")); ax.text(0.4, 16.0, "grounded die-cast aluminium headstage box (Hammond 1590B), battery powered", fontsize=8, color="gray")
    # electrode and IN node
    ax.text(0.4, 12.6, "cis electrode\nAg/AgCl 550015\n+ 50 mm PTFE wire\n(+ chip C_chip)", fontsize=7)
    ax.plot([2.6, 4.0], [12.2, 12.2], "k"); ax.text(3.0, 12.45, "IN", fontsize=8, fontweight="bold")
    opamp(ax, 5.5, 12.2, "U1 ADA4530-1\n(TIA)")
    ax.plot([4.0, 5.5], [12.2 - 0.4, 12.2 - 0.4], "k"); ax.plot([4.0, 4.0], [12.2, 12.2 - 0.4], "k"); ax.text(4.15, 11.55, "-IN", fontsize=7)
    ax.plot([4.0, 4.0], [12.2, 14.0], "k"); ax.plot([4.0, 11.0], [14.0, 14.0], "k"); res(ax, 6.5, 14.0, 2.4, label="R1  1 GOhm (R1B 100 M)"); ax.plot([11.0, 11.0], [14.0, 12.2], "k"); ax.plot([7.1, 11.0], [12.2, 12.2], "k")
    ax.text(11.2, 12.4, "OUT1", fontsize=8, fontweight="bold"); ax.text(6.0, 14.85, "C1 0.15 pF parasitic (no part)", fontsize=6.5, style="italic")
    ax.text(5.4, 10.2, "+IN = AGND (0 V)  |  GRD pins 2,7 = GUARD\nV+ +5 V, V- -5 V  (C2, C3 decoupling)", fontsize=7)
    # stage 2
    res(ax, 13.8, 12.2, 1.6, label="R2 10k"); ax.plot([11.0, 13.8], [12.2, 12.2], "k"); ax.plot([15.4, 17.0], [12.2, 12.2], "k"); ax.text(13.6, 11.2, "CL 10/22/33 nF (JP2)\nacross R2: lead zero", fontsize=6.5)
    opamp(ax, 17.0, 12.2, "U2A\n(stage 2)"); ax.text(16.3, 12.5, "N2", fontsize=7)
    ax.plot([16.6, 16.6], [12.2, 14.4], "k"); ax.plot([16.6, 20.0], [14.4, 14.4], "k"); res(ax, 17.6, 14.4, 1.6, label="R3 10k  |  C4 1-2.2 nF (JP3)"); ax.plot([20.0, 20.0], [14.4, 12.2], "k")
    ax.plot([18.8, 20.0], [12.2, 12.2], "k"); ax.text(20.1, 12.4, "OUT2 +-4.4 V", fontsize=8, fontweight="bold")
    # divider and ADC
    ax.plot([20.0, 21.5], [12.2, 12.2], "k"); res(ax, 21.5, 12.2, 1.6, label="R4 24k"); ax.plot([23.1, 24.5], [12.2, 12.2], "k"); ax.text(24.6, 12.1, "AIN0", fontsize=8, fontweight="bold")
    ax.plot([24.0, 24.0], [12.2, 10.4], "k"); res(ax, 23.2, 10.4, 1.6, label=""); ax.text(24.2, 10.2, "R5 10k to VCM 1.5 V (REF5025/15k divider -> AIN1)", fontsize=6.5)
    ax.add_patch(Rectangle((25.5, 9.2), 4.0, 4.8, fc="#e8f4e8", ec="k")); ax.text(27.5, 12.6, "Waveshare AD/DA\nADS1256, 24 bit\nsinc5, 30 kSPS\nPGA 1, buffer on", ha="center", fontsize=7.5)
    ax.text(27.5, 10.2, "SPI mode 1\nDRDY, CS, RST\n-> Raspberry Pi\n(owned)", ha="center", fontsize=7)
    # bias path
    ax.text(0.4, 6.7, "BIAS PATH (DAC8552 0-5 V)", fontsize=8, fontweight="bold")
    res(ax, 1.0, 5.6, 1.6, label="R6/R7 summing"); ax.plot([0.6, 1.0], [5.6, 5.6], "k"); ax.text(0.4, 4.8, "DAC_IN", fontsize=7)
    opamp(ax, 4.2, 5.6, "U2B"); ax.plot([2.6, 4.2], [5.6, 5.6], "k"); ax.text(1.0, 4.2, "V_bias = (V_DAC - 2.5 V)/12.5 -> +-200 mV, RC 100 Hz", fontsize=6.5)
    ax.plot([6.0, 8.0], [5.6, 5.6], "k"); res(ax, 8.0, 5.6, 1.4, label="R8 1k"); ax.plot([9.4, 10.5], [5.6, 5.6], "k"); ax.text(10.6, 5.5, "trans electrode\nAg/AgCl 550015", fontsize=7)
    # power
    ax.text(14.0, 6.7, "POWER (inside the box)", fontsize=8, fontweight="bold")
    ax.text(14.0, 5.2, "2 x 9 V battery -> LT3045 (+5 V) and LT3094 (-5 V)\nstar ground at U1; OUT/BIAS BNC shields = AGND\nbox = chassis, tied to protective earth at ONE point (the DAQ side)", fontsize=7)
    # chip capacitance note
    ax.annotate("C_chip (NT005X: model 340 pF, floating Si)\nadds en x 2 pi f C: dominant noise term", xy=(2.9, 12.0), xytext=(1.0, 9.0), fontsize=7, color="crimson", arrowprops=dict(arrowstyle="->", color="crimson"))
    ax.text(14.0, 2.6, "SIGNAL PATH: pore current -> IN -> U1 (1 V/nA) -> U2A (lead comp, -1) -> divider -> ADS1256 (sinc5, -3 dB 6.1 kHz) -> Pi\nNOISE: R1 Johnson 4kT/R1 ; U1 en x 2 pi f (C_chip + 8 pF + stray) ; bias path en x 2 pi f C ; chip dielectric loss ; ADC after the divider", fontsize=7.5)
    fig.savefig(HERE / "schematic.png", dpi=150, bbox_inches="tight"); plt.close(fig)


if __name__ == "__main__":
    t = write_files(); schematic(); print("parts total", round(t, 2))
