"""Y0 (PLAN_xreader.md, row `Y0`): honest re-price of the BOM on two paths, plus the DAQ specification test.

INPUT rows (LINES, DAQ_CANDS) are evidence as read on 2026-11-28 (URLs and marks on every row). Everything derived (totals, delta,
MEASURED fraction, the DAQ clause verdicts, the chosen DAQ per path) is computed here from those rows and from the project's own
noise model (src/s13/cell50.class_noise); nothing derived is typed.

Registered rules (PLAN_xreader.md Y0): MEASURED = an asking price read on a fetched vendor/listing page (URL + date); ASSUMED =
snippet / memory / range / unreadable page / project-file figure; NOT AVAILABLE = quote-only or nothing readable. point = lowest MEASURED
listing, else midpoint of the ASSUMED range. DAQ MEETS iff (a) fs >= 16 kS/s (+ anti-alias <= 8 kHz upstream), (b) DC-coupled,
(c) ADC noise adds <= 5% in quadrature to the SMALLEST in-band noise rms of the passing cells with full scale = +-2x the open-pore
current, (d) input range accepts the amplifier output (a passive/op-amp scaling stage is priced where needed).
"""
import json, math, sys
sys.dont_write_bytecode = True
from src.xr.xr_common import RESXR, ROOT

DATE = "2026-11-28"
M, A, NA = "MEASURED", "ASSUMED", "NOT AVAILABLE"

# ---------------------------------------------------------------- priced lines
# path: both | sin | protein.  low/point/high USD per UNIT; qty multiplies.  daq lines are chosen separately (see DAQ_CANDS).
def L(path, lid, part, qty, low, point, high, mark, src, note=""):
    return dict(path=path, id=lid, part=part, qty=qty, low=low, point=point, high=high, mark=mark, src=src, note=note)

BOM_NUM = "project BOM.md line (session 13, ASSUMED price carried unchanged)"
COMMON = [
    L("both", "c1",  "SiN membrane chips, 5 nm window (BOM line 1)", 5, 24, 24, 24, A, BOM_NUM),
    L("both", "c2",  "PTFE/PEEK flow cell (BOM line 2)", 1, 45, 45, 45, A, BOM_NUM),
    L("both", "c3",  "Ag/AgCl pellet electrodes 1 mm (BOM line 3)", 2, 18, 18, 18, A, BOM_NUM,
      "Warner E-205 (64-1309) 'Starting at $37.50' on warneronline.com listing page 2026-11-28 is a group minimum, per-item price behind login; BOM unit left at $18 ASSUMED"),
    L("both", "c4",  "KCl ACS 500 g (BOM line 4)", 1, 32, 32, 32, A, BOM_NUM),
    L("both", "c5",  "HEPES 25 g (BOM line 5)", 1, 28, 28, 28, A, BOM_NUM),
    L("both", "c6",  "EDTA 100 g (BOM line 6)", 1, 22, 22, 22, A, BOM_NUM),
    L("both", "c9",  "Faraday cage (BOM line 9)", 1, 25, 25, 25, A, BOM_NUM),
    L("both", "c10", "Vibration isolation (BOM line 10)", 1, 15, 15, 15, A, BOM_NUM),
    L("both", "c11", "Syringes, tubing, filters (BOM line 11)", 1, 12, 12, 12, A, BOM_NUM),
    L("both", "c12", "poly-dA 40-mer (BOM line 12)", 1, 60, 60, 60, A, BOM_NUM),
    L("both", "c13", "defined mixed 40-mer (BOM line 13)", 1, 60, 60, 60, A, BOM_NUM),
]
SIN_FE = [  # itemised home-built TIA (BOM-SiN). RO10's lump "$150" is kept beside, not summed.
    L("sin", "s7.1", "ADA4530-1ARZ electrometer op amp (headstage + spare)", 2, 17.45, 31.09, 37.29, A,
      "search-result snippets only: findchips/Mouser $31.09 qty 1, LCSC $17.45, flux.ai/Mouser $37.29; Digi-Key page 403, Mouser page timed out"),
    L("sin", "s7.2", "feedback resistors 100 MOhm / 1 GOhm (4)", 4, 3, 6, 15, A, "no page read (Mouser timeout); memory"),
    L("sin", "s7.3", "second-stage low-noise op amp", 2, 3, 6, 10, A, "no page read (Digi-Key 403); memory"),
    L("sin", "s7.4", "guard-ring PCB, 5 boards", 1, 15, 30, 60, A, "memory (fab-service minimum order)"),
    L("sin", "s7.5", "die-cast Al enclosures (headstage + gain box)", 2, 8, 14, 25, A, "no page read (Digi-Key 403); memory"),
    L("sin", "s7.6", "battery supply, BNC, standoffs, caps, misc", 1, 20, 40, 80, A, "memory"),
]
PROTEIN_FE = [
    L("protein", "p7.1", "used Axopatch 200B (amplifier main unit)", 1, 3850.00, 3850.00, 4199.87, M,
      "https://spwindustrial.com/axon-instruments-axopatch-200b-integrating-patch-clamp/ read 2026-11-28: 'Now: $4,159.92', Used, in stock, 1 yr replacement warranty, shipping $39.95 (high = 4159.92+39.95). "
      "Point/low $3,850.00 = 'Axon Instrument Axopatch 200B' (SKU BZ10130576) in that page's related-products block; its own page (spwindustrial.com/axon-instrument-axopatch-200b-integrating-patch-clamp/) NOT opened",
      "listing does NOT say a headstage is included"),
    L("protein", "p7.2", "headstage (CV 203BU class) -- inclusion unknown, no price read", 1, 500, 1500, 2500, A,
      "no page read; Boston Industries bundle page lists 'Headstage: CV 203BU' only inside a $20,995-22,995 package. PLACEHOLDER, widest-range line in this BOM"),
]
OTHER_QUOTES = [  # not summed: no price exists to read
    dict(cfg="Elements e16 / eONE / ePatch (nanoscaleLABS, US supplier)", mark=NA, src="nanoscalelabs.com/current-amplifiers read 2026-11-28: 'Request a quote' only; info@nanoscalelabs.com, (703) 662-3276"),
    dict(cfg="Tecella Pico 2 (via Elliot Scientific)", mark=NA, src="elliotscientific.com/Tecella-Amplifiers read 2026-11-28: GBP 0.00 placeholder, 'Request Quote'; sales@elliotscientific.com"),
    dict(cfg="Molecular Devices Axopatch 200B, new", mark=NA, src="moleculardevices.com 200B page read 2026-11-28: 'Request Pricing' only"),
    dict(cfg="Axopatch 200B + Digidata 1550B + CV 203BU headstage + pCLAMP 10, refurbished (Boston Industries)", mark=M, price=22995.00,
         src="https://www.bostonind.com/laboratory/microscopes-and-imaging/patch-clamp-amplifiers read 2026-11-28: $22,995.00; same page: with Digidata 1440A $20,995.00. Includes the digitiser, so not additive"),
]

# ---------------------------------------------------------------- DAQ candidates (chain = ADC + what it needs to be usable)
def D(name, bits, fs, coupled, span_v, noise_v, low, point, high, mark, src, extra=0.0, extra_note="", noise_note="", dc_mark=A):
    return dict(name=name, bits=bits, fs_max=fs, dc=coupled, span_v=span_v, noise_v=noise_v, low=low, point=point, high=high,
                mark=mark, src=src, extra=extra, extra_note=extra_note, noise_note=noise_note, dc_mark=dc_mark)

DAQ = [
    D("generic 24-bit USB audio interface (AC-coupled line input)", 24, 192000, False, 2.0, None, 100, 150, 250, A,
      "no page read; memory (typical consumer/prosumer interface)", noise_note="AC coupling is the failing clause; noise not needed",
      dc_mark="ASSUMED (line inputs are normally AC-coupled; not looked up for a specific model)"),
    D("Expert Sleepers ES-9 (DC-coupled 24-bit Eurorack/USB audio interface)", 24, 192000, True, 20.0, None, 569, 679, 679, A,
      "perfectcircuit.com page 403; $679 from search snippets of Perfect Circuit/Ctrl-Mod/Big City Music, $569 launch price from a MusicRadar snippet; 'DC-coupled, +-10 V' from retailer snippets",
      noise_note="ES-9 noise spec not retrievable -> clause (c) UNDETERMINED", dc_mark="ASSUMED (retailer snippets, not the vendor page)"),
    D("Waveshare High-Precision AD/DA board (TI ADS1256, 24-bit, 30 kSPS)", 24, 30000, True, 5.0, 10.728e-6, 36.79, 36.79, 48.50, M,
      "https://www.robotshop.com/products/raspberry-pi-high-precision-ad-da-expansion-board read 2026-11-28: '36.79 USD', backorder; $48.50 high from a search snippet",
      extra=15, extra_note="needs a Raspberry Pi-class SPI host (OWNED by Felix, stated 2026-11-28, so $0 and no line; amendment Y0-1) and a scaling/anti-alias stage ($15 ASSUMED) to take a +-10 V amplifier output into the 0-5 V input; the board's DAC8552 (snippet-level) can also supply the 200 mV bias",
      noise_note="TI ADS1256 datasheet (SBAS288K) Table 1: input-referred noise 10.728 uV rms, PGA=1, buffer on, 30 kSPS; Table 4 (buffer off) 7.017 uV; -3 dB bandwidth 6106 Hz at 30 kSPS (Table 12), 4807 Hz at 15 kSPS",
      dc_mark="datasheet (DC-accurate delta-sigma converter)"),
    D("NI USB-6421, new (16-bit, 250 kS/s, +-10 V)", 16, 250000, True, 20.0, None, 1465.00, 1465.00, 1465.00, M,
      "https://www.ni.com/en/shop/hardware/voltage/model-usb-6421 read 2026-11-28: 'Starting at $1,465.00', status Active, lead time 4-5 or 12-13 weeks",
      noise_note="ideal-ADC q/sqrt(12) only (a lower bound; real M/X-series noise is higher)", dc_mark="ASSUMED (the ni.com page does not list coupling; NI M/X-series inputs are DC-coupled)"),
    D("NI USB-6211, used (16-bit, 250 kS/s, +-10 V)", 16, 250000, True, 20.0, None, 250, 250, 1111.50, A,
      "ni.com page read 2026-11-28: product DISCONTINUED for purchase, no price. $250 = UCSD surplus snippet (listing page now 'not found'); $1,111.50 = eBay open-box snippet (page 403)",
      noise_note="ideal-ADC q/sqrt(12) only", dc_mark="ASSUMED"),
    D("LabJack T7 (16-bit, 100 kS/s stream, +-10 V)", 16, 100000, True, 20.0, None, 570, 570, 570, A,
      "labjack.com pages returned HTTP 429 twice; $570 from search snippets of labjack.com", noise_note="ideal-ADC q/sqrt(12) only", dc_mark="ASSUMED"),
    D("MCC USB-1808X (18-bit, 200 kS/s/ch)", 18, 200000, True, 20.0, None, 989, 989, 989, A,
      "digilent.com page 403; $989 from search snippets (Digilent, RobotShop, TEquipment)", noise_note="ideal-ADC q/sqrt(12) only", dc_mark="ASSUMED"),
]

FS_REQ = 16000.0            # passing cells: protein_pore_kw inherits SOLID_STATE f_sample=16000, v_bases=1000 (cell50.py)
F_NYQ = FS_REQ / 2
ADC_ADD_MAX = 0.05          # CHOSEN
EVENT_S = 0.150            # a 150-base barcode at 1000 b/s (CHOSEN, project spec)


def model_noise():
    """Smallest in-band noise rms (pA) over the passing cells, per class, from the project's own analytic split."""
    from src.s13.cell50 import class_noise
    out = {}
    cells = {
        "protein": [dict(pore_class="protein", s_b=sb, i_white_amp=amp) for sb in (0.0833, 0.1118, 0.15) for amp in (0.015, 0.020)],
        "sin": [dict(pore_class="solid_state", s_b=sb, i_white_amp=amp) for sb in (0.0141, 0.0266) for amp in (0.060, 0.030)],
    }
    for cls, specs in cells.items():
        rows = []
        for s in specs:
            n = class_noise(s)
            rows.append(dict(spec=s, total_pA=n["total_pA"], white_pA=n["white_pA"], pink_pA=n["pink_pA"], i_open_pA=n["i_open_pA"],
                             i_dc_pA=n["i_dc_pA"], f_sample=n["f_sample"], v_bases=n["v_bases"], band_Hz=[None, n["f_sample"] / 2]))
        out[cls] = dict(rows=rows, min_total_pA=min(r["total_pA"] for r in rows), i_open_pA=rows[0]["i_open_pA"],
                        f_sample=rows[0]["f_sample"], v_bases=rows[0]["v_bases"])
    return out


def clause_eval(c, cls, MN):
    I_open = MN[cls]["i_open_pA"]; span_I = 4.0 * I_open        # +-2x open-pore current (registered)
    a = c["fs_max"] >= FS_REQ
    b = bool(c["dc"])
    if c["noise_v"] is not None:
        adc_pA = c["noise_v"] / c["span_v"] * span_I; basis = "datasheet rms noise"
    elif c["name"].startswith("Expert") or c["name"].startswith("generic"):
        adc_pA = None; basis = "not retrievable"
    else:
        adc_pA = span_I / 2 ** c["bits"] / math.sqrt(12); basis = "ideal q/sqrt(12)"
    lim = math.sqrt((1 + ADC_ADD_MAX) ** 2 - 1) * MN[cls]["min_total_pA"]    # 0.3122 x smallest noise
    cc = None if adc_pA is None else bool(adc_pA <= lim)
    d = True if c["span_v"] >= 20.0 else "needs scaling stage"
    verdict = ("FAILS (b: AC-coupled)" if not b else
               "UNDETERMINED (c: noise spec unreadable); a, b, d met" if cc is None else
               ("MEETS" if (a and cc) else f"FAILS ({'a' if not a else 'c'})"))
    return dict(a_fs=a, b_dc=b, c_quant=cc, d_range=d, adc_noise_pA=adc_pA, noise_basis=basis, limit_pA=lim,
                span_I_pA=span_I, min_total_pA=MN[cls]["min_total_pA"], verdict=verdict)


def totals(lines):
    t = {k: 0.0 for k in ("low", "point", "high", "measured_point")}
    for l in lines:
        q = l["qty"]
        for k in ("low", "point", "high"):
            t[k] += q * l[k]
        if l["mark"] == M:
            t["measured_point"] += q * l["point"]
    return t


def choose(cls, MN):
    """Cheapest candidate (point price incl. extras) that MEETS all registered clauses for this class."""
    ev = [(c, clause_eval(c, cls, MN)) for c in DAQ]
    ok = [(c["point"] + c["extra"], c, e) for c, e in ev if e["verdict"] == "MEETS"]
    ok.sort(key=lambda x: x[0])
    return ev, ok[0][1], ok[0][2]


def droop():
    return {f"{f} Hz": round(math.exp(-2 * math.pi * f * EVENT_S), 4) for f in (20, 5, 1, 0.1)}


def main():
    MN = model_noise()
    res = {}
    for cls, fe in (("sin", SIN_FE), ("protein", PROTEIN_FE)):
        ev, c, e = choose(cls, MN)
        dl = [L(cls, "daq", c["name"], 1, c["low"], c["point"], c["high"], c["mark"], c["src"], c["extra_note"])]
        if c["extra"]:
            dl_extra = [L(cls, "daq.cond", "input scaling + anti-alias RC stage", 1, 8, 15, 30, A, "memory; not read")]
            dl = [L(cls, "daq", c["name"], 1, c["low"], c["point"], c["high"], c["mark"], c["src"], c["extra_note"])] + dl_extra
        lines = COMMON + fe + dl
        res[cls] = dict(lines=lines, totals=totals(lines), daq_chosen=c["name"], daq_eval=e,
                        daq_all=[dict(name=c2["name"], price=dict(low=c2["low"], point=c2["point"], high=c2["high"], extra=c2["extra"]), mark=c2["mark"],
                                      src=c2["src"], dc_mark=c2["dc_mark"], noise_note=c2["noise_note"], eval=e2) for c2, e2 in ev])
    s, p = res["sin"]["totals"], res["protein"]["totals"]
    delta = {k: p[k] - s[k] for k in ("low", "point", "high")}
    # delta using ONLY the lines whose price is MEASURED on each side (the rest of each side is held at zero): the floor of the delta
    meas_only = p["measured_point"] - s["measured_point"]
    # RO10 comparison for the front end
    sin_fe_pt = sum(l["qty"] * l["point"] for l in SIN_FE)
    # protein front end all-in (amplifier + headstage + DAQ chain) against X3's registered $5000 all-in cap
    pl = [l for l in res["protein"]["lines"] if l["id"].startswith(("p7", "daq"))]
    fe_all = totals(pl)
    S = dict(date=DATE, rule="point = lowest MEASURED listing else midpoint of ASSUMED range (CHOSEN, registered)",
             model=MN, fs_req=FS_REQ, band_hz=F_NYQ, adc_add_max=ADC_ADD_MAX, droop_150ms=droop(), event_s=EVENT_S,
             paths=res, delta=delta, delta_measured_only=meas_only, protein_fe_allin=fe_all, x3_cap=5000, sin_fe_itemised_point=sin_fe_pt, ro10_fe=150.0,
             other_quotes=OTHER_QUOTES, original_total=455.0,
             headlines=dict(
                 sin_total=round(s["point"], 2), sin_low=round(s["low"], 2), sin_high=round(s["high"], 2),
                 protein_total=round(p["point"], 2), protein_low=round(p["low"], 2), protein_high=round(p["high"], 2),
                 delta_point=round(delta["point"], 2), delta_low=round(delta["low"], 2), delta_high=round(delta["high"], 2),
                 sin_measured_frac=round(s["measured_point"] / s["point"], 3), protein_measured_frac=round(p["measured_point"] / p["point"], 3),
                 delta_measured_only=round(meas_only, 2), protein_fe_allin_point=round(fe_all["point"], 2),
                 protein_fe_allin_low=round(fe_all["low"], 2), protein_fe_allin_high=round(fe_all["high"], 2),
                 daq_sin=res["sin"]["daq_chosen"], daq_protein=res["protein"]["daq_chosen"]))
    json.dump(S, open(RESXR / "y0_bom.json", "w"), indent=1)
    write_md(S)
    for k, v in S["headlines"].items():
        print(f"{k:24s} {v}")
    print("model min noise pA:", {k: round(MN[k]["min_total_pA"], 3) for k in MN})
    for c in res["sin"]["daq_all"]:
        print(f"  {c['name'][:58]:58s} {c['eval']['verdict']}  adc={c['eval']['adc_noise_pA']}  lim={c['eval']['limit_pA']:.3f}")


def usd(x):
    return f"${x:,.2f}" if abs(x - round(x)) > 1e-9 else f"${x:,.0f}"


def rows(lines):
    out = []
    for l in lines:
        q = l["qty"]
        out.append(f"| {l['id']} | {l['part']} | {q} | {usd(l['point'])} [{usd(l['low'])}, {usd(l['high'])}] | {usd(q * l['point'])} | **{l['mark']}** | {l['src']}{(' -- ' + l['note']) if l['note'] else ''} |")
    return "\n".join(out)


def render(S):
    P = S["paths"]; H = S["headlines"]; MN = S["model"]
    ds = P["sin"]["daq_eval"]; dp = P["protein"]["daq_eval"]
    cand = []
    for c in P["sin"]["daq_all"]:
        cand.append(f"| {c['name']} | {usd(c['price']['point'] + c['price']['extra'])} | {c['mark']} | {c['eval']['a_fs']} | {c['eval']['b_dc']} ({c['dc_mark'].split(' (')[0]}) | "
                    f"{'n/a' if c['eval']['adc_noise_pA'] is None else f'{c['eval']['adc_noise_pA']:.3f} pA'} | {c['eval']['verdict']} |")
    cand_p = []
    for c in P["protein"]["daq_all"]:
        cand_p.append(f"| {c['name']} | {'n/a' if c['eval']['adc_noise_pA'] is None else f'{c['eval']['adc_noise_pA']:.3f} pA'} | {c['eval']['verdict']} |")
    md = f"""# BOM_Y0 -- the BOM re-priced with no amplifier and no DAQ owned (two paths)

*Generated by `python -m src.xr.y0_bom` from the rows in that file (registered in `PLAN_xreader.md` Y0 before any lookup, commit `0051677f`). Do not hand-edit. Prices read {S['date']}.*

**Correction (premise P15).** `build/BOM.md` lines 7 (amplifier) and 8 (DAQ) say "$0, ASSUMED already owned". Felix owns neither, so those lines are false and the **$455 BUY NOW** total is wrong. `build/BOM.md` itself is a generated session-13 file and is left as it was except for an erratum banner pointing here.

**Amendment Y0-1 (Felix, 2026-11-28).** Felix owns a Raspberry Pi, so the SPI-host line ($60 ASSUMED, $0 if owned) is dropped from both totals (it cancels in the delta). The Pi is OWNED, not priced; nothing else changed.

## 0. The two totals
| | BOM-SiN (built front end) | BOM-PROTEIN (purchased front end) | DELTA (PROTEIN - SiN) |
|---|---:|---:|---:|
| **point** | **{usd(H['sin_total'])}** | **{usd(H['protein_total'])}** | **{usd(H['delta_point'])}** |
| range [low, high] | [{usd(H['sin_low'])}, {usd(H['sin_high'])}] | [{usd(H['protein_low'])}, {usd(H['protein_high'])}] | [{usd(H['delta_low'])}, {usd(H['delta_high'])}] |
| share of the point that is MEASURED | {H['sin_measured_frac']:.1%} | {H['protein_measured_frac']:.1%} | |
| delta from MEASURED lines only (both sides) | | | {usd(H['delta_measured_only'])} |

* The old "BUY NOW" total was $455. Both new totals include that $455 (all of it ASSUMED price) plus the amplifier and DAQ the old total left at $0.
* **DELTA = the cost of single-base resolution on the amplifier-plus-DAQ side only.** Chips, flow cell, reagents and oligos are carried identically in both columns so they cancel. It does **not** include what the protein path additionally needs: a protein pore, a bilayer, and the enzyme motor (Q55D; `BOM.md` s4 already excluded it). The delta is therefore a floor on the real cost of the protein route.
* The delta rests mostly on one MEASURED asking price ($3,850 to $4,160 for a used Axopatch 200B main unit) and one placeholder (the headstage, ASSUMED, the widest range in this file). **Whether the listed Axopatch includes a headstage is not stated on the page.** Without a headstage the 200B does not work.
* **Effect on X3 (recorded, X3's registered verdict is not edited):** X3 priced the Axopatch-class front end at an ASSUMED $2,500. The lowest price read here is $3,850 for the amplifier alone. Amplifier + headstage + DAQ chain is {usd(H['protein_fe_allin_point'])} at the point, [{usd(H['protein_fe_allin_low'])}, {usd(H['protein_fe_allin_high'])}] over the range, against X3's $5,000 all-in cap. Under X3's own rule (lowest case) it still clears, only because the headstage placeholder is at its low end; at the point it does not.
* Priced-but-not-owned does not mean a quote exists: the e16, eONE, ePatch, Tecella Pico 2 and new Axopatch 200B prices are NOT AVAILABLE (quote-only); drafts of the quote requests are in `build/QUOTE_REQUESTS_Y0.md` and **have not been sent**.

## 1. BOM-SiN (SiN-BARCODE; built front end)
Requirement: amplifier input noise <= 1 pA/rtHz (BOM line 7's own spec); Q75A/Q75D find the front end inert on SiN above the pore's own ~0.023 pA/rtHz floor. A 100 MOhm feedback resistor alone is 0.013 pA/rtHz (4kT/R), so a competent home build clears 1 pA/rtHz by about two orders of magnitude and is not what limits SiN-BARCODE. Scope: this is the BARCODE path; SiN de novo is a different claim (Q75A: 0 of 84 rows clear 0.90) and is not reopened.
| id | part | qty | unit point [low, high] | line (point) | mark | source |
|---|---|---:|---|---:|---|---|
{rows(P['sin']['lines'])}
| **TOTAL** | | | | **{usd(H['sin_total'])}** [{usd(H['sin_low'])}, {usd(H['sin_high'])}] | | |

Front end itemised: **{usd(S['sin_fe_itemised_point'])}** (point of rows s7.1-s7.6) against RO10's lump "$150" (ASSUMED, no parts list existed). Neither is an instrument noise measurement: building it and measuring it is the point (Q75C: the build "replaces four ASSUMED rows with measurements").

## 2. BOM-PROTEIN (purchased Axopatch-class front end)
Requirement: d_edge <= 0.015 pA/rtHz (X3 / XR5; a used Axopatch 200B's open-circuit figure is 0.13 pA rms at 10 kHz, vendor spec). X3's "$2500, ASSUMED" is **not supported** by any price read here: the lowest MEASURED asking price is $3,850.00.
| id | part | qty | unit point [low, high] | line (point) | mark | source |
|---|---|---:|---|---:|---|---|
{rows(P['protein']['lines'])}
| **TOTAL** | | | | **{usd(H['protein_total'])}** [{usd(H['protein_low'])}, {usd(H['protein_high'])}] | | |

Other front ends (not summed; nothing to read):
""" + "\n".join(f"* {q['cfg']}: **{q['mark']}**" + (f" {usd(q['price'])}" if q.get('price') else "") + f" -- {q['src']}" for q in S["other_quotes"]) + f"""

## 3. The DAQ question: does a cheaper 24-bit audio ADC meet the bandwidth the passing cells need?
**What the passing cells need (from code, not a guess).** The Q75 passing cells (protein at i_white <= 0.020, N=10) and the SiN live spec both inherit `SOLID_STATE`: **f_sample = {S['fs_req']:.0f} Hz (16 kS/s), 1000 b/s, so the model band is up to the {S['band_hz']:.0f} Hz Nyquist** (`cell50.py`). Q61B shows accuracy collapses below ~16 samples per base. So 16 kS/s per channel is a floor.
**Answer: a cheaper 24-bit audio ADC meets the bandwidth (sample rate and passband) but NOT the DC-coupling requirement unless it is a DC-coupled model, and the cheapest converter that meets every registered clause is not an audio device at all (see the table).** Bandwidth alone: yes, any 24-bit audio ADC meets it (44.1-192 kS/s, passband well past 8 kHz). **It fails on a different clause: DC coupling.** The blocked-current LEVEL is the signal and a barcode event lasts ~{S['event_s']*1000:.0f} ms; an AC-coupled input with a high-pass corner f_hp keeps exp(-2 pi f_hp t) of a held level: {', '.join(f'{k}: {v:.1%}' for k, v in S['droop_150ms'].items())}. A typical audio interface corner (about 20 Hz) leaves essentially nothing.
Smallest in-band noise rms over the passing cells (model `class_noise`): protein **{MN['protein']['min_total_pA']:.3f} pA**, SiN **{MN['sin']['min_total_pA']:.3f} pA**; the ADC may add <= 5% in quadrature, i.e. <= 0.312x those. Full scale = +-2x the open-pore current (protein {MN['protein']['i_open_pA']:.0f} pA, SiN {MN['sin']['i_open_pA']:.0f} pA).

**SiN path** (limit {ds['limit_pA']:.2f} pA):
| candidate | price (point, incl. extras) | mark | (a) >=16 kS/s | (b) DC | ADC noise at that scale | verdict |
|---|---:|---|---|---|---:|---|
""" + "\n".join(cand) + f"""

**Protein path** (limit {dp['limit_pA']:.3f} pA):
| candidate | ADC noise at that scale | verdict |
|---|---:|---|
""" + "\n".join(cand_p) + f"""

**Chosen** (cheapest candidate that MEETS every registered clause): SiN: **{P['sin']['daq_chosen']}**; protein: **{P['protein']['daq_chosen']}**.
Consequences stated plainly:
* **Quantisation (clause c) is not the binding clause for any candidate of 16 bits or more.** With the amplifier gain set so +-2x the open-pore current fills the converter, an ideal 16-bit LSB is far below the smallest in-band noise (see the tables). So BOM line 8's "16-bit" is not wrong on resolution. The caveat: that is an ideal-ADC lower bound; a real 16-bit board's own analogue noise was not looked up and could be larger. What actually separates the candidates is **DC coupling, the host/driver burden, and price**.
* The ADS1256 board is the cheapest converter that meets all four clauses, and it is cheap because it is a 30 kSPS part. **Caveat the registered rule does not capture:** its sinc filter is -3 dB at **6,106 Hz** at 30 kSPS, below the model's 8 kHz Nyquist; the effect on accuracy was **not simulated**. The 15 kSPS setting (4,807 Hz) would be worse. The Waveshare demo code does not reach 30 kSPS out of the box (its wiki says so); custom SPI code is needed.
* The ES-9 class (DC-coupled audio ADC) probably meets it too, but its noise spec could not be read, so clause (c) is UNDETERMINED and at a snippet price of $679 it costs about 6x the whole ADS1256 chain.

## 4. Marks
MEASURED rows: the Axopatch asking price(s), the Boston Industries bundle, the ADS1256 board, the NI USB-6421 list price. Everything else is ASSUMED or NOT AVAILABLE; the full list with sources is in the tables above and in `results/xr/y0_bom.json`. Asking prices only, not transactions; none of the listings carries a date, so "read {S['date']}" is the only date.
"""
    q = """# Quote requests (DRAFTS, NOT SENT) -- Y0

Registered rule: these are drafts. Sending is Felix's to do (it is outward-facing). Until a reply exists the prices are NOT AVAILABLE in `results/xr/y0_bom.json`.

**Fill these in once, then paste into each message below:**
> YOUR NAME: [YOUR NAME]    YOUR EMAIL: [YOUR EMAIL]    SHIP-TO (city, country, postal code): [YOUR SHIP-TO ADDRESS]    PHONE (optional): [YOUR PHONE]    AFFILIATION (or "independent researcher"): [YOUR AFFILIATION]

Each request states, in one line, which spec number the quote resolves. When a reply arrives, replace the NOT AVAILABLE line in `y0_bom.py` (OTHER_QUOTES / the p7.x rows) and regenerate.

## 1. Elements e16 / eONE / ePatch (US supplier: nanoscaleLABS, LLC, info@nanoscalelabs.com, (703) 662-3276; contact form on nanoscalelabs.com/current-amplifiers)
**Resolves: the price of an amplifier that meets d_edge <= 0.015 pA/rtHz (the protein-path front end, X3 / XR5) and the input-referred noise density with a real chip + holder (the datasheet figure 0.0071 is open-circuit). Fills BOM-PROTEIN line p7.1/p7.2 and shrinks the $5,154 delta range.**
Subject: Quote request -- Elements e16 and eONE (single channel), [YOUR AFFILIATION]
> Hello, I am setting up a solid-state/protein nanopore recording rig and would like a quote (USD, delivered to [YOUR SHIP-TO ADDRESS]) for (1) one Elements eONE or one channel-equivalent of the e16, with the headstage/connector set, and (2) the lowest-cost configuration that meets <= 0.015 pA/rtHz input-referred current noise at 8 kHz, or (3) your datasheet's input-referred noise density for each model with a typical chip + holder capacitance. Please also say what the digitiser/DAQ requirements are (our target is 16 kS/s, DC-coupled) and whether any educational or small-lab pricing applies. Lead time? Thank you, [YOUR NAME], [YOUR EMAIL], [YOUR PHONE]

## 2. Tecella Pico 2 (distributor: Elliot Scientific, sales@elliotscientific.com, +44 (0)1582 766300; US OEM contact on a 2019 release may be stale)
**Resolves: the price and the datasheet noise (pA rms at a stated bandwidth, open input and with a holder) of a second candidate for the d_edge <= 0.015 pA/rtHz requirement (X3 / XR5, candidate 2). Fills BOM-PROTEIN "other front ends".**
Subject: Quote request -- Tecella Pico 2 (single channel), USD
> Hello, please quote (USD if possible; otherwise GBP ex-VAT) one Tecella Pico 2 with USB cable and software, and send the datasheet noise figure (pA rms and bandwidth, open input, and with a typical holder). I need DC-coupled recording at >= 16 kS/s. Do you ship to [YOUR SHIP-TO ADDRESS]? Thank you, [YOUR NAME], [YOUR EMAIL], [YOUR PHONE]

## 3. Molecular Devices Axopatch 200B, new (RFQ form: moleculardevices.com 'Request Pricing')
**Resolves: the new-unit price of the Axopatch 200B with CV 203BU headstage (BOM-PROTEIN lines p7.1 + p7.2; replaces the $1,500 ASSUMED headstage placeholder) and whether the model is still in production.**
> Request: new Axopatch 200B with CV 203BU headstage and cables, USD list price and lead time delivered to [YOUR SHIP-TO ADDRESS]; and whether the 200B remains in production. [YOUR NAME], [YOUR EMAIL], [YOUR AFFILIATION]

## 4. Question for the seller of the used 200B you would actually buy
**Resolves: whether the $3,850-$4,160 used listing includes a headstage (BOM-PROTEIN line p7.2, the widest-range line in the file, $500-$2,500 ASSUMED) and whether the unit meets its 0.13 pA rms noise spec.**
> Does the listing include the CV 203BU headstage, power cord, the headstage cable, and a pipette/chip holder? Was it tested for noise (open-circuit rms at 10 kHz, spec 0.13 pA)? Return terms? Shipping to [YOUR SHIP-TO ADDRESS]? (spwindustrial.com lists the 200B at $4,159.92 with a 1-year replacement warranty and does not say whether the headstage is included.) [YOUR NAME], [YOUR EMAIL]
"""
    return md, q


def write_md(S):
    md, q = render(S)
    (ROOT / "build" / "BOM_Y0.md").write_text(md, encoding="utf-8")
    (ROOT / "build" / "QUOTE_REQUESTS_Y0.md").write_text(q, encoding="utf-8")


if __name__ == "__main__":
    main()
