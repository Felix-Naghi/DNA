"""B2 noise budget of the SiN headstage (ADA4530-1 TIA, 1 Gohm feedback) -> build/frontend/noise_budget.json + noise_spectrum.png.
Run: python build/frontend/noise_budget.py
Every datasheet number is read from build/datasheet_facts.json (MEASURED); every design/layout number below is marked in PARAMS (ASSUMED or CHOSEN)."""
import json, math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
F = json.load(open(HERE.parent / "datasheet_facts.json"))
kB, T, q = F["constants"]["kB"], F["constants"]["T_K"], F["constants"]["q"]
eps0, epsr = F["constants"]["eps0"], F["constants"]["eps_SiN"]
SIG = F["constants"]["sigma_1M_KCl_S_per_m"]
A4530, ADS, NT = F["ADA4530-1"], F["ADS1256"], F["NT005X"]

PARAMS = {  # value, mark, note
    "Rf_ohm": (1.0e9, "CHOSEN", "the brief's 1 Gohm feedback resistor"),
    "Cf_pF": (0.15, "ASSUMED", "parasitic capacitance of a 1 Gohm high-value SMD/axial resistor, typically 0.05-0.25 pF; guarded layout; trimmed in B5"),
    "Cin_amp_pF": (A4530["cin_pF"]["v"], "MEASURED", "ADA4530-1 input capacitance"),
    "Cstray_pF": (3.0, "ASSUMED", "PCB + connector + 50 mm of guarded lead to the electrode, guard-driven"),
    "en_white_nV": (A4530["en_nV_rtHz_10kHz"]["v"], "MEASURED", "ADA4530-1 at 10 kHz"),
    "en_corner_Hz": (None, "DERIVED", "from the 16 nV/rtHz at 1 kHz and 14 at 10 kHz points; checked against 80 nV at 10 Hz"),
    "in_fA": (A4530["in_fA_rtHz_0p1Hz"]["v"], "MEASURED", "ADA4530-1 current noise"),
    "Ib_fA": (A4530["ib_max_fA"]["v"], "MEASURED", "max bias current: shot noise sqrt(2 q Ib), an upper bound"),
    "e_bias_nV": (10.0, "ASSUMED", "noise of the bias path (DAC8552 divided 10:1, RC-filtered, buffered); acts across the chip capacitance like en"),
    "adc_divider": (3.5, "CHOSEN", "divider between the +-4.4 V stage-2 output and the ADS1256 input (buffer-on common-mode range is 0.1-3.0 V: VCM 1.5 V +- 1.25 V at full scale)"),
    "e_stage2_nV": (10.0, "ASSUMED", "second-stage op amp (OPA2192-class)"),
    "tan_delta": (1.0e-3, "ASSUMED", "dielectric loss factor of the SiN/Si chip capacitance"),
    "oring_id_mm": (1.0, "ASSUMED", "front-face wetted diameter (the micro o-ring inner diameter; fluid wets the chip up to the o-ring)"),
    "back_opening_um": (None, "DERIVED", "KOH-etched pyramid opening on the back: window + 2 x 200 um / tan(54.74 deg)"),
    "G_pore_nS": (None, "DERIVED", "cylinder-plus-access model of synth.py, d = 5 nm, L = 30 nm (NT005X), 1 M KCl"),
}
FS = 30000.0
FCLK = ADS["fclkin_Hz"]["v"]


def en_density(f):
    w = PARAMS["en_white_nV"][0] * 1e-9
    f1k, e1k = 1e3, A4530["en_nV_rtHz_1kHz"]["v"] * 1e-9
    fc = f1k / ((e1k / w) ** 2 - 1)
    return w * np.sqrt(1 + fc / np.asarray(f, dtype=float)), fc


def sinc5_response(f, fclk=FCLK, num_ave=1):
    """ADS1256 |H(f)| from the data sheet's Equation 2 (sinc5 x averager)."""
    f = np.asarray(f, dtype=float)
    x = np.pi * f / fclk
    with np.errstate(divide="ignore", invalid="ignore"):
        s5 = np.abs(np.sin(256 * x) / (64 * np.sin(4 * x))) ** 5
        av = np.abs(np.sin(256 * num_ave * x) / (num_ave * np.sin(256 * x)))
    s5 = np.where(np.isfinite(s5), s5, 1.0)
    av = np.where(np.isfinite(av), av, 1.0) if num_ave > 1 else 1.0
    return s5 * av


def G_pore_nS(d_nm, L_nm):
    d, L = d_nm * 1e-9, L_nm * 1e-9
    return 1e9 / (4 * L / (SIG * math.pi * d * d) + 1 / (SIG * d))


def chip_capacitance_pF(oring_id_mm=1.0, hole_mm=None, t_nm=None):
    """ASSUMED model: floating Si frame; cis fluid -> SiN (t) -> Si -> SiN walls of the KOH pyramid -> trans fluid.
    Front face wetted over pi (ID/2)^2 (minus the window); back pyramid walls wetted. Series of the two SiN capacitors, plus the membrane window itself in parallel."""
    t = (t_nm or NT["membrane_nm"]["v"]) * 1e-9
    win = NT["window_um"]["v"] * 1e-6
    d_front = (hole_mm if hole_mm else oring_id_mm) * 1e-3
    A_front = math.pi * (d_front / 2) ** 2 - win ** 2
    depth = NT["frame_thickness_um"]["v"] * 1e-6
    open_back = win + 2 * depth / math.tan(math.radians(54.74))
    slant = depth / math.sin(math.radians(54.74))
    A_walls = 4 * 0.5 * (win + open_back) * slant
    C = lambda A: eps0 * epsr * A / t
    Cf_, Cb_ = C(A_front), C(A_walls)
    C_win = C(win ** 2)
    return (Cf_ * Cb_ / (Cf_ + Cb_) + C_win) * 1e12, dict(A_front_mm2=A_front * 1e6, A_walls_mm2=A_walls * 1e6, open_back_um=open_back * 1e6, C_front_pF=Cf_ * 1e12, C_walls_pF=Cb_ * 1e12, C_window_pF=C_win * 1e12)


def terms(f, Ctot_pF, Cchip_pF, Rf=None, Cf_pF=None):
    """Input-referred current noise density terms, A/rtHz, at frequencies f (Hz)."""
    Rf = Rf or PARAMS["Rf_ohm"][0]
    f = np.asarray(f, dtype=float)
    en, _ = en_density(f)
    w = 2 * np.pi * f
    Ct = Ctot_pF * 1e-12
    e_tot = np.sqrt(en ** 2 + (PARAMS["e_bias_nV"][0] * 1e-9) ** 2)
    out = {
        "Rf Johnson 4kT/Rf": np.sqrt(4 * kB * T / Rf) * np.ones_like(f),
        "amp current noise": np.sqrt((PARAMS["in_fA"][0] * 1e-15) ** 2 + 2 * q * PARAMS["Ib_fA"][0] * 1e-15) * np.ones_like(f),
        "en x 2 pi f C_in (amp + bias path)": e_tot * w * Ct,
        "chip dielectric loss": np.sqrt(4 * kB * T * PARAMS["tan_delta"][0] * w * Cchip_pF * 1e-12),
        "stage 2 / ADC (referred to input)": None,
    }
    # stage 2 and ADC, referred to the input through the (compensated) 1/Rf: flat after compensation, sinc5-weighted elsewhere
    e2 = PARAMS["e_stage2_nV"][0] * 1e-9
    NEB = np.trapezoid(sinc5_response(np.linspace(0, FS / 2, 4000)) ** 2, np.linspace(0, FS / 2, 4000))
    e_adc = ADS["noise_uVrms_buffer_on_pga1"]["v"]["30000"] * 1e-6 / math.sqrt(NEB)
    Cf = (Cf_pF if Cf_pF else PARAMS["Cf_pF"][0]) * 1e-12
    out["stage 2 / ADC (referred to input)"] = np.sqrt(e2 ** 2 + (e_adc * PARAMS["adc_divider"][0]) ** 2) * np.sqrt(1 + (w * Rf * Cf) ** 2) / Rf
    return out


def tia_response(f, Ctot_pF, Rf=None, Cf_pF=None, gbp=None):
    """Uncompensated TIA closed loop: Vout/Iin = -Zf / (1 + NG/A), A = GBP/(j f) (single pole), NG = 1 + Zf/Zin."""
    Rf = Rf or PARAMS["Rf_ohm"][0]; Cf = (Cf_pF if Cf_pF else PARAMS["Cf_pF"][0]) * 1e-12; gbp = (gbp or A4530["gbp_MHz"]["v"]) * 1e6
    s = 2j * np.pi * np.asarray(f, dtype=float)
    Zf = Rf / (1 + s * Rf * Cf); Zin = 1 / (s * Ctot_pF * 1e-12)
    NG = 1 + Zf / Zin; A = gbp / s
    return -Zf / (1 + NG / A)


def bw3(Ctot_pF, **kw):
    f = np.logspace(0, 6, 6000)
    H = np.abs(tia_response(f, Ctot_pF, **kw)); H0 = H[0]
    below = np.flatnonzero(H < H0 / math.sqrt(2))
    return float(f[below[0]]) if below.size else float("inf")


def main():
    en, fc = en_density(np.array([10.0, 1e3, 1e4]))
    PARAMS["en_corner_Hz"] = (fc, "DERIVED", PARAMS["en_corner_Hz"][2])
    Cchip_mid, geo = chip_capacitance_pF(PARAMS["oring_id_mm"][0])
    Cchip_small, geo_small = chip_capacitance_pF(0.3)
    PARAMS["back_opening_um"] = (geo["open_back_um"], "DERIVED", PARAMS["back_opening_um"][2])
    Gp = G_pore_nS(5.0, NT["membrane_nm"]["v"]); PARAMS["G_pore_nS"] = (Gp, "DERIVED", PARAMS["G_pore_nS"][2])
    scen = {"LOW (insulated frame, 20 pF)": 20.0, f"MID (model, o-ring ID {PARAMS['oring_id_mm'][0]:g} mm, floating Si)": Cchip_mid,
            f"MID-small (wetted dia 0.3 mm)": Cchip_small, "HIGH (1000 pF)": 1000.0}
    Cfix = PARAMS["Cin_amp_pF"][0] + PARAMS["Cstray_pF"][0]
    fgrid = np.logspace(0, math.log10(15000), 600)
    fs_pts = [100.0, 1000.0, 6106.0, 15000.0]
    NEBgrid = np.linspace(0, FS / 2, 4000)
    NEB = float(np.trapezoid(sinc5_response(NEBgrid) ** 2, NEBgrid))
    res = dict(params={k: dict(v=v[0], mark=v[1], note=v[2]) for k, v in PARAMS.items()}, chip_geometry=geo, chip_geometry_small=geo_small,
               pore_thermal_pA_rtHz=math.sqrt(4 * kB * T * Gp * 1e-9) * 1e12, NEB_sinc5_Hz=NEB, scenarios={})
    for name, Cc in scen.items():
        Ct = Cc + Cfix
        tt = terms(fgrid, Ct, Cc)
        tot = np.sqrt(sum(v ** 2 for v in tt.values()))
        H2 = sinc5_response(fgrid) ** 2
        # rms over 0..15 kHz weighted by the true sinc5 response (what the DAQ passes), and effective flat density
        rms = math.sqrt(np.trapezoid(tot ** 2 * H2, fgrid))
        i_eff = rms / math.sqrt(np.trapezoid(H2, fgrid))
        row = dict(C_chip_pF=Cc, C_total_pF=Ct, i_white_eff_pA_rtHz=i_eff * 1e12, rms_pA_sinc5_weighted=rms * 1e12,
                   tia_bw_minus3dB_Hz=bw3(Ct), tia_bw_rolloff_Cf_only_Hz=1 / (2 * math.pi * PARAMS["Rf_ohm"][0] * PARAMS["Cf_pF"][0] * 1e-12), terms_pA_rtHz={})
        for f0 in fs_pts:
            tf = terms(np.array([f0]), Ct, Cc)
            row["terms_pA_rtHz"][f"{f0:g} Hz"] = {k: float(v[0] * 1e12) for k, v in tf.items()}
            row["terms_pA_rtHz"][f"{f0:g} Hz"]["TOTAL front end"] = float(np.sqrt(sum(v[0] ** 2 for v in tf.values())) * 1e12)
        # with the pore: thermal + front end
        row["total_with_pore_thermal_eff_pA_rtHz"] = math.sqrt(i_eff ** 2 * 1e24 + res["pore_thermal_pA_rtHz"] ** 2)
        res["scenarios"][name] = row
    res["requirements"] = dict(sin_requirement_pA_rtHz=1.0, q75_home_ceiling_pA_rtHz=0.030, protein_class_requirement_pA_rtHz=0.015, axopatch_d_edge_pA_rtHz=0.00225)
    for name, row in res["scenarios"].items():
        row["vs_1pA"] = "PASS" if row["i_white_eff_pA_rtHz"] <= 1.0 else "FAIL"
        row["vs_0p030_home_ceiling"] = "BELOW" if row["i_white_eff_pA_rtHz"] <= 0.030 else "ABOVE"
        row["vs_0p015_protein"] = "BELOW" if row["i_white_eff_pA_rtHz"] <= 0.015 else "ABOVE"
    # alias check: sinc5 attenuation at the frequencies that fold onto 0-6 kHz
    res["sinc5_attenuation_dB"] = {f"{f:g}": float(20 * np.log10(sinc5_response(f))) for f in (6106.0, 15000.0, 24000.0, 30000.0, 36000.0, 54000.0)}
    res["sinc5_minus3dB_Hz_check"] = float(np.interp(1 / math.sqrt(2), sinc5_response(np.linspace(0, 15000, 15001))[::-1], np.linspace(0, 15000, 15001)[::-1]))
    # figure
    fig, axs = plt.subplots(1, 2, figsize=(14, 5.4))
    ax = axs[0]
    mid = [k for k in scen if k.startswith("MID (")][0]
    tt = terms(fgrid, scen[mid] + Cfix, scen[mid])
    for k, v in tt.items():
        ax.loglog(fgrid, v * 1e12, label=k)
    tot = np.sqrt(sum(v ** 2 for v in tt.values()))
    ax.loglog(fgrid, tot * 1e12, "k", lw=2.2, label="TOTAL front end")
    ax.axhline(res["pore_thermal_pA_rtHz"], color="gray", ls="--", label="pore thermal sqrt(4kT G), 5 nm pore")
    ax.axhline(1.0, color="r", ls=":", label="SiN requirement 1 pA/rtHz"); ax.axhline(0.030, color="m", ls=":", label="Q75 home ceiling 0.030")
    ax.set_xlabel("frequency (Hz)"); ax.set_ylabel("input-referred current noise (pA/rtHz)"); ax.set_ylim(1e-4, 10)
    ax.set_title(f"Noise terms, {mid}", fontsize=9); ax.legend(fontsize=6.5, loc="upper left"); ax.grid(alpha=0.3, which="both")
    ax = axs[1]
    H2 = sinc5_response(fgrid) ** 2
    for name, Cc in scen.items():
        tt = terms(fgrid, Cc + Cfix, Cc); tot = np.sqrt(sum(v ** 2 for v in tt.values()))
        ax.loglog(fgrid, tot * 1e12, label=name + " front end")
        ax.loglog(fgrid, tot * 1e12 * np.sqrt(H2), "--", lw=0.9, color=ax.lines[-1].get_color())
    ax.axhline(1.0, color="r", ls=":"); ax.axhline(0.030, color="m", ls=":")
    ax.set_xlabel("frequency (Hz)"); ax.set_ylabel("pA/rtHz  (solid: at the input; dashed: after the ADS1256 sinc5, what M1's Welch PSD shows)")
    ax.set_title("Sealed-chip spectrum M1 should return, by chip capacitance (aliasing folds not drawn)", fontsize=9)
    ax.legend(fontsize=6.5); ax.grid(alpha=0.3, which="both"); ax.set_ylim(1e-4, 10)
    fig.tight_layout(); fig.savefig(HERE / "noise_spectrum.png", dpi=150)
    json.dump(res, open(HERE / "noise_budget.json", "w"), indent=1)
    for name, row in res["scenarios"].items():
        print(f"{name:60s} Ctot {row['C_total_pF']:7.1f} pF  i_white_eff {row['i_white_eff_pA_rtHz']:.4f} pA/rtHz  TIA -3dB {row['tia_bw_minus3dB_Hz']:.0f} Hz  {row['vs_1pA']} 1pA, {row['vs_0p030_home_ceiling']} 0.030")
    print("pore thermal", round(res["pore_thermal_pA_rtHz"], 4), "NEB", round(NEB, 1), "sinc5 -3dB check", round(res["sinc5_minus3dB_Hz_check"], 1), "(datasheet 6106)")
    print("chip C", round(Cchip_mid, 1), "pF", geo, "small", round(Cchip_small, 1))


if __name__ == "__main__":
    main()
