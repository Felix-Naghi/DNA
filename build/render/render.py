"""B6 renders: assembly (flow cell + headstage box + Faraday cage), exploded view of the flow cell, and a one-page system diagram.
Geometry comes from build/cad/flowcell_gen.py (the B1 parameters) and the box dimensions below. Run: python build/render/render.py
Outputs: build/render/assembly.png, exploded.png, system_diagram.png.
Marks: the cage (200 x 160 x 150 mm) and headstage box (Hammond 1590B, 112 x 60 x 31 mm) sizes are ASSUMED."""
import json, sys
from pathlib import Path
import numpy as np
import trimesh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cad"))
import flowcell_gen as G

NB = json.load(open(HERE.parent / "frontend" / "noise_budget.json"))
P = G.read_params()
CELL = G.Cell(P)
PARTS = CELL.parts()
LIGHT = np.array([0.4, -0.5, 0.75]); LIGHT /= np.linalg.norm(LIGHT)


def mesh_of(m):
    return G.to_trimesh(m)


def add_mesh(ax, tm, color, alpha=1.0, offset=(0, 0, 0), rot=None, edge=False):
    v = tm.vertices.copy()
    if rot is not None:
        v = v @ rot.T
    v = v + np.array(offset)
    tris = v[tm.faces]
    n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]); n /= (np.linalg.norm(n, axis=1, keepdims=True) + 1e-12)
    sh = 0.45 + 0.55 * np.clip(n @ LIGHT, 0, 1)
    base = np.array(matplotlib.colors.to_rgb(color))
    fc = np.clip(base[None, :] * sh[:, None], 0, 1)
    pc = Poly3DCollection(tris, facecolors=np.c_[fc, np.full(len(fc), alpha)], edgecolors=(0, 0, 0, 0.08) if edge else "none", linewidths=0.2)
    ax.add_collection3d(pc)
    return v


def box(ax, c0, c1, color, alpha=0.15, edge="k", lw=0.8):
    x0, y0, z0 = c0; x1, y1, z1 = c1
    V = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0], [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]])
    F = [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [1, 2, 6, 5], [0, 3, 7, 4]]
    ax.add_collection3d(Poly3DCollection([V[f] for f in F], facecolors=color, alpha=alpha, edgecolors=edge, linewidths=lw))


def tube(ax, p0, p1, color="gray", lw=1.5):
    ax.plot([p0[0], p1[0]], [p0[1], p1[1]], [p0[2], p1[2]], color=color, lw=lw)


def setup(ax, lim, elev=30, azim=-62):
    ax.set_xlim(*lim[0]); ax.set_ylim(*lim[1]); ax.set_zlim(*lim[2]); ax.set_box_aspect((lim[0][1] - lim[0][0], lim[1][1] - lim[1][0], lim[2][1] - lim[2][0]))
    ax.view_init(elev=elev, azim=azim); ax.set_axis_off()


def assembly():
    fig = plt.figure(figsize=(13, 9)); ax = fig.add_subplot(111, projection="3d")
    # Faraday cage 200 x 160 x 150 (translucent), floor at z = 0; foam feet on a 10 kg slab are drawn below
    box(ax, (-100, -80, 0), (100, 80, 150), "#b8c4d6", alpha=0.04, edge="#3a4a66", lw=0.8)
    box(ax, (-130, -105, -22), (130, 105, -6), "#8d8d8d", alpha=0.35, edge="k")        # paving slab
    for sx in (-1, 1):
        for sy in (-1, 1):
            box(ax, (sx * 95 - 8, sy * 70 - 8, -6), (sx * 95 + 8, sy * 70 + 8, 0), "#d4a017", alpha=0.95)   # sorbothane/foam feet
    # headstage box (Hammond 1590B): 112 x 60 x 31, lid on top, set at the cage centre
    hb = ((-56, -30, 0), (56, 30, 31))
    box(ax, *hb, "#9aa4b4", alpha=0.95, edge="k", lw=1.0)
    ax.text(0, -34, 33, "headstage box (ADA4530-1 TIA, battery)", fontsize=7, ha="center")
    # flow cell on the lid: assembly parts rotated so the cell axis is vertical, interface at z = 31 + 24
    zc = 31 + 20
    t = P["puck_t"]
    parts = PARTS["_asm"]
    cols = dict(trans="#7f9fd0", lower="#d8b24a", upper="#e8d38a", cis="#7f9fd0")
    for k, m in parts.items():
        add_mesh(ax, mesh_of(m), cols[k], offset=(0, 0, zc))
    # tubing: 1/16 in PTFE lines leaving the cell sideways and exiting through the cage wall
    bw = P["block_w"]
    for dz, y in ((-CELL.block_h + 4, 0), (CELL.block_h - 4, 0)):
        tube(ax, (-bw / 2, y, zc + dz), (-100, y, zc + dz + 8), "#e8e8e8", 2)
        tube(ax, (bw / 2, y, zc + dz), (100, y, zc + dz + 8), "#e8e8e8", 2)
    # electrode leads (to the headstage IN turret and BIAS) as thin lines
    tube(ax, (0, bw / 2, zc + CELL.block_h / 2), (0, 22, 31), "#b8860b", 1.2); tube(ax, (0, bw / 2, zc - CELL.block_h / 2), (12, 24, 31), "#b8860b", 1.2)
    # coax to the DAQ outside the cage; Pi + Waveshare board
    tube(ax, (56, 0, 15), (100, 0, 15), "k", 1.6); tube(ax, (100, 0, 15), (170, 0, 15), "k", 1.6)
    box(ax, (150, -40, 0), (205, 40, 24), "#2e7d32", alpha=0.85, edge="k"); ax.text(178, 0, 40, "Raspberry Pi + Waveshare AD/DA\n(outside the cage)", fontsize=7, ha="center")
    ax.text(0, -92, 150, "Faraday cage 200 x 160 x 150 mm (ASSUMED), grounded at ONE point", fontsize=7, ha="center")
    ax.text(0, 0, -30, "10 kg paving slab on foam feet", fontsize=7, ha="center")
    ax.text(-100, 0, zc + 30, "1/16 in PTFE tubing\\n(cis, trans: 2 lines each side)", fontsize=6.5)
    setup(ax, [(-135, 215), (-110, 110), (-25, 160)], elev=32, azim=-62)
    ax.set_title("SiN-BARCODE rig, assembly (B1 CAD + enclosure + cage; sizes of box and cage ASSUMED)", fontsize=10)
    fig.savefig(HERE / "assembly.png", dpi=150, bbox_inches="tight"); plt.close(fig)


def exploded():
    fig = plt.figure(figsize=(11, 10)); ax = fig.add_subplot(111, projection="3d")
    off = dict(trans=-42, lower=-14, upper=14, cis=42)
    cols = dict(trans="#7f9fd0", lower="#d8b24a", upper="#e8d38a", cis="#7f9fd0")
    names = dict(trans="trans half-cell (PETG)", lower="puck_lower (resin): chip pocket + trans micro groove", upper="puck_upper (resin): cis micro groove", cis="cis half-cell (PETG)")
    for k, m in PARTS["_asm"].items():
        v = add_mesh(ax, mesh_of(m), cols[k], offset=(0, 0, off[k]), edge=True)
        ax.text(P["block_w"] / 2 + 6, 0, off[k] + (4 if k in ("cis", "upper") else -2), names[k], fontsize=7)
    # o-rings and chip as small rings / disc
    th = np.linspace(0, 2 * np.pi, 80)
    for z, r, c, lab in ((off["upper"] - 3.0 + 0.25, P["mo_id"] / 2 + P["mo_cs"] / 2, "k", "micro o-ring (cis)"), (off["lower"] + 0.1, P["mo_id"] / 2 + P["mo_cs"] / 2, "k", "micro o-ring (trans)"),
                         (off["upper"] + 3.0 - CELL.lo_gd / 2, P["lo_id"] / 2 + P["lo_cs"] / 2, "#222", "AS568-109 (cis side)"), (off["lower"] - 3.0 + CELL.lo_gd / 2, P["lo_id"] / 2 + P["lo_cs"] / 2, "#222", "AS568-109 (trans side)")):
        ax.plot(r * np.cos(th), r * np.sin(th), np.full_like(th, z), color=c, lw=2.2)
    ax.plot(1.5 * np.cos(th), 1.5 * np.sin(th), np.full_like(th, off["lower"] + 0.05), color="crimson", lw=3)
    ax.text(-4, 0, off["lower"] + 6, "chip: Norcada NT005X", fontsize=7, color="crimson")
    for z0, z1 in ((off["trans"] + 18, off["lower"] - 4), (off["lower"] + 4, off["upper"] - 4), (off["upper"] + 4, off["cis"] - 18)):
        ax.plot([0, 0], [0, 0], [z0, z1], color="gray", ls=":", lw=1)
    for sx in (-1, 1):
        for sy in (-1, 1):
            ax.plot([sx * P["screw_pitch"]] * 2, [sy * P["screw_pitch"]] * 2, [off["trans"] - 4, off["cis"] + 8], color="#555", lw=1.4)
    ax.text(0, -26, off["cis"] + 12, "4 x M3 bolts + thumb-nuts", fontsize=7, ha="center")
    setup(ax, [(-24, 62), (-24, 24), (-70, 62)], elev=18, azim=-50)
    ax.set_title("Flow cell, exploded: a chip change lifts the cis block and the cartridge; tubing and electrodes stay on the half-cells", fontsize=9)
    fig.savefig(HERE / "exploded.png", dpi=150, bbox_inches="tight"); plt.close(fig)


def system_diagram():
    c1p = HERE.parent.parent / "results" / "xr" / "c1a_summary.json"
    if c1p.exists():
        c1 = json.load(open(c1p))["primary"]
        C1TXT = (f"C1 detector hook:NL NOT wired: C1 {c1['verdict']}NL(P {c1['P']:.4f} vs 0.25;NLobelisk: no role)" if c1["verdict"] == "KILL" else f"C1 hook: not wiredNL(C1 {c1['verdict']},NLtweezer model only)")
    else:
        C1TXT = "C1 detector hook:NLNOT wired (C1 not run)"
    C1TXT = C1TXT.replace("NL", chr(10))
    S = NB["scenarios"]; mid = [k for k in S if k.startswith("MID (")][0]
    T = S[mid]["terms_pA_rtHz"]["6106 Hz"]; T1 = S[mid]["terms_pA_rtHz"]["1000 Hz"]
    fig, ax = plt.subplots(figsize=(17, 10)); ax.set_xlim(0, 34); ax.set_ylim(0, 20); ax.axis("off")

    def block(x, y, w, h, text, fc, ec="k"):
        ax.add_patch(plt.Rectangle((x, y), w, h, fc=fc, ec=ec, lw=1.4)); ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=8)

    def arrow(x0, y0, x1, y1, color="#1f4e9c", lw=2.6, text=None):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=lw, color=color))
        if text: ax.text((x0 + x1) / 2, (y0 + y1) / 2 + 0.45, text, fontsize=7, ha="center", color=color)
    def noise(x, y, text):
        ax.text(x, y, text, fontsize=7, color="crimson", ha="center", va="center", bbox=dict(boxstyle="round,pad=0.25", fc="#fff0f0", ec="crimson", lw=0.8))
    ax.text(17, 19.3, "SiN-BARCODE: system diagram (signal path in blue, noise contributors in red, marks in the text)", ha="center", fontsize=12, fontweight="bold")
    # fluidics
    ax.add_patch(plt.Rectangle((0.3, 11.3), 8.4, 7.4, fc="#eaf2fb", ec="#3a6ea5", ls="--", lw=1.2)); ax.text(0.5, 18.3, "FLUIDICS (flow cell, printed: cad/FLOWCELL.md)", fontsize=8, color="#3a6ea5")
    block(0.8, 15.2, 2.3, 1.8, "syringe + 0.2 um\nfilter, cis", "white"); block(0.8, 12.0, 2.3, 1.8, "syringe +\nfilter, trans", "white")
    block(4.2, 12.4, 3.9, 4.5, "cis chamber 100 uL\n| NT005X chip (30 nm SiN,\n50 um window, pore by CBD) |\ntrans chamber 100 uL", "#dfe9f7")
    arrow(3.1, 16.1, 4.2, 15.6, "#3a6ea5", 1.5); arrow(3.1, 12.9, 4.2, 13.4, "#3a6ea5", 1.5)
    noise(6.2, 11.0, f"pore thermal 0.010 pA/rtHz\n(sqrt(4kT G), 5 nm pore, 6.1 nS)\n+ pore 1/f (grows as V^n: M1)")
    # electrodes
    block(9.4, 15.6, 2.4, 1.6, "cis electrode\nAg/AgCl 550015", "#f7ead0"); block(9.4, 12.4, 2.4, 1.6, "trans electrode\nAg/AgCl 550015", "#f7ead0")
    arrow(8.1, 15.6, 9.4, 16.2, "#b8860b", 1.5); arrow(8.1, 13.4, 9.4, 13.2, "#b8860b", 1.5)
    # headstage
    ax.add_patch(plt.Rectangle((12.4, 9.8), 10.0, 9.0, fc="#f2f2f2", ec="gray", ls=":", lw=1.4)); ax.text(12.6, 18.4, "HEADSTAGE BOX (grounded Al, battery, guard)", fontsize=8, color="gray")
    block(13.0, 14.4, 3.4, 2.4, "U1 ADA4530-1\nTIA, R1 = 1 GOhm\n(1 V per nA)", "#e8f0ff"); block(17.4, 14.4, 3.6, 2.4, "U2A stage 2:\nlead compensation,\ngain -1, divider 3.4", "#e8f0ff")
    block(13.0, 10.6, 3.4, 2.0, "bias path\nDAC 0-5 V -> +-200 mV", "#fff7e0")
    arrow(11.8, 16.4, 13.0, 15.8); arrow(16.4, 15.6, 17.4, 15.6, text="OUT1")
    arrow(13.0, 11.6, 11.9, 13.0, "#b8860b", 1.8, "BIAS")
    noise(14.7, 18.0, f"R1 Johnson 4kT/R1:\n{T['Rf Johnson 4kT/Rf']:.4f} pA/rtHz (flat)")
    noise(18.8, 12.6, f"en x 2 pi f C_in (C_chip {S[mid]['C_chip_pF']:.0f} pF):\n{T1['en x 2 pi f C_in (amp + bias path)']:.3f} at 1 kHz,\n{T['en x 2 pi f C_in (amp + bias path)']:.2f} at 6.1 kHz pA/rtHz")
    noise(21.4, 10.8, f"chip dielectric loss {T['chip dielectric loss']:.3f}\nstage 2/ADC {T['stage 2 / ADC (referred to input)']:.4f} pA/rtHz")
    # DAQ
    block(24.0, 14.4, 4.4, 2.4, "Waveshare AD/DA\nADS1256 24 bit,\nsinc5, 30 kSPS, -3 dB 6.1 kHz,\nPGA 1, DC coupled", "#e6f4e6"); arrow(21.0, 15.6, 24.0, 15.6, text="OUT2 +-4.4 V, BNC")
    noise(26.2, 12.6, "ADC 10.7 uVrms at 30 kSPS PGA 1\n(= 0.004 pA after the divider and 1 GOhm)")
    block(24.0, 9.6, 4.4, 2.0, "Raspberry Pi (owned)\nSPI mode 1, DRDY poll,\nads1256_stream.c", "#e6f4e6"); arrow(26.2, 14.4, 26.2, 11.6, text="SPI")
    arrow(25.0, 11.6, 25.0, 14.4, "#b8860b", 1.5, "DAC_IN")
    # software
    ax.add_patch(plt.Rectangle((0.3, 0.6), 33.4, 7.7, fc="#f6f1fb", ec="#7a4fa3", ls="--", lw=1.2)); ax.text(0.5, 7.9, "HOST SOFTWARE (build/firmware, build/analysis)", fontsize=8, color="#7a4fa3")
    block(1.0, 4.2, 4.6, 2.6, "acquire.py\ncode -> pA (cal.json),\nrecords .npz + meta.json", "white"); block(6.6, 4.2, 4.6, 2.6, "detect.py (online)\n15-40 % blockade,\nhysteresis, NOISY flag", "white")
    block(12.2, 4.2, 4.6, 2.6, "run_all.py fitters\nM1 PSD, M2 G, M3 s_b,\nM4 dwell", "white"); block(17.8, 4.2, 5.0, 2.6, "decode.py\nevents -> levels -> calls,\nNO-CALL rule (R1-R4)", "white")
    block(23.8, 4.2, 4.6, 2.6, C1TXT, "#f0f0f0", ec="gray"); block(29.0, 4.2, 4.2, 2.6, "bench decisions:\nPASS/FAIL per M1-M4", "#fffbe6")
    for x in (5.6, 11.2, 16.8, 22.8, 28.4):
        arrow(x, 5.5, x + 1.0, 5.5, "#7a4fa3", 1.8)
    arrow(26.2, 9.6, 3.3, 6.8, "#1f4e9c", 2.4, None); ax.text(14.0, 8.6, "raw 30 kS/s stream (DC coupled, timestamps, gap log)", fontsize=7.5, color="#1f4e9c", ha="center")
    ax.text(1.0, 2.6, "SIGNAL PATH: pore current -> Ag/AgCl -> IN -> U1 (1 V/nA) -> U2A (lead) -> divider -> ADS1256 sinc5 -> Pi -> events -> levels -> calls", fontsize=8.5, color="#1f4e9c")
    ax.text(1.0, 1.7, f"PREDICTED i_white (front end, model chip): {S[mid]['i_white_eff_pA_rtHz']:.2f} pA/rtHz: below the 1 pA/rtHz SiN requirement, {S[mid]['i_white_eff_pA_rtHz'] / 0.030:.1f}x above Q75's 0.030 ceiling; this front end is for SiN only (A1: 0.030 never passes on the protein path)", fontsize=8.5, color="crimson")
    fig.savefig(HERE / "system_diagram.png", dpi=140, bbox_inches="tight"); plt.close(fig)


if __name__ == "__main__":
    assembly(); exploded(); system_diagram(); print("wrote renders in", HERE)
