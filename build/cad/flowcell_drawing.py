"""Dimensioned drawing of the flow cell: section through the assembly (y = 0 plane) plus a chip-stack detail. Dimensions come from flowcell_report.json.
Run: python build/cad/flowcell_drawing.py  ->  build/cad/flowcell_drawing.png"""
import json
from pathlib import Path
import numpy as np
import trimesh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

HERE = Path(__file__).resolve().parent
R = json.load(open(HERE / "flowcell_report.json"))
P, D = R["params"], R["derived"]
COL = {"block_trans": "#9bb3d1", "puck_lower": "#d8c27a", "puck_upper": "#e8d9a0", "block_cis": "#9bb3d1"}


import sys
sys.path.insert(0, str(HERE))
import flowcell_gen as G
from manifold3d import Manifold
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch

_CELL = G.Cell(G.read_params())
_PARTS = _CELL.parts()


def section(name, z_off, mirror=False):
    """Cross-section polygons (x, z) of a part at y = 0: slab-intersect, rotate y->z, project."""
    m = _PARTS[name]
    if mirror:
        m = m.mirror([0, 0, 1])
    m = m.translate([0, 0, z_off])
    slab = Manifold.cube([200, 0.02, 200]).translate([-100, -0.01, -100])
    sl = (m ^ slab).rotate([90, 0, 0])          # (x,y,z) -> (x,-z,y)... project to xy: (x, -z)
    cs = sl.project()
    return [np.array(pg) * np.array([1, -1]) for pg in cs.to_polygons()]


def draw_polys(ax, polys, color):
    verts, codes = [], []
    for pg in polys:
        verts.extend(list(pg) + [pg[0]]); codes.extend([MPath.MOVETO] + [MPath.LINETO] * (len(pg) - 1) + [MPath.CLOSEPOLY])
    if verts:
        ax.add_patch(PathPatch(MPath(verts, codes), fc=color, ec="k", lw=0.6))


def dim(ax, x0, z0, x1, z1, text, off=0.0, horiz=True):
    ax.annotate("", xy=(x1, z1), xytext=(x0, z0), arrowprops=dict(arrowstyle="<->", lw=0.7, color="crimson"))
    ax.text((x0 + x1) / 2 + (0 if horiz else off), (z0 + z1) / 2 + (off if horiz else 0), text, color="crimson", fontsize=7, ha="center", va="center",
            bbox=dict(fc="white", ec="none", pad=0.4))


def main():
    t, rd = P["puck_t"], P["recess_depth"]; bh = D["block_h_mm"]; bw = P["block_w"]
    fig, axs = plt.subplots(1, 2, figsize=(15, 8.2), gridspec_kw=dict(width_ratios=[1.15, 1]))
    ax = axs[0]
    draw_polys(ax, section("block_trans", 0, mirror=True), COL["block_trans"])
    draw_polys(ax, section("puck_lower", -t), COL["puck_lower"])
    draw_polys(ax, section("puck_upper", 0), COL["puck_upper"])
    draw_polys(ax, section("block_cis", 0), COL["block_cis"])
    ax.set_aspect("equal"); ax.set_xlim(-bw / 2 - 8, bw / 2 + 8); ax.set_ylim(-bh - 3, bh + 3)
    ax.set_title("Section through y = 0 (cis block top, trans block bottom; mm)", fontsize=9)
    dim(ax, -bw / 2, bh + 1.5, bw / 2, bh + 1.5, f"{bw:g} block width", 0.8)
    dim(ax, bw / 2 + 2, 0, bw / 2 + 2, bh, f"{bh:.2f} block height", -0.0, horiz=False)
    dim(ax, bw / 2 + 5, -t, bw / 2 + 5, t, f"2 x {t:g} cartridge", 0, horiz=False)
    dim(ax, -P["puck_d"] / 2, -bh - 1.5, P["puck_d"] / 2, -bh - 1.5, f"{P['puck_d']:g} cartridge dia", -0.9)
    dim(ax, -P["chamber_d"] / 2, bh * 0.55, P["chamber_d"] / 2, bh * 0.55, f"{P['chamber_d']:g} chamber dia", 0.8)
    dim(ax, -bw / 2 - 3, rd, -bw / 2 - 3, rd + D["chamber_h_mm"], f"{D['chamber_h_mm']:.2f} chamber ({P['chamber_uL']:g} uL)", 0, horiz=False)
    ax.text(0, bh + 3.0, "CIS (top)", ha="center", fontsize=8); ax.text(0, -bh - 3.0, "TRANS (bottom)", ha="center", fontsize=8)
    ax.set_xlabel("x (mm)"); ax.set_ylabel("z (mm), interface plane at z = 0")
    # detail
    ax = axs[1]
    for n, off, col, mir in (("puck_lower", -t, COL["puck_lower"], False), ("puck_upper", 0, COL["puck_upper"], False)):
        draw_polys(ax, section(n, off, mir), col)
    ax.set_aspect("equal"); ax.set_xlim(-5.2, 5.2); ax.set_ylim(-2.2, 2.2)
    # chip as a rectangle
    chip_w = P["chip_d"] if int(P["chip_shape"]) == 0 else P["chip_sq"]
    zc = -(D["pocket_h_mm"] - P["chip_t"])
    ax.add_patch(plt.Rectangle((-chip_w / 2, -D["pocket_h_mm"]), chip_w, P["chip_t"], fc="#6a6a6a", ec="k", lw=0.6))
    ax.set_title("Chip stack detail (chip drawn dark; micro o-rings sit in the grooves either side of it)", fontsize=9)
    ho = D["micro_groove_in_d_mm"] / 2; hi = D["micro_groove_out_d_mm"] / 2
    dim(ax, -P["pocket_d"] / 2 if False else -(P["chip_d"] + 2 * P["chip_clear"]) / 2, -1.6, (P["chip_d"] + 2 * P["chip_clear"]) / 2, -1.6, f"{P['chip_d'] + 2 * P['chip_clear']:.2f} pocket", -0.25)
    dim(ax, -hi, 1.45, hi, 1.45, f"{D['micro_groove_out_d_mm']:.2f} groove OD", 0.2)
    dim(ax, -ho, 1.0, ho, 1.0, f"{D['micro_groove_in_d_mm']:.2f} groove ID = o-ring ID", 0.2)
    dim(ax, -P["hole_d"] / 2, -1.9, P["hole_d"] / 2, -1.9, f"{P['hole_d']:g} fluid hole", -0.2)
    dim(ax, 3.6, -D["pocket_h_mm"], 3.6, 0, f"{D['pocket_h_mm']:.2f} pocket depth", 0, horiz=False)
    dim(ax, 4.4, -D["pocket_h_mm"], 4.4, -D["pocket_h_mm"] + P["chip_t"], f"chip {P['chip_t']:g}", 0, horiz=False)
    dim(ax, hi + 0.15, 0.3, hi + 0.15 + 0.0001, 0.3 - D["micro_groove_depth_mm"], f"groove depth {D['micro_groove_depth_mm']:.2f}", 0.0, horiz=False)
    ax.set_xlabel("x (mm)")
    fig.suptitle("SiN-BARCODE flow cell. Chip: Norcada NT005X 3.0 mm round (MEASURED); micro o-ring 1.0 x 0.5 mm (ASSUMED); large o-ring AS568-109 (ASSUMED)", fontsize=9)
    fig.tight_layout()
    fig.savefig(HERE / "flowcell_drawing.png", dpi=160)
    print("wrote", HERE / "flowcell_drawing.png")


if __name__ == "__main__":
    main()
