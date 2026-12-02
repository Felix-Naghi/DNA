"""Builds the flow-cell STLs from the PARAMETERS block of flowcell.scad (single source of truth) with manifold3d.
Run from anywhere:  python build/cad/flowcell_gen.py
Writes build/cad/{block_cis,block_trans,puck_upper,puck_lower,assembly}.stl and build/cad/flowcell_report.json (volumes, bounding boxes, groove sizes).
This is a MIRROR of the .scad modules (same parameter values, same construction); the .scad itself was not compiled on this machine."""
import json, re, math
from pathlib import Path
import numpy as np
import trimesh
from manifold3d import Manifold

HERE = Path(__file__).resolve().parent
SEG = 64
EPS = 0.01


def read_params(path=HERE / "flowcell.scad"):
    P = {}
    txt = path.read_text(encoding="utf8")
    blk = txt.split("// ---------------- PARAMETERS")[1].split("// ------------------------------------------------------------------------")[0]
    for ln in blk.splitlines():
        m = re.match(r"\s*(\w+)\s*=\s*([-0-9.eE+]+)\s*;\s*//\s*([MA])\b\s*(.*)", ln)
        if m:
            P[m.group(1)] = float(m.group(2)); P.setdefault("_marks", {})[m.group(1)] = (m.group(3), m.group(4).strip())
    return P


def cyl(d, h, z0=0.0, x=0.0, y=0.0, seg=SEG):
    return Manifold.cylinder(h, d / 2, d / 2, seg).translate([x, y, z0])


def cyl_x(d, x0, x1, y, z):             # along +x
    return Manifold.cylinder(x1 - x0, d / 2, d / 2, SEG).rotate([0, 90, 0]).translate([x0, y, z])


def cyl_y(d, y0, y1, x, z):             # along +y
    return Manifold.cylinder(y1 - y0, d / 2, d / 2, SEG).rotate([-90, 0, 0]).translate([x, y0, z])


def box(x0, y0, z0, x1, y1, z1):
    return Manifold.cube([x1 - x0, y1 - y0, z1 - z0]).translate([x0, y0, z0])


class Cell:
    def __init__(self, P):
        self.P = P
        g = P
        self.chamber_h = g["chamber_uL"] / (math.pi * (g["chamber_d"] / 2) ** 2)
        self.mo_gd = g["mo_cs"] * g["mo_depth_frac"]; self.mo_gw = g["mo_cs"] * g["mo_width_frac"]
        self.mo_g_in = g["mo_id"]; self.mo_g_out = g["mo_id"] + 2 * self.mo_gw
        self.lo_gd = g["lo_cs"] * g["lo_depth_frac"]; self.lo_gw = g["lo_cs"] * g["lo_width_frac"]
        self.lo_g_in = g["lo_id"]; self.lo_g_out = g["lo_id"] + 2 * self.lo_gw
        self.pocket_d = g["chip_d"] + 2 * g["chip_clear"]; self.pocket_sq = g["chip_sq"] + 2 * g["chip_clear"]
        self.pocket_h = g["chip_t"] + 0.05
        self.block_h = g["recess_depth"] + self.chamber_h + g["roof"]

    def ring_groove(self, d_in, d_out, depth, z0):
        return cyl(d_out, depth + EPS, z0) - cyl(d_in, depth + 3 * EPS, z0 - EPS)

    def chip_pocket(self, z0):
        g = self.P
        if int(g["chip_shape"]) == 0:
            return cyl(self.pocket_d, self.pocket_h, z0)
        s = self.pocket_sq
        return box(-s / 2, -s / 2, z0, s / 2, s / 2, z0 + self.pocket_h)

    def puck_lower(self):
        g = self.P; t = g["puck_t"]
        m = cyl(g["puck_d"], t)
        m = m - cyl(g["hole_d"], t + 2 * EPS, -EPS)
        m = m - self.chip_pocket(t - self.pocket_h)
        m = m - self.ring_groove(self.mo_g_in, self.mo_g_out, self.mo_gd, t - self.pocket_h - self.mo_gd)
        m = m - self.ring_groove(self.lo_g_in, self.lo_g_out, self.lo_gd, -EPS)
        for sgn in (1, -1):
            m = m - cyl(1.2, 1.0 + EPS, t - 1.0, sgn * (g["puck_d"] / 2 - 1.5), 0)
        return m

    def puck_upper(self):
        g = self.P; t = g["puck_t"]
        m = cyl(g["puck_d"], t)
        m = m - cyl(g["hole_d"], t + 2 * EPS, -EPS)
        m = m - self.ring_groove(self.mo_g_in, self.mo_g_out, self.mo_gd, -EPS)
        m = m - self.ring_groove(self.lo_g_in, self.lo_g_out, self.lo_gd + EPS, t - self.lo_gd)
        for sgn in (1, -1):
            m = m + cyl(1.0, 1.0 + EPS, -1.0, sgn * (g["puck_d"] / 2 - 1.5), 0)
        return m

    def half_cell(self, role):
        g = self.P; ch = self.chamber_h; bw = g["block_w"]; bh = self.block_h; rd = g["recess_depth"]
        out_frac, in_frac = (0.85, 0.20) if role == "cis" else (0.20, 0.85)
        m = box(-bw / 2, -bw / 2, 0, bw / 2, bw / 2, bh)
        m = m - cyl(g["puck_d"] + g["recess_clear"], rd + EPS, -EPS)
        m = m - cyl(g["chamber_d"], ch + EPS, rd - EPS)
        m = m - cyl_x(g["tube_bore"], -bw / 2 - EPS, -g["chamber_d"] / 2 + EPS, 0, rd + in_frac * ch)
        m = m - cyl_x(g["tube_bore"], g["chamber_d"] / 2 - EPS, bw / 2 + EPS, 0, rd + out_frac * ch)
        ez = rd + 0.5 * ch
        m = m - cyl_y(g["elec_d"] + g["elec_clear"], g["chamber_d"] / 2 - EPS, g["chamber_d"] / 2 + g["elec_len"] + 2, 0, ez)
        m = m - cyl_y(g["elec_wire_d"] + 0.4, g["chamber_d"] / 2 + g["elec_len"], g["chamber_d"] / 2 + g["elec_len"] + bw, 0, ez)
        p = g["screw_pitch"]
        for sx in (-1, 1):
            for sy in (-1, 1):
                m = m - cyl(g["m3_clear"], bh + 2 * EPS, -EPS, sx * p, sy * p)
                if role == "cis":
                    m = m - cyl(g["m3_head_d"] + 0.4, 3.2 + EPS, bh - 3.2, sx * p, sy * p)
                else:
                    d_hex = g["nut_af"] / math.cos(math.radians(30)) + 0.2
                    m = m - Manifold.cylinder(g["nut_t"] + EPS, d_hex / 2, d_hex / 2, 6).translate([sx * p, sy * p, bh - g["nut_t"]])
        return m

    def parts(self):
        g = self.P; t = g["puck_t"]
        trans = self.half_cell("trans").mirror([0, 0, 1])
        lower = self.puck_lower().translate([0, 0, -t])
        upper = self.puck_upper()
        cis = self.half_cell("cis")
        return dict(block_cis=self.half_cell("cis"), block_trans=self.half_cell("trans"), puck_upper=self.puck_upper(), puck_lower=self.puck_lower(),
                    _asm=dict(trans=trans, lower=lower, upper=upper, cis=cis))


def to_trimesh(m):
    mesh = m.to_mesh()
    return trimesh.Trimesh(vertices=np.asarray(mesh.vert_properties)[:, :3], faces=np.asarray(mesh.tri_verts), process=True)


def main():
    P = read_params()
    c = Cell(P)
    parts = c.parts()
    rep = dict(params={k: v for k, v in P.items() if not k.startswith("_")}, marks={k: list(v) for k, v in P["_marks"].items()}, derived=dict(
        chamber_h_mm=c.chamber_h, block_h_mm=c.block_h, micro_groove_depth_mm=c.mo_gd, micro_groove_width_mm=c.mo_gw, micro_groove_in_d_mm=c.mo_g_in,
        micro_groove_out_d_mm=c.mo_g_out, large_groove_depth_mm=c.lo_gd, large_groove_width_mm=c.lo_gw, large_groove_in_d_mm=c.lo_g_in,
        large_groove_out_d_mm=c.lo_g_out, pocket_d_mm=c.pocket_d, pocket_h_mm=c.pocket_h,
        ), parts={})
    mo_prot = P["mo_cs"] - c.mo_gd                      # protrusion of each micro o-ring beyond its groove
    comp = 2 * mo_prot - (c.pocket_h - P["chip_t"])     # pocket has c.pocket_h of room for chip + two protrusions
    rep["derived"]["micro_oring_protrusion_each_mm"] = mo_prot
    rep["derived"]["micro_oring_total_compression_mm"] = comp
    rep["derived"]["micro_oring_squeeze_each_frac"] = comp / 2 / P["mo_cs"]
    # large o-ring: protrudes lo_cs - lo_gd beyond the groove, pressed against the flat recess floor (blocks meet at the interface plane, puck_t = recess_depth)
    rep["derived"]["large_oring_protrusion_mm"] = P["lo_cs"] - c.lo_gd
    rep["derived"]["large_oring_squeeze_frac"] = (P["lo_cs"] - c.lo_gd) / P["lo_cs"]  # protrusion / CS: the groove is cut so a closed gap squeezes by this fraction
    for name, m in parts.items():
        if name.startswith("_"):
            continue
        tm = to_trimesh(m)
        tm.export(HERE / f"{name}.stl")
        rep["parts"][name] = dict(volume_mm3=float(tm.volume), watertight=bool(tm.is_watertight), bbox_mm=[float(x) for x in tm.extents])
    a = parts["_asm"]
    asm = trimesh.util.concatenate([to_trimesh(v) for v in a.values()])
    asm.export(HERE / "assembly.stl")
    # exploded: offset each along z
    off = dict(trans=-30, lower=-12, upper=12, cis=30)
    expl = trimesh.util.concatenate([to_trimesh(v.translate([0, 0, off[k]])) for k, v in a.items()])
    expl.export(HERE / "exploded.stl")
    rep["parts"]["assembly"] = dict(bbox_mm=[float(x) for x in asm.extents])
    # chamber volume check: cavity volume of one block = chamber cylinder
    rep["checks"] = dict(
        chamber_volume_uL=float(math.pi * (P["chamber_d"] / 2) ** 2 * c.chamber_h),
        tubing_ports_clear_of_recess=bool(0.20 * c.chamber_h - P["tube_bore"] / 2 > 0.3 and 0.85 * c.chamber_h + P["tube_bore"] / 2 < c.chamber_h),
        electrode_bore_mm=P["elec_d"] + P["elec_clear"],
        micro_groove_inside_chip=bool(c.mo_g_out < P["chip_d"] - 0.3),
        large_groove_inside_puck=bool(c.lo_g_out < P["puck_d"] - 2.0),
        chamber_inside_large_oring=bool(P["chamber_d"] < P["lo_id"]),
        hole_smaller_than_micro_oring_id=bool(P["hole_d"] < P["mo_id"]))
    json.dump(rep, open(HERE / "flowcell_report.json", "w"), indent=1)
    print(json.dumps({k: rep[k] for k in ("derived", "parts", "checks")}, indent=1))


if __name__ == "__main__":
    main()
