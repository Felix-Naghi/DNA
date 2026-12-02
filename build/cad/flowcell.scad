// SiN-BARCODE flow cell -- parametric, printable.  Units: mm.  Written 2026-12-02.
// SOURCE OF TRUTH for the geometry. build/cad/flowcell_gen.py reads the PARAMETERS block below and builds the same solids as STL
// (this machine had no OpenSCAD: the .scad was NOT compiled here; open it, press F6, and compare the volumes in build/cad/flowcell_report.json).
// Marks: M = MEASURED (datasheet / vendor page, build/datasheet_facts.json), A = ASSUMED (design rule or remembered standard; verify).
//
// PARTS (print each once; the two half-cells are the same module with role = cis / trans):
//   half_cell(role)  cis block (above the chip), trans block (below).   PETG, 0.2 mm layers, or resin
//   puck_upper       chip cartridge, upper half  (cis micro o-ring groove)        RESIN (or machined PEEK): grooves are 0.4 mm deep
//   puck_lower       chip cartridge, lower half  (chip pocket + trans micro o-ring groove)  RESIN
// A chip change = loosen four thumb-nuts, lift the cis block, lift the cartridge (the tubing and electrodes stay on the half-cells), swap the chip.

// ---------------- PARAMETERS (name = value; // mark note) ----------------
chip_shape      = 0;      // A 0 = round 3.0 mm (Norcada NT005X), 1 = square (Norcada NBPX 5 x 5 mm)
chip_d          = 3.0;    // M NT005X frame diameter (round); square option uses chip_sq
chip_sq         = 5.0;    // M NBPX5000.5Z-HR frame 5 x 5 mm
chip_t          = 0.20;   // M frame thickness 200 um
chip_clear      = 0.05;   // A radial/side clearance of the pocket
chamber_uL      = 100;    // A chamber volume per side, microlitres (design target; chamber_d fixes the depth)
chamber_d       = 4.0;    // A chamber bore (4 mm so the 100 uL chamber is 8 mm tall and the 1.65 mm ports clear the puck recess)
mo_id           = 1.0;    // A micro o-ring inner diameter: generic FKM 1.0 x 0.5 mm (metric); verify availability
mo_cs           = 0.5;    // A micro o-ring cross-section
mo_depth_frac   = 0.80;   // A groove depth = frac x CS  (20 % squeeze, static face seal rule of thumb)
mo_width_frac   = 1.40;   // A groove width = frac x CS
hole_d          = 0.8;    // A fluid hole through each puck (smaller than the o-ring ID)
puck_d          = 16.0;   // A cartridge diameter
puck_t          = 3.0;    // A thickness of each puck half
lo_id           = 7.65;   // A large o-ring AS568-109: ID 0.301 in = 7.65 mm (remembered, verify)
lo_cs           = 1.78;   // A AS568-109 cross-section 0.070 in
lo_depth_frac   = 0.80;   // A
lo_width_frac   = 1.40;   // A
block_w         = 30.0;   // A half-cell footprint (square)
recess_depth    = 3.0;    // A puck registration recess in each block (= puck_t so the two blocks meet at the interface plane)
recess_clear    = 0.20;   // A diametral clearance of the recess around the puck
screw_pitch     = 11.5;   // A M3 bolt positions at +-screw_pitch
m3_clear        = 3.4;    // A M3 clearance hole
m3_head_d       = 6.0;    // A counterbore for an M3 socket head (cis block)
nut_af          = 5.6;    // A M3 hex nut across flats (trans block pocket)
nut_t           = 2.6;    // A M3 hex nut thickness
tube_od         = 1.6;    // A 1/16 in = 1.5875 mm PTFE/PEEK tubing, press fit with epoxy
tube_bore       = 1.65;   // A port bore for it
elec_d          = 2.0;    // M A-M Systems 550015 pellet diameter
elec_len        = 4.0;    // M pellet length
elec_clear      = 0.15;   // A
elec_wire_d     = 1.0;    // A wire channel (the 70 mm Ag wire)
roof            = 3.0;    // A solid above the chamber
print_tol       = 0.0;    // A global XY offset for compensation (mm), set after a test print
// -------------------------------------------------------------------------

$fn = 64;
eps = 0.01;
chamber_h   = chamber_uL / (PI * pow(chamber_d / 2, 2));          // mm, since 1 uL = 1 mm^3
mo_gd       = mo_cs * mo_depth_frac;                                // micro groove depth
mo_gw       = mo_cs * mo_width_frac;                                // micro groove width
mo_g_in     = mo_id;                                                 // groove inner diameter = o-ring ID
mo_g_out    = mo_id + 2 * mo_gw;                                     // groove outer diameter
lo_gd       = lo_cs * lo_depth_frac;
lo_gw       = lo_cs * lo_width_frac;
lo_g_in     = lo_id;
lo_g_out    = lo_id + 2 * lo_gw;
pocket_d    = chip_d + 2 * chip_clear;
pocket_sq   = chip_sq + 2 * chip_clear;
pocket_h    = chip_t + 0.05;
block_h     = recess_depth + chamber_h + roof;

module ring_groove(d_in, d_out, depth) {
    difference() { cylinder(d = d_out, h = depth + eps); translate([0, 0, -eps]) cylinder(d = d_in, h = depth + 3 * eps); }
}

module chip_pocket() {
    if (chip_shape == 0) cylinder(d = pocket_d, h = pocket_h);
    else translate([-pocket_sq / 2, -pocket_sq / 2, 0]) cube([pocket_sq, pocket_sq, pocket_h]);
}

// lower puck: top face carries the chip pocket (floor = trans micro groove); bottom face carries the large o-ring groove
module puck_lower() {
    difference() {
        cylinder(d = puck_d, h = puck_t);
        translate([0, 0, -eps]) cylinder(d = hole_d, h = puck_t + 2 * eps);                                    // trans fluid path
        translate([0, 0, puck_t - pocket_h]) chip_pocket();                                                      // chip pocket from the top face
        translate([0, 0, puck_t - pocket_h - mo_gd]) ring_groove(mo_g_in, mo_g_out, mo_gd);                     // micro groove in the pocket floor
        translate([0, 0, -eps]) ring_groove(lo_g_in, lo_g_out, lo_gd);                                           // large o-ring groove, bottom face
        for (a = [0, 180]) rotate([0, 0, a]) translate([puck_d / 2 - 1.5, 0, puck_t - 1.0]) cylinder(d = 1.2, h = 1.0 + eps); // 2 alignment sockets
    }
}

// upper puck: bottom face carries the cis micro groove (presses the chip), top face the large o-ring groove
module puck_upper() {
    difference() {
        cylinder(d = puck_d, h = puck_t);
        translate([0, 0, -eps]) cylinder(d = hole_d, h = puck_t + 2 * eps);                                     // cis fluid path
        translate([0, 0, -eps]) ring_groove(mo_g_in, mo_g_out, mo_gd);                                           // micro groove, bottom face
        translate([0, 0, puck_t - lo_gd]) ring_groove(lo_g_in, lo_g_out, lo_gd + eps);                          // large groove, top face
    }
    for (a = [0, 180]) rotate([0, 0, a]) translate([puck_d / 2 - 1.5, 0, -1.0]) cylinder(d = 1.0, h = 1.0 + eps);  // 2 alignment pins (print separately if preferred)
}

// half cell. Printed with the interface face down; cavity opens on that face. role: "cis" or "trans".
module half_cell(role = "cis") {
    ch = chamber_h;
    out_frac = (role == "cis") ? 0.85 : 0.20;     // flush/vent port height from the interface face: cis vents at the roof, trans next to the chip
    in_frac  = (role == "cis") ? 0.20 : 0.85;
    difference() {
        translate([-block_w / 2, -block_w / 2, 0]) cube([block_w, block_w, block_h]);
        // puck registration recess
        translate([0, 0, -eps]) cylinder(d = puck_d + recess_clear, h = recess_depth + eps);
        // chamber
        translate([0, 0, recess_depth - eps]) cylinder(d = chamber_d, h = ch + eps);
        // two tubing ports from the -x and +x sides
        translate([-block_w / 2 - eps, 0, recess_depth + in_frac * ch]) rotate([0, 90, 0]) cylinder(d = tube_bore, h = block_w / 2 - chamber_d / 2 + eps);
        translate([chamber_d / 2 - eps, 0, recess_depth + out_frac * ch]) rotate([0, 90, 0]) cylinder(d = tube_bore, h = block_w / 2 - chamber_d / 2 + 2 * eps);
        // electrode port from +y: pellet bore into the chamber side wall at mid height, then a wire channel out the back
        translate([0, chamber_d / 2 - eps, recess_depth + 0.5 * ch]) rotate([-90, 0, 0]) cylinder(d = elec_d + elec_clear, h = elec_len + 2);
        translate([0, chamber_d / 2 + elec_len, recess_depth + 0.5 * ch]) rotate([-90, 0, 0]) cylinder(d = elec_wire_d + 0.4, h = block_w);
        // four M3 bolts
        for (sx = [-1, 1], sy = [-1, 1]) translate([sx * screw_pitch, sy * screw_pitch, -eps]) {
            cylinder(d = m3_clear, h = block_h + 2 * eps);
            if (role == "cis") translate([0, 0, block_h - 3.2]) cylinder(d = m3_head_d + 0.4, h = 3.2 + eps);       // socket-head counterbore, top face
            else translate([0, 0, block_h - nut_t]) cylinder(d = nut_af / cos(30) + 0.2, h = nut_t + eps, $fn = 6); // nut pocket, outer face
        }
    }
}

module assembly() {
    // interface plane at z = 0.  trans block below (mirrored), lower puck [-puck_t, 0], upper puck [0, puck_t], cis block above.
    color("lightsteelblue") mirror([0, 0, 1]) half_cell("trans");
    color("khaki") translate([0, 0, -puck_t]) puck_lower();
    color("wheat") puck_upper();
    color("lightsteelblue") half_cell("cis");
}

// Select what to render: set which = "assembly" | "cis" | "trans" | "puck_upper" | "puck_lower"
which = "assembly";
if (which == "assembly") assembly();
else if (which == "cis") half_cell("cis");
else if (which == "trans") half_cell("trans");
else if (which == "puck_upper") puck_upper();
else if (which == "puck_lower") puck_lower();
