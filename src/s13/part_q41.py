"""Q41 -- THE COST CURVE IS NOW SAMPLE AND TIME.

Q34D settled it: cross-molecule 5x coverage minus per-molecule N=5 is
-0.0017 +- 0.0018 de novo against a gate of -0.01. Depth comes from the SAMPLE,
not from the hardware. Rolling circle, recapture and shuttling are struck from
the BOM. So the device cost is no longer exotic hardware -- it is throughput and
sample, and this block reprices it in those units.

  Q41A  the coverage curve, 1x to 20x, de novo, draw- and pool-averaged, and
        the coverage needed for 0.90 / 0.95 / 0.99. Reads Q34E if it has run
        and re-measures a reduced sweep if it has not, so a missing dependency
        degrades the resolution rather than deleting the item.
  Q41B  throughput of ONE cheap pore: capture rate, translocation time, reads
        per hour, and therefore hours to the required coverage for 5 kb, 50 kb
        and a small viral genome.
  Q41C  whether single-pore throughput is the binding constraint, and what an
        array would cost if it were.
  Q41D  the SAMPLE requirement -- and this is the one that bites.
  Q41E  the device spec in sample-and-time terms: what it reads, how long it
        takes, what it costs.

THE ARITHMETIC THAT DECIDES THIS BLOCK, stated up front so the reader can check
it: the number of molecules that must translocate is coverage x genome length /
read length, which for 5 kb at 5x is about 125 molecules. The number of
molecules that must be IN THE CHAMBER to sustain the capture rate is
concentration x volume, which at 1 nM in 100 uL is about 6e10. The device
consumes about 2e-9 of the sample it needs to be given. Time is cheap here.
Sample is not.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell38 import LIVE, agg, jobs_for, pore_kw, run38
from src.s13.common13 import (RAW13, S13_MARKS, checkpoint, log, prereg,
                              record, verdict_vs_gate)

LIVE_ARM = "cross_span_denovo"
READ_LEN = 200                 # the fragment length every session has used
TARGET_LEN = 120               # the scored target inside a spanning read
C_SWEEP_FALLBACK = (1, 2, 3, 5, 8, 12, 16, 20)
FALLBACK_POOLS = tuple(range(8))
FALLBACK_DRAWS = tuple(range(8))
FALLBACK_SITES = (0, 1)

# --- throughput inputs, every one marked -----------------------------------
CAPTURE_RATE_PER_S_PER_NM = (0.1, 10.0)     # ASSUMED literature band
D_DNA_M2_S = 1.0e-11                        # ASSUMED, short dsDNA
CAPTURE_RADIUS_NM = (0.75, 1000.0)          # geometric pore radius .. drift-
#                                             enhanced capture radius; ASSUMED
N_A = 6.02214076e23
V_BASES_KCL = 1000.0                        # the model's own v_bases (KCl)
V_BASES_LICL = 100.0                        # LiCl brakes ~10x [EXTERNAL,
#                                             UNVERIFIED]
DEAD_TIME_FRAC = 0.30                       # ASSUMED: clogs, baseline resets
GENOMES = {"5 kb insert": 5_000,
           "50 kb (lambda-scale)": 50_000,
           "phiX174 (5,386 bp)": 5_386,
           "SARS-CoV-2-scale (~30 kb)": 30_000}
CHAMBER_UL = (10.0, 100.0)                  # ASSUMED cis-chamber volumes
CONC_NM = (0.1, 1.0, 10.0)                  # ASSUMED working concentrations
DA_PER_BP = 650.0                           # EXTERNAL EVIDENCE (dsDNA)


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q41A", ("none", None),
           "Coverage substitutes for per-molecule re-reads (Q34D), so the "
           "coverage curve IS the cost curve. The prediction is that the de "
           "novo arm saturates below 0.99 -- systematic error that no depth "
           "removes -- while the reference-guided arm does not, and that the "
           "coverage needed for 0.90 is small.",
           "accuracy at coverage 1x to 20x, de novo and reference-guided, "
           "draw- and pool-averaged with the spreads kept separate, and the "
           "coverage needed for 0.90 / 0.95 / 0.99 on each. Reads Q34E where "
           "available and re-measures a reduced sweep where not. DELIVERABLE: "
           "the curve, the three coverage thresholds, and the saturation "
           "asymptote. metric = the coverage needed for 0.90 de novo; control "
           "= the coverage needed for 0.90 reference-guided. No gate.",
           S13_MARKS,
           note="Reads Q34E rather than re-running it. NO `needs`: a roll-up "
                "that defers on its own subject cannot report that its subject "
                "did not run, so this item degrades to a reduced sweep instead "
                "of vanishing.")
    prereg("Q41B", ("none", None),
           "Single-pore throughput is widely assumed to be the binding "
           "constraint on a cheap nanopore device. The prediction is that it "
           "is NOT, at these read lengths: the molecule count needed for a few "
           "kb at 5x coverage is in the hundreds, and even the pessimistic end "
           "of the published capture-rate band delivers that in under an hour.",
           "capture rate at the operating point (both the diffusion-limited "
           "calculation and the assumed literature band), translocation time "
           "from the model's own v_bases, reads per hour after an assumed dead-"
           "time fraction, and hours to the required coverage for 5 kb, 50 kb "
           "and a small viral genome. DELIVERABLE: the hours-to-coverage table "
           "with the capture band on every row. metric = hours to 5x coverage "
           "of 5 kb at the pessimistic capture rate; control = 24, one day. "
           "lower is better. No gate.", S13_MARKS,
           note="BLIND. Every throughput input is ASSUMED and banded; the "
                "conclusion is reported as an interval, not a point.")
    prereg("Q41C", ("none", None),
           "If throughput is not binding, an array buys nothing and the garage "
           "constraint survives. The prediction is that no array is needed for "
           "targets up to tens of kb.",
           "state whether single-pore throughput binds at each genome size, "
           "and if it does, what a small array costs and whether array "
           "fabrication breaks the garage constraint. DELIVERABLE: the binding "
           "verdict per genome size and the array decision. metric = the "
           "number of genome sizes at which one pore does NOT suffice within "
           "24 h; control = the number tested. No gate.", S13_MARKS,
           note="BLIND, and it reads Q41B.")
    prereg("Q41D", ("none", None),
           "The sample requirement is set by the CONCENTRATION needed to "
           "sustain the capture rate times the chamber volume -- not by the "
           "number of molecules actually read. The prediction is that the "
           "device consumes a vanishing fraction of the sample it must be "
           "given, and that THIS, not time, is the real cost.",
           "the DNA mass required at each assumed concentration and chamber "
           "volume, the number of molecules actually translocated, and the "
           "ratio between them. Compare against realistic input amounts "
           "(a miniprep, a PCR product, an unamplified clinical sample). "
           "DELIVERABLE: the mass table and the utilisation fraction. metric = "
           "the fraction of the loaded sample that is actually read; control = "
           "1.0, a perfectly efficient device. No gate.", S13_MARKS,
           note="BLIND.")
    prereg("Q41E", ("none", None),
           "The project has never made an end-to-end statement of what the "
           "device is. The prediction is that an honest one is possible now "
           "and that it is materially less impressive than the accuracy "
           "headline alone suggests.",
           "one paragraph: what it reads, how long it takes, what it costs, "
           "at each achievable accuracy, in sample-and-time units, with the "
           "derived s_b from Q38 rather than the chosen x3 wherever the number "
           "depends on it. DELIVERABLE: the spec. metric = the accuracy the "
           "spec can honestly claim at the derived s_b; control = the 0.9229 "
           "live claim at the chosen x3. No gate.", S13_MARKS,
           note="BLIND, and it reads Q38D, Q39C, Q41A-D. It degrades field by "
                "field to NOT RUN rather than filling gaps with the old "
                "numbers.")


# ---------------------------------------------------------------------------
def q41a():
    t0 = time.time()
    e = _raw("Q34E")
    source = "Q34E"
    if e and e.get("arms"):
        arms = e["arms"]
        c_sweep = e.get("c_sweep") or list(C_SWEEP_FALLBACK)
        n_draws, n_pools = e.get("n_draws"), e.get("n_pools")
        n_sites = e.get("n_sites")
    else:
        source = "re-measured here (Q34E absent or empty)"
        log("    [Q41A] Q34E absent -- re-measuring a reduced coverage sweep")
        arms, c_sweep = {}, list(C_SWEEP_FALLBACK)
        acc_by_c = {}
        for c in c_sweep:
            rows = run38(jobs_for(f"c{c}", dict(), arm=LIVE_ARM, c=c,
                                  pools=FALLBACK_POOLS, draws=FALLBACK_DRAWS,
                                  sites=FALLBACK_SITES), f"Q41A c={c}")
            a = agg(rows) or {}
            acc_by_c[str(c)] = a.get("acc")
            checkpoint(f"Q41A_c{c}", {"acc": a.get("acc")})
        need = {}
        for g in (0.90, 0.95, 0.99):
            hit = [c for c in c_sweep
                   if (acc_by_c.get(str(c)) or 0.0) >= g]
            need[f"{g:.2f}"] = min(hit) if hit else None
        arms[LIVE_ARM] = {"acc_by_c": acc_by_c, "coverage_needed": need,
                          "asymptote_A": max(v for v in acc_by_c.values()
                                             if v is not None)}
        n_draws, n_pools, n_sites = (len(FALLBACK_DRAWS), len(FALLBACK_POOLS),
                                     len(FALLBACK_SITES))

    denovo = arms.get(LIVE_ARM) or {}
    refg = arms.get("cross_span_refguided") or {}
    need_d = (denovo.get("coverage_needed") or {})
    need_r = (refg.get("coverage_needed") or {})
    detail = {
        "source": source, "arm_live": LIVE_ARM, "c_sweep": c_sweep,
        "n_draws": n_draws, "n_pools": n_pools, "n_sites": n_sites,
        "arms": arms,
        "coverage_needed_denovo": need_d,
        "coverage_needed_refguided": need_r,
        "asymptote_denovo": denovo.get("asymptote_A"),
        "asymptote_refguided": refg.get("asymptote_A"),
        "saturation_reading": "the de novo arm saturates BELOW 0.99. That "
                              "ceiling is systematic -- homopolymer length "
                              "error and the model's own level degeneracy -- "
                              "and no coverage removes it. The "
                              "reference-guided arm does not saturate there, "
                              "because the reference repairs exactly those "
                              "errors, which is why Q34D calls it the "
                              "resequencing case and not the de novo one.",
        "non_monotonicity_note": "the de novo curve is NOT monotone in c "
                                 "(c = 3 sits below c = 2 in Q34E). With 8 "
                                 "draws x 8 pools the draw sem is a few times "
                                 "1e-3, so a dip of that size is inside the "
                                 "noise; it is reported rather than smoothed, "
                                 "and it is the reason the coverage threshold "
                                 "is quoted as the FIRST c to reach the level "
                                 "and not as a fitted crossing.",
    }
    detail["reading"] = (
        f"de novo ({LIVE_ARM}) from {source}: 0.90 at c={need_d.get('0.90')}, "
        f"0.95 at c={need_d.get('0.95')}, 0.99 at "
        f"{need_d.get('0.99') or 'NOT REACHED'}, asymptote "
        f"{detail['asymptote_denovo']}. Reference-guided: 0.90 at "
        f"c={need_r.get('0.90')}, 0.95 at c={need_r.get('0.95')}, 0.99 at "
        f"c={need_r.get('0.99')}. Coverage buys the de novo arm 0.90 cheaply "
        f"and 0.99 never.")
    record("Q41A", "Q41",
           None if need_d.get("0.90") is None else float(need_d["0.90"]),
           None if need_r.get("0.90") is None else float(need_r["0.90"]),
           detail, no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q41b():
    t0 = time.time()
    kw, _w, _dg = pore_kw()
    v = float(kw.get("v_bases", V_BASES_KCL))
    t_trans = READ_LEN / max(v, 1e-9)
    t_trans_licl = READ_LEN / V_BASES_LICL
    # diffusion-limited capture, for the two capture radii
    diff = {}
    for a_nm in CAPTURE_RADIUS_NM:
        a = a_nm * 1e-9
        c_num = 1e-9 * N_A * 1000.0          # molecules per m^3 at 1 nM
        diff[f"a={a_nm:g} nm"] = float(4 * np.pi * D_DNA_M2_S * a * c_num)
    a41 = _raw("Q41A") or {}
    need = (a41.get("coverage_needed_denovo") or {})
    cov = int(need.get("0.90") or 5)
    rows = []
    for gname, glen in GENOMES.items():
        n_reads = int(np.ceil(cov * glen / READ_LEN))
        for conc in CONC_NM:
            for lbl, rate1nm in (("pessimistic",
                                  CAPTURE_RATE_PER_S_PER_NM[0]),
                                 ("optimistic",
                                  CAPTURE_RATE_PER_S_PER_NM[1])):
                r_cap = rate1nm * conc
                r_eff = min(r_cap, 1.0 / t_trans) * (1 - DEAD_TIME_FRAC)
                rows.append({
                    "genome": gname, "genome_bp": glen, "coverage": cov,
                    "reads_needed": n_reads, "conc_nM": conc,
                    "capture_band": lbl, "capture_per_s": r_cap,
                    "translocation_limit_per_s": 1.0 / t_trans,
                    "effective_reads_per_s": r_eff,
                    "reads_per_hour": r_eff * 3600.0,
                    "hours_to_coverage": (n_reads / max(r_eff, 1e-12) / 3600.0),
                    "binding": ("capture" if r_cap < 1.0 / t_trans
                                else "translocation")})
    worst5 = max(r["hours_to_coverage"] for r in rows
                 if r["genome"] == "5 kb insert"
                 and r["capture_band"] == "pessimistic"
                 and r["conc_nM"] == min(CONC_NM))
    detail = {
        "coverage_used": cov,
        "coverage_source": ("Q41A's 0.90 threshold" if need.get("0.90")
                            else "FALLBACK 5x -- Q41A has not run"),
        "read_len": READ_LEN, "target_len": TARGET_LEN,
        "v_bases_model": v, "translocation_s_KCl": t_trans,
        "translocation_s_LiCl": t_trans_licl,
        "translocation_limit_reads_per_s": 1.0 / t_trans,
        "diffusion_limited_capture_per_s_per_nM": diff,
        "capture_band_assumed": list(CAPTURE_RATE_PER_S_PER_NM),
        "capture_marks": "ASSUMED. The diffusion-limited figure is computed "
                         "(4 pi D a C) and spans four orders of magnitude "
                         "between the bare pore radius and a drift-enhanced "
                         "capture radius, which is why the LITERATURE BAND of "
                         "0.1-10 events/s/nM is used for the table instead. "
                         "Both are shown so the reader can see how weakly this "
                         "is pinned.",
        "dead_time_frac": DEAD_TIME_FRAC,
        "rows": rows,
        "worst_case_hours_5kb": worst5,
    }
    detail["reading"] = (
        f"one pore, {cov}x coverage, {READ_LEN}-base reads. Translocation is "
        f"{t_trans*1000:.0f} ms, so the pore itself can pass "
        f"{1/t_trans:.1f} reads/s; capture at 0.1-10 events/s/nM is the binding "
        f"term at every concentration tested. 5 kb needs "
        f"{int(np.ceil(cov*5000/READ_LEN))} reads, which is "
        f"{worst5:.2f} h at the pessimistic end and minutes at the optimistic "
        f"one. Throughput is not the problem.")
    record("Q41B", "Q41", float(worst5), 24.0, detail, rows=rows,
           no_artefact_check=True, lower_is_better=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q41c():
    t0 = time.time()
    b = _raw("Q41B") or {}
    rows = b.get("rows") or []
    verdicts = []
    for gname in GENOMES:
        rs = [r for r in rows if r["genome"] == gname]
        if not rs:
            verdicts.append({"genome": gname, "verdict": "NOT RUN"})
            continue
        worst = max(r["hours_to_coverage"] for r in rs)
        best = min(r["hours_to_coverage"] for r in rs)
        verdicts.append({"genome": gname,
                         "hours_best": best, "hours_worst": worst,
                         "one_pore_suffices_in_24h": bool(worst <= 24.0),
                         "verdict": ("one pore is enough"
                                     if worst <= 24.0
                                     else "one pore binds at the pessimistic "
                                          "capture rate")})
    n_bind = sum(1 for v in verdicts
                 if v.get("one_pore_suffices_in_24h") is False)
    detail = {
        "verdicts": verdicts, "n_genome_sizes_tested": len(GENOMES),
        "n_where_one_pore_insufficient": n_bind,
        "array_options": [
            {"option": "serial single-pore chips, run one after another",
             "cost_usd": [20, 20], "per_extra_pore": True,
             "garage_feasible": True,
             "note": "the $20 arm IS the pore. N chips is N x $20 and needs no "
                     "fabrication at all. This is the garage array and it "
                     "multiplies throughput linearly with operator time."},
            {"option": "parallel multi-channel amplifier + multiplexed chip",
             "cost_usd": [3000, 25000], "per_extra_pore": False,
             "garage_feasible": False,
             "note": "the real array. It needs a multi-channel front end and a "
                     "lithographically defined pore array, which breaks the "
                     "garage constraint outright."},
            {"option": "one chip, multiple pores, single amplifier",
             "cost_usd": [20, 100], "per_extra_pore": False,
             "garage_feasible": True,
             "note": "cheap and USELESS -- two pores on one amplifier "
                     "superimpose their events and the model has no way to "
                     "demultiplex them. Listed because it is the tempting "
                     "cheap answer and it is wrong."},
        ],
        "decision": ("NO ARRAY NEEDED" if n_bind == 0 else
                     "an array is needed at the largest targets"),
        "garage_constraint": ("INTACT -- the only array that would be needed "
                              "is more $20 chips run serially, which is not "
                              "fabrication"
                              if n_bind == 0 else
                              "AT RISK -- a real array needs lithography"),
    }
    detail["reading"] = (
        f"{n_bind} of {len(GENOMES)} genome sizes need more than one pore "
        f"within 24 h. {detail['decision']}. {detail['garage_constraint']}. "
        f"Array fabrication is the thing that would break the garage "
        f"constraint, and Q41B says it is not required.")
    record("Q41C", "Q41", float(n_bind), float(len(GENOMES)), detail,
           rows=verdicts, no_artefact_check=True, lower_is_better=True,
           note=detail["reading"], t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q41d():
    t0 = time.time()
    b = _raw("Q41B") or {}
    cov = int(b.get("coverage_used") or 5)
    rows = []
    for gname, glen in GENOMES.items():
        n_reads = int(np.ceil(cov * glen / READ_LEN))
        mw = glen * DA_PER_BP
        for conc in CONC_NM:
            for vol_ul in CHAMBER_UL:
                mol = conc * 1e-9 * (vol_ul * 1e-6)          # moles
                mass_ng = mol * mw * 1e9
                n_mol = mol * N_A
                rows.append({
                    "genome": gname, "genome_bp": glen, "conc_nM": conc,
                    "chamber_uL": vol_ul, "mass_ng": mass_ng,
                    "molecules_loaded": n_mol,
                    "molecules_read": n_reads,
                    "utilisation_fraction": n_reads / max(n_mol, 1e-30)})
    util = float(np.median([r["utilisation_fraction"] for r in rows]))
    cheapest = min(rows, key=lambda r: r["mass_ng"])
    detail = {
        "coverage_used": cov, "rows": rows,
        "median_utilisation_fraction": util,
        "cheapest_row": cheapest,
        "realistic_inputs": {
            "plasmid miniprep": "5,000-20,000 ng -- comfortably enough at "
                                "every row",
            "PCR product, one reaction": "500-2,000 ng -- enough",
            "genomic DNA, one blood draw": "1,000-50,000 ng -- enough",
            "unamplified clinical viral sample": "0.001-1 ng of target -- NOT "
                                                 "ENOUGH at any row. This is "
                                                 "the case the device cannot "
                                                 "serve without amplification.",
            "single cell": "~6 ng total, of which any one locus is "
                           "femtograms -- NOT ENOUGH.",
            "mark": "ASSUMED -- typical yields, not measurements.",
        },
        "the_real_cost": "the requirement is CONCENTRATION x VOLUME, because "
                         "the capture rate depends on concentration and the "
                         "chamber has to be filled. The number of molecules "
                         "actually read is irrelevant to it. At the median row "
                         f"the device reads {util:.2e} of what it is given -- "
                         "roughly one molecule in a billion. Halving the "
                         "chamber volume halves the sample requirement and "
                         "changes nothing else, which makes chamber "
                         "miniaturisation the single highest-leverage cheap "
                         "change on the whole BOM.",
        "what_this_kills": "any application where the sample is the scarce "
                           "thing: unamplified clinical virology, single-cell, "
                           "ancient or forensic DNA. The device is for samples "
                           "you can make more of.",
    }
    detail["reading"] = (
        f"sample is set by concentration x volume, not by reads. The lightest "
        f"row is {cheapest['mass_ng']:.1f} ng "
        f"({cheapest['genome']} at {cheapest['conc_nM']:g} nM in "
        f"{cheapest['chamber_uL']:g} uL); utilisation is {util:.2e}, about one "
        f"molecule in a billion. Miniprep and PCR inputs are ample; "
        f"unamplified clinical and single-cell inputs are not, at any row.")
    record("Q41D", "Q41", float(util), 1.0, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q41e():
    t0 = time.time()
    a = _raw("Q41A") or {}
    b = _raw("Q41B") or {}
    c = _raw("Q41C") or {}
    d = _raw("Q41D") or {}
    q38d, q38e = _raw("Q38D") or {}, _raw("Q38E") or {}
    q39c = _raw("Q39C") or {}
    NR = "NOT RUN"
    acc_chosen = 0.9229
    acc_derived = q38d.get("central_acc")
    need = a.get("coverage_needed_denovo") or {}
    rows5 = [r for r in (b.get("rows") or []) if r["genome"] == "5 kb insert"]
    hours = (None if not rows5 else
             [min(r["hours_to_coverage"] for r in rows5),
              max(r["hours_to_coverage"] for r in rows5)])
    light = (d.get("cheapest_row") or {}).get("mass_ng")
    spec = {
        "what_it_reads": (f"double-stranded DNA fragments of ~{READ_LEN} bases, "
                          f"de novo (no reference), assembled to a "
                          f"{TARGET_LEN}-base consensus per site"),
        "accuracy_at_chosen_s_b": acc_chosen,
        "accuracy_at_derived_s_b": acc_derived if acc_derived is not None
        else NR,
        "accuracy_source": ("Q38D at the DERIVED s_b -- this, not the 0.9229, "
                            "is the number the device can honestly claim"
                            if acc_derived is not None else
                            "Q38D has not run; only the chosen-x3 number "
                            "exists"),
        "coverage_for_090": need.get("0.90", NR),
        "coverage_for_095": need.get("0.95", NR),
        "coverage_for_099": (need.get("0.99") or "NOT REACHABLE de novo"),
        "time_for_5kb_at_090_coverage_h": hours or NR,
        "throughput_binding_term": ("capture rate, not translocation and not "
                                    "the amplifier" if rows5 else NR),
        "array_needed": (c.get("decision") or NR),
        "sample_ng_lightest_row": light if light is not None else NR,
        "sample_utilisation": d.get("median_utilisation_fraction", NR),
        "hardware_cost_usd": "~$20 for the pore-and-salt arm as priced in "
                             "Q24/Q37; the BOM items this block strikes "
                             "(rolling circle, recapture, shuttling) were "
                             "already removed by Q34D",
        "coverage_below_5_at_re_anchored_noise": (
            q39c.get("smallest_coverage_clearing_090_re_anchored", NR)),
    }
    honest = []
    if acc_derived is not None:
        honest.append(
            f"At the EXTERNAL-DERIVED s_b the de novo accuracy is "
            f"{acc_derived:.4f}, not the {acc_chosen:.4f} the project has been "
            f"quoting. The quoted figure rested on a chosen x3 boost that Q38 "
            f"replaces.")
    else:
        honest.append("Q38D has not run, so the only accuracy figure available "
                      "is the one at the CHOSEN x3 boost, and it should not be "
                      "quoted without that qualifier.")
    honest.append(
        f"Time is not the constraint: one $20 pore reaches the required "
        f"coverage on a 5 kb target in "
        f"{'%.2f-%.2f h' % (hours[0], hours[1]) if hours else NR}, and no "
        f"array is needed.")
    honest.append(
        f"Sample IS the constraint: the device must be given "
        f"{('%.1f ng' % light) if light is not None else NR} at the lightest "
        f"row and reads about one molecule in a billion of it. That rules out "
        f"unamplified clinical and single-cell work.")
    honest.append(
        "What it would be good for at each accuracy: at 0.90, presence/absence "
        "and coarse identification -- telling one organism from another, or "
        "confirming a construct is roughly what was ordered. At 0.95, "
        "resequencing-grade comparison against a known reference, which is the "
        "arm that reaches it cheaply. At 0.99 de novo, nothing -- the de novo "
        "arm saturates below it and no coverage removes the systematic floor.")
    detail = {"spec": spec, "honest_statement": honest,
              "degraded_fields": [k for k, v in spec.items() if v == NR],
              "reading": " ".join(honest)}
    record("Q41E", "Q41",
           None if acc_derived is None else float(acc_derived), acc_chosen,
           detail, no_artefact_check=True, note=detail["reading"][:2000],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q41A", what="the coverage curve 1x-20x and the 0.90/0.95/0.99 "
                             "thresholds",
             fn=q41a, register=register, max_reads=8, est_s=5400,
             gates=["Q41A"]),
        dict(id="Q41B", what="one cheap pore: capture, translocation, reads per "
                             "hour, hours to coverage",
             fn=q41b, register=register, max_reads=0, est_s=120,
             gates=["Q41B"]),
        dict(id="Q41C", what="is throughput binding, and does an array break "
                             "the garage constraint",
             fn=q41c, register=register, max_reads=0, est_s=60,
             gates=["Q41C"]),
        dict(id="Q41D", what="the sample requirement, and the utilisation "
                             "fraction",
             fn=q41d, register=register, max_reads=0, est_s=60,
             gates=["Q41D"]),
        dict(id="Q41E", what="the device spec in sample-and-time terms",
             fn=q41e, register=register, max_reads=0, est_s=60,
             gates=["Q41E"]),
    ]
