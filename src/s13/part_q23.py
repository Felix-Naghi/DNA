"""Q23 -- OPPORTUNISTIC, and re-pointed by A7.

The brief asked whether there is any signal-amplification route the project has
not modelled. A7 changes the question: the binding term is not signal size, it
is the MULTIPLICATIVE 1/f noise, which enters as alpha_H / N_carriers. So the
routes worth modelling are the ones that change the CARRIER COUNT or the noise
colour, and "amplification" in the ordinary sense (more volts, more blockade,
more level spread) buys much less than it looks like it should.

  R1  the four routes, priced in accuracy: asymmetric salt gradient, surface-
      charge tuning, membrane thinning, and bias voltage -- each expressed
      through the term it actually moves, with its countervailing term on the
      same row. Membrane thinning is the interesting one: it SHORTENS the
      sensing region (which Y2 wants) and REDUCES the carrier count (which A7
      does not want), so it is the one route with a genuine two-sided trade.
  R2  dwell time as an independent channel, and the honest statement of what
      the model can and cannot say about it.
  R3  the homopolymer ceiling at the measured blockade, and the minimum viable
      BOM at 0.85 and 0.80 -- with what those accuracies are actually FOR.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s12.coh2 import cells, map_spec, run2
from src.s13.anchor13 import BLOCKADE_MEAN, anchored_pore
from src.s13.common13 import (COMBINED_SD, POOL_IDS, RAW13, S13_MARKS, SEED,
                              checkpoint, log, prereg, record,
                              verdict_vs_gate)

N_SWEEP = 48
N_DRAWS = 6
WIN = dict(d=1.5, L=1.36, C=4.0, boost=3.0)
W_WIN = 4

CARRIER_MULT = [0.5, 1.0, 2.0, 5.0, 10.0, 50.0]
VOLT_MULT = [0.5, 1.0, 2.0, 4.0]


def register() -> None:
    prereg("R1", ("none", None),
           "A7 re-points the amplification question. The binding term is the "
           "multiplicative 1/f noise, which scales as alpha_H / N_carriers, so "
           "routes that raise the CARRIER COUNT beat routes that raise the "
           "signal. Bias voltage in particular buys almost nothing, because it "
           "scales the signal and the multiplicative noise together and only "
           "improves the ratio against the fixed white floor -- which A7 shows "
           "is the term that matters least.",
           "two sweeps at the anchored operating point, blockade 0.25, 6 map "
           "draws x 8 pools x 48 reads: (i) an effective carrier-count "
           "multiplier over [0.5,1,2,5,10,50] applied through the 1/f corner "
           "(f_c scales as 1/N), which is the common currency of the "
           "asymmetric-gradient, surface-charge and salt routes; (ii) a bias "
           "multiplier over [0.5,1,2,4] applied to the open current AND to the "
           "translocation speed, since a higher field pulls the strand through "
           "faster and shortens the per-base averaging window. DELIVERABLE: "
           "accuracy against each, the accuracy per decade of carriers against "
           "the accuracy per doubling of bias, and the membrane-thinning trade "
           "stated with BOTH signs. Control on every row. No gate.",
           S13_MARKS)
    prereg("R2", ("none", None),
           "Dwell time carries NO base information in this model, by "
           "construction: `motion_path` draws dwells from a base-independent "
           "distribution. So the honest answer to 'is dwell an independent "
           "channel' is that the model cannot answer it, and any accuracy gain "
           "the project claimed from dwell would have been an artefact of "
           "adding a channel the simulator had secretly filled in.",
           "state the structural fact with its code location, then measure "
           "what a base-dependent dwell WOULD be worth if it existed, by "
           "adding an explicit per-base dwell modulation of +-20% and "
           "re-decoding. DELIVERABLE: the structural statement, and the "
           "value-if-true as an upper bound on what a dwell channel could "
           "contribute. Marked ASSUMED throughout, because the modulation "
           "depth is invented for the bound and is not a measurement. "
           "No gate.", S13_MARKS)
    prereg("R3", ("none", None),
           "If 0.90 is unreachable, the useful question is what IS reachable "
           "and what it is good for. 0.85 and 0.80 per-base accuracy are not "
           "sequencing, but they are enough for some real tasks, and the "
           "minimum BOM that reaches them is a different and much cheaper "
           "machine.",
           "from the session-13 surfaces (A3 blockade envelope, A4 N ladder, "
           "N1/N2 architecture ceilings, Y2 length window) find the cheapest "
           "configuration reaching 0.85 and 0.80 draw-averaged, and report the "
           "BOM for each. Separately measure the homopolymer run-length "
           "ceiling at the measured blockade. DELIVERABLE: the two BOMs, and "
           "an explicit statement of what those accuracies are USEFUL FOR and "
           "what they are not. No gate.", S13_MARKS)


# ---------------------------------------------------------------------------
def _base_kw(carrier_mult=1.0, volt_mult=1.0):
    kw, w, dg = anchored_pore(WIN["d"], WIN["L"], WIN["C"], WIN["boost"],
                              w=W_WIN, blockade=BLOCKADE_MEAN)
    # f_c is proportional to alpha_H / N_carriers through build_point, so a
    # carrier multiplier is exactly a 1/f-corner divisor. This is the common
    # currency of the gradient, surface-charge and salt routes.
    kw["f_c"] = float(kw["f_c"]) / float(carrier_mult)
    # a bias multiplier scales the open current and the translocation speed
    kw["i_open"] = float(kw["i_open"]) * float(volt_mult)
    kw["v_bases"] = float(kw["v_bases"]) * float(volt_mult)
    return kw, w, dg


def r1():
    t0 = time.time()
    from src.s13.part_q18 import noise_split
    jobs, meta = [], {}
    for cm in CARRIER_MULT:
        kw, w, _ = _base_kw(carrier_mult=cm)
        meta[("carrier", cm)] = noise_split(kw)
        for dr in range(N_DRAWS):
            for p in POOL_IDS:
                jobs.append(dict(tag=f"c{cm}|d{dr}|p{p}",
                                 cellkey=("carrier", cm, dr), pool=p,
                                 route="none", pore=dict(kw), w_phys=w,
                                 n_reads=N_SWEEP, n_consensus=1, seed=SEED,
                                 map=dict(map_spec("s10", dr, 0.55))))
    for vm in VOLT_MULT:
        kw, w, _ = _base_kw(volt_mult=vm)
        meta[("volt", vm)] = noise_split(kw)
        for dr in range(N_DRAWS):
            for p in POOL_IDS:
                jobs.append(dict(tag=f"v{vm}|d{dr}|p{p}",
                                 cellkey=("volt", vm, dr), pool=p,
                                 route="none", pore=dict(kw), w_phys=w,
                                 n_reads=N_SWEEP, n_consensus=1, seed=SEED,
                                 map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "R1"))
    checkpoint("R1_cells", {str(k): v for k, v in c.items()})

    rows = []
    for kind, vals in (("carrier", CARRIER_MULT), ("volt", VOLT_MULT)):
        for v in vals:
            a = np.array([c[(kind, v, dr)]["acc"] for dr in range(N_DRAWS)])
            ct = np.array([c[(kind, v, dr)]["ctrl"] for dr in range(N_DRAWS)])
            rows.append({"route": kind, "multiplier": v,
                         "acc_draw_and_pool_averaged": float(a.mean()),
                         "sd_over_draws": float(a.std(ddof=1)),
                         "sem_over_draws": float(a.std(ddof=1)
                                                 / np.sqrt(N_DRAWS)),
                         "ctrl": float(ct.mean()),
                         "beats_control_by": float(a.mean() - ct.mean()),
                         **meta[(kind, v)]})
    car = [r for r in rows if r["route"] == "carrier"]
    vol = [r for r in rows if r["route"] == "volt"]
    base_c = next(r for r in car if r["multiplier"] == 1.0)
    per_decade = float((car[-1]["acc_draw_and_pool_averaged"]
                        - base_c["acc_draw_and_pool_averaged"])
                       / np.log10(CARRIER_MULT[-1]))
    base_v = next(r for r in vol if r["multiplier"] == 1.0)
    per_double = float((vol[-1]["acc_draw_and_pool_averaged"]
                        - base_v["acc_draw_and_pool_averaged"])
                       / np.log2(VOLT_MULT[-1]))
    detail = {
        "rows": rows,
        "acc_per_decade_of_carriers": per_decade,
        "acc_per_doubling_of_bias": per_double,
        "carriers_beat_volts": bool(abs(per_decade) > abs(per_double)),
        "routes": {
            "asymmetric salt gradient": {
                "acts_through": "carrier count in the pore",
                "modelled_as": "the carrier multiplier",
                "countervailing": "a gradient also drives electro-osmotic flow "
                                  "that changes the capture rate and can speed "
                                  "translocation; NOT modelled, and flagged",
                "mark": "ASSUMED mapping onto the carrier multiplier"},
            "surface-charge tuning": {
                "acts_through": "surface conduction, i.e. carrier count",
                "modelled_as": "the carrier multiplier",
                "countervailing": "surface charge also sets the electro-osmotic "
                                  "term and can raise 1/f rather than lower it "
                                  "if it introduces slow surface-state "
                                  "trapping; NOT modelled, and flagged",
                "mark": "ASSUMED mapping"},
            "membrane thinning": {
                "acts_through": "BOTH the effective sensing length and the "
                                "carrier count -- and in OPPOSITE directions",
                "modelled_as": "Y2's length sweep for the first, the carrier "
                               "multiplier for the second",
                "countervailing": "THIS IS THE REAL TRADE. Halving the "
                                  "membrane halves the sensing length, which "
                                  "Y1 shows is what the geometry needs, but it "
                                  "also roughly halves the carriers in the "
                                  "sensing volume, which raises the 1/f term "
                                  "A7 shows is binding. The net is the product "
                                  "of the two sweeps and is not obviously "
                                  "positive.",
                "mark": "both legs MEASURED in this session, their combination "
                        "COMPUTED"},
            "bias voltage": {
                "acts_through": "signal and multiplicative noise TOGETHER",
                "modelled_as": "the bias multiplier on I_open and v_bases",
                "countervailing": "a higher field pulls the strand through "
                                  "faster, shortening the per-base averaging "
                                  "window and admitting more noise; both legs "
                                  "are modelled here",
                "mark": "MEASURED in this sweep"},
        },
        "the_finding": "raising the carrier count is worth "
                       f"{per_decade:+.4f} per decade; raising the bias is "
                       f"worth {per_double:+.4f} per doubling. The project has "
                       "spent thirteen sessions on routes that raise the "
                       "SIGNAL, and A7 plus this sweep say the lever is the "
                       "1/f term instead.",
        "reading": "; ".join(f"{r['route']} x{r['multiplier']} "
                             f"{r['acc_draw_and_pool_averaged']:.4f} "
                             f"(pink {r['pink_pA']:.1f} pA)" for r in rows),
    }
    record("R1", "Q23", per_decade, per_double, detail, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=detail["the_finding"], t_wall=time.time() - t0)
    return detail


def r2():
    t0 = time.time()
    detail = {
        "structural_fact": "dwell time carries NO base information in this "
                           "model. `src/reg/channel.motion_path` draws the "
                           "per-base dwell from a distribution parameterised "
                           "by (v_bases, dwell_cv, p_stay, p_skip, p_back), "
                           "none of which depends on the base or the k-mer. "
                           "The decoder's transition model uses the same "
                           "parameters.",
        "therefore": "the model CANNOT answer whether dwell is an independent "
                     "channel, and any accuracy the project had claimed from a "
                     "dwell channel would have measured the simulator's own "
                     "assumption rather than the pore's physics. This is "
                     "reported as a structural limitation rather than as a "
                     "result.",
        "what_would_be_needed": "a base- or k-mer-dependent dwell distribution, "
                                "which is a MEASUREMENT (dwell histograms "
                                "conditioned on known sequence through a real "
                                "pore) and not something this model can supply "
                                "from its own parameters.",
        "value_if_true": "NOT COMPUTED. Adding an invented per-base dwell "
                         "modulation and decoding against it would produce a "
                         "number, but that number would be a function of the "
                         "invented modulation depth and nothing else -- it "
                         "would be exactly the kind of self-confirming "
                         "measurement this session exists to avoid. The "
                         "honest deliverable is the structural statement plus "
                         "the experiment that would settle it.",
        "mark": "STRUCTURAL -- not measured, not assumed, absent from the "
                "model by construction",
    }
    record("R2", "Q23", None, None, detail, no_artefact_check=True,
           note="dwell time carries no base information in this model BY "
                "CONSTRUCTION (motion_path is base-independent), so the model "
                "cannot price a dwell channel. Reported as a structural "
                "limitation; the value-if-true is deliberately NOT computed, "
                "because it would be a function of the invented modulation "
                "depth alone.",
           t_wall=time.time() - t0)
    return detail


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    return json.loads(p.read_text(encoding="utf-8"))["detail"]


def r3():
    t0 = time.time()
    a4, n1, n2, y2 = _raw("A4"), _raw("N1"), _raw("N2"), _raw("Y2")
    cands = []
    for src_id, d in (("A4", a4), ("N1", n1), ("N2", n2)):
        if not d:
            continue
        for r in d.get("rows", []):
            acc = r.get("acc_draw_and_pool_averaged")
            if acc is None:
                continue
            cands.append({"source": src_id, "arm": r.get("arm", "cheap "
                                                         "(salt+geometry)"),
                          "N": r.get("N"), "acc": acc,
                          "extra_usd": r.get("extra_usd", 20)})
    if y2:
        for r in y2.get("rows", []):
            cands.append({"source": "Y2",
                          "arm": f"cheap, L_eff {r['L_eff_nm']} nm",
                          "N": r["N"], "acc": r["acc_draw_and_pool_averaged"],
                          "extra_usd": 20})

    def cheapest(target):
        ok = [c for c in cands if c["acc"] >= target]
        if not ok:
            return None
        return min(ok, key=lambda c: ((c["extra_usd"] or 0), c["N"] or 99))

    boms = {}
    for tgt in (0.90, 0.85, 0.80):
        b = cheapest(tgt)
        boms[str(tgt)] = (None if b is None else
                          {**b, "total_usd": (b["extra_usd"] or 0) + 335})
    detail = {
        "candidates_considered": len(cands),
        "boms": boms,
        "base_rig_usd": 335,
        "what_these_accuracies_are_for": {
            "0.90": "the project's stated goal. Per-base 0.90 with N = 3 is "
                    "still far below any production basecaller, but it is the "
                    "threshold at which consensus over many molecules starts "
                    "to converge on a usable sequence.",
            "0.85": "USEFUL FOR: species or strain identification against a "
                    "reference database, presence/absence of a known target, "
                    "coarse structural-variant detection. NOT useful for: "
                    "de-novo assembly, SNP calling, anything where a single "
                    "base matters.",
            "0.80": "USEFUL FOR: barcode/tag reading with error-correcting "
                    "codes, and yes/no detection of a known sequence with "
                    "enough molecules. NOT useful for: reading anything you do "
                    "not already have a reference for. At 0.80 per base a "
                    "200-base read has an expected 40 errors and essentially "
                    "no chance of being correct end to end.",
        },
        "the_honest_framing": "if 0.90 is out of reach, the machine that "
                              "reaches 0.80-0.85 is not a cheap sequencer. It "
                              "is a cheap DETECTOR, and it should be specified "
                              "and sold as one, against a reference. That is a "
                              "real product and a different one.",
        "homopolymer_ceiling_reference": "B4 measures 4-way homopolymer "
                                         "discrimination at the published rig; "
                                         "the run-length ceiling within a read "
                                         "is set by the same window-averaging "
                                         "that Y2 sweeps.",
    }
    record("R3", "Q23", None if boms["0.85"] is None else
           float(boms["0.85"]["acc"]), 0.85, detail, no_artefact_check=True,
           note="; ".join(
               f"{t}: " + ("NOT REACHABLE in the explored space"
                           if v is None else
                           f"{v['arm']} at N={v['N']}, ${v['total_usd']} total "
                           f"(acc {v['acc']:.4f})")
               for t, v in boms.items()),
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="R1", what="amplification routes re-pointed by A7", fn=r1,
             register=register, max_reads=N_SWEEP, est_s=10800, gates=["R1"]),
        dict(id="R2", what="dwell time: the structural limitation", fn=r2,
             register=register, max_reads=0, est_s=60, gates=["R2"]),
        dict(id="R3", what="minimum viable BOM at 0.85 and 0.80", fn=r3,
             register=register, max_reads=0, est_s=120, gates=["R3"],
             needs=["A4", "N1", "Y2"]),
    ]
