"""PART C, second queue -- C4/C5 REPAIRED.

THE BUG. C4 swept pore LENGTH from 3 to 20 nm and found the optimum at
L = 20 nm, because length raises the sensing volume, hence N_c, hence the
Hooge SNR, at no modelled cost. There is a cost and it is the entire goal of
this project: THE SENSING VOLUME IS THE K-MER WINDOW. A 20 nm-thick membrane
holds L/0.34 = 59 bases in the constriction, so it reads a 59-mer average and
has no base resolution whatever. C4/C5's winning geometry is an artefact of a
missing coupling, and C5's 0.9835 IS WITHDRAWN as a base-resolution result.
The rows stand in the log; this file supersedes them.

THE REPAIR. w = round(L / 0.34 nm), clamped to [2, 6], and the decode is run
at that w with the level table for that w -- not at a fixed w = 4. The
countervailing term is then explicit and large: length buys carriers and
spends base resolution.

This turns C4 into the joint optimum the brief actually asked for:

    SNR_mult  ~  s_b(d) * sqrt(N_c(d, L, C))
    N_c       ~  C * ( pi/4 d^2 L  +  pi/6 d^3 )
    s_b(d)    ~  (2.2 nm / d)^2          DNA cross-section over pore area
    w         =  L / 0.34 nm             bases in the sensing volume

so length enters N_c linearly and w linearly, and diameter enters N_c as d^3
(access-dominated for a thin membrane) and s_b as d^-2. The prediction is that
the optimum sits at the THINNEST membrane that still admits enough carriers,
i.e. that the base-resolution constraint binds and the N_c lever is spent on
CONCENTRATION rather than on geometry.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import time

import numpy as np

from src.s10.common10 import RES10, SEED, log, prereg, record, write_json
from src.s10.partA import A_MARKS
from src.s10.partB import N_GATE, N_SWEEP, SPEC, sp
from src.s10.partC import ALPHA_H, V_BIAS, build_point
from src.s10.runner import get_reads, run

BASE_RISE_NM = 0.34


def w_of_length(L_nm):
    return int(np.clip(round(L_nm / BASE_RISE_NM), 2, 6))


def register():
    prereg("C4b", ("none", None),
           "WITHDRAWS C4/C5. Joint optimum over (diameter, length, salt) with "
           "the sensing length correctly coupled to the k-mer window "
           "w = L/0.34 nm.",
           "PREDICTED: the optimum moves to the THINNEST membrane the sweep "
           "allows, because length buys sqrt(N_c) and spends base resolution "
           "linearly, and the N_c lever is therefore spent on CONCENTRATION. "
           "If the optimum stays at long L the coupling is not binding and the "
           "repair has failed.", A_MARKS)
    prereg("C5b", ("ge", 0.90),
           "THE REPAIRED GATE. Some (salt, geometry) point reaches >= 0.90 "
           "base accuracy at mult_frac = 1.0 with NO front-end changes, at a "
           "membrane thin enough to resolve bases.",
           "metric = best accuracy over the repaired joint sweep at 96 reads, "
           "restricted to PHYSICAL, UNSATURATED points with w <= 5. Control = "
           "the session-8 spec pore at the same mult_frac.", A_MARKS)
    prereg("C6", ("none", None),
           "The price of the N_c lever, stated as the brief asks: dollars.",
           "report the accuracy gain from 1 M to the best concentration and "
           "the reagent cost of the change.", A_MARKS)


def c4b(reads):
    t0 = time.time()
    jobs, diags = [], {}
    for d in (1.2, 1.5, 2.0, 3.0, 4.0):
        for L in (0.7, 1.0, 1.4, 1.7, 2.0):
            for c in (1.0, 2.0, 3.0, 4.0):
                w = w_of_length(L)
                s0 = 0.033 * min(1.0, (2.2 / d) ** 2) * 3.0
                blk = float(np.clip((2.2 / d) ** 2 * 0.5, 0.02, 0.95))
                kw, dg = build_point(d, L, c, "KCl", s0=s0, blockade=blk)
                kw["w"] = w
                tag = f"d{d}|L{L}|c{c}"
                dg["w"] = w
                diags[tag] = dg
                jobs.append(dict(tag=tag, route="none", pore=kw,
                                 n_reads=32, seed=SEED))
    rr = run(jobs, reads, "C4b", quiet=True)
    rows = []
    for x in rr:
        dg = diags[x["tag"]]
        rows.append({"d_nm": dg["d_nm"], "L_nm": dg["L_nm"], "w": dg["w"],
                     "c_molar": dg["c_molar"], "N_carriers": dg["N_carriers"],
                     "f_c_Hz": dg["f_c_Hz"], "I_open_pA": dg["I_open_pA"],
                     "spread_of_blocked": dg["spread_of_blocked"],
                     "sigma_delta": dg["sigma_delta"],
                     "physical": x["diag"]["physical"],
                     "tia_saturated": dg["tia_saturated"],
                     "acc": x["acc"], "ctrl": x["acc_shuffled_control"]})
    ok = [r for r in rows if r["physical"] and not r["tia_saturated"]]
    ok.sort(key=lambda z: -z["acc"])
    best = ok[0]
    # did the optimum move to the thin end?
    lens = sorted(set(r["L_nm"] for r in ok))
    moved = bool(best["L_nm"] <= lens[1])
    record("C4b", "C", best["acc"], 0.0,
           {"best": best, "optimum_at_thin_end": moved,
            "prediction_held": moved, "top10": ok[:10],
            "withdraws": "C4, C5", "rows": rows}, rows=rows,
           note=f"repaired joint optimum d={best['d_nm']} nm, L={best['L_nm']} "
                f"nm (w={best['w']}), {best['c_molar']} M KCl -> "
                f"{best['acc']:.4f}", t_wall=time.time() - t0)
    return rows, ok


def c5b(reads, ok):
    t0 = time.time()
    top = [r for r in ok if r["w"] <= 5][:4]
    jobs = []
    for i, r in enumerate(top):
        s0 = 0.033 * min(1.0, (2.2 / r["d_nm"]) ** 2) * 3.0
        blk = float(np.clip((2.2 / r["d_nm"]) ** 2 * 0.5, 0.02, 0.95))
        kw, _ = build_point(r["d_nm"], r["L_nm"], r["c_molar"], "KCl", s0=s0,
                            blockade=blk)
        kw["w"] = r["w"]
        jobs.append(dict(tag=f"top{i}", idx=i, route="none", pore=kw,
                         n_reads=N_GATE, seed=SEED))
    jobs.append(dict(tag="s8spec", idx=-1, route="none",
                     pore=sp(mult_frac=1.0), n_reads=N_GATE, seed=SEED))
    rr = {x["idx"]: x for x in run(jobs, reads, "C5b", quiet=True)}
    rows = [{"rank": i, "d_nm": top[i]["d_nm"], "L_nm": top[i]["L_nm"],
             "w": top[i]["w"], "c_molar": top[i]["c_molar"],
             "acc_96reads": rr[i]["acc"], "sem": rr[i]["acc_sem"],
             "ctrl": rr[i]["acc_shuffled_control"]} for i in range(len(top))]
    best = max(rows, key=lambda z: z["acc_96reads"])
    record("C5b", "C", best["acc_96reads"], rr[-1]["acc"],
           {"session8_spec_pore_same_mult_frac": rr[-1]["acc"],
            "best": best, "rows": rows}, rows=rows,
           note=f"best base-resolving (salt, geometry) point at 96 reads, "
                f"mult_frac = 1, no front-end changes: d={best['d_nm']} nm, "
                f"L={best['L_nm']} nm, w={best['w']}, {best['c_molar']} M",
           t_wall=time.time() - t0)
    return rows


def c6(reads, ok):
    """Price the lever."""
    t0 = time.time()
    best = ok[0]
    jobs = []
    for c in (1.0, best["c_molar"]):
        s0 = 0.033 * min(1.0, (2.2 / best["d_nm"]) ** 2) * 3.0
        blk = float(np.clip((2.2 / best["d_nm"]) ** 2 * 0.5, 0.02, 0.95))
        kw, _ = build_point(best["d_nm"], best["L_nm"], c, "KCl", s0=s0,
                            blockade=blk)
        kw["w"] = best["w"]
        jobs.append(dict(tag=f"c{c}", cx=c, route="none", pore=kw,
                         n_reads=N_GATE, seed=SEED))
    rr = {x["cx"]: x for x in run(jobs, reads, "C6", quiet=True)}
    gain = rr[best["c_molar"]]["acc"] - rr[1.0]["acc"]
    # ASSUMED reagent prices: KCl ~ $0.05/g, 4 M in 10 mL = 3.0 g.
    grams = best["c_molar"] * 74.55 * 0.010
    usd = grams * 0.05
    rows = [{"c_molar": 1.0, "acc": rr[1.0]["acc"]},
            {"c_molar": best["c_molar"], "acc": rr[best["c_molar"]]["acc"]}]
    record("C6", "C", gain, 0.0,
           {"accuracy_gain": gain, "grams_KCl_per_10mL": grams,
            "usd_of_salt": usd, "usd_per_accuracy_point": usd / max(gain, 1e-9)
            / 100.0, "rows": rows,
            "caveat": "the salt is free; what is NOT free is a membrane thin "
                      "enough to resolve bases and a pore that survives 4 M",
            }, rows=rows,
           note=f"1 M -> {best['c_molar']} M buys {gain:+.4f} accuracy for "
                f"${usd:.2f} of KCl", t_wall=time.time() - t0)
    return rows


def main():
    register()
    reads = get_reads()
    rows, ok = c4b(reads)
    out = {"C4b": rows, "C5b": c5b(reads, ok), "C6": c6(reads, ok)}
    write_json(RES10 / "partC2_summary.json", out)
    log("Part C (repaired) complete")
    return out


if __name__ == "__main__":
    main()
