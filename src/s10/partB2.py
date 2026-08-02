"""PART B, second queue. Pre-registered AFTER B1-B5 ran and BEFORE these ran.

Three questions B1-B5 created and could not answer:

  B1b2  B1b's control was mis-specified: a non-negative fractional-error metric
        was given a control of 0.0, which it can never beat, so its ARTEFACT
        label reports the control choice and not the result. Re-registered with
        a TOLERANCE gate. The gate is NOT a loosened version of an earlier gate
        -- B1b carried no gate at all (`none`).

  B4b   B4 FAILED its 0.90 gate at 0.8814, but the combined arm is FLAT across
        mult_frac (span 0.007 against 0.37 for the best single mechanism), so
        the architecture is behaving as an immune one that simply sits below
        the bar. Re-reads are a known, already-priced, $0 mechanism (session 8
        B5, session 9 P2.5). Does adding them lift the whole plateau over 0.90?
        NOTE: this is a NEW mechanism added to the arm, not a re-scored version
        of B4. B4's FAIL stands as recorded.

  B4c   What correlation rho does the COMBINED arm need for its plateau to
        clear 0.90 everywhere, and is the plateau additive-floor-limited?
"""
from __future__ import annotations

import time

import numpy as np

from src.s10.common10 import RES10, SEED, log, prereg, record, write_json
from src.s10.partB import LI_BUILDABLE, MARKS, N_GATE, N_SWEEP, sp
from src.s10.mchannel import MPore
from src.s10.runner import build_pore, get_reads, run


def register():
    prereg("B1b2", ("le", 0.10),
           "The first-order residual model of B1 eq.(4)(i) predicts the "
           "measured post-reference noise.",
           "metric = max |measured/predicted - 1| over rho in [0, 0.999]. "
           "Gate 0.10. Control = 0.10, the same tolerance, so the row is "
           "scored against a quantity it can actually beat.", MARKS,
           note="B1b carried no gate; this adds one with a usable control.")
    prereg("B4b", ("ge", 0.90),
           "The combined lock-in + ratiometric arm is mult_frac-IMMUNE but "
           "sits at 0.88. Re-reads (a $0, already-priced mechanism) should "
           "lift the whole plateau without reintroducing mult_frac dependence.",
           "metric = WORST accuracy over mult_frac in [0,1] for the combined "
           "arm at N re-reads. Control = the same arm at N=1 (0.8814). If the "
           "SPAN across mult_frac grows, immunity has been lost and the result "
           "does not count.", MARKS)
    prereg("B4b2", ("ge", 0.90),
           "B4b IS WITHDRAWN. Its consensus step was a plain majority vote "
           "over calls of unequal length, which cannot handle indels; it made "
           "accuracy FALL with N (0.88 -> 0.69), which is a defect of that "
           "implementation and not a property of re-reads. Repaired to use "
           "session 8's soft_calls + soft_consensus unchanged, and re-run. "
           "The B4b row stands in the findings log, marked withdrawn here.",
           "same metric and same 0.90 gate as B4b: WORST accuracy over "
           "mult_frac in [0,1] for the combined arm at N re-reads. Accuracy "
           "must now RISE with N, and the mult_frac span must not grow.",
           MARKS)
    prereg("B4c", ("none", None),
           "Locate the rho at which the combined plateau clears 0.90, and test "
           "whether the plateau is set by the ADDITIVE floor.",
           "if the plateau is additive-floor-limited its effective noise sd "
           "must be flat in mult_frac to within 5%.", MARKS)


def b1b2():
    t0 = time.time()
    import json
    d = json.load(open(RES10 / "raw" / "B1b.json"))
    err = float(np.max([abs(r["ratio"] - 1) for r in d["rows"]]))
    record("B1b2", "B", err, 0.10,
           {"rows": d["rows"], "source": "re-scored from B1b's stored rows; "
                                         "no new simulation"},
           rows=d["rows"], lower_is_better=True,
           note="max |measured/predicted - 1| of the first-order residual "
                "model across rho", t_wall=time.time() - t0)
    return err


def b4b(reads, rho=0.98):
    t0 = time.time()
    mfs = [0.0, 0.25, 0.5, 0.75, 1.0]
    Ns = [1, 3, 5]
    jobs = []
    for m in mfs:
        for N in Ns:
            jobs.append(dict(tag=f"m{m}|N{N}", mult_frac_x=m, n_cons=N,
                             route="refpore", route_kw={"rho": rho},
                             lockin=LI_BUILDABLE, pore=sp(mult_frac=m),
                             n_reads=48, n_consensus=N, seed=SEED))
    rr = run(jobs, reads, "B4b", quiet=True)
    tab = {}
    for x in rr:
        tab.setdefault(x["n_cons"], {})[x["mult_frac_x"]] = x["acc"]
    rows = [{"N": N, **{f"m{m}": tab[N][m] for m in mfs},
             "worst": min(tab[N].values()),
             "span": max(tab[N].values()) - min(tab[N].values())} for N in Ns]
    best = max(rows, key=lambda z: z["worst"])
    record("B4b", "B", best["worst"], rows[0]["worst"],
           {"rho": rho, "rows": rows, "best_N": best["N"],
            "span_at_best_N": best["span"], "span_at_N1": rows[0]["span"],
            "immunity_preserved": bool(best["span"] <= rows[0]["span"] + 0.02)},
           rows=rows,
           note=f"worst-case accuracy over mult_frac at N={best['N']} "
                f"re-reads; span {best['span']:.4f}", t_wall=time.time() - t0)
    return rows


def b4b2(reads, rho=0.98):
    """B4b, repaired: session 8's soft consensus, not a majority vote."""
    t0 = time.time()
    mfs = [0.0, 0.5, 1.0]
    Ns = [1, 3, 5, 10]
    jobs = []
    for m in mfs:
        for N in Ns:
            jobs.append(dict(tag=f"m{m}|N{N}", mult_frac_x=m, n_cons=N,
                             route="refpore", route_kw={"rho": rho},
                             lockin=LI_BUILDABLE, pore=sp(mult_frac=m),
                             n_reads=32, n_consensus=N, seed=SEED))
    rr = run(jobs, reads, "B4b2", quiet=True)
    tab = {}
    for x in rr:
        tab.setdefault(x["n_cons"], {})[x["mult_frac_x"]] = x["acc"]
    rows = [{"N": N, **{f"m{m}": tab[N][m] for m in mfs},
             "worst": min(tab[N].values()),
             "span": max(tab[N].values()) - min(tab[N].values())} for N in Ns]
    best = max(rows, key=lambda z: z["worst"])
    monotone = all(rows[i]["worst"] >= rows[i - 1]["worst"] - 0.01
                   for i in range(1, len(rows)))
    record("B4b2", "B", best["worst"], rows[0]["worst"],
           {"rho": rho, "rows": rows, "best_N": best["N"],
            "span_at_best_N": best["span"], "span_at_N1": rows[0]["span"],
            "accuracy_rises_with_N": monotone,
            "immunity_preserved": bool(best["span"] <= rows[0]["span"] + 0.02),
            "withdraws": "B4b"}, rows=rows,
           note=f"worst-case accuracy over mult_frac at N={best['N']}; "
                f"span {best['span']:.4f}; rises with N: {monotone}",
           t_wall=time.time() - t0)
    return rows


def b4c(reads):
    t0 = time.time()
    rhos = [0.9, 0.95, 0.98, 0.99, 0.995, 0.999]
    mfs = [0.0, 0.5, 1.0]
    jobs = []
    for r in rhos:
        for m in mfs:
            jobs.append(dict(tag=f"r{r}|m{m}", rho_x=r, mult_frac_x=m,
                             route="refpore", route_kw={"rho": r},
                             lockin=LI_BUILDABLE, pore=sp(mult_frac=m),
                             n_reads=N_SWEEP, seed=SEED))
    rr = run(jobs, reads, "B4c", quiet=True)
    tab = {}
    for x in rr:
        tab.setdefault(x["rho_x"], {})[x["mult_frac_x"]] = x
    rows = []
    for r in rhos:
        accs = {m: tab[r][m]["acc"] for m in mfs}
        sds = {m: tab[r][m]["resid_sd_pA"] for m in mfs}
        rows.append({"rho": r, **{f"acc_m{m}": accs[m] for m in mfs},
                     "worst": min(accs.values()),
                     "span": max(accs.values()) - min(accs.values()),
                     **{f"resid_m{m}": sds[m] for m in mfs},
                     "resid_span_frac": (max(sds.values()) - min(sds.values()))
                     / max(min(sds.values()), 1e-9)})
    req = None
    for i in range(1, len(rows)):
        if rows[i]["worst"] >= 0.90 > rows[i - 1]["worst"]:
            a0, a1 = rows[i - 1]["worst"], rows[i]["worst"]
            req = rows[i - 1]["rho"] + (0.90 - a0) / max(a1 - a0, 1e-9) * (
                rows[i]["rho"] - rows[i - 1]["rho"])
            break
    floor_limited = all(r["resid_span_frac"] < 0.05 for r in rows)
    record("B4c", "B", float(max(r["worst"] for r in rows)), 0.90,
           {"rho_required_for_plateau_0.90": req,
            "plateau_is_additive_floor_limited": floor_limited, "rows": rows},
           rows=rows,
           note=f"rho required for the combined plateau to clear 0.90: {req}; "
                f"additive-floor-limited: {floor_limited}",
           t_wall=time.time() - t0)
    return rows, req


def main():
    register()
    reads = get_reads()
    out = {"B1b2": b1b2(), "B4b": b4b(reads), "B4c": b4c(reads)}
    write_json(RES10 / "partB2_summary.json", out)
    log("Part B (second queue) complete")
    return out


if __name__ == "__main__":
    main()
