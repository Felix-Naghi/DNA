"""PART 2 -- VARIANCE AUDIT OF SESSIONS 8-10.

Report11 P1f measured what sessions 8-10 never reported: the between-POOL sd
of an accuracy number, 0.0034 at 96 reads, 2.4x the between-seed sd. Every
gate and every A-vs-B comparison in those sessions was scored against a margin
that did not know about it.

V1 (2a)  the pool-variance FLOOR, measured over 8 fixed pools at four read
         counts and five operating points, because the floor depends on both.
V2 (2b)  sweep the session-9 and session-10 findings logs for every gate and
         every A-vs-B margin under ~3x the applicable floor.
V3 (2c)  B4b2's mult_frac IMMUNITY -- claimed span 0.002 at N=10, measured on
         one pool at 32 reads. Re-established over 8 pools per cell, or the
         immunity claim is withdrawn.
V4 (2c)  B2f's ratiometric-vs-differential equivalence (max |delta| 0.0097).
V6 (2c)  the session-8 spec numbers later gates were measured against.

(V5, the Sobol re-run with pool as an explicit factor, is `part2f.py`: it is
2 500 evaluations and runs separately.)

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from src.s10.partB import LI_BUILDABLE, sp
from src.s11.part1 import win_pore
from src.s12.common12 import (POOL_IDS, RES12, ROOT, S12_MARKS, SEED, log,
                              prereg, record, write_json)
from src.s12.runner12 import run

N_READ_LEVELS = [8, 32, 48, 96]

OPS = {
    "c5b_winner_4M":      lambda: win_pore()[0],
    "c5b_winner_1M":      lambda: win_pore(c=1.0)[0],
    "s8_spec_m1":         lambda: sp(mult_frac=1.0),
    "s8_spec_m0":         lambda: sp(mult_frac=0.0),
    "s8_spec_garage_fc100": lambda: sp(mult_frac=1.0, f_c=100.0),
}


def register():
    prereg("V1", ("none", None),
           "The pool-variance floor is not one number: it depends on how many "
           "reads were averaged and on where the operating point sits on the "
           "accuracy scale. Measure it before using it to judge anything.",
           "for 5 operating points x 4 read counts, the sd of accuracy over "
           "8 FIXED molecule pools at seed 1337. Report the between-seed sd "
           "on one pool alongside, so the two components stay separate. No "
           "gate: this is the measuring stick, not a test.", S12_MARKS)
    prereg("V2", ("none", None),
           "Some conclusions in sessions 9 and 10 were decided by margins "
           "smaller than the noise floor nobody had measured.",
           "scan every machine-readable findings row in results/auto "
           "(session 9) and results/s10 (session 10). For each, compute the "
           "GATE margin and, where both are accuracies, the METRIC-vs-CONTROL "
           "margin, and compare with 3x the V1 floor at that row's read count "
           "and accuracy. Output the list. No gate -- the output is the list.",
           S12_MARKS)
    prereg("V3", ("le", 0.02),
           "B4b2's mult_frac IMMUNITY survives pool averaging. Its claimed "
           "span of 0.002 across mult_frac was measured on ONE pool at 32 "
           "reads, where report11 puts the pool sd near 0.006 -- i.e. the span "
           "was reported an order of magnitude below its own noise floor.",
           "metric = the mult_frac SPAN of the pool-averaged combined arm at "
           "the best N (max over m in {0,0.5,1} minus min, each cell averaged "
           "over 8 pools). Gate: span <= 0.02, the tolerance B4b2 itself used "
           "for 'immunity preserved'. Control = the span of the single-"
           "mechanism arm over the same range, which must be much larger for "
           "the word 'immune' to mean anything. Also report the per-cell pool "
           "sd, so the span can be read against its own floor.", S12_MARKS)
    prereg("V4", ("le", 0.02),
           "B2f's finding -- dividing by a reference and subtracting it are "
           "the same thing here -- survives pool averaging. Its max |delta| of "
           "0.0097 was measured on one pool at 32 reads.",
           "metric = max |acc(divide) - acc(subtract)| over (mult_frac, rho), "
           "each arm averaged over 8 pools. Gate 0.02, B2f's own predicted "
           "tolerance. Control = 0.02. Report the pool sd of the DIFFERENCE, "
           "which is the quantity that matters and is smaller than the pool sd "
           "of either arm because the two arms share a pool.", S12_MARKS)
    prereg("V6", ("none", None),
           "The session-8 spec numbers that later gates were scored against, "
           "re-measured with pool-averaged error bars.",
           "the spec pore at mult_frac 0 and 1, and the session-9 'best known' "
           "baseline, over 8 pools at 96 reads. Report mean, pool sd, seed sd. "
           "No gate: these are baselines, and the point is their error bars.",
           S12_MARKS)


# ---------------------------------------------------------------------------
def v1():
    t0 = time.time()
    jobs = []
    for op, mk in OPS.items():
        kw = mk()
        for n in N_READ_LEVELS:
            for pid in POOL_IDS:
                jobs.append(dict(tag=f"{op}|n{n}|p{pid}", op=op, nr=n,
                                 pool=pid, route="none", pore=dict(kw),
                                 n_reads=n, seed=SEED))
    # between-seed component on one pool, for the same grid
    seeds = [SEED, 60013, 70241, 80809, 91127, 10247, 20359, 30491]
    for op, mk in OPS.items():
        kw = mk()
        for n in N_READ_LEVELS:
            for s in seeds:
                jobs.append(dict(tag=f"{op}|n{n}|s{s}", op=op, nr=n, pool=0,
                                 sdx=s, route="none", pore=dict(kw),
                                 n_reads=n, seed=s))
    rr = run(jobs, "V1")
    grid, sgrid = {}, {}
    for x in rr:
        key = (x["op"], x["nr"])
        if "sdx" in x:
            sgrid.setdefault(key, []).append(x["acc"])
        else:
            grid.setdefault(key, []).append(x["acc"])
    rows = []
    for (op, n), accs in sorted(grid.items()):
        sa = sgrid[(op, n)]
        rows.append({"operating_point": op, "n_reads": n,
                     "mean_acc": float(np.mean(accs)),
                     "sd_pool": float(np.std(accs, ddof=1)),
                     "sd_seed": float(np.std(sa, ddof=1)),
                     "ratio_pool_over_seed": float(
                         np.std(accs, ddof=1) / max(np.std(sa, ddof=1), 1e-9)),
                     "min": float(min(accs)), "max": float(max(accs)),
                     "n_pools": len(accs)})
    detail = {"rows": rows, "pool_ids": POOL_IDS, "seeds": seeds,
              "report11_P1f_reference": {"acc": 0.9097, "sd_pool": 0.0034,
                                         "sd_seed": 0.0014, "n_reads": 96}}
    record("V1", "2", None, None, detail, rows=rows,
           note=f"pool-variance floor measured at {len(rows)} "
                f"(operating point x read count) cells over 8 pools",
           t_wall=time.time() - t0)
    write_json(RES12 / "v1_floor.json", detail)
    return rows


# ---------------------------------------------------------------------------
def floor_fn(rows):
    """sd_pool(accuracy, n_reads) by nearest read count and linear
    interpolation in accuracy. Conservative: takes the LARGER of the two
    bracketing operating points."""
    by_n = {}
    for r in rows:
        by_n.setdefault(r["n_reads"], []).append((r["mean_acc"], r["sd_pool"]))
    for n in by_n:
        by_n[n].sort()

    def f(acc, n_reads):
        ns = sorted(by_n)
        n = min(ns, key=lambda z: abs(np.log(max(z, 1)) -
                                      np.log(max(n_reads, 1))))
        pts = by_n[n]
        if acc <= pts[0][0]:
            return pts[0][1], n
        if acc >= pts[-1][0]:
            return pts[-1][1], n
        for i in range(1, len(pts)):
            if acc <= pts[i][0]:
                return max(pts[i - 1][1], pts[i][1]), n
        return pts[-1][1], n
    return f


def _gate_margin(gate, gv, metric, control):
    kind = gate[0]
    if metric is None or gv is None:
        return None
    if kind in ("ge", "gt_control"):
        return metric - gv
    if kind in ("le", "lt_control"):
        return gv - metric
    return None


def _nreads_of(raw_path: Path, default=48):
    """Recover the read count an experiment ran at from its raw json."""
    try:
        d = json.loads(raw_path.read_text(encoding="utf-8"))
    except Exception:                                        # noqa: BLE001
        return default, "ASSUMED (raw file unreadable)"
    found = []

    def walk(o):
        if isinstance(o, dict):
            for k, v in o.items():
                if k in ("n_reads", "N", "n_mol") and isinstance(v, (int,
                                                                     float)):
                    found.append(int(v))
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
    walk(d)
    if found:
        return int(max(found)), "MEASURED (from the experiment's raw row)"
    return default, "ASSUMED (not recorded; session default 48)"


def v2(floor_rows):
    t0 = time.time()
    f = floor_fn(floor_rows)
    at_risk, allrows = [], []
    sources = [("session10", ROOT / "results" / "s10" / "findings10.jsonl",
                ROOT / "results" / "s10" / "raw"),
               ("session9", ROOT / "results" / "auto" / "findings.jsonl",
                ROOT / "results" / "auto" / "res")]
    for sess, log_path, raw_dir in sources:
        if not log_path.exists():
            continue
        for line in log_path.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            r = json.loads(line)
            m, c = r.get("metric"), r.get("control")
            if m is None or not np.isfinite(m):
                continue
            nr, nr_mark = _nreads_of(raw_dir / f"{r['id']}.json")
            acc_like = 0.0 <= m <= 1.0
            sd, n_used = f(m if acc_like else 0.6, nr)
            gm = _gate_margin(r.get("gate", ["none"]), r.get("gate_value_used"),
                              m, c)
            cm = (abs(m - c) if (c is not None and np.isfinite(c)
                                 and 0.0 <= c <= 1.0 and acc_like) else None)
            row = {"session": sess, "id": r["id"], "verdict": r.get("verdict"),
                   "metric": m, "control": c, "gate": r.get("gate"),
                   "n_reads": nr, "n_reads_mark": nr_mark,
                   "floor_sd_pool": sd, "floor_n_reads_used": n_used,
                   "gate_margin": gm, "control_margin": cm,
                   "gate_margin_in_sd": (None if gm is None
                                         else gm / max(sd, 1e-9)),
                   "control_margin_in_sd": (None if cm is None
                                            else cm / max(sd, 1e-9)),
                   "accuracy_like": acc_like,
                   "note": (r.get("note") or "")[:160]}
            allrows.append(row)
            risky = []
            if gm is not None and acc_like and abs(gm) < 3 * sd:
                risky.append("gate")
            if cm is not None and cm < 3 * sd:
                risky.append("control")
            if risky:
                row["at_risk"] = risky
                at_risk.append(row)
    at_risk.sort(key=lambda z: min([abs(z["gate_margin_in_sd"])
                                    if z["gate_margin_in_sd"] is not None
                                    else 9e9,
                                    z["control_margin_in_sd"]
                                    if z["control_margin_in_sd"] is not None
                                    else 9e9]))
    detail = {"n_rows_scanned": len(allrows), "n_at_risk": len(at_risk),
              "criterion": "margin < 3 x pool sd at that row's read count and "
                           "accuracy",
              "session8_note":
                  "results/metrics8.json is a nested summary with no "
                  "machine-readable gate rows, so session 8 is not scannable "
                  "the same way. Its numbers enter this session through V6, "
                  "which re-measures the spec baselines later gates were "
                  "scored against.",
              "at_risk": at_risk, "all_rows": allrows}
    record("V2", "2", None, None, detail, rows=at_risk,
           note=f"{len(at_risk)} of {len(allrows)} machine-readable rows in "
                f"sessions 9-10 have a margin under 3x the measured pool sd",
           t_wall=time.time() - t0)
    write_json(RES12 / "v2_at_risk.json", detail)
    return at_risk, allrows


# ---------------------------------------------------------------------------
def v3():
    """B4b2's immunity, over 8 pools per cell."""
    t0 = time.time()
    mfs = [0.0, 0.5, 1.0]
    Ns = [1, 3, 5, 10]
    rho = 0.98
    jobs = []
    for m in mfs:
        for N in Ns:
            for pid in POOL_IDS:
                jobs.append(dict(tag=f"comb|m{m}|N{N}|p{pid}", arm="combined",
                                 mx=m, nx=N, pool=pid, route="refpore",
                                 route_kw={"rho": rho}, lockin=LI_BUILDABLE,
                                 pore=sp(mult_frac=m), n_reads=32,
                                 n_consensus=N, seed=SEED))
    # the single-mechanism control arm B4b2 compared itself against
    for m in mfs:
        for pid in POOL_IDS:
            jobs.append(dict(tag=f"single|m{m}|p{pid}", arm="single", mx=m,
                             nx=1, pool=pid, route="none",
                             lockin=LI_BUILDABLE, pore=sp(mult_frac=m),
                             n_reads=32, n_consensus=1, seed=SEED))
    rr = run(jobs, "V3")
    cell = {}
    for x in rr:
        cell.setdefault((x["arm"], x["nx"], x["mx"]), []).append(x["acc"])
    rows = []
    for (arm, N, m), accs in sorted(cell.items()):
        rows.append({"arm": arm, "N": N, "mult_frac": m,
                     "acc": float(np.mean(accs)),
                     "sd_pool": float(np.std(accs, ddof=1)),
                     "sem_pool": float(np.std(accs, ddof=1) / np.sqrt(len(accs))),
                     "n_pools": len(accs)})
    spans = {}
    for N in Ns:
        vals = [r["acc"] for r in rows if r["arm"] == "combined" and r["N"] == N]
        sds = [r["sd_pool"] for r in rows
               if r["arm"] == "combined" and r["N"] == N]
        spans[N] = {"worst": float(min(vals)), "best": float(max(vals)),
                    "span": float(max(vals) - min(vals)),
                    "mean_cell_sd_pool": float(np.mean(sds))}
    best_N = max(spans, key=lambda z: spans[z]["worst"])
    sing = [r["acc"] for r in rows if r["arm"] == "single"]
    single_span = float(max(sing) - min(sing))
    span = spans[best_N]["span"]
    cell_sd = spans[best_N]["mean_cell_sd_pool"]
    detail = {"rho": rho, "best_N": best_N, "spans_by_N": spans,
              "single_arm_span": single_span,
              "b4b2_reported_span_at_N10": 0.002,
              "span_over_cell_pool_sd": float(span / max(cell_sd, 1e-9)),
              "immunity_still_supported": bool(span <= 0.02),
              "span_resolvable": bool(span > 2 * cell_sd),
              "rows": rows}
    record("V3", "2", span, single_span, detail, rows=rows,
           lower_is_better=True, no_artefact_check=True,
           sd_pool=cell_sd, n_pools=len(POOL_IDS),
           note=f"pool-averaged mult_frac span of the combined arm at N="
                f"{best_N}: {span:.4f} against a per-cell pool sd of "
                f"{cell_sd:.4f}; single-mechanism arm spans {single_span:.4f}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def v4():
    """B2f divide-vs-subtract, 8 pools, both arms sharing each pool."""
    t0 = time.time()
    from src.reg.align import error_profile
    from src.reg.levels import level_table
    from src.reg.s8_decoders2 import prep_stats
    from src.s10.mchannel import (MPore, apply_ratio, decode_read,
                                  make_reference, prepare, simulate_mult)
    from src.s11.reads11 import pool

    lv = level_table(4, "full4", 0.55)
    rows, per_pool = [], {}
    for m in (0.5, 1.0):
        pore = MPore(**sp(mult_frac=m))
        for rho in (0.5, 0.9, 0.98):
            ds = []
            for pid in POOL_IDS:
                reads = pool(pid)[:32]
                acc_d, acc_s = [], []
                rng = np.random.default_rng(SEED)
                for bases in reads:
                    sim = simulate_mult(bases, pore, rng, lv)
                    ref, _ = make_reference("refpore", sim, pore, rng, rho=rho)
                    x_div = apply_ratio(sim, ref, pore)
                    sl = slice(sim["n_fl"], sim["n_fl"] + sim["n_in"])
                    x_sub = sim["trace_full"][sl] - (ref - sim["i_dc"])
                    for x, acc in ((x_div, acc_d), (x_sub, acc_s)):
                        r = prepare(sim, x, pore)
                        call = decode_read(r, pore, lv, "hmm_tuned",
                                           prep_stats(r))
                        acc.append(error_profile(bases, call)["acc"])
                ds.append((float(np.mean(acc_d)), float(np.mean(acc_s))))
            div = np.array([a for a, _ in ds])
            sub = np.array([b for _, b in ds])
            per_pool[f"m{m}|rho{rho}"] = ds
            rows.append({"mult_frac": m, "rho": rho,
                         "acc_divide": float(div.mean()),
                         "acc_subtract": float(sub.mean()),
                         "delta": float(div.mean() - sub.mean()),
                         "sd_pool_divide": float(div.std(ddof=1)),
                         "sd_pool_delta": float((div - sub).std(ddof=1)),
                         "sem_pool_delta": float((div - sub).std(ddof=1)
                                                 / np.sqrt(len(ds)))})
            log(f"      m={m} rho={rho} delta={div.mean()-sub.mean():+.4f} "
                f"+- {(div-sub).std(ddof=1)/np.sqrt(len(ds)):.4f}")
    metric = float(max(abs(r["delta"]) for r in rows))
    worst = max(rows, key=lambda z: abs(z["delta"]))
    detail = {"rows": rows, "per_pool": per_pool,
              "b2f_reported_max_delta": 0.0097,
              "largest_delta_row": worst,
              "largest_delta_in_sem": float(abs(worst["delta"])
                                            / max(worst["sem_pool_delta"],
                                                  1e-9)),
              "paired_design": "both arms share each pool and each rng draw, "
                               "so the pool component cancels in the "
                               "DIFFERENCE and sd_pool_delta is the right "
                               "error bar"}
    record("V4", "2", metric, 0.02, detail, rows=rows, lower_is_better=True,
           sd_pool=float(np.mean([r["sd_pool_delta"] for r in rows])),
           n_pools=len(POOL_IDS),
           note=f"max |divide - subtract| over 8 pools = {metric:.4f}; "
                f"largest row {worst['delta']:+.4f} +- "
                f"{worst['sem_pool_delta']:.4f}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def v6():
    """The session-8 spec baselines later gates were scored against."""
    t0 = time.time()
    base = {
        "s8_spec_m1 (session 10's control everywhere)": sp(mult_frac=1.0),
        "s8_spec_m0 (session 9's lock-in arm reference)": sp(mult_frac=0.0),
        "s8_spec_fc100 (the garage-stack pore, D1's rank-1)":
            sp(mult_frac=1.0, f_c=100.0),
        "s8_spec_fc5000_untreated": sp(mult_frac=1.0, f_c=5000.0),
    }
    seeds = [SEED, 60013, 70241, 80809]
    jobs = []
    for name, kw in base.items():
        for pid in POOL_IDS:
            jobs.append(dict(tag=f"{name}|p{pid}", nm=name, pool=pid, sdx=SEED,
                             route="none", pore=dict(kw), n_reads=96,
                             seed=SEED))
        for s in seeds[1:]:
            jobs.append(dict(tag=f"{name}|s{s}", nm=name, pool=0, sdx=s,
                             route="none", pore=dict(kw), n_reads=96, seed=s))
    rr = run(jobs, "V6")
    rows = []
    for name in base:
        pa = [x["acc"] for x in rr if x["nm"] == name and x["sdx"] == SEED]
        sa = [x["acc"] for x in rr if x["nm"] == name and x["pool"] == 0]
        ct = [x["acc_shuffled_control"] for x in rr if x["nm"] == name]
        rows.append({"baseline": name, "mean_over_pools": float(np.mean(pa)),
                     "sd_pool": float(np.std(pa, ddof=1)),
                     "sem_pool": float(np.std(pa, ddof=1) / np.sqrt(len(pa))),
                     "sd_seed": float(np.std(sa, ddof=1)),
                     "shuffled_control": float(np.mean(ct)),
                     "n_pools": len(pa)})
    detail = {"rows": rows,
              "report10_values": {"s8_spec_m1": 0.5939,
                                  "session9_best_known": 0.7850}}
    record("V6", "2", None, None, detail, rows=rows,
           note="; ".join(f"{r['baseline'].split(' ')[0]} "
                          f"{r['mean_over_pools']:.4f}+-{r['sd_pool']:.4f}"
                          for r in rows),
           t_wall=time.time() - t0)
    return rows


def main():
    register()
    out = {}
    out["V1"] = v1()
    out["V2"], _ = v2(out["V1"])
    out["V3"] = v3()
    out["V4"] = v4()
    out["V6"] = v6()
    write_json(RES12 / "part2_summary.json", out)
    log("Part 2 complete (V5 Sobol runs separately: python -m src.s12.part2f)")
    return out


if __name__ == "__main__":
    main()
