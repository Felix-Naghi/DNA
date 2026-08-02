"""PART 1, REPAIRED -- the molecule-pool fault, and Part 1 re-run on top of it.

P1b FAILED. Re-running C5b's winning configuration at the session-10 seed did
NOT reproduce 0.9123958...; it produced a different number in every process:
0.9085, 0.9115, 0.9059, 0.9154, ... The cause is NOT in session 10's code. It
is `src/reg/s8_grid.py:134`,

    rng = np.random.default_rng(SEED + abs(hash(seed_tag)) % 10 ** 6)

with `seed_tag` a STRING. CPython salts `hash(str)` per process, so the
128-molecule pool underlying every session-8/9/10 accuracy number is a fresh
random draw each run. Declared seeds fixed the CHANNEL realisation and never
fixed the SEQUENCES. Pinning PYTHONHASHSEED makes it reproducible again, which
identifies the mechanism beyond doubt.

This file (a) demonstrates the fault and the fix, (b) puts an honest error bar
on the headline by measuring the pool-to-pool spread, and (c) re-runs P1c and
P1d on FIXED pools so seed effects and pool effects are no longer confounded.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import subprocess
import sys
import time

import numpy as np

from src.s10.partB import N_GATE, sp
from src.s10.partC2 import w_of_length
from src.s10.runner import run
from src.s11.common11 import (FRESH_SEEDS, RES11, S11_MARKS, SEED, log, prereg,
                              record, write_json)
from src.s11.part1 import C5b_REPORTED, S8_SPEC_AT_M1, WIN, win_pore
from src.s11.reads11 import pool, pool_digest

N_POOLS = 8
POOL_IDS = list(range(N_POOLS))
SEED_LADDER = [SEED, 60013, 70241, 80809, 91127, 10247, 20359, 30491]


def register():
    prereg("P1e", ("ge", 1.0),
           "The failure of P1b is a molecule-pool fault in src/reg, not a "
           "session-10 error: build_reads8 seeds its RNG with hash(str), which "
           "CPython randomises per process, so sessions 8-10 fixed the channel "
           "realisation but never fixed the sequences.",
           "metric = 1.0 only if ALL of: (i) two independent PROCESSES calling "
           "build_reads8(128, 200, 's10') return pools with DIFFERENT md5 "
           "digests; (ii) the same call with PYTHONHASHSEED pinned returns the "
           "SAME digest in two processes, identifying the mechanism; (iii) "
           "src/s11/reads11.pool(0), which seeds from an INTEGER, returns the "
           "same digest in two processes with hashing left random. Control = "
           "0.0. Any sub-check failing means the diagnosis is wrong and P1b's "
           "failure is unexplained.", S11_MARKS)
    prereg("P1f", ("ge", 0.90),
           "THE CORRECTED HEADLINE. C5b's winning configuration, measured over "
           "molecule pools rather than on one accidental pool, still clears "
           "0.90 -- and 0.9124 is one draw from that distribution, not a "
           "point value.",
           "metric = MEAN accuracy of the C5b winner over 8 fixed, distinct "
           "molecule pools at 96 reads and seed 1337. Report sd over pools "
           "against the sd over 8 channel seeds on one pool, so the two "
           "variance components can be compared, and state where report10's "
           "0.9124 falls in the pool distribution. Control = mean shuffled "
           "control over the same 8 runs.", S11_MARKS)
    prereg("P1g", ("le", 0.0),
           "With the integer-seeded pool the pipeline is bit-reproducible "
           "across processes, so session 11's numbers can be checked by anyone "
           "who re-runs them.",
           "metric = |acc(process A) - acc(process B)| for the C5b winner on "
           "pool 0 at seed 1337, the two processes launched separately with "
           "hashing left random. Predict exactly 0.0. Control = the same "
           "difference for the session-10 pool path, which must be > 0.",
           S11_MARKS)
    prereg("P1h", ("ge", 0.90),
           "0.9124 is not a channel-seed artefact either: on a FIXED pool, "
           "with seed the only thing varying, the configuration clears 0.90 on "
           "three seeds never used in sessions 9 or 10.",
           "metric = MEAN accuracy over seeds [60013, 70241, 80809] on pool 0 "
           "at 96 reads. Verify the three metrics are NOT bit-identical "
           "(report9 P3.1). Control = mean shuffled control. This repeats P1c "
           "with the pool held fixed, so seed variance is no longer confounded "
           "with pool variance.", S11_MARKS)
    prereg("P1i", ("gt_control", 0.25),
           "TRUE ABLATION on a fixed pool: removing the small-pore / high-salt "
           "change collapses the accuracy towards the session-8 spec pore.",
           "metric = live C5b winner; control = the FULLY ablated arm, the "
           "session-8 spec pore at mult_frac = 1.0, which retains none of the "
           "four changed factors. All arms share pool 0 and seed 1337, so the "
           "arms differ ONLY in the ablated factors. One-at-a-time arms are "
           "reported for attribution but are NOT the control. Gate: live >= "
           "ablated + 0.25.", S11_MARKS)


# ---------------------------------------------------------------------------
def _digest_in_subprocess(arg, hashseed=None):
    env = None
    if hashseed is not None:
        import os
        env = dict(os.environ, PYTHONHASHSEED=str(hashseed))
    out = subprocess.run([sys.executable, "-m", "src.s11.reads11", arg],
                         capture_output=True, text=True, env=env,
                         cwd=str(RES11.parents[1]))
    if out.returncode != 0:
        raise RuntimeError(out.stderr[-2000:])
    return out.stdout.strip().splitlines()[-1]


def p1e():
    t0 = time.time()
    a1 = _digest_in_subprocess("s10")
    a2 = _digest_in_subprocess("s10")
    b1 = _digest_in_subprocess("s10", hashseed=0)
    b2 = _digest_in_subprocess("s10", hashseed=0)
    c1 = _digest_in_subprocess("s11")
    c2 = _digest_in_subprocess("s11")
    chk_i = a1 != a2
    chk_ii = b1 == b2
    chk_iii = c1 == c2 == pool_digest(0)
    ok = chk_i and chk_ii and chk_iii
    detail = {
        "s10_path_two_processes": [a1, a2], "differ": chk_i,
        "s10_path_PYTHONHASHSEED_0": [b1, b2], "same_when_pinned": chk_ii,
        "s11_integer_seeded_pool": [c1, c2, pool_digest(0)],
        "s11_reproducible": chk_iii,
        "offending_line": "src/reg/s8_grid.py:134  "
                          "np.random.default_rng(SEED + abs(hash(seed_tag)) "
                          "% 10**6)   # seed_tag is a str",
        "also_affected": "src/reg/s8_grid.py:56 (_run_job's per-job rng, "
                         "session-8 grid only; session 10's runner has its own "
                         "_one and is not affected by that second site)",
        "scope": "every accuracy number in sessions 8, 9 and 10 that came "
                 "through build_reads8 -- i.e. all of them. The estimates stay "
                 "UNBIASED (each pool is a valid draw of 128 real 200-base "
                 "reads) but they carry an unreported pool-to-pool variance "
                 "component and cannot be reproduced exactly.",
        "checks": {"i_s10_pool_varies_per_process": chk_i,
                   "ii_mechanism_is_hash_randomisation": chk_ii,
                   "iii_s11_pool_is_deterministic": chk_iii},
    }
    record("P1e", "1", 1.0 if ok else 0.0, 0.0, detail,
           note=f"s10 pool digests across two processes: {a1[:8]} vs {a2[:8]} "
                f"(differ={chk_i}); pinned PYTHONHASHSEED=0: {b1[:8]} twice "
                f"(same={chk_ii}); s11 integer-seeded pool: {c1[:8]} twice "
                f"(same={chk_iii})",
           t_wall=time.time() - t0)
    return ok, detail


def p1f():
    t0 = time.time()
    kw, dg = win_pore()
    # (a) 8 fixed pools, one seed
    accs, ctrls, rows = [], [], []
    for pid in POOL_IDS:
        r = run([dict(tag=f"pool{pid}", route="none", pore=dict(kw),
                      n_reads=N_GATE, seed=SEED)], pool(pid), "P1f",
                quiet=True)[0]
        accs.append(r["acc"])
        ctrls.append(r["acc_shuffled_control"])
        rows.append({"axis": "pool", "pool": pid, "seed": SEED,
                     "acc": r["acc"], "sem": r["acc_sem"],
                     "ctrl": r["acc_shuffled_control"]})
        log(f"      pool {pid}: {r['acc']:.4f}")
    # (b) 8 seeds, one fixed pool
    saccs = []
    for s in SEED_LADDER:
        r = run([dict(tag=f"seed{s}", route="none", pore=dict(kw),
                      n_reads=N_GATE, seed=s)], pool(0), "P1f", quiet=True)[0]
        saccs.append(r["acc"])
        rows.append({"axis": "seed", "pool": 0, "seed": s, "acc": r["acc"],
                     "sem": r["acc_sem"], "ctrl": r["acc_shuffled_control"]})
    sd_pool = float(np.std(accs, ddof=1))
    sd_seed = float(np.std(saccs, ddof=1))
    mean = float(np.mean(accs))
    n_below = int(sum(1 for a in accs if a < C5b_REPORTED))
    detail = {
        "pool_ids": POOL_IDS, "accs_over_pools": accs,
        "mean_over_pools": mean, "sd_over_pools": sd_pool,
        "min_over_pools": float(min(accs)), "max_over_pools": float(max(accs)),
        "seed_ladder": SEED_LADDER, "accs_over_seeds": saccs,
        "mean_over_seeds": float(np.mean(saccs)), "sd_over_seeds": sd_seed,
        "report10_headline": C5b_REPORTED,
        "report10_sem_within_pool": 0.003475156095573195,
        "pools_below_report10_headline": n_below,
        "headline_percentile_in_pool_distribution":
            100.0 * n_below / len(accs),
        "config": {"d_nm": WIN["d_nm"], "L_nm": WIN["L_nm"], "w": WIN["w"],
                   "c_molar": WIN["c_molar"], "N_carriers": dg["N_carriers"],
                   "f_c_Hz": dg["f_c_Hz"], "s_b": dg["spread_of_blocked"],
                   "I_open_pA": dg["I_open_pA"]},
        "rows": rows}
    record("P1f", "1", mean, float(np.mean(ctrls)), detail, rows=rows,
           note=f"corrected headline: {mean:.4f} +- {sd_pool:.4f} (sd over 8 "
                f"pools), range {min(accs):.4f}-{max(accs):.4f}; sd over 8 "
                f"channel seeds on one pool = {sd_seed:.4f}; report10's "
                f"{C5b_REPORTED:.4f} is above {n_below}/8 of the pools",
           t_wall=time.time() - t0)
    return detail


def p1g():
    t0 = time.time()
    code = ("from src.s10.runner import run;"
            "from src.s10.partB import N_GATE;"
            "from src.s11.part1 import win_pore;"
            "from src.s11.reads11 import pool;"
            "kw,_=win_pore();"
            "r=run([dict(tag='a',route='none',pore=dict(kw),n_reads=N_GATE,"
            "seed=1337)],pool(0),'x',quiet=True)[0];"
            "print(repr(r['acc']))")
    old = ("from src.s10.runner import get_reads, run;"
           "from src.s10.partB import N_GATE;"
           "from src.s11.part1 import win_pore;"
           "kw,_=win_pore();"
           "r=run([dict(tag='a',route='none',pore=dict(kw),n_reads=N_GATE,"
           "seed=1337)],get_reads(),'x',quiet=True)[0];"
           "print(repr(r['acc']))")

    def _acc(src):
        out = subprocess.run([sys.executable, "-c", src], capture_output=True,
                             text=True, cwd=str(RES11.parents[1]))
        if out.returncode != 0:
            raise RuntimeError(out.stderr[-2000:])
        return float(out.stdout.strip().splitlines()[-1])

    a, b = _acc(code), _acc(code)
    oa, ob = _acc(old), _acc(old)
    detail = {"s11_pool_two_processes": [a, b], "s11_abs_diff": abs(a - b),
              "s10_pool_two_processes": [oa, ob],
              "s10_abs_diff": abs(oa - ob)}
    record("P1g", "1", abs(a - b), abs(oa - ob), detail,
           note=f"s11 deterministic pool: {a!r} vs {b!r} (diff "
                f"{abs(a-b):.2e}); session-10 pool path: {oa:.4f} vs {ob:.4f} "
                f"(diff {abs(oa-ob):.4f})",
           lower_is_better=True, t_wall=time.time() - t0)
    return detail


def p1h():
    t0 = time.time()
    kw, _ = win_pore()
    jobs = [dict(tag=f"seed{s}", sd=s, route="none", pore=dict(kw),
                 n_reads=N_GATE, seed=s) for s in FRESH_SEEDS]
    rr = {x["sd"]: x for x in run(jobs, pool(0), "P1h", quiet=True)}
    accs = [rr[s]["acc"] for s in FRESH_SEEDS]
    ctrls = [rr[s]["acc_shuffled_control"] for s in FRESH_SEEDS]
    distinct = len(set(f"{a:.17g}" for a in accs)) == len(accs)
    rows = [{"seed": s, "acc": rr[s]["acc"], "sem": rr[s]["acc_sem"],
             "ctrl": rr[s]["acc_shuffled_control"]} for s in FRESH_SEEDS]
    detail = {"pool": 0, "seeds": FRESH_SEEDS, "accs": accs,
              "controls": ctrls, "mean": float(np.mean(accs)),
              "sd": float(np.std(accs, ddof=1)),
              "spread": float(max(accs) - min(accs)),
              "reseed_reached_the_jobs": distinct, "rows": rows}
    record("P1h", "1", float(np.mean(accs)), float(np.mean(ctrls)), detail,
           rows=rows,
           note=f"fixed pool 0, fresh seeds {FRESH_SEEDS} -> "
                f"{['%.4f' % a for a in accs]}, mean {np.mean(accs):.4f}, "
                f"sd {np.std(accs, ddof=1):.4f}; non-identical: {distinct}",
           t_wall=time.time() - t0)
    return detail


def p1i():
    t0 = time.time()
    arms = {
        "live": win_pore()[0],
        "minus_high_salt_4M_to_1M": win_pore(c=1.0)[0],
        "minus_sb_x3_boost": win_pore(boost=1.0)[0],
        "minus_small_pore_1.5nm_to_5nm": win_pore(d_nm=5.0)[0],
        "minus_thin_sensing_length_1.4nm_to_10nm":
            win_pore(L_nm=10.0, w=w_of_length(10.0))[0],
        "minus_salt_and_boost": win_pore(c=1.0, boost=1.0)[0],
        "FULL_ABLATION_s8_spec_pore": sp(mult_frac=1.0),
    }
    jobs = [dict(tag=k, route="none", pore=dict(v), n_reads=N_GATE, seed=SEED)
            for k, v in arms.items()]
    rr = {x["tag"]: x for x in run(jobs, pool(0), "P1i", quiet=True)}
    rows = [{"arm": k, "acc": rr[k]["acc"], "sem": rr[k]["acc_sem"],
             "ctrl": rr[k]["acc_shuffled_control"],
             "w": arms[k].get("w", 4), "i_open_pA": arms[k]["i_open"],
             "s_b": arms[k]["spread_frac"], "blockade": arms[k]["blockade"],
             "f_c_Hz": arms[k]["f_c"],
             "physical": rr[k]["diag"]["physical"],
             "headroom": rr[k]["diag"]["level_headroom"]} for k in arms]
    live = rr["live"]["acc"]
    abl = rr["FULL_ABLATION_s8_spec_pore"]["acc"]
    detail = {"live": live, "full_ablation": abl, "drop": live - abl,
              "s8_spec_as_reported_in_report10": S8_SPEC_AT_M1,
              "control_arm_retains": "none of: 1.5 nm pore, 1.4 nm sensing "
                                     "length, 4 M salt, x3 s_b boost",
              "attribution": {r["arm"]: live - r["acc"] for r in rows
                              if r["arm"] != "live"},
              "pool": 0, "seed": SEED, "rows": rows}
    record("P1i", "1", live, abl, detail, rows=rows,
           note=f"pool 0: live {live:.4f} vs FULLY ablated session-8 spec "
                f"pore at mult_frac=1 {abl:.4f}; drop {live-abl:.4f}",
           t_wall=time.time() - t0)
    return detail


def main():
    register()
    out = {}
    ok, out["P1e"] = p1e()
    if not ok:
        log("P1e failed -- the P1b diagnosis is wrong. Stopping.")
        write_json(RES11 / "part1r_summary.json", out)
        return out
    out["P1f"] = p1f()
    out["P1g"] = p1g()
    out["P1h"] = p1h()
    out["P1i"] = p1i()
    write_json(RES11 / "part1r_summary.json", out)
    log("Part 1 (repaired) complete")
    return out


if __name__ == "__main__":
    main()
