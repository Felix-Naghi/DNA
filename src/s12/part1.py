"""PART 1 -- THE DETERMINISM HARNESS.

Three sessions caught three reproducibility faults one symptom at a time
(report9 P3.1 silent reseed; report10's four withdrawals; report11 P1e's pool
hash). All three are the same class of fault: THE DECLARED SEED DID NOT
CONTROL THE REALISATION. This part stops catching them individually.

1a  every non-deterministic seed site replaced with a stable digest
1b  tests/determinism.py, five assertions
1c  wired: src/s12/common12.record refuses to score any gate unless the
    harness passed on the CURRENT source tree (mtime-invalidated)
1d  which prior code paths were affected, and which were not

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

from src.s12.common12 import (DET, RES12, ROOT, S12_MARKS, log, prereg,
                              record, write_json)

# 1a -- every site replaced. (file, line, what it seeded, which sessions used it)
FIXED_SITES = [
    ("src/reg/common.py", 42, "rng_for(*tag) -- generic tagged generator",
     "sessions 6-8: p1_sanity, p2_decomp, p7a"),
    ("src/reg/grid.py", 52, "per-job rng in the session-6 grid worker",
     "session 6"),
    ("src/reg/grid.py", 66, "build_reads (session-6 molecule pool)",
     "session 6"),
    ("src/reg/grid7.py", 53, "per-job rng in the session-7 grid worker",
     "session 7"),
    ("src/reg/grid7.py", 67, "build_reads7 (session-7 molecule pool)",
     "session 7"),
    ("src/reg/p5_homopolymer.py", 136, "per-job rng, homopolymer sweep",
     "session 6 P5"),
    ("src/reg/s8_ctc.py", 89, "CTC training-pool rng", "session 8 CTC"),
    ("src/reg/s8_ctc.py", 320, "CTC evaluation rng", "session 8 CTC"),
    ("src/reg/s8_grid.py", 57, "per-job rng in the session-8 grid worker",
     "session 8 (all Parts run through run_jobs8)"),
    ("src/reg/s8_grid.py", 134, "build_reads8 -- THE MOLECULE POOL",
     "sessions 8, 9 (via driver), 10 and 11 (via s10.runner.get_reads): "
     "every accuracy number in three sessions"),
    ("src/reg/s8_part0.py", 330, "homopolymer job rng", "session 8 Part 0"),
    ("src/reg/s8_partB.py", 368, "re-read/consensus job rng", "session 8 B"),
    ("src/reg/s8_partF.py", 76, "Part F job rng", "session 8 F"),
    ("src/auto/experiments.py", 528, "N-sweep job rng", "session 9"),
    ("src/auto/experiments.py", 1051, "experiment job rng", "session 9"),
    ("src/auto/pass2.py", 142, "pass-2 job rng", "session 9 pass 2"),
    ("src/auto/pass2.py", 263, "pass-2 N-sweep rng", "session 9 pass 2"),
    ("src/auto/pass3.py", 115, "pass-3 N-sweep rng", "session 9 pass 3"),
    ("src/auto/pass3.py", 187, "pass-3 job rng", "session 9 pass 3"),
]

NOT_AFFECTED = [
    ("src/s10/runner.py:_one", "takes an explicit INTEGER seed from the job "
     "dict; never hashed a string. Session 10/11 CHANNEL realisations were "
     "always reproducible -- only the molecule pool underneath them was not."),
    ("src/s10/mchannel.py", "every generator is derived from the passed rng; "
     "no hashing anywhere."),
    ("src/reg/levels.py:level_table", "seeds from `SEED + 991*w`, integers "
     "only. Verified byte-identical across processes (report11) and asserted "
     "in the harness (D1)."),
    ("src/s11/reads11.py", "written after the fault was found; integer-seeded "
     "by construction."),
    ("data/genomes.fasta -> load_genomes", "file order, no rng."),
]


def register():
    prereg("D0", ("ge", 1.0),
           "After the repair, the declared seed controls the realisation "
           "everywhere: a fixed job is bit-identical across processes, the "
           "molecule pool digest is stable, PYTHONHASHSEED has no effect, and "
           "no `abs(hash(` seed site survives in src/ -- while a CHANGED "
           "declared seed still changes the answer.",
           "metric = 1.0 only if all five assertions in tests/determinism.py "
           "pass (D1 separate processes identical, D2 declared seed still "
           "live, D3 pool digest stable, D4 PYTHONHASHSEED inert, D5 no seed "
           "site remains). Control = 0.0. This gate is evaluated FIRST and "
           "common12.record refuses to score anything else while it fails.",
           S12_MARKS)
    prereg("D1", ("none", None),
           "Inventory: which seed sites were non-deterministic, which code "
           "paths they fed, and which paths were never affected.",
           "list every site with file:line and the sessions downstream of it. "
           "No gate -- this is a record, not a test.", S12_MARKS)
    prereg("D2", ("ge", 1.0),
           "The pool-aware runner introduced this session changes NOTHING "
           "about the physics: a job on pool p through runner12 is "
           "bit-identical to the same job through the session-10 runner given "
           "pool p's reads.",
           "metric = 1.0 only if accuracy, shuffled control and residual sd "
           "all match exactly on two different pools. Control = 0.0. If this "
           "fails, every pool-averaged number this session is measured on a "
           "different channel from session 10 and is not comparable.",
           S12_MARKS)


def d0():
    t0 = time.time()
    p = subprocess.run([sys.executable, "-m", "tests.determinism"],
                       capture_output=True, text=True, cwd=str(ROOT))
    for line in p.stdout.strip().splitlines():
        log("  " + line)
    res = json.loads(DET.read_text(encoding="utf-8"))
    ok = res["verdict"] == "PASS"
    # record() itself calls require_determinism(), so a FAIL here raises
    # before anything is written -- which is the intended behaviour.
    record("D0", "1", 1.0 if ok else 0.0, 0.0,
           {"checks": res["checks"], "detail": res["detail"],
            "harness": "tests/determinism.py",
            "verdict_file": str(DET.relative_to(ROOT))},
           note="; ".join(f"{k}={'PASS' if v else 'FAIL'}"
                          for k, v in res["checks"].items()),
           t_wall=time.time() - t0)
    return ok, res


def d1():
    t0 = time.time()
    rows = [{"file": f, "line": ln, "seeded": what, "downstream": who}
            for f, ln, what, who in FIXED_SITES]
    detail = {
        "n_sites_fixed": len(rows),
        "replacement": "src/reg/common.stable_hash(obj, mod) -- blake2b of "
                       "repr(obj), 8-byte digest, modulo. Stable across "
                       "processes, machines and Python versions.",
        "sites": rows,
        "not_affected": [{"path": a, "why": b} for a, b in NOT_AFFECTED],
        "consequence_for_sessions_8_10":
            "The estimates were UNBIASED -- each draw was a valid random pool "
            "of real 200-base reads -- but every quoted uncertainty omitted "
            "the between-pool component, and no session-8/9/10 number can be "
            "reproduced exactly by re-running, then or now. The repair does "
            "not recover the old draws (they were random); it makes all "
            "FUTURE draws fixed. Sessions 8-10 outputs in results/ are left "
            "untouched.",
        "consequence_for_session_12":
            "Every headline is averaged over 8 fixed pools with the "
            "between-pool sd reported separately from the between-seed sd.",
    }
    record("D1", "1", None, None, detail, rows=rows,
           note=f"{len(rows)} non-deterministic seed sites replaced across "
                f"{len(set(r['file'] for r in rows))} files; molecule pool "
                f"(s8_grid.py:134) fed sessions 8, 9, 10 and 11",
           t_wall=time.time() - t0)
    return detail


def d2():
    t0 = time.time()
    from src.s12.runner12 import selfcheck
    ok, o = selfcheck()
    record("D2", "1", 1.0 if ok else 0.0, 0.0, o,
           note="runner12 == session-10 runner, bit-for-bit, on pools 0 and 3",
           t_wall=time.time() - t0)
    return ok, o


def main():
    register()
    out = {}
    ok, out["D0"] = d0()
    out["D1"] = d1()
    ok2, out["D2"] = d2()
    write_json(RES12 / "part1_summary.json", out)
    log(f"Part 1 complete (harness {'PASS' if ok else 'FAIL'}, "
        f"runner12 {'PASS' if ok2 else 'FAIL'})")
    return out


if __name__ == "__main__":
    main()
