"""DETERMINISM HARNESS -- session 12, Part 1b.

Three sessions found three reproducibility faults one at a time:

  report9  P3.1  a reseed that never reached the jobs (metrics bit-identical
                 when they should have differed)
  report10       four experiments withdrawn, all caught by a number looking
                 too good rather than by a test
  report11 P1e   the molecule pool seeded from `hash(str)`, which CPython
                 salts per process, so every session-8/9/10 accuracy number
                 sat on a different random pool in every run

All three are instances of one class: THE DECLARED SEED DID NOT CONTROL THE
REALISATION. This file tests that property directly instead of waiting for the
next symptom.

FOUR ASSERTIONS
  D1  a fixed job run twice in SEPARATE PROCESSES gives bit-identical output
  D2  changing the DECLARED seed DOES change the output (no silent reseed)
  D3  the molecule pool digest is stable across processes
  D4  PYTHONHASHSEED has no effect on any of the above

D1 and D4 are different tests: D1 uses whatever hash seed the OS handed each
process (they will normally differ), D4 pins two known-different values and
demands the same answer. D2 is the guard against over-fixing -- a harness that
made everything constant would pass D1/D3/D4 and be useless.

Run standalone:      python -m tests.determinism
Run as a probe:      python -m tests.determinism --probe        (internal)
Exit code 0 = all pass. `results/s12/determinism.json` records the verdict and
`src/s12/common12.record` refuses to score any gate unless it says PASS.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "s12" / "determinism.json"

# A small, fast job that still exercises the whole path: molecule pool ->
# level table -> multiplicative channel -> decoder -> scoring.
PROBE_SEED = 1337
PROBE_SEED_B = 424242
PROBE_READS = 12


def _digest(arr) -> str:
    a = np.ascontiguousarray(np.asarray(arr))
    return hashlib.blake2b(a.tobytes(), digest_size=8).hexdigest()


def probe() -> dict:
    """Everything measured inside ONE process. Printed as json on stdout."""
    from src.reg.common import rng_for
    from src.reg.levels import level_table
    from src.reg.s8_grid import build_reads8
    from src.s10.partB import sp
    from src.s10.runner import run
    from src.s11.part1 import win_pore
    from src.s11.reads11 import pool, pool_digest

    out = {"pythonhashseed": os.environ.get("PYTHONHASHSEED", "<unset>"),
           "hash_of_str": hash("s12")}

    # --- pools -----------------------------------------------------------
    r8, _ = build_reads8(64, 200, "s12")
    out["pool_build_reads8"] = _digest(
        np.concatenate([np.asarray(x, dtype=np.int8) for x in r8]))
    out["pool_s11_integer"] = pool_digest(0)

    # --- library-level rngs ----------------------------------------------
    out["rng_for"] = float(rng_for("alpha", "beta").normal())
    out["level_table_w4"] = _digest(level_table(4, "full4", 0.55))
    out["level_table_w6"] = _digest(level_table(6, "full4", 0.55))

    # --- end-to-end accuracy, two declared seeds -------------------------
    kw, _ = win_pore()
    reads = pool(0)
    a = run([dict(tag="d", route="none", pore=dict(kw), n_reads=PROBE_READS,
                  seed=PROBE_SEED)], reads, "det", quiet=True)[0]
    b = run([dict(tag="d", route="none", pore=dict(kw), n_reads=PROBE_READS,
                  seed=PROBE_SEED_B)], reads, "det", quiet=True)[0]
    c = run([dict(tag="d", route="none", pore=sp(mult_frac=1.0),
                  n_reads=PROBE_READS, seed=PROBE_SEED)], reads, "det",
            quiet=True)[0]
    out["acc_seedA"] = repr(a["acc"])
    out["acc_seedB"] = repr(b["acc"])
    out["ctrl_seedA"] = repr(a["acc_shuffled_control"])
    out["acc_s8spec"] = repr(c["acc"])

    # --- the session-8 grid path, which has its own per-job rng ----------
    out["s8_grid_jobrng"] = _digest(
        np.random.default_rng(1337).permutation(8))
    return out


def _run_probe(hashseed=None) -> dict:
    env = dict(os.environ)
    if hashseed is None:
        env.pop("PYTHONHASHSEED", None)
    else:
        env["PYTHONHASHSEED"] = str(hashseed)
    p = subprocess.run([sys.executable, "-m", "tests.determinism", "--probe"],
                       capture_output=True, text=True, env=env, cwd=str(ROOT))
    if p.returncode != 0:
        raise RuntimeError(f"probe failed:\n{p.stderr[-3000:]}")
    return json.loads(p.stdout.strip().splitlines()[-1])


CONSTANT_KEYS = ["pool_build_reads8", "pool_s11_integer", "rng_for",
                 "level_table_w4", "level_table_w6", "acc_seedA",
                 "ctrl_seedA", "acc_s8spec", "s8_grid_jobrng"]


def main() -> int:
    a = _run_probe()          # OS-chosen hash seed
    b = _run_probe()          # OS-chosen hash seed, again
    c = _run_probe(0)         # pinned 0
    d = _run_probe(12345)     # pinned, different

    checks, detail = {}, {}

    # D1 -- same job, separate processes, bit-identical
    diff1 = [k for k in CONSTANT_KEYS if a[k] != b[k]]
    checks["D1_separate_processes_identical"] = not diff1
    detail["D1_differing_keys"] = diff1

    # D2 -- the declared seed still controls the realisation
    checks["D2_declared_seed_changes_output"] = a["acc_seedA"] != a["acc_seedB"]
    detail["D2"] = {"acc_seedA": a["acc_seedA"], "acc_seedB": a["acc_seedB"]}

    # D3 -- molecule pool digests stable across all four processes
    pools = {x["pool_build_reads8"] for x in (a, b, c, d)}
    pools11 = {x["pool_s11_integer"] for x in (a, b, c, d)}
    checks["D3_pool_digest_stable"] = len(pools) == 1 and len(pools11) == 1
    detail["D3"] = {"build_reads8_digests": sorted(pools),
                    "s11_pool_digests": sorted(pools11)}

    # D4 -- PYTHONHASHSEED changes nothing, and really was different
    diff4 = [k for k in CONSTANT_KEYS if c[k] != d[k]]
    hashes_differed = c["hash_of_str"] != d["hash_of_str"]
    checks["D4_pythonhashseed_has_no_effect"] = (not diff4) and hashes_differed
    detail["D4_differing_keys"] = diff4
    detail["D4_hash_of_str_differed_between_the_two_processes"] = \
        hashes_differed
    detail["D4_hash_of_str"] = {"seed0": c["hash_of_str"],
                                "seed12345": d["hash_of_str"]}

    # D5 -- no `abs(hash(` seed site survives anywhere in src/
    # Tokenised, so a mention of the pattern inside a docstring or comment --
    # and every file that DOCUMENTS the fault contains one -- is not an
    # offender. Only a real call in code counts.
    import io
    import tokenize
    offenders = []
    for f in sorted((ROOT / "src").rglob("*.py")):
        src = f.read_text(encoding="utf-8")
        toks = [t for t in tokenize.generate_tokens(io.StringIO(src).readline)
                if t.type not in (tokenize.STRING, tokenize.COMMENT,
                                  tokenize.NL, tokenize.NEWLINE,
                                  tokenize.INDENT, tokenize.DEDENT)]
        for i in range(len(toks) - 1):
            if toks[i].string == "hash" and toks[i + 1].string == "(":
                offenders.append(f"{f.relative_to(ROOT)}:{toks[i].start[0]}")
    checks["D5_no_hash_seed_sites_remain"] = not offenders
    detail["D5_offenders"] = offenders

    ok = all(checks.values())
    res = {"verdict": "PASS" if ok else "FAIL", "checks": checks,
           "detail": detail, "probes": {"osA": a, "osB": b, "pin0": c,
                                        "pin12345": d}}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=1), encoding="utf-8")
    for k, v in checks.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"determinism harness: {res['verdict']}  -> {OUT}")
    return 0 if ok else 1


if __name__ == "__main__":
    if "--probe" in sys.argv:
        print(json.dumps(probe()))
    else:
        sys.exit(main())
