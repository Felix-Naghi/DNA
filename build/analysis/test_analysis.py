"""Score every fitter against synthetic traces with KNOWN ground truth.

    python build/analysis/test_analysis.py

Exit code 0 if every fitter recovers its own parameter inside tolerance.
Prints one JSON blob either way; a failing fitter is reported, not hidden.
"""
import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import run_all                  # noqa: E402
import synth                    # noqa: E402

TOL = {"conductance_nS": 0.10, "noise_exponent_n": 0.40,
       "s_b": 0.50, "blockade": 0.20, "bases_per_s": 0.60}


def main():
    with tempfile.TemporaryDirectory() as td:
        truth = synth.write_suite(td)
        got = run_all.main(td)
    checks = []

    def chk(name, fitted, true, tol):
        ok = (fitted is not None and true not in (None, 0)
              and abs(fitted - true) <= tol * abs(true))
        checks.append({"parameter": name, "fitted": fitted, "truth": true,
                       "rel_tolerance": tol,
                       "rel_error": (None if fitted is None or not true
                                     else abs(fitted - true) / abs(true)),
                       "PASS": bool(ok)})

    m2 = got["M2_conductance"]
    chk("conductance_nS", m2.get("conductance_nS"),
        truth["conductance_nS"], TOL["conductance_nS"])
    m1 = got["M1_noise_psd"]
    chk("noise_exponent_n", m1.get("noise_exponent_n"),
        truth["noise_exponent_n"], TOL["noise_exponent_n"])
    m3 = got["M3_blocked_levels"]
    chk("s_b", m3.get("s_b"), truth["s_b"], TOL["s_b"])
    chk("blockade", m3.get("blockade"), truth["blockade"], TOL["blockade"])
    m4 = got["M4_dwell"]
    chk("bases_per_s", m4.get("bases_per_s"), truth["bases_per_s"],
        TOL["bases_per_s"])

    n_pass = sum(1 for c in checks if c["PASS"])
    out = {"checks": checks, "n_pass": n_pass, "n_total": len(checks),
           "fraction_passing": n_pass / max(len(checks), 1),
           "fitter_output": got}
    print(json.dumps(out, indent=1))
    return 0 if n_pass == len(checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
