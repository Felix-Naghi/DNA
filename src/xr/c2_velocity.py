"""C2 (XR14): does A1's unbraked pass survive a genuinely unretarded velocity? Registered in PLAN_xreader.md before this ran.
Usage (from the repo root): python -m src.xr.c2_velocity [budget_seconds]. Resumable: one json per row in results/xr/a1/ (tag c2*)."""
import sys, time
import numpy as np
from src.xr import a1_protein as A

AMP = 0.0023
SBS = A.SB                      # (0.0833, 0.1118, 0.1500)
COVS = (1, 5, 20, 50)
U_V = (1.0e5, 1.0e6, 1.0e4, 3.0e4, 3.0e5)          # gate-critical first (1e5, 1e6), then the reproduction and the rest
M_V = (1.0e5, 3.0e4, 1.0e4, 3.0e3)
F_V = ((1.0e5, 50000.0), (1.0e6, 50000.0))        # reported-only f_sample 50 kS/s variants


def tag_of(kind, v, fs=None):
    return f"c2{kind}_v{v:g}" + (f"_fs{fs:g}" if fs else "")


def plan():
    P = []
    for sb in (A.LO,):
        for v in U_V[:2]:
            for c in COVS:
                P.append((sb, "no_motor_1e4", v, None, "U", c))
    for v in M_V:
        for c in COVS:
            P.append((A.LO, "motor_live_spec", v, None, "M", c))
    for v in U_V[2:]:
        for c in COVS:
            P.append((A.LO, "no_motor_1e4", v, None, "U", c))
    for sb in SBS[1:]:
        for v in U_V:
            for c in COVS:
                P.append((sb, "no_motor_1e4", v, None, "U", c))
        for v in M_V:
            for c in COVS:
                P.append((sb, "motor_live_spec", v, None, "M", c))
    for v, fs in F_V:
        for c in (5, 20, 50):
            P.append((A.LO, "no_motor_1e4", v, fs, "F", c))
    return P


def main(budget):
    t0 = time.time()
    for sb, arm, v, fs, kind, c in plan():
        if time.time() - t0 > budget:
            print("budget reached", flush=True)
            return
        ov = dict(v_bases=float(v))
        if fs:
            ov["f_sample"] = float(fs)
        A.run_denovo_row(AMP, sb, arm, c, tag=tag_of(kind, v, fs), override_extra=ov)


if __name__ == "__main__":
    A.WORKERS = 16
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 1e9)
    print("done c2")
