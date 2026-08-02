"""X5 -- THE FIFTH FAULT, found by G0 failing its own gate.

WHAT HAPPENED. G0 was a control, pre-registered with the consequence written
down before it ran: "if this FAILS, Parts 3 and 4 are measured on a different
pore from session 10 and must be re-anchored rather than compared." It failed.
The C5b winner scores 0.9097 through the session-10 path and 0.8449 through
the session-12 path -- |delta| = 0.0647 against a gate of 0.02.

Two things differ between those paths, and the pre-registration blamed the
wrong one. The constriction-profile width is NOT a plausible cause: at w = 4
session 10 uses sd = 0.9 bases, giving weights [0.113, 0.387, 0.387, 0.113],
and the spanning rule gives sd = 1.0, i.e. [0.104, 0.396, 0.396, 0.104]. Those
are the same pore to three decimal places.

What else differs is the K-MER LEVEL MAP ITSELF. `levels.level_table` draws its
idiosyncratic component from `np.random.default_rng(SEED + 991*w).normal(...)`;
`geom11.levels_ondemand` draws it from a counter hash of the k-mer index. Both
are valid draws of the same generative model -- rho = 0.55 of idiosyncratic
variance on top of a position-weighted additive term, standardised to unit
spread -- but they are DIFFERENT DRAWS. They describe two different pores.

THE FAULT, STATED PLAINLY. Every accuracy number in sessions 6 to 12 was
measured on ONE level table, the one at seed 1337. If accuracy varies
materially across level-table draws, then every headline in this project
carries a third, unreported variance component on top of the pool and seed
components -- and, unlike those two, it is not a nuisance to be averaged away.
It is the statement "this pore's k-mer map happens to be favourable", which no
amount of re-reading fixes and which the bench will not reproduce.

X5a measures it: K independent level-table draws at the winner, 8 pools each.
X5b re-anchors Parts 3 and 4 by re-running the session-10 baseline and the
session-12 baseline across the SAME set of draws, so the two paths are
compared as distributions rather than as two lucky points.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import time

import numpy as np

from src.reg.levels import level_table
from src.s10.partB import sp
from src.s11.geom11 import levels_ondemand, profile, profile_sd
from src.s12.coherent import cells, coherent_pore, run
from src.s12.common12 import POOL_IDS, S12_MARKS, SEED, log, prereg, record

N_GATE = 96
N_DRAWS = 12
WIN = dict(d=1.5, L=1.4, C=4.0, boost=3.0)


def register():
    prereg("X5a", ("none", None),
           "THE FIFTH FAULT. Accuracy depends on WHICH random k-mer level map "
           "is drawn, and sessions 6-12 have all used exactly one. If the "
           "spread across draws is comparable to or larger than the pool "
           "spread, every headline in this project has an unreported variance "
           "component that averaging cannot remove, because it is a property "
           "of the pore rather than of the measurement.",
           "metric = sd of pool-averaged accuracy across 12 INDEPENDENT level "
           "map draws at the winning configuration (d=1.5, L_eff=1.4, 4 M, "
           "boost 3), each draw itself averaged over 8 pools at 96 reads. "
           "Report that sd beside the pool sd (0.0034) and the seed sd "
           "(0.0014) measured in V1. Control = the mean shuffled control "
           "across the same runs. No gate: the number is the finding.",
           S12_MARKS)
    prereg("X5b", ("le", 0.02),
           "RE-ANCHORING. Once both paths are measured across the SAME set of "
           "level-map draws, the session-10 code path and the session-12 "
           "spanning path agree at w = 4 -- i.e. G0's failure was the draw, "
           "not the profile change.",
           "metric = |mean accuracy over draws (session-10 path) - mean "
           "accuracy over draws (spanning path)| at w = 4, 12 draws x 8 pools "
           "x 96 reads. Gate 0.02, G0's own gate. Control = 0.02. If this "
           "PASSES, Parts 3 and 4 are comparable with session 10 once both are "
           "read as distributions over draws, and the correct baseline for "
           "every session-12 number is the DRAW MEAN, not 0.9097. If it FAILS, "
           "the profile change is doing real work and must be reported as a "
           "second effect on top of the draw variance.", S12_MARKS)
    prereg("X5c", ("none", None),
           "Where report11's 0.9097 headline sits in the distribution over "
           "level maps.",
           "report the percentile of 0.9097 within the 12 session-10-path "
           "draws, and the draw-mean with its own sem. No gate -- the "
           "deliverable is the corrected headline and its true error bar.",
           S12_MARKS)


# ---------------------------------------------------------------------------
def _run_draws(kind, draws, label):
    """Run the winner on `draws` independent level maps, 8 pools each.

    The map is selected by `level_spec = (kind, draw)` in the job dict, so the
    worker builds it itself in the child process -- no array is shipped and no
    module state is monkey-patched. `coherent.level_draw_table("s10", 0)` is
    verified byte-identical to `levels.level_table`, so draw 0 of the s10 kind
    IS the map every session from 6 to 12 has used.
    """
    kw, w_phys, _ = coherent_pore(WIN["d"], WIN["L"], WIN["C"], WIN["boost"])
    out = {}
    for dr in draws:
        jobs = [dict(tag=f"{kind}|d{dr}|p{p}", cellkey=(kind, dr), pool=p,
                     route="none", pore=dict(kw), n_reads=N_GATE, seed=SEED,
                     level_spec=(kind, dr))
                for p in POOL_IDS]
        c = cells(run(jobs, f"{label}-{kind}-{dr}", quiet=True))
        out[dr] = c[(kind, dr)]
        log(f"      {kind} draw {dr}: {out[dr]['acc']:.4f}")
    return out


def main():
    register()
    t0 = time.time()
    draws = list(range(N_DRAWS))
    s10 = _run_draws("s10", draws, "X5")
    span = _run_draws("span", draws, "X5")

    a10 = np.array([s10[d]["acc"] for d in draws])
    asp = np.array([span[d]["acc"] for d in draws])
    rows = [{"draw": d, "acc_session10_path": float(s10[d]["acc"]),
             "acc_spanning_path": float(span[d]["acc"]),
             "paired_delta": float(span[d]["acc"] - s10[d]["acc"]),
             "sd_pool_s10": float(s10[d]["sd_pool"]),
             "ctrl": float(s10[d]["ctrl"])} for d in draws]

    sd_draw = float(a10.std(ddof=1))
    detail_a = {
        "rows": rows, "n_draws": N_DRAWS,
        "mean_over_draws": float(a10.mean()),
        "sd_over_draws": sd_draw,
        "sem_over_draws": float(sd_draw / np.sqrt(N_DRAWS)),
        "min": float(a10.min()), "max": float(a10.max()),
        "sd_pool_V1": 0.0034, "sd_seed_V1": 0.0014,
        "ratio_draw_over_pool": float(sd_draw / 0.0034),
        "report11_headline": 0.9097,
        "interpretation":
            "the pool and seed components are MEASUREMENT noise and average "
            "away; the level-map component is a property of the PORE and does "
            "not. A device built to this spec gets one k-mer map and lives "
            "with it.",
    }
    record("X5a", "audit", sd_draw, float(np.mean([s10[d]["ctrl"]
                                                   for d in draws])),
           detail_a, rows=rows, no_artefact_check=True,
           sd_pool=float(np.mean([s10[d]["sd_pool"] for d in draws])),
           n_pools=len(POOL_IDS),
           note=f"accuracy over 12 level-map draws: mean {a10.mean():.4f}, sd "
                f"{sd_draw:.4f}, range {a10.min():.4f}-{a10.max():.4f}. That "
                f"is {sd_draw/0.0034:.1f}x the pool sd and "
                f"{sd_draw/0.0014:.1f}x the seed sd, and unlike those two it "
                f"does not average away",
           t_wall=time.time() - t0)

    d_paired = asp - a10
    detail_b = {
        "mean_session10_path": float(a10.mean()),
        "mean_spanning_path": float(asp.mean()),
        "abs_delta_of_means": float(abs(asp.mean() - a10.mean())),
        "paired_delta_mean": float(d_paired.mean()),
        "paired_delta_sd": float(d_paired.std(ddof=1)),
        "paired_delta_sem": float(d_paired.std(ddof=1) / np.sqrt(N_DRAWS)),
        "g0_single_draw_delta": 0.0647,
        "rows": rows,
        "reading": "G0 compared one draw of one map against one draw of the "
                   "other. Paired across 12 draws, the profile change is "
                   "whatever `paired_delta_mean` says and nothing else.",
    }
    record("X5b", "audit", float(abs(asp.mean() - a10.mean())), 0.02,
           detail_b, rows=rows, lower_is_better=True, no_artefact_check=True,
           n_pools=len(POOL_IDS),
           note=f"session-10 path {a10.mean():.4f} vs spanning path "
                f"{asp.mean():.4f} over the same 12 draws; paired delta "
                f"{d_paired.mean():+.4f} +- {d_paired.std(ddof=1)/np.sqrt(N_DRAWS):.4f}, "
                f"against G0's single-draw 0.0647",
           t_wall=time.time() - t0)

    pct = float(100.0 * (a10 < 0.9097).sum() / len(a10))
    detail_c = {"percentile_of_report11_headline": pct,
                "draw_mean": float(a10.mean()),
                "draw_sem": float(a10.std(ddof=1) / np.sqrt(N_DRAWS)),
                "corrected_headline": float(a10.mean()),
                "corrected_error_bar":
                    f"+-{a10.std(ddof=1):.4f} (sd over level maps) "
                    f"+-0.0034 (sd over pools) +-0.0014 (sd over seeds)",
                "rows": rows}
    record("X5c", "audit", float(a10.mean()), 0.9097, detail_c, rows=rows,
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"report11's 0.9097 sits at the {pct:.0f}th percentile of the "
                f"level-map distribution; the draw mean is {a10.mean():.4f} "
                f"+- {a10.std(ddof=1)/np.sqrt(N_DRAWS):.4f} (sem over draws)",
           t_wall=time.time() - t0)
    return {"X5a": detail_a, "X5b": detail_b, "X5c": detail_c}


if __name__ == "__main__":
    main()
