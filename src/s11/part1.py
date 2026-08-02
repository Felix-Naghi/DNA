"""PART 1 -- PRE-PURCHASE AUDIT OF THE C5b HEADLINE (0.9124).

Four questions, all blocking on the BUY recommendation.

1a  PROVENANCE. Was 0.9124 produced BEFORE or AFTER the w = round(L/0.34 nm)
    repair that withdrew C4/C5? Settled by CODE PATH, not by narrative: rebuild
    both the withdrawn C5 winner's job and the C5b winner's job exactly as
    their own source files build them, and read back the `w` that the MPore
    actually receives and the `w` that the runner's level table is built at.
1b  REPRODUCTION. Re-run C5b's winning configuration at the session-10 seed and
    check it lands on 0.9123958... If it does not, the number in report10 is
    not the number the code produces.
1c  FRESH SEEDS. Re-run from scratch on 3 seeds never used in sessions 9 or 10,
    and verify the three metrics are NOT bit-identical (report9 P3.1's fault:
    a reseed that never reached the jobs).
1d  TRUE ABLATION. Remove ONLY the small-pore / high-salt change and check the
    accuracy collapses towards the session-8 spec pore's 0.5939, with NO
    non-ablated arm left in the comparison (report9 P3.2's fault).

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import time

import numpy as np

from src.reg.levels import level_table
from src.s10.mchannel import MPore
from src.s10.partB import N_GATE, sp
from src.s10.partC import build_point
from src.s10.partC2 import w_of_length
from src.s10.runner import get_reads, run
from src.s11.common11 import (FRESH_SEEDS, RES11, S11_MARKS, SEED, log, prereg,
                              record, write_json)

# The C5b winner, exactly as reported in report10 C4b/C5b.
WIN = dict(d_nm=1.5, L_nm=1.4, c_molar=4.0, salt="KCl", w=4)
C5b_REPORTED = 0.9123958333333334
C5_WITHDRAWN_WINNER = dict(d_nm=3.0, L_nm=20.0, c_molar=4.0, salt="KCl")
S8_SPEC_AT_M1 = 0.5938541666666667


def s0_of(d_nm, boost=3.0):
    """report10's ASSUMED small-pore fractional-modulation enhancement."""
    return 0.033 * min(1.0, (2.2 / d_nm) ** 2) * boost


def blk_of(d_nm):
    return float(np.clip((2.2 / d_nm) ** 2 * 0.5, 0.02, 0.95))


def win_pore(d_nm=None, L_nm=None, c=None, boost=3.0, salt="KCl", w=None):
    d = WIN["d_nm"] if d_nm is None else d_nm
    L = WIN["L_nm"] if L_nm is None else L_nm
    c = WIN["c_molar"] if c is None else c
    kw, dg = build_point(d, L, c, salt, s0=s0_of(d, boost), blockade=blk_of(d))
    kw["w"] = w_of_length(L) if w is None else int(w)
    dg["w"] = kw["w"]
    return kw, dg


def register():
    prereg("P1a", ("ge", 1.0),
           "C5b's 0.9124 was produced AFTER the length -> k-mer-window repair, "
           "and the withdrawn C5's was produced BEFORE it. Decided by the code "
           "path: partC2.c5b sets pore['w'] = w_of_length(L); partC.c4c5 never "
           "sets 'w' at all, so its pores inherit SPEC's default w = 4 "
           "regardless of membrane length.",
           "metric = 1.0 only if ALL of: (i) the C5b winner's MPore.w equals "
           "round(L/0.34) = 4; (ii) the runner's level table is built at that "
           "same w, i.e. 4**w rows, so the repair reaches the DECODER and not "
           "only the job dict; (iii) the withdrawn C5 winner's MPore.w is 4 "
           "while its geometry implies 59 bases, i.e. the bug is present there "
           "and absent in C5b. Any of the three failing -> 0.0 and the BUY is "
           "suspended. Control = 0.0 (a code audit has no shuffled control; "
           "the three sub-checks are each other's control).", S11_MARKS)
    prereg("P1b", ("le", 1e-9),
           "The number printed in report10 is the number this code produces "
           "for that configuration at the session-10 seed.",
           "metric = |acc(C5b winner, seed 1337, 96 reads) - 0.9123958333|. "
           "Predict < 1e-9 (bit-identical). Control = the shuffled-sequence "
           "control of the re-run, which must stay near 0.39 as reported.",
           S11_MARKS)
    prereg("P1c", ("ge", 0.90),
           "0.9124 is not a seed artefact: the winning configuration clears "
           "0.90 on seeds never used before.",
           "metric = MEAN accuracy over 3 fresh seeds [60013, 70241, 80809] at "
           "96 reads. Also report sd and spread, and verify the three metrics "
           "are NOT bit-identical -- if they are, the reseed did not reach the "
           "jobs (report9 P3.1) and the whole re-verification is void. Control "
           "= mean shuffled control over the same three runs.", S11_MARKS)
    prereg("P1d", ("gt_control", 0.25),
           "The small-pore / high-salt change is what produces the result: "
           "remove it and the accuracy collapses towards the session-8 spec "
           "pore.",
           "metric = live C5b winner accuracy; control = the FULLY ablated arm "
           "= the session-8 spec pore at the same mult_frac = 1.0, which "
           "retains NONE of the changed factors (not the 1.5 nm pore, not the "
           "1.4 nm sensing length, not 4 M salt, not the x3 s_b boost). Gate: "
           "live >= ablated + 0.25. One-at-a-time arms reported alongside so "
           "the collapse can be attributed. If any arm in the comparison still "
           "carries part of the change, the ablation is void (report9 P3.2).",
           S11_MARKS)


# ---------------------------------------------------------------------------
def p1a(reads):
    t0 = time.time()
    # --- (i) + (ii): the C5b winner, built by partC2's own code path --------
    kw_fix, dg_fix = win_pore()
    pore_fix = MPore(**{k: v for k, v in kw_fix.items()
                        if k in MPore.__dataclass_fields__})
    lv_fix = level_table(pore_fix.w, pore_fix.levelfn, pore_fix.rho_lv)
    w_expected = w_of_length(WIN["L_nm"])
    chk_i = bool(pore_fix.w == w_expected == WIN["w"])
    chk_ii = bool(lv_fix.shape[0] == 4 ** pore_fix.w)

    # --- (iii): the WITHDRAWN C5 winner, built by partC's own code path -----
    d, L, c = (C5_WITHDRAWN_WINNER["d_nm"], C5_WITHDRAWN_WINNER["L_nm"],
               C5_WITHDRAWN_WINNER["c_molar"])
    kw_bug, _ = build_point(d, L, c, "KCl", s0=s0_of(d), blockade=blk_of(d))
    # partC.c4c5 NEVER sets kw['w'] -- reproduced faithfully by not setting it.
    pore_bug = MPore(**{k: v for k, v in kw_bug.items()
                        if k in MPore.__dataclass_fields__})
    bases_in_volume = L / 0.34
    chk_iii = bool(pore_bug.w == 4 and "w" not in kw_bug
                   and bases_in_volume > 50)

    ok = chk_i and chk_ii and chk_iii
    detail = {
        "C5b_winner": {"d_nm": WIN["d_nm"], "L_nm": WIN["L_nm"],
                       "c_molar": WIN["c_molar"],
                       "w_of_length": w_expected, "MPore_w": pore_fix.w,
                       "level_table_rows": int(lv_fix.shape[0]),
                       "expected_rows": 4 ** pore_fix.w,
                       "job_dict_sets_w": "w" in kw_fix,
                       "N_carriers": dg_fix["N_carriers"],
                       "f_c_Hz": dg_fix["f_c_Hz"],
                       "I_open_pA": dg_fix["I_open_pA"],
                       "spread_of_blocked": dg_fix["spread_of_blocked"]},
        "C5_withdrawn_winner": {"d_nm": d, "L_nm": L, "c_molar": c,
                                "bases_in_sensing_volume": bases_in_volume,
                                "w_of_length_clamped": w_of_length(L),
                                "job_dict_sets_w": "w" in kw_bug,
                                "MPore_w": pore_bug.w},
        "checks": {"i_window_coupled": chk_i,
                   "ii_repair_reaches_decoder": chk_ii,
                   "iii_bug_present_in_withdrawn_arm": chk_iii},
        "code_path": [
            "src/s10/partC2.py:47  w_of_length(L) = clip(round(L/0.34),2,6)",
            "src/s10/partC2.py:80  c4b: w = w_of_length(L)",
            "src/s10/partC2.py:84  c4b: kw['w'] = w",
            "src/s10/partC2.py:127 c5b: kw['w'] = r['w']  (carried from c4b)",
            "src/s10/runner.py:76  lv = _lv(pore.w, ...) -> level_table(w)",
            "src/s10/mchannel.py:253 kidx = kmer_index(bases, pore.w)",
            "src/s10/partC.py:326  c4c5: build_point(...) and NO kw['w'] "
            "assignment -> SPEC default w=4 for every L up to 20 nm",
        ],
    }
    record("P1a", "1", 1.0 if ok else 0.0, 0.0, detail,
           note=f"C5b winner: MPore.w={pore_fix.w} = round(1.4/0.34); level "
                f"table {lv_fix.shape[0]} = 4**{pore_fix.w} rows, so the "
                f"repair reaches the decoder. Withdrawn C5 winner: L=20 nm = "
                f"{bases_in_volume:.0f} bases in the volume but MPore.w="
                f"{pore_bug.w}. 0.9124 is POST-FIX.",
           t_wall=time.time() - t0)
    return ok, detail


def p1b(reads):
    t0 = time.time()
    kw, _ = win_pore()
    jobs = [dict(tag="c5b_repro", route="none", pore=kw, n_reads=N_GATE,
                 seed=SEED)]
    r = run(jobs, reads, "P1b", quiet=True)[0]
    delta = abs(r["acc"] - C5b_REPORTED)
    detail = {"acc": r["acc"], "reported": C5b_REPORTED, "abs_delta": delta,
              "sem": r["acc_sem"], "shuffled_control": r["acc_shuffled_control"],
              "diag": r["diag"]}
    record("P1b", "1", delta, r["acc_shuffled_control"], detail,
           note=f"re-run at seed {SEED}: {r['acc']:.10f} vs reported "
                f"{C5b_REPORTED:.10f}, |delta| = {delta:.2e}",
           lower_is_better=True, t_wall=time.time() - t0,
           no_artefact_check=True)
    return r


def p1c(reads):
    t0 = time.time()
    kw, dg = win_pore()
    jobs = [dict(tag=f"seed{s}", sd=s, route="none", pore=dict(kw),
                 n_reads=N_GATE, seed=s) for s in FRESH_SEEDS]
    rr = {x["sd"]: x for x in run(jobs, reads, "P1c", quiet=True)}
    accs = [rr[s]["acc"] for s in FRESH_SEEDS]
    ctrls = [rr[s]["acc_shuffled_control"] for s in FRESH_SEEDS]
    distinct = len(set(f"{a:.17g}" for a in accs)) == len(accs)
    rows = [{"seed": s, "acc": rr[s]["acc"], "sem": rr[s]["acc_sem"],
             "ctrl": rr[s]["acc_shuffled_control"]} for s in FRESH_SEEDS]
    detail = {"seeds": FRESH_SEEDS, "accs": accs, "controls": ctrls,
              "mean": float(np.mean(accs)), "sd": float(np.std(accs, ddof=1)),
              "spread": float(max(accs) - min(accs)),
              "reseed_reached_the_jobs": distinct,
              "seed1337_for_reference": C5b_REPORTED,
              "diag": rr[FRESH_SEEDS[0]]["diag"],
              "N_carriers": dg["N_carriers"], "f_c_Hz": dg["f_c_Hz"],
              "s_b": dg["spread_of_blocked"], "rows": rows}
    record("P1c", "1", float(np.mean(accs)), float(np.mean(ctrls)), detail,
           rows=rows,
           note=f"3 fresh seeds {FRESH_SEEDS} -> "
                f"{['%.4f' % a for a in accs]}, mean {np.mean(accs):.4f}, "
                f"sd {np.std(accs, ddof=1):.4f}, spread "
                f"{max(accs)-min(accs):.4f}; non-identical: {distinct}",
           t_wall=time.time() - t0)
    return detail


def p1d(reads):
    """TRUE ablation. Every arm below removes part of the change; the arm used
    as the CONTROL removes all of it."""
    t0 = time.time()
    arms = {}
    arms["live"] = win_pore()[0]
    arms["minus_high_salt"] = win_pore(c=1.0)[0]
    arms["minus_sb_x3_boost"] = win_pore(boost=1.0)[0]
    arms["minus_small_pore"] = win_pore(d_nm=5.0)[0]
    arms["minus_thin_sensing_length"] = win_pore(L_nm=10.0, w=w_of_length(10.0))[0]
    arms["minus_salt_and_boost"] = win_pore(c=1.0, boost=1.0)[0]
    # FULL ablation: the session-8 spec pore at the same mult_frac. Retains
    # none of the four changed factors.
    arms["FULL_ABLATION_s8_spec"] = sp(mult_frac=1.0)

    jobs = [dict(tag=k, route="none", pore=dict(v), n_reads=N_GATE, seed=SEED)
            for k, v in arms.items()]
    rr = {x["tag"]: x for x in run(jobs, reads, "P1d", quiet=True)}
    rows = []
    for k in arms:
        x = rr[k]
        rows.append({"arm": k, "acc": x["acc"], "sem": x["acc_sem"],
                     "ctrl": x["acc_shuffled_control"],
                     "w": arms[k].get("w", 4),
                     "i_open_pA": arms[k]["i_open"],
                     "s_b": arms[k]["spread_frac"],
                     "blockade": arms[k]["blockade"],
                     "f_c_Hz": arms[k]["f_c"],
                     "physical": x["diag"]["physical"],
                     "headroom": x["diag"]["level_headroom"]})
    live = rr["live"]["acc"]
    abl = rr["FULL_ABLATION_s8_spec"]["acc"]
    detail = {"live": live, "full_ablation": abl, "drop": live - abl,
              "s8_spec_reported_in_report10": S8_SPEC_AT_M1,
              "full_ablation_matches_report10":
                  abs(abl - S8_SPEC_AT_M1) < 1e-9,
              "arms_retaining_part_of_the_change":
                  [k for k in arms if k not in
                   ("live", "FULL_ABLATION_s8_spec")],
              "control_arm_retains_nothing": True, "rows": rows}
    record("P1d", "1", live, abl, detail, rows=rows,
           note=f"live {live:.4f} vs FULLY ablated (session-8 spec pore, "
                f"mult_frac=1) {abl:.4f}; drop {live-abl:.4f}",
           t_wall=time.time() - t0)
    return detail


def main():
    register()
    reads = get_reads()
    out = {}
    ok, out["P1a"] = p1a(reads)
    if not ok:
        log("P1a FAILED -- provenance not established. Stopping Part 1.")
        write_json(RES11 / "part1_summary.json", out)
        return out
    r1b = p1b(reads)
    out["P1b"] = {"acc": r1b["acc"], "delta": abs(r1b["acc"] - C5b_REPORTED),
                  "ctrl": r1b["acc_shuffled_control"]}
    out["P1c"] = p1c(reads)
    out["P1d"] = p1d(reads)
    write_json(RES11 / "part1_summary.json", out)
    log("Part 1 complete")
    return out


if __name__ == "__main__":
    main()
