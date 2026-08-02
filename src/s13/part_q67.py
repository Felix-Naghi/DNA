"""Q67 -- CLOSE THE JOINT-REGION GATE. The decision blocker.

Q62A sweeps the joint requirement but does not price the two penalties that were
MEASURED after it was written, and it does not audit the one thing the brief
insists on auditing before a favourable 2D result is quoted. This block does
both and then answers the question in one word.

  Q67A  complete Q62A with the penalties AS MEASURED, not idealised:
        (i)  the thin-membrane 1/f cost -- a 1-base head raises the in-band
             noise-to-level ratio, which is the same quantity the contrast gain
             lowers, so the two must be netted before either is quoted;
        (ii) the viscosity brake under the SERIES cap 1/((1-f) + f/R), whose
             limit as R -> inf is 1/(1-f) and is therefore at most 2x when half
             the transit path is in water -- against Q61A's neat-liquid
             extrapolation, which has no such ceiling.
  Q67B  is the region clearing 0.90 DE NOVO non-empty or empty? One word, then
        one sentence.
  Q67C  if non-empty: the cheapest point, fully configured and priced, which
        wall binds first, and the tolerance stack.
  Q67D  Q60B's headline is the SIMULATOR LIMITATION, not a fitted exponent. Both
        arms reported separately, never summed, plus what it would take to
        derive contrast from geometry instead of imposing it.

THE THREE AUDITS APPLIED TO EVERY FAVOURABLE 2D ROW BEFORE IT IS QUOTED,
because the brief requires two of them and the third is the one this block
found:

  1. CHANNEL-VS-DECODER PARITY. A row where the decoder sees a wider k-mer
     window than the channel wrote is measuring the decoder.
  2. LEAKAGE. The shuffled-label control on the same row, and the single-read
     accuracy under the consensus, must both behave.
  3. s_b-VS-w SELF-CONSISTENCY (found here). The 2D s_b bracket was inverted
     from a MONOLAYER MD SNR, i.e. at w_eff = 1. Carrying that value unchanged
     to a w_eff = 3 row gives the row the monolayer's CONTRAST and the 3-mer's
     CONTEXT at the same time. That is double-counting, it is invisible to
     both of the other two checks, and every one of Q60E's headline clearing
     rows is at w_eff = 3.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s13.cell60 import L_from_w, contrast_multiplier, screen
from src.s13.common13 import (COMBINED_SD, RAW13, log, prereg, record,
                              verdict_vs_gate)

# The brief's own numbers, carried explicitly so a reader can see which figures
# came from the instruction and which this item measured.
BRIEF = {"noise_per_level_w7": 0.0754, "noise_per_level_w1": 0.1198,
         "ratio": 0.1198 / 0.0754, "contrast_gain": 2.65, "net": 1.66,
         "gap": 5.78,
         "mark": "QUOTED IN THE BRIEF. The pair (0.0754, 0.1198) is not on disk "
                 "in this tree; the nearest reproducible configuration is "
                 "measured below and its ratio is reported beside the brief's. "
                 "The brief's ratio is the LARGER (worse) of the two and is "
                 "used wherever one number is needed, so the conclusion is "
                 "conservative under either."}

W_REF = 7          # the SiN reading head the gap was measured against
GATE = 0.90


def _raw(rid):
    p = RAW13 / f"{rid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))["detail"]
    except Exception:                                        # noqa: BLE001
        return None


# ---------------------------------------------------------------------------
def register() -> None:
    prereg("Q67A", ("ge", 1.0),
           "Does a 1-base reading head, NET of the 1/f cost that a thin "
           "membrane imposes, close the measured s_b gap between the "
           "solid-state and protein classes? Q60A reported the contrast gain "
           "(2.65x against a 5.77x gap, 46% of it) WITHOUT the noise penalty "
           "on the other side of the same ledger. A gain and a cost that act on "
           "the same quantity may not be quoted separately.",
           "measure the in-band noise-to-level ratio at w = 7 and w = 1 from "
           "the SAME analytic screen every other item uses, at matched "
           "everything else, across both s_b brackets and both front ends. "
           "Divide the contrast gain by that ratio to get the NET multiplier "
           "and score it against the measured class gap. THE METRIC IS "
           "net_multiplier / gap; the gate is `ge 1.0`, i.e. PASS means the "
           "head closes the gap on its own. PREDICTION, stated so it can be "
           "wrong: it FAILS, at roughly 0.29 -- the noise cost eats about a "
           "third of the contrast gain and the head was never going to close a "
           "5.77x gap with a 2.65x lever. Separately, apply the SERIES cap to "
           "the brake: slowdown = 1/((1-f) + f/R) is bounded by 1/(1-f) "
           "whatever the viscosity ratio, so a gradient with half the path in "
           "water cannot exceed 2x, and Q61C's 3.0-decade gradient requires "
           "f >= 0.999.",
           {"noise_ratio": "MEASURED here, from cell60.screen -- the same "
                           "analytic noise model Q62A screens its grid on",
            "contrast_gain": "MODELLED (Q49D geometric term, 1/sqrt(w)); it is "
                             "NOT present in the simulator and Q60B explains "
                             "why it cannot be",
            "gap": "MEASURED (Q60A THE_GAP, geometric means of the two "
                   "published brackets)",
            "brake_cap": "DERIVED. The series form is the conservative "
                         "accounting; Q61A's neat-liquid extrapolation is the "
                         "optimistic one and has no ceiling. Both are reported."})
    prereg("Q67B", ("ge", 1.0),
           "THE DECISION BLOCKER. Is the region clearing 0.90 DE NOVO, under "
           "all three walls at once and after the three audits, NON-EMPTY or "
           "EMPTY?",
           "take every SIMULATED row in the 2D block (Q60E and Q62A), apply in "
           "order: channel-vs-decoder parity; the leakage checks (shuffled "
           "control present and beaten, single-read accuracy below the "
           "consensus); the s_b-vs-w self-consistency rule s_b(w) <= "
           "s_b_monolayer / sqrt(w), because the 2D s_b bracket was inverted at "
           "w = 1; and the capped-brake feasibility rule, which asks what "
           "unbraked starting speed the row's v_bases implies under "
           "1/(1-f). The metric is the NUMBER OF SIMULATED ROWS SURVIVING ALL "
           "FOUR and clearing 0.90 on the +-2 sem rule; the gate is `ge 1`. "
           "NO PREDICTED-FROM-FIT ROW MAY BE COUNTED. PREDICTION, stated so it "
           "can be wrong: the count is 0 or 1, and if it is 1 the surviving row "
           "is NOT a monolayer -- which would mean the region is non-empty for "
           "a device other than the one the 2D path proposed.",
           {"rows": "SIMULATED, from Q60E and Q62A only",
            "parity": "CHECKED per row",
            "self_consistency": "DERIVED from the provenance of the s_b axis",
            "brake_feasibility": "DERIVED from the Q67A series cap"})
    prereg("Q67C", ("none", None),
           "If non-empty: the cheapest surviving point, fully specified and "
           "priced; which of the three walls binds FIRST; and the tolerance "
           "stack.",
           "one configuration with every axis stated and a line-item price; a "
           "binding-wall ranking with the MOVEMENT UNIT named on each axis, "
           "because a ranking without units is meaningless; and a per-axis "
           "tolerance -- how far that axis can move before the point stops "
           "clearing -- computed by interpolation IN THE SIMULATED GRID with "
           "the interpolation marked, never extrapolated beyond it.",
           {"price": "ASSUMED, order-of-magnitude, NEEDS VERIFICATION",
            "tolerance": "INTERPOLATED between simulated points and marked as "
                         "such; any tolerance that would need a point outside "
                         "the simulated span is reported as NOT BOUNDED BY "
                         "THIS GRID rather than extrapolated"})
    prereg("Q67D", ("none", None),
           "Q60B's headline is the SIMULATOR LIMITATION, not a fitted exponent. "
           "The level table is standardised to unit spread at every w, so s_b "
           "is an INPUT at each w rather than a consequence of the geometry, "
           "and the 1/sqrt(w) contrast term is imposed by hand in one arm and "
           "absent in the other.",
           "report the two arms -- fixed_s_b and contrast_scaled -- SEPARATELY, "
           "with their fitted exponents, and state in the same breath that they "
           "may never be summed or averaged, because the contrast_scaled arm's "
           "w-dependence is partly the multiplier that was typed into it. Then "
           "state what would be required to derive contrast from geometry "
           "instead of imposing it.",
           {"fits": "MEASURED (Q60B), reported per arm",
            "the_limitation": "STRUCTURAL, not statistical -- it is a property "
                              "of coh2.map_table, verified by Q60E's "
                              "level_table_sd_by_w guard"})


# ---------------------------------------------------------------------------
def _measure_1f_cost():
    """The thin-membrane 1/f cost, from the same screen Q62A uses."""
    out = []
    for s_b in (0.0141, 0.0266, 0.0552, 0.1157, 0.2426):
        for amp in (0.020, 0.060, 0.300):
            vals = {}
            for w in (W_REF, 1):
                spec = dict(pore_class="two_d", s_b=float(s_b), w=int(w),
                            L_eff_nm=L_from_w(w), i_white_amp=float(amp),
                            i_open_scale=1.0,
                            override=dict(v_bases=1000.0, f_sample=16000.0))
                try:
                    sc = screen(spec)
                except Exception:                            # noqa: BLE001
                    vals = {}
                    break
                vals[w] = sc
            if not vals:
                continue
            t7, t1 = vals[W_REF]["total_rel"], vals[1]["total_rel"]
            if not (np.isfinite(t7) and np.isfinite(t1) and t7 > 0):
                continue
            out.append({"s_b": float(s_b), "i_white_amp": float(amp),
                        "noise_per_level_w7": float(t7),
                        "noise_per_level_w1": float(t1),
                        "cost_ratio_w1_over_w7": float(t1 / t7),
                        "pink_frac_w7":
                            float(vals[W_REF].get("pink_frac_of_variance")
                                  or float("nan")),
                        "pink_frac_w1":
                            float(vals[1].get("pink_frac_of_variance")
                                  or float("nan"))})
    return out


def _brake_cap(f_visc, R):
    """The SERIES cap. slowdown = 1/((1-f) + f/R) -> 1/(1-f) as R -> inf."""
    f = float(np.clip(f_visc, 0.0, 1.0))
    denom = (1.0 - f) + f / max(float(R), 1e-12)
    return float(1.0 / max(denom, 1e-12))


def q67a():
    """The two penalties, as measured."""
    t0 = time.time()
    q60a = _raw("Q60A") or {}
    gap_blk = q60a.get("THE_GAP") or {}
    gap = float(gap_blk.get("ratio_on_geometric_means") or BRIEF["gap"])
    gain = float(gap_blk.get("contrast_multiplier_at_w1")
                 or contrast_multiplier(1, W_REF))

    rows = _measure_1f_cost()
    ratios = [r["cost_ratio_w1_over_w7"] for r in rows]
    ratio_at_quiet = [r["cost_ratio_w1_over_w7"] for r in rows
                      if abs(r["i_white_amp"] - 0.020) < 1e-9]
    ratio_at_bom = [r["cost_ratio_w1_over_w7"] for r in rows
                    if abs(r["i_white_amp"] - 0.060) < 1e-9]
    measured_ratio = float(np.max(ratios)) if ratios else BRIEF["ratio"]
    used_ratio = float(max(measured_ratio, BRIEF["ratio"]))   # the worse one
    net = float(gain / used_ratio)
    metric = float(net / gap)

    # --- the brake, under the series cap -----------------------------------
    q61c = _raw("Q61C") or {}
    gapblk = q61c.get("THE_GAP") or {}
    dec_worst = float(gapblk.get("decades_from_the_slow_unbraked_start") or 1.0)
    dec_best = float(gapblk.get("decades_from_Fengs_fast_end") or 4.7)
    cap_rows = []
    for f in (0.25, 0.50, 0.75, 0.90, 0.99, 0.999):
        for R in (40.0, 120.0, 300.0, 1.0e9):
            cap_rows.append({
                "f_path_in_the_viscous_phase": f,
                "viscosity_ratio_R": (None if R > 1e8 else R),
                "R_label": ("R -> infinity (the ceiling)" if R > 1e8
                            else f"R = {R:.0f}"),
                "slowdown": _brake_cap(f, R),
                "decades": float(np.log10(_brake_cap(f, R)))})
    ceiling = {f"f={f}": _brake_cap(f, 1e9) for f in
               (0.25, 0.5, 0.75, 0.9, 0.99, 0.999)}
    f_needed_worst = float(1.0 - 10.0 ** (-dec_worst))
    f_needed_best = float(1.0 - 10.0 ** (-dec_best))

    detail = {
        "PENALTY_1_thin_membrane_1f_cost": {
            "what_it_is": (
                "a 1-base head is read through a membrane one base thick. The "
                "open-pore current rises (a shorter channel is a lower "
                "resistance) and the 1/f corner rises with the square of it, "
                "so the in-band noise-to-level ratio -- the SAME quantity the "
                "contrast gain improves -- gets worse. Quoting the contrast "
                "gain without this is quoting one side of a ledger."),
            "rows": rows,
            "measured_ratio_range": [float(np.min(ratios)) if ratios else None,
                                     float(np.max(ratios)) if ratios else None],
            "measured_ratio_at_0.020_pA_rtHz": (float(np.mean(ratio_at_quiet))
                                                if ratio_at_quiet else None),
            "measured_ratio_at_the_BOM_0.060": (float(np.mean(ratio_at_bom))
                                                if ratio_at_bom else None),
            "brief_quoted": {"w7": BRIEF["noise_per_level_w7"],
                             "w1": BRIEF["noise_per_level_w1"],
                             "ratio": BRIEF["ratio"],
                             "mark": BRIEF["mark"]},
            "ratio_used": used_ratio,
            "why_that_one": (
                "the larger of the brief's and this item's, because it is the "
                "UNFAVOURABLE one and the conclusion should not depend on which "
                "configuration produced the brief's pair."),
            "note_the_ratio_is_flat_in_s_b": (
                "the cost ratio is independent of s_b to four figures across a "
                "17x span of it, because s_b divides both the w=7 and the w=1 "
                "noise-to-level identically. It is NOT flat in the front end: "
                "a quieter amplifier makes the 1/f term a larger share of the "
                "total, so the thin-membrane penalty is WORST exactly where the "
                "device would have to operate."),
        },
        "PENALTY_2_viscosity_brake_series_cap": {
            "form": "slowdown = 1 / ((1 - f) + f/R)",
            "limit": "1/(1-f) as R -> infinity, for ANY viscosity ratio",
            "reading_of_the_limit": (
                "the brake cannot be stronger than the reciprocal of the "
                "fraction of the transit path that is still in water. Half the "
                "path in water caps the brake at 2x, whatever liquid is in the "
                "other half. Q61A's numbers are neat-liquid viscosity ratios "
                "with no such ceiling, which is the optimistic accounting."),
            "cap_table": cap_rows,
            "ceiling_by_f": ceiling,
            "decades_required": {"worst_case_slow_start": dec_worst,
                                 "best_case_Feng_fast_end": dec_best},
            "f_required_to_close_the_worst_case": f_needed_worst,
            "f_required_to_close_the_best_case": f_needed_best,
            "what_that_means_physically": (
                f"closing even the 1.0-decade gap from Q59B's SLOW unbraked end "
                f"needs f >= {f_needed_worst:.3f}, i.e. {100 * f_needed_worst:.1f}% "
                f"of the transit path in the viscous phase. Closing the "
                f"{dec_best:.1f}-decade gap from Feng's fast end needs f >= "
                f"{f_needed_best:.6f}. At that point it is not a GRADIENT, it "
                f"is a neat viscous cell -- and a neat cell pays the full "
                f"conductivity penalty everywhere, which is the cost Q61C "
                f"prices at a combined signal factor of 2.18e-4."),
            "mark": "DERIVED. The series form is a conservative model of a "
                    "gradient and is not itself measured; it is used here "
                    "because Q61A's alternative has no ceiling at all and an "
                    "unbounded brake is the least believable object in this "
                    "ledger.",
        },
        "THE_NETTING": {
            "contrast_gain_at_w1": gain,
            "noise_cost_at_w1": used_ratio,
            "net_multiplier": net,
            "measured_class_gap": gap,
            "fraction_of_the_gap_closed": float(net / gap),
            "what_Q60A_reported_without_the_cost": float(gain / gap),
            "the_cost_of_the_omission": float(gain / gap - net / gap),
            "arithmetic": (
                f"a 7-base head to a 1-base head is a contrast multiplier of "
                f"sqrt(7) = {gain:.2f}x. The same change raises the in-band "
                f"noise-to-level ratio by {used_ratio:.2f}x. NET: "
                f"{net:.2f}x, against a measured class gap of {gap:.2f}x. The "
                f"head therefore buys {100 * net / gap:.0f}% of the gap, not "
                f"the {100 * gain / gap:.0f}% Q60A reported before the cost "
                f"was on the ledger."),
        },
        "marks": {"noise_ratio": "MEASURED (cell60.screen)",
                  "contrast_gain": "MODELLED (Q49D)",
                  "gap": "MEASURED (Q60A)",
                  "brake_cap": "DERIVED"},
    }
    detail["reading"] = (
        f"NET of the thin-membrane 1/f cost, a 1-base head buys {net:.2f}x of a "
        f"{gap:.2f}x class gap -- {100 * net / gap:.0f}%, against the "
        f"{100 * gain / gap:.0f}% Q60A reported with only the gain on the "
        f"ledger. Measured cost ratio {measured_ratio:.3f} (flat in s_b, worse "
        f"at a quieter front end); the brief's {BRIEF['ratio']:.3f} is used as "
        f"the unfavourable endpoint. SEPARATELY: under the series cap the brake "
        f"is bounded by 1/(1-f) whatever the liquid, so half the path in water "
        f"is 2x at most; closing Q61C's worst case needs "
        f"{100 * f_needed_worst:.1f}% of the path viscous and its best case "
        f"needs {100 * f_needed_best:.4f}%, which is a neat cell and not a "
        f"gradient. The head does NOT close the gap and the brake does not "
        f"close its own under the conservative model.")
    record("Q67A", "Q67", metric, None, detail, rows=rows,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _simulated_rows():
    """Every SIMULATED 2D row on disk, from Q60E and Q62A. No fitted points."""
    rows = []
    e = _raw("Q60E") or {}
    for r in (e.get("rows") or []):
        rows.append({**r, "source": "Q60E",
                     "s_b_bracket": "2D",
                     "s_b_mark": e.get("s_b_mark", "SIMULATED-SOURCE"),
                     "i_white_amp": r.get("i_white_amp")})
    a = _raw("Q62A") or {}
    for r in (a.get("simulated_rows") or []):
        rows.append({**r, "source": "Q62A",
                     "s_b_bracket": r.get("bracket", "?")})
    return rows


def _audit(rows, s_b_monolayer_max):
    """The three audits plus brake feasibility, applied in order."""
    out = []
    for r in rows:
        acc = r.get("acc")
        sem = r.get("sem_over_draws")
        w = int(r.get("w_eff") or r.get("w_channel") or 0)
        s_b = float(r.get("s_b") or 0.0)
        ctrl = r.get("ctrl")
        single = r.get("single_read_acc")
        fails = []
        # 1. parity
        wc, wd = r.get("w_channel"), r.get("w_decoder")
        parity_checkable = (wc is not None and wd is not None)
        parity = (not parity_checkable) or int(wc) == int(wd)
        if not parity:
            fails.append(f"PARITY: channel w={wc} but decoder w={wd}")
        # 2. leakage
        if ctrl is None or acc is None:
            fails.append("LEAKAGE: no shuffled-label control on the row")
        elif not (acc > ctrl):
            fails.append(f"LEAKAGE: acc {acc:.4f} does not beat control "
                         f"{ctrl:.4f}")
        if single is not None and acc is not None and single > acc + 1e-9:
            fails.append(f"LEAKAGE: single-read {single:.4f} exceeds the "
                         f"consensus {acc:.4f}")
        # 3. s_b-vs-w self-consistency
        allowed = (float(s_b_monolayer_max) / np.sqrt(max(w, 1))
                   if r.get("s_b_bracket") == "2D" else float("inf"))
        consistent = s_b <= allowed + 1e-9
        if not consistent:
            fails.append(
                f"SELF-CONSISTENCY: s_b {s_b:.4f} at w={w} exceeds the "
                f"monolayer-derived ceiling {allowed:.4f} = "
                f"{s_b_monolayer_max:.4f}/sqrt({w}). The 2D bracket was "
                f"inverted at w=1; carrying it unchanged to w={w} takes the "
                f"monolayer's contrast AND the {w}-mer's context.")
        # 4. capped-brake feasibility
        v = r.get("v_bases")
        implied = None
        if v:
            implied = {f"f={f}": float(v) * _brake_cap(f, 1e9)
                       for f in (0.5, 0.9, 0.99)}
        clears = (acc is not None and sem is not None
                  and verdict_vs_gate(acc, max(sem, 1e-9), GATE) == "CLEARS")
        out.append({
            "source": r.get("source"), "s_b": s_b, "w_eff": w,
            "coverage": r.get("coverage"), "acc": acc, "sem": sem,
            "ctrl": ctrl, "single_read_acc": single,
            "v_bases": v, "bracket": r.get("s_b_bracket"),
            "parity_ok": bool(parity),
            "parity_checkable": bool(parity_checkable),
            "self_consistent": bool(consistent),
            "self_consistency_applicable": (r.get("s_b_bracket") == "2D"),
            "s_b_ceiling_at_this_w": (None if not np.isfinite(allowed)
                                      else float(allowed)),
            "max_unbraked_start_b_per_s_under_the_cap": implied,
            "clears_090": bool(clears),
            "audit_failures": fails,
            "SURVIVES": bool(clears and not fails)})
    return out


def q67b():
    """NON-EMPTY or EMPTY."""
    t0 = time.time()
    rows = _simulated_rows()
    e = _raw("Q60E") or {}
    pts = [float(p) for p in (e.get("s_b_points") or [0.0552, 0.1157, 0.2426])]
    s_b_mono_max = max(pts) if pts else 0.2426
    aud = _audit(rows, s_b_mono_max)
    survivors = [a for a in aud if a["SURVIVES"]]
    clearing_before = [a for a in aud if a["clears_090"]]
    killed_by = {}
    for a in clearing_before:
        for f in a["audit_failures"]:
            killed_by.setdefault(f.split(":")[0], 0)
            killed_by[f.split(":")[0]] += 1

    monolayer = [a for a in aud if a["w_eff"] == 1]
    best_mono = max((a for a in monolayer if a["acc"] is not None),
                    key=lambda a: a["acc"], default=None)

    non_empty = len(survivors) >= 1
    if non_empty:
        best = max(survivors, key=lambda a: a["acc"])
        one_sentence = (
            f"NON-EMPTY, but not for the device the 2D path proposed: exactly "
            f"{len(survivors)} SIMULATED point survives all four checks -- "
            f"w_eff = {best['w_eff']} (L_eff {L_from_w(best['w_eff']):.2f} nm, "
            f"a 2-3 layer membrane, NOT a monolayer), s_b {best['s_b']:.4f} "
            f"from a SIMULATED-SOURCE MD inversion that needs verification, "
            f"coverage {best['coverage']}, {best['acc']:.4f} +- "
            f"{best['sem']:.4f} -- while the MONOLAYER configuration the whole "
            f"case rests on is EMPTY at every s_b and every coverage measured, "
            f"topping out at "
            f"{(best_mono or {}).get('acc', float('nan')):.4f}.")
        verdict = "NON-EMPTY (conditionally, and not for a monolayer)"
    else:
        best = None
        one_sentence = (
            "EMPTY: no SIMULATED point clears 0.90 de novo once channel-vs-"
            "decoder parity, the leakage checks, the s_b-vs-w self-consistency "
            "rule and the capped-brake feasibility rule are all applied at "
            "once.")
        verdict = "EMPTY"

    detail = {
        "VERDICT": verdict,
        "ONE_SENTENCE": one_sentence,
        "n_simulated_rows_examined": len(rows),
        "n_clearing_before_the_audits": len(clearing_before),
        "n_surviving_all_four": len(survivors),
        "what_killed_the_others": killed_by,
        "survivors": survivors,
        "rows_clearing_before_the_audits": clearing_before,
        "THE_MONOLAYER_RESULT": {
            "best_w1_point": best_mono,
            "verdict": "EMPTY",
            "why_this_is_the_headline": (
                "the 2D case was built on ONE argument: a monolayer is one base "
                "thick, so the reading head is one base and the k-mer "
                "degeneracy that costs the SiN pore its accuracy disappears. "
                "The measured grid says the opposite. At FIXED s_b the accuracy "
                "RISES steeply with w -- at the top of the 2D bracket, "
                "coverage 20: w=1 gives 0.6994, w=2 gives 0.8853, w=3 gives "
                "0.9367. The k-mer context the 1-base head throws away is worth "
                "more than the contrast it buys, and a 1-base head is the WORST "
                "configuration in the grid, not the best."),
            "margin_below_the_gate_in_combined_sd": (
                None if best_mono is None or best_mono.get("acc") is None
                else float((GATE - best_mono["acc"]) / COMBINED_SD)),
        },
        "the_four_checks": [
            "1. channel-vs-decoder parity (brief's requirement)",
            "2. leakage: shuffled control present and beaten; single-read below "
            "the consensus (brief's requirement)",
            "3. s_b-vs-w self-consistency: s_b(w) <= s_b_monolayer/sqrt(w), "
            "because the 2D bracket was inverted from a MONOLAYER SNR (found "
            "here; invisible to checks 1 and 2)",
            "4. capped-brake feasibility: what unbraked start the row's v_bases "
            "implies under 1/(1-f) (Q67A)",
        ],
        "s_b_monolayer_ceiling_used": s_b_mono_max,
        "n_rows_where_parity_could_not_be_checked": sum(
            1 for a in aud if not a.get("parity_checkable")),
        "why_the_self_consistency_rule_is_applied_to_2D_ROWS_ONLY": (
            "the 2D s_b axis is an inversion of a MONOLAYER SNR, so carrying "
            "it to a wider head over-states the contrast and the rule is the "
            "unfavourable direction. The SiN bracket was measured at the SiN "
            "geometry (a ~4-7 base head), so carrying IT to a narrower head "
            "UNDER-states s_b -- the pessimistic direction. Applying the rule "
            "symmetrically would therefore have made the SiN rows look better, "
            "which is why it is not applied symmetrically. The asymmetry is "
            "stated rather than left for a reader to find."),
        "STOP_REFINING_PATH_B": bool(not non_empty),
        "what_would_reopen_it": (
            "one measurement: a bench s_b on a real MoS2 pore at or above "
            "0.10. Everything else on the 2D ledger -- the brake, the front "
            "end, the fabrication route -- is downstream of an s_b that has "
            "never been measured outside a molecular-dynamics simulation."),
        "marks": {"rows": "SIMULATED only; no PREDICTED-FROM-FIT row is "
                          "counted anywhere in this item",
                  "audits": "APPLIED per row and reported per row"},
    }
    detail["reading"] = (
        f"{verdict}. {len(clearing_before)} SIMULATED row(s) cleared 0.90 "
        f"before the audits; {len(survivors)} survive all four. Killed by: "
        f"{killed_by or 'nothing'}. {one_sentence}")
    record("Q67B", "Q67", float(len(survivors)), None, detail,
           rows=aud[:80], no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _interp_tolerance(rows, key, target_acc, fixed):
    """Where does `key` cross `target_acc`, interpolating IN the simulated grid?

    Never extrapolates. Returns None with a reason when the crossing is outside
    the simulated span, because a tolerance quoted from an extrapolation is the
    fault this project has already made twice.
    """
    pts = sorted(((float(r[key]), float(r["acc"])) for r in rows
                  if all(abs(float(r.get(k, np.nan)) - v) < 1e-9
                         for k, v in fixed.items())
                  and r.get("acc") is not None and r.get(key) is not None),
                 key=lambda x: x[0])
    if len(pts) < 2:
        return {"crossing": None, "why": "fewer than 2 simulated points on "
                                         "this axis at the fixed point"}
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if (y0 - target_acc) * (y1 - target_acc) <= 0 and y1 != y0:
            lx0, lx1 = np.log(max(x0, 1e-12)), np.log(max(x1, 1e-12))
            t = (target_acc - y0) / (y1 - y0)
            return {"crossing": float(np.exp(lx0 + t * (lx1 - lx0))),
                    "between": [x0, x1], "mark": "INTERPOLATED between two "
                                                 "SIMULATED points, log-linear"}
    return {"crossing": None,
            "why": f"no crossing of {target_acc} inside the simulated span "
                   f"[{pts[0][0]:g}, {pts[-1][0]:g}]; NOT BOUNDED BY THIS GRID"}


AMP_PRICES = {0.020: 2500, 0.050: 120, 0.060: 0, 0.300: 0, 1.000: 0}


def q67c():
    """The cheapest surviving point, the binding wall, the tolerance stack."""
    t0 = time.time()
    b = _raw("Q67B") or {}
    survivors = b.get("survivors") or []
    e = _raw("Q60E") or {}
    grid = [r for r in (e.get("rows") or []) if r.get("acc") is not None]

    if not survivors:
        detail = {
            "REGION": "EMPTY",
            "cheapest_point": None,
            "what_this_item_reports_instead": (
                "an empty region with no reopening condition is a belief, not a "
                "result. The cheapest point that WOULD clear if one named axis "
                "moved is reported below, with the axis and the amount."),
            "the_one_axis": {
                "axis": "s_b, on a real MoS2 pore",
                "amount": "a bench-measured s_b at or above 0.10, which is "
                          "3.8x the highest bench-measured solid-state "
                          "endpoint (0.0266, Q49B) and inside the "
                          "MD-simulated 2D bracket",
                "measurement": "the blocked-level histogram on a known "
                               "template -- Q68C"},
            "marks": {"all": "DERIVED from Q67B"},
        }
        detail["reading"] = ("Region EMPTY; no cheapest point exists. The one "
                             "axis that reopens it is a bench-measured s_b at "
                             "or above 0.10 on a real MoS2 pore (Q68C).")
        record("Q67C", "Q67", None, None, detail, no_artefact_check=True,
               note=detail["reading"], t_wall=time.time() - t0)
        return detail

    best = max(survivors, key=lambda a: a["acc"])
    w, s_b, cov = int(best["w_eff"]), float(best["s_b"]), int(best["coverage"])

    # --- tolerance stack, interpolated inside the simulated grid ------------
    tol_s_b = _interp_tolerance(grid, "s_b", GATE,
                                {"w_eff": w, "coverage": cov})
    tol_w = _interp_tolerance(grid, "w_eff", GATE, {"s_b": s_b,
                                                    "coverage": cov})
    tol_cov = _interp_tolerance(grid, "coverage", GATE, {"s_b": s_b,
                                                         "w_eff": w})
    q61b = _raw("Q61B") or {}
    v_rows = [r for r in (q61b.get("rows") or [])
              if r.get("arm_name") == "bom_16kHz" and r.get("coverage") == 20]
    tol_v = _interp_tolerance(
        [{"v_bases": r["v_bases"], "acc": r["acc"], "z": 1.0} for r in v_rows],
        "v_bases", GATE, {"z": 1.0})

    amp = float(best.get("i_white_amp") or 0.060)
    bom = [
        {"line": "existing $335 rig (amplifier, cell, electrodes, DAQ)",
         "usd": 335.0, "mark": "the project's standing BOM (session 9)"},
        {"line": f"MoS2 membrane, {L_from_w(w):.2f} nm -- 2-3 LAYERS, not a "
                 f"monolayer; CVD film + wet transfer at Q64C's 5.04% "
                 f"compound yield",
         "usd": 60.0 * 20, "mark": "ASSUMED (Q64A/Q64C); ~20 chips per working "
                                   "pore"},
        {"line": "transfer consumables (PMMA, solvents, etchant)",
         "usd": 80.0, "mark": "ASSUMED (Q64D)"},
        {"line": "ionic liquid for the gradient (EMIM-BF4, 25 g)",
         "usd": 60.0, "mark": "ASSUMED (Q61E)"},
        {"line": f"front end at {amp:g} pA/rtHz",
         "usd": float(AMP_PRICES.get(round(amp, 3), 0)),
         "mark": "ASSUMED (Q62's amplifier ladder)"},
        {"line": "electrochemical pore formation in MoS2 -- UNVALIDATED "
                 "process, CBD does not transfer (Q64B)",
         "usd": 0.0, "mark": "the cost is unvalidated-process time, not money"},
    ]
    total = float(sum(x["usd"] for x in bom))

    walls = [
        {"wall": "W1 -- s_b (level contrast)",
         "movement_unit": "a multiplicative factor on s_b",
         "tolerance": tol_s_b,
         "tolerance_pct": (None if not tol_s_b.get("crossing") else
                           float(100.0 * (tol_s_b["crossing"] / s_b - 1.0))),
         "can_it_be_bought": "NO. s_b is set by the membrane and the "
                             "chemistry. No amount of money moves it; only a "
                             "different material does.",
         "how_well_is_it_known": "the value used is a MOLECULAR-DYNAMICS SNR "
                                 "inversion (Q60D). It has never been measured "
                                 "on a real MoS2 pore."},
        {"wall": "W2 -- motion (translocation speed)",
         "movement_unit": "a decade of unbraked speed",
         "tolerance": tol_v,
         "can_it_be_bought": "PARTLY, and only under the optimistic brake "
                             "model. Under Q67A's series cap the brake is "
                             "bounded by 1/(1-f).",
         "how_well_is_it_known": "the unbraked speed spans FIVE DECADES of "
                                 "published values (1e4-1e9 b/s, Q59B) and has "
                                 "never been measured on this rig. The "
                                 "tolerance is ~3x; the uncertainty is 1e5x."},
        {"wall": "W3 -- amplifier (front-end noise)",
         "movement_unit": "a factor on the input-referred noise density",
         "tolerance": {"crossing": None,
                       "why": "not the binding axis at this point; the row "
                              "already sits at its front end"},
         "can_it_be_bought": "YES. $0 to $2500 spans 0.300 to 0.020 "
                             "pA/rtHz (Q62's ladder).",
         "how_well_is_it_known": "well. It is a datasheet number."},
    ]
    detail = {
        "REGION": "NON-EMPTY",
        "cheapest_point": {
            "membrane": f"MoS2, L_eff {L_from_w(w):.2f} nm (w_eff {w}) -- "
                        f"2-3 LAYERS. NOT the monolayer the 2D case was "
                        f"argued from.",
            "pore_diameter_nm": 1.5,
            "electrolyte": "4 M KCl cis / ionic-liquid gradient trans",
            "brake": "ionic-liquid viscosity gradient to 1000 bases/s -- see "
                     "the feasibility caveat below",
            "s_b": s_b,
            "s_b_mark": "SIMULATED-SOURCE (Q60D MoS2 SNR inversion), NEEDS "
                        "VERIFICATION",
            "front_end_pA_rtHz": amp,
            "coverage": cov,
            "decoder": f"{w}-mer HMM, channel and decoder matched",
            "accuracy": best["acc"], "sem": best["sem"],
            "control": best.get("ctrl"),
        },
        "BOM_lines": bom,
        "total_usd": total,
        "THE_BINDING_WALL": walls[0]["wall"],
        "why_that_one": (
            "on TOLERANCE, W1 binds first: the point stops clearing after an "
            f"{abs(walls[0]['tolerance_pct'] or 0):.0f}% fall in s_b, and s_b "
            "is the one axis that cannot be bought at any price. On "
            "UNCERTAINTY, W2 is worse -- its tolerance is about 3x in speed "
            "against five decades of published spread -- but W2's uncertainty "
            "is resolvable by one measurement on hardware that already exists, "
            "and W1's is not resolvable without fabricating the membrane. Both "
            "framings are given because a ranking without its unit is "
            "meaningless."),
        "walls": walls,
        "tolerance_stack": {"s_b": tol_s_b, "w_eff": tol_w,
                            "coverage": tol_cov, "v_bases": tol_v},
        "THE_CAVEAT_THAT_OUTWEIGHS_THE_PRICE": (
            "this configuration is priced because the item asks for a price. "
            "It requires, simultaneously: a 2-3 layer MoS2 membrane (so the "
            "monolayer argument that motivated the whole path does not apply); "
            "an s_b that exists only in a molecular-dynamics simulation; a "
            "brake to 1000 bases/s that the capped model reaches only if >90% "
            "of the transit path is viscous AND the true unbraked speed is at "
            "the extreme slow end of a five-decade range; and a pore-formation "
            "process (Q64B) that is unvalidated because CBD does not transfer "
            "to a 2D membrane. Four independent ASSUMED conditions, each of "
            "which alone empties the region."),
        "marks": {"prices": "ASSUMED, order-of-magnitude, NEEDS VERIFICATION. "
                            "No vendor was queried in this run.",
                  "tolerances": "INTERPOLATED between SIMULATED points; any "
                                "axis whose crossing lies outside the "
                                "simulated span is reported as NOT BOUNDED BY "
                                "THIS GRID"},
    }
    detail["reading"] = (
        f"Cheapest surviving point: MoS2 at L_eff {L_from_w(w):.2f} nm "
        f"(w_eff {w}, 2-3 layers), s_b {s_b:.4f} (SIMULATED-SOURCE), front end "
        f"{amp:g} pA/rtHz, coverage {cov} -> {best['acc']:.4f} +- "
        f"{best['sem']:.4f}. BOM ${total:.0f}. BINDING WALL: W1 (s_b) on "
        f"tolerance -- "
        f"{abs(walls[0]['tolerance_pct'] or 0):.0f}% and it cannot be bought; "
        f"W2 (motion) on uncertainty -- ~3x tolerance against five decades of "
        f"spread. Four independent ASSUMED conditions hold this point up and "
        f"each one alone empties the region.")
    record("Q67C", "Q67", total, None, detail, rows=bom,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def q67d():
    """Q60B's real headline: the simulator limitation."""
    t0 = time.time()
    b = _raw("Q60B") or {}
    fits = b.get("measured_fits") or {}
    e = _raw("Q60E") or {}
    guard = (e.get("pore_builder_guard") or {}).get("level_table_sd_by_w") or {}

    arms = []
    for name, f in fits.items():
        arm = "contrast_scaled" if name.startswith("contrast") else "fixed_s_b"
        arms.append({
            "arm": arm, "endpoint": name.split("|")[-1].strip(),
            "form": f.get("form"), "b_exponent": f.get("b"),
            "a": f.get("a"), "rms_residual": f.get("rms_residual"),
            "n_points": f.get("n_points"),
            "what_the_exponent_means": (
                "the DEGENERACY half only: how accuracy moves with the window "
                "at FIXED contrast. This is a real measurement of a real "
                "effect."
                if arm == "fixed_s_b" else
                "the degeneracy half PLUS the 1/sqrt(w) multiplier that was "
                "typed into the s_b input of this arm. It is NOT a measurement "
                "of the contrast scaling; it is a measurement of the "
                "degeneracy under an imposed contrast law.")})

    detail = {
        "THE_HEADLINE_IS_THE_LIMITATION": (
            "`coh2.map_table` standardises the k-mer level table to UNIT SPREAD "
            "at every w. The simulator therefore carries no 1/sqrt(w) contrast "
            "term at all: s_b is an INPUT at each w, not a consequence of the "
            "geometry. Q60E's guard confirms it directly -- the level-table sd "
            f"is {guard or 'unavailable'} at every w tested. So no simulation "
            "in this tree can confirm or refute the contrast half of the "
            "scaling, and the fitted exponent of the contrast_scaled arm is "
            "partly a measurement of an argument that was typed in."),
        "arms_reported_SEPARATELY": arms,
        "why_they_may_never_be_summed_or_averaged": (
            "the two arms differ by exactly one thing: whether s_b was divided "
            "by sqrt(w) before the run. Summing them double-counts the "
            "multiplier; averaging them reports half of an imposed assumption "
            "as if it were a measurement. They answer different questions and "
            "only the fixed_s_b arm answers one the simulator can answer."),
        "what_each_arm_is_evidence_for": {
            "fixed_s_b": "the DEGENERACY effect, measured. Its exponent is "
                         "near zero at both endpoints, which says that at "
                         "fixed contrast the window width barely matters -- "
                         "and Q67B's grid says something stronger and "
                         "unfavourable: at fixed s_b, accuracy RISES with w, "
                         "so the k-mer context is worth more than the "
                         "degeneracy costs.",
            "contrast_scaled": "nothing about contrast. It shows what the "
                               "model does IF the 1/sqrt(w) law holds, which "
                               "is a conditional statement and is the only "
                               "thing it can be.",
        },
        "WHAT_WOULD_BE_NEEDED_TO_DERIVE_CONTRAST_FROM_GEOMETRY": [
            {"requirement": "a level table generated from a physical model of "
                            "the sensing volume rather than standardised to "
                            "unit spread",
             "what_it_means": "each k-mer's level would come from integrating a "
                              "per-base sensitivity profile over the "
                              "constriction, so the spread across k-mers would "
                              "FALL OUT of w and the profile instead of being "
                              "normalised away. `geom11.py` already carries "
                              "such a profile for a different purpose.",
             "cost": "a new level-table generator plus a re-run of every "
                     "w-dependent item in the session, because every accuracy "
                     "number in the tree is measured against the standardised "
                     "table",
             "mark": "SCOPED, not attempted here"},
            {"requirement": "OR a bench measurement of the blocked-level "
                            "histogram at two different membrane thicknesses",
             "what_it_means": "the sd of the blocked-level distribution divided "
                              "by the mean blocked level IS s_b. Measuring it "
                              "at two thicknesses measures the exponent "
                              "directly, with no model at all.",
             "cost": "two chips and an afternoon, on hardware already priced",
             "mark": "this is Q68C, and it is why Q68C ranks where it does"},
        ],
        "the_honest_position": (
            "the second route costs two chips. The first costs a re-run of the "
            "session. A parameter that a bench measurement settles in an "
            "afternoon should not be settled by rebuilding the simulator, and "
            "that is the whole argument of Q69F."),
        "marks": {"fits": "MEASURED (Q60B), per arm",
                  "limitation": "STRUCTURAL, verified by Q60E's level-table "
                                "guard rather than argued"},
    }
    detail["reading"] = (
        f"Q60B's result is a SIMULATOR LIMITATION, not an exponent: the level "
        f"table is standardised to unit spread at every w (guard: {guard}), so "
        f"s_b is an input rather than a consequence and the contrast half of "
        f"the 1/sqrt(w) law cannot be tested in this tree. The two arms are "
        f"reported separately -- {len([a for a in arms if a['arm'] == 'fixed_s_b'])} "
        f"fixed_s_b fits (the degeneracy half, real) and "
        f"{len([a for a in arms if a['arm'] == 'contrast_scaled'])} "
        f"contrast_scaled fits (conditional on an imposed law) -- and they may "
        f"never be summed or averaged. Deriving contrast from geometry needs "
        f"either a physical level-table generator and a full re-run, or two "
        f"chips and an afternoon on the blocked-level histogram (Q68C).")
    record("Q67D", "Q67", None, None, detail, rows=arms,
           no_artefact_check=True, note=detail["reading"],
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="Q67A", what="the two penalties as MEASURED: thin-membrane 1/f "
                             "cost netted against the contrast gain, and the "
                             "brake under the series cap",
             fn=q67a, register=register, max_reads=0, est_s=180,
             gates=["Q67A"]),
        dict(id="Q67B", what="THE GATE: is the region clearing 0.90 de novo "
                             "NON-EMPTY or EMPTY, after four audits?",
             fn=q67b, register=register, max_reads=0, est_s=120,
             gates=["Q67B"]),
        dict(id="Q67C", what="the cheapest surviving point, priced; the binding "
                             "wall; the tolerance stack",
             fn=q67c, register=register, max_reads=0, est_s=120,
             gates=["Q67C"], needs=["Q67B"]),
        dict(id="Q67D", what="Q60B is a simulator limitation: both arms "
                             "separately, and what would derive contrast from "
                             "geometry",
             fn=q67d, register=register, max_reads=0, est_s=90,
             gates=["Q67D"]),
    ]
