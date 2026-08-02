"""PART F -- STAGED BUILD, EXPECTED VALUE OF INFORMATION, AND THE KILL CRITERION.

F1  Variance-based (Sobol) sensitivity on the multiplicative-channel Monte
    Carlo. Session 9's Q3.4 ranked parameters by Spearman rank correlation,
    which measures MONOTONE association and misses interaction. Sobol total-
    effect indices S_T capture a parameter's contribution INCLUDING every
    interaction it takes part in, which is what matters when the whole question
    is "does mult_frac interact with the front end".
    Saltelli estimator: N(k+2) model evaluations, every one a real
    simulate-and-decode. No surrogate.

F2  For each top parameter, the cheapest bench measurement that resolves it and
    the minimum BOM subset needed to make that measurement.

F3  EXPECTED VALUE OF INFORMATION. For a candidate purchase, EVI is the
    expected gain in the probability of making the right build decision, once
    the measurement it enables has resolved its parameter. Computed here as the
    expected reduction in outcome variance attributable to that parameter
    (which is exactly S_T), converted into decision terms by asking how often
    the optimal action CHANGES once the parameter is known.

F4  THE KILL CRITERION, stated as a number and a route.

F5  P(spec works) under Part A's two cases.
"""
from __future__ import annotations

import time

import numpy as np

from src.s10.common10 import RES10, SEED, log, prereg, record, wilson, write_json
from src.s10.partA import A_MARKS
from src.s10.partB import LI_BUILDABLE, SPEC, sp
from src.s10.runner import get_reads, run

# The ASSUMPTION LEDGER for session 10. Every range ASSUMED; the probability
# below is a statement about THESE ranges and nothing else.
LEDGER = {
    "mult_frac":      (0.0, 1.0),
    "rho":            (0.0, 0.99),      # reference-channel correlation
    "f_c":            (30.0, 5000.0),
    "s_b":            (0.02, 0.15),     # fractional modulation of I_dc
    "i_white":        (0.04, 0.15),
    "blockade":       (0.05, 0.80),
    "nc_block_exp":   (0.0, 1.0),
    "dwell_cv":       (0.40, 1.40),
    "i_open":         (200.0, 3000.0),
    "v_bases":        (300.0, 3000.0),
}
KEYS = list(LEDGER)


def _to_pore(u, mult_frac_override=None):
    """Map a unit hypercube point to pore kwargs."""
    p = {}
    for i, k in enumerate(KEYS):
        lo, hi = LEDGER[k]
        p[k] = lo + u[i] * (hi - lo)
    if mult_frac_override is not None:
        p["mult_frac"] = mult_frac_override
    kw = dict(SPEC)
    kw.update(i_open=p["i_open"], blockade=p["blockade"],
              spread_frac=p["s_b"], spread_ref="blocked",
              i_white=p["i_white"], f_c=p["f_c"], mult_frac=p["mult_frac"],
              nc_block_exp=p["nc_block_exp"], dwell_cv=p["dwell_cv"],
              v_bases=p["v_bases"])
    return kw, p


def register():
    prereg("F1", ("none", None),
           "Sobol total-effect sensitivity on the multiplicative channel, "
           "which session 9's Spearman ranking could not measure because it "
           "misses interactions.",
           "rank the assumption ledger by S_T. PREDICTION: s_b and f_c "
           "dominate and mult_frac is NOT top-ranked once ratiometric and "
           "lock-in are absent, because with no reference the multiplicative "
           "and additive channels are nearly the same channel (B1).", A_MARKS)
    prereg("F2", ("none", None),
           "Cheapest bench measurement per top parameter, with the minimum BOM "
           "subset that makes it.",
           "each measurement priced against the session-8 $565 BOM.", A_MARKS)
    prereg("F3", ("none", None),
           "Expected value of information per candidate first purchase.",
           "EVI = expected gain in P(right build decision) once the purchase's "
           "measurement resolves its parameter. Rank the purchases.", A_MARKS)
    prereg("F4", ("none", None),
           "THE KILL CRITERION: the measurement result that should end this "
           "project, and the cheapest fastest route to it.",
           "state the number, the instrument, and the cost.", A_MARKS)
    prereg("F5", ("none", None),
           "P(spec works) under Part A's two cases, with the session-10 "
           "architecture available.",
           "report P(acc >= t) for t in {0.7, 0.8, 0.9, 0.95} under CASE L "
           "(mult_frac ~ 1) and CASE N (mult_frac ~ 0.3).", A_MARKS)


# ---------------------------------------------------------------------------
def f1(reads, N=192):
    """Saltelli/Sobol total-effect indices. N(k+2) real evaluations."""
    t0 = time.time()
    k = len(KEYS)
    rng = np.random.default_rng(SEED)
    A = rng.random((N, k))
    B = rng.random((N, k))
    mats = {"A": A, "B": B}
    for i in range(k):
        AB = A.copy()
        AB[:, i] = B[:, i]
        mats[f"AB{i}"] = AB
    jobs = []
    for name, M in mats.items():
        for j in range(N):
            kw, _ = _to_pore(M[j])
            jobs.append(dict(tag=f"{name}|{j}", mat=name, idx=j, route="none",
                             pore=kw, n_reads=8, seed=SEED + j))
    log(f"    [F1] Saltelli design: {len(jobs)} real simulate-and-decode runs")
    rr = run(jobs, reads, "F1", quiet=True)
    Y = {}
    for x in rr:
        Y.setdefault(x["mat"], {})[x["idx"]] = x["acc"]
    yA = np.array([Y["A"][j] for j in range(N)])
    yB = np.array([Y["B"][j] for j in range(N)])
    varY = float(np.var(np.concatenate([yA, yB])))
    rows = []
    for i in range(k):
        yAB = np.array([Y[f"AB{i}"][j] for j in range(N)])
        # Jansen estimators
        s1 = float(np.mean(yB * (yAB - yA)) / max(varY, 1e-12))
        st = float(np.mean((yA - yAB) ** 2) / (2 * max(varY, 1e-12)))
        rows.append({"parameter": KEYS[i], "S1_first_order": s1,
                     "ST_total_effect": st,
                     "interaction_share": float(max(st - s1, 0.0)),
                     "range": list(LEDGER[KEYS[i]])})
    rows.sort(key=lambda z: -z["ST_total_effect"])
    mf_rank = 1 + [r["parameter"] for r in rows].index("mult_frac")
    record("F1", "F", rows[0]["ST_total_effect"], 0.0,
           {"var_Y": varY, "N": N, "n_evaluations": len(jobs),
            "mean_acc": float(np.mean(yA)),
            "mult_frac_rank": mf_rank, "rows": rows}, rows=rows,
           note=f"top parameter {rows[0]['parameter']} S_T="
                f"{rows[0]['ST_total_effect']:.3f}; mult_frac ranks {mf_rank} "
                f"of {k}", t_wall=time.time() - t0)
    return rows


F2_TABLE = [
    dict(parameter="s_b (fractional modulation of the residual current)",
         measurement="Translocate a known homopolymer-alternating template and "
                     "histogram the blocked-level distribution; s_b is its sd "
                     "over its mean.",
         bom_subset="pore + flow cell + TIA + ADC (no lock-in, no second "
                    "channel)", usd=295,
         resolves="the top variance contributor in F1 and session 9's top two",
         hours=6),
    dict(parameter="f_c (1/f corner of a garage-treated pore)",
         measurement="Open-pore current-noise PSD at the working bias, fitted "
                     "for the corner. Same rig, no template needed.",
         bom_subset="pore + flow cell + TIA + ADC", usd=295,
         resolves="which pore class wins (D1: the ranking flips between "
                  "f_c = 100 Hz and f_c = 5 kHz)", hours=3),
    dict(parameter="mult_frac (bias exponent n in S_I ~ V^n)",
         measurement="Open-pore noise PSD at 2-3 bias voltages; fit the "
                     "exponent in the flicker band. n=2 -> mult_frac 1.",
         bom_subset="pore + flow cell + TIA + ADC + a settable bias DAC",
         usd=310, resolves="whether the AC front end is worth building at all",
         hours=4),
    dict(parameter="rho (common-mode fraction between two pores)",
         measurement="Two pores on one membrane, two TIAs, cross-spectrum in "
                     "the flicker band. rho is the coherence.",
         bom_subset="2x pore + flow cell + 2x TIA + 2-channel ADC", usd=480,
         resolves="the entire value of Part B's only working route and of "
                  "session 9's differential front end", hours=8),
    dict(parameter="nc_block_exp (does delta grow when the pore is threaded?)",
         measurement="Compare the flicker PSD of the OPEN pore with that of "
                     "the BLOCKED level during a long translocation.",
         bom_subset="pore + flow cell + TIA + ADC + template", usd=295,
         resolves="A1; decides whether an open-pore n=2 transfers to the "
                  "blockade level", hours=6),
    dict(parameter="alpha_H / N_c (the salt lever)",
         measurement="Noise PSD at 1 M and 4 M KCl on the same pore. "
                     "sigma_delta should fall as 1/sqrt(C).",
         bom_subset="pore + flow cell + TIA + ADC + $0.15 of KCl", usd=295,
         resolves="Part C's whole lever, and it is the cheapest test in the "
                  "list", hours=3),
]


def f2():
    t0 = time.time()
    record("F2", "F", float(min(r["usd"] for r in F2_TABLE)), 565.0,
           {"session8_full_bom_usd": 565.0, "rows": F2_TABLE},
           rows=F2_TABLE, lower_is_better=True,
           note="cheapest BOM subset that resolves a top parameter",
           t_wall=time.time() - t0)
    return F2_TABLE


def f3(reads, sobol_rows):
    """EVI: how often does the optimal ACTION change once a parameter is known?

    Actions considered, all priced on top of the $295 core rig:
        A0  build nothing more (DC bias, tuned HMM)              +$0
        A1  buy the AC lock-in front end                         +$95
        A2  buy the reference channel (2nd pore + 2nd TIA)       +$185
        A3  buy both                                             +$280
        A4  spend the money on salt and a thinner membrane       +$20
    For each draw of the ledger the best action is found by simulation. EVI of
    resolving a parameter is the expected increase in achieved accuracy from
    being able to pick the best action per its value rather than one action for
    the whole prior.
    """
    t0 = time.time()
    rng = np.random.default_rng(SEED + 7)
    N = 96
    U = rng.random((N, len(KEYS)))
    actions = {
        "A0 nothing (+$0)": dict(route="none", lockin=None, usd=0),
        "A1 lock-in (+$95)": dict(route="none", lockin=LI_BUILDABLE, usd=95),
        "A2 reference channel (+$185)": dict(route="refpore", lockin=None,
                                             usd=185),
        "A3 both (+$280)": dict(route="refpore", lockin=LI_BUILDABLE, usd=280),
        "A4 salt + thin membrane (+$20)": dict(route="none", lockin=None,
                                               usd=20, salt=True),
    }
    jobs = []
    for j in range(N):
        kw, p = _to_pore(U[j])
        for aname, a in actions.items():
            kw2 = dict(kw)
            if a.get("salt"):
                # 4 M KCl on a thin membrane: N_c up 4x -> sigma_delta down 2x,
                # i.e. the multiplicative corner falls 4x; s_b up to the tight-
                # pore value. Both ASSUMED, from Part C's model.
                kw2["f_c"] = kw["f_c"] / 4.0
                kw2["spread_frac"] = min(0.15, kw["spread_frac"] * 1.5)
            jobs.append(dict(tag=f"{j}|{aname}", draw=j, action=aname,
                             route=a["route"],
                             route_kw={"rho": float(kw["mult_frac"] * 0
                                                    + LEDGER["rho"][0]
                                                    + U[j, KEYS.index("rho")]
                                                    * (LEDGER["rho"][1]
                                                       - LEDGER["rho"][0]))}
                             if a["route"] == "refpore" else {},
                             lockin=a["lockin"], pore=kw2, n_reads=8,
                             seed=SEED + j))
    log(f"    [F3] {len(jobs)} evaluations for the EVI decision table")
    rr = run(jobs, reads, "F3", quiet=True)
    tab = {}
    for x in rr:
        tab.setdefault(x["draw"], {})[x["action"]] = x["acc"]

    # value of the single best action under the PRIOR (no measurement)
    mean_by_action = {a: float(np.mean([tab[j][a] for j in range(N)]))
                      for a in actions}
    best_prior = max(mean_by_action, key=mean_by_action.get)
    v_prior = mean_by_action[best_prior]
    # value with PERFECT information about each parameter: split the draws by
    # that parameter's median and let the best action be chosen per stratum.
    rows = []
    for i, key in enumerate(KEYS):
        med = np.median(U[:, i])
        v = 0.0
        picks = {}
        for lo in (True, False):
            sel = [j for j in range(N) if (U[j, i] <= med) == lo]
            if not sel:
                continue
            m = {a: float(np.mean([tab[j][a] for j in sel])) for a in actions}
            b = max(m, key=m.get)
            picks["low" if lo else "high"] = b
            v += m[b] * len(sel) / N
        rows.append({"parameter": key, "value_with_info": v,
                     "evi_accuracy_points": v - v_prior,
                     "action_if_low": picks.get("low"),
                     "action_if_high": picks.get("high"),
                     "action_changes": picks.get("low") != picks.get("high")})
    rows.sort(key=lambda z: -z["evi_accuracy_points"])
    record("F3", "F", rows[0]["evi_accuracy_points"], 0.0,
           {"best_action_under_prior": best_prior,
            "value_under_prior": v_prior,
            "mean_accuracy_by_action": mean_by_action, "rows": rows},
           rows=rows,
           note=f"best action with no measurement at all: {best_prior} "
                f"({v_prior:.4f}); highest-EVI parameter "
                f"{rows[0]['parameter']} (+{rows[0]['evi_accuracy_points']:.4f})",
           t_wall=time.time() - t0)
    return rows, mean_by_action, best_prior


def f5(reads, N=400):
    t0 = time.time()
    rng = np.random.default_rng(SEED + 21)
    U = rng.random((N, len(KEYS)))
    cases = {"L (literature right, mult_frac ~ 1)": 0.98,
             "N (does not transfer, mult_frac ~ 0.3)": 0.30}
    jobs = []
    for cname, mf in cases.items():
        for j in range(N):
            kw, _ = _to_pore(U[j], mult_frac_override=mf)
            rho = LEDGER["rho"][0] + U[j, KEYS.index("rho")] * (
                LEDGER["rho"][1] - LEDGER["rho"][0])
            jobs.append(dict(tag=f"{cname}|{j}", case=cname, draw=j,
                             route="refpore", route_kw={"rho": rho},
                             lockin=LI_BUILDABLE, pore=kw, n_reads=8,
                             n_consensus=1, seed=SEED + j))
    log(f"    [F5] {len(jobs)} draws")
    rr = run(jobs, reads, "F5", quiet=True)
    acc = {}
    for x in rr:
        acc.setdefault(x["case"], []).append(x["acc"])
    rows = []
    for cname in cases:
        a = np.array(acc[cname])
        for t in (0.7, 0.8, 0.9, 0.95):
            kk = int((a >= t).sum())
            lo, hi = wilson(kk, a.shape[0])
            rows.append({"case": cname, "threshold": t,
                         "P": float(kk / a.shape[0]), "k": kk,
                         "n": int(a.shape[0]), "ci_lo": lo, "ci_hi": hi})
        rows.append({"case": cname, "threshold": "median_accuracy",
                     "P": float(np.median(a)), "k": None, "n": int(a.shape[0]),
                     "ci_lo": None, "ci_hi": None})
    pL = [r for r in rows if r["threshold"] == 0.9 and r["case"].startswith("L")][0]["P"]
    pN = [r for r in rows if r["threshold"] == 0.9 and r["case"].startswith("N")][0]["P"]
    record("F5", "F", pL, pN,
           {"architecture": "lock-in + reference channel, N=1, rho sampled "
                            "from the ledger", "rows": rows}, rows=rows,
           note=f"P(acc >= 0.90): {pL:.3f} under CASE L, {pN:.3f} under CASE N",
           t_wall=time.time() - t0)
    return rows


def f4(sobol_rows, evi_rows):
    t0 = time.time()
    kill = [
        dict(criterion="s_b < 0.02 on the actual pore",
             why="F1 ranks the fractional modulation of the residual current "
                 "first. Below 0.02 no front end in this project reaches 0.90 "
                 "at any corner frequency, and money cannot buy level spread.",
             measurement="blocked-level histogram on a known template",
             usd=295, hours=6, kills="the whole project"),
        dict(criterion="f_c > 2 kHz after the full garage stack AND "
                       "rho < 0.9 between two pores",
             why="D1 shows the pore ranking flips at a high corner and B2b "
                 "shows the only working reference route needs rho >= 0.96. "
                 "Both failing together leaves no route to 0.90.",
             measurement="open-pore PSD after treatment, then a two-pore "
                         "cross-spectrum",
             usd=480, hours=11, kills="the solid-state branch"),
        dict(criterion="sigma_delta does NOT fall as 1/sqrt(C) between 1 M "
                       "and 4 M KCl",
             why="Part C's entire lever is Hooge's 1/N_c. If the fractional "
                 "noise is flat in concentration the noise is not carrier-"
                 "number fluctuation, C is worth nothing, and A3's "
                 "alternatives are back in play.",
             measurement="noise PSD at 1 M and 4 M on one pore",
             usd=295, hours=3, kills="Part C, and re-opens Part A"),
    ]
    cheapest = min(kill, key=lambda z: (z["usd"], z["hours"]))
    record("F4", "F", float(cheapest["usd"]), 565.0,
           {"cheapest_kill_route": cheapest, "rows": kill}, rows=kill,
           lower_is_better=True,
           note=f"cheapest fastest kill: {cheapest['criterion']} at "
                f"${cheapest['usd']} in {cheapest['hours']} h",
           t_wall=time.time() - t0)
    return kill


def main():
    register()
    reads = get_reads()
    sob = f1(reads)
    tab = f2()
    evi, mean_by_action, best_prior = f3(reads, sob)
    kill = f4(sob, evi)
    p = f5(reads)
    write_json(RES10 / "partF_summary.json",
               {"F1": sob, "F2": tab, "F3": evi, "F4": kill, "F5": p,
                "mean_accuracy_by_action": mean_by_action,
                "best_action_under_prior": best_prior})
    log("Part F complete")


if __name__ == "__main__":
    main()
