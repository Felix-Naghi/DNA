"""PART B -- RATIOMETRIC DETECTION.

Run FIRST, per the brief. Every gate in this file is pre-registered by
`register()` before `main()` runs a single job.

=============================================================================
B1. THE ALGEBRA
=============================================================================
Write the measured current with a molecule threaded as

    I(t) = ( I_dc + s(t) ) * ( 1 + d(t) ) + n(t)                        (1)

and a reference channel that sees the same fluctuation as

    R(t) = I_dc * ( 1 + d_r(t) ) + n_r(t),   d_r = rho*d + sqrt(1-rho^2)*d_i
                                                                        (2)
Form the ratio r = I/R.

CASE 1 -- PERFECT REFERENCE (rho = 1, n_r = 0):

    r = ( I_dc + s )( 1 + d ) / ( I_dc ( 1 + d ) ) = 1 + s/I_dc         (3)

  d cancels EXACTLY -- to ALL orders, not to first order. This is the whole
  claim, and it is why multiplicative noise is a different case rather than a
  worse one: an additive noise term cannot be divided out of (1) because it
  does not multiply the signal, whereas d does and therefore appears in the
  numerator and denominator identically. Note in particular that the CROSS
  TERM s(t)*d(t) -- the only genuinely non-additive part of the noise -- also
  cancels exactly. Verified numerically in B1a.

CASE 2 -- IMPERFECT REFERENCE. Expand to second order with e = d - d_r:

    r = (1 + s/I_dc)(1 + d)(1 + d_r)^-1 + n/R - (I_dc+s) (1+d) n_r / R^2
      = (1 + s/I_dc) [ 1 + e - e*d_r + O(e d_r^2) ]
        + n/I_dc (1 - d_r) - n_r/I_dc (1 + s/I_dc)(1 + e) + ...          (4)

  Reading (4) term by term -- this is the honest list of where it fails:

   (i)   (1 + s/I_dc) * e            THE FIRST-ORDER RESIDUAL. var = 2(1-rho)
                                     var_d for a correlated reference. This is
                                     the dominant failure and it is linear in
                                     the reference's imperfection, not
                                     quadratic. Ratiometric detection does NOT
                                     get second-order suppression of a bad
                                     reference.
   (ii)  -(1 + s/I_dc) * e * d_r     SECOND ORDER. rms ~ sigma_e*sigma_d, i.e.
                                     ~1e-4 of the signal at the session-8 spec.
                                     Genuinely negligible.
   (iii) n/I_dc                      the measurement channel's own ADDITIVE
                                     noise. UNTOUCHED by the ratio. Ratiometric
                                     detection does nothing to additive noise,
                                     exactly as lock-in does nothing to
                                     multiplicative noise. The two are duals.
   (iv)  -n_r/I_dc                   the REFERENCE channel's additive noise,
                                     added in full. A reference route pays for
                                     its own noise floor. This is why a route
                                     that averages the reference over a long
                                     window (interp, intref) is cheap in noise
                                     but poor in bandwidth, and a route that
                                     tracks at full bandwidth (refpore) pays
                                     sqrt(2) on the white floor.
   (v)   s*d_r/I_dc * (n_r term)     third order, ignored.

  Where the cancellation fails, stated in one line: the ratio removes exactly
  the part of d that the reference SEES -- in correlation and in bandwidth --
  and nothing else. Everything additive survives untouched.

=============================================================================
B2. THE FOUR ROUTES, AND WHAT EACH ONE CAN PHYSICALLY SEE
=============================================================================
(a) interpolated baseline    -- open-pore flanks, a scalar before and after.
                                Sees d only at frequencies below 1/T_event.
                                FREE.
(b) reference pore           -- full bandwidth, correlation rho unmeasured.
                                $185 and a second pore on one membrane.
(c) two-frequency            -- one front end, two carriers.
(d) internal reference blocks-- designed templates only; samples d at
                                v/(l_pay+l_ref) Hz. Costs read length.
(e) self-normalisation       -- running window on the trace itself. FREE, and
                                the direct test of whether report9's ADDITIVE
                                baseline negative carries over.

A PREDICTION IS RECORDED FOR EACH BEFORE THE RUN, in `register()`, because the
in-band 1/f power is spread evenly per octave: a reference that only sees d
below f_ref removes ln(f_ref/f_lo)/ln(f_hi/f_lo) of the flicker VARIANCE. At
the session-8 spec f_lo = 5 Hz, f_hi = 8 kHz, so the whole band is 7.4 nepers
wide and a reference good to 50 Hz removes only 31 % of the power, i.e. 17 %
of the amplitude. Routes (a) and (d) are therefore predicted to be weak and
route (b) strong -- and route (e) is predicted to LOSE, because its window mean
contains signal.
"""
from __future__ import annotations

import time
from dataclasses import replace

import numpy as np

from src.s10.common10 import (PLOTS10, RES10, SEED, log, marks, prereg, record,
                              write_json)
from src.s10.mchannel import MPore, selfcheck
from src.s10.runner import get_reads, run

# ---------------------------------------------------------------------------
# THE OPERATING POINT. Session 8's Part F spec (S1) with the corner moved to
# the untreated-SiN value, which is the regime the brief asks about. Every
# pore number here is ASSUMED, carried from session 8 D4 unchanged.
# ---------------------------------------------------------------------------
SPEC = dict(i_open=1500.0, blockade=0.10, spread_frac=0.030, i_white=0.060,
            f_c=5.0e3, alpha=1.0, v_bases=1.0e3, f_sample=16.0e3,
            dwell_cv=0.75, motion="braked", nc_block_exp=0.0)

LI_BUILDABLE = dict(c_mem=2.0e-12, ff_null_db=26.0, v_pk=0.2, r_series=20.0e3,
                    c_in=30.0e-12, e_n=3.0e-9, phase_jitter=1.0e-4,
                    am_noise=1.0e-5, adc_bits=24.0, i_max_tia=1.0e-6,
                    f_mod=32.0e3)

N_GATE = 96     # reads for gate experiments
N_SWEEP = 48    # reads for sweeps

MARKS = marks(
    mult_frac="ASSUMED (swept 0-1; the literature argues for 1.0)",
    f_c="ASSUMED (session 8 D4, untreated SiN)",
    i_open="ASSUMED (session 8 D4)",
    blockade="ASSUMED -- NEW THIS SESSION, session 8 never represented it",
    spread_frac="ASSUMED (session 8 D4)",
    i_white="ASSUMED (session 8 D4)",
    nc_block_exp="ASSUMED (A1; 0 / 0.5 / 1 all carried)",
    rho_reference="ASSUMED (swept 0-0.999; unmeasured, report9 falsification #3)",
    decoder="SIMULATED (session 8 tuned HMM, imported unchanged)",
    accuracy="SIMULATED (end-to-end simulate-and-decode, no surrogate)",
)


def sp(**kw):
    d = dict(SPEC)
    d.update(kw)
    return d


# ---------------------------------------------------------------------------
# PRE-REGISTRATION. Runs before any job.
# ---------------------------------------------------------------------------
def register():
    prereg("B0", ("ge", 1.0), "Machinery self-check.",
           "Every invariant in mchannel.selfcheck passes; if not, no Part B "
           "number means anything.", MARKS)
    prereg("B1a", ("le", 1.10),
           "With a PERFECT simultaneous reference the ratio cancels delta to "
           "all orders, so the residual noise falls to the pure ADDITIVE "
           "floor and no further.",
           "metric = residual_sd(oracle ref) / analytic additive floor, at "
           "mult_frac=1. Predict 1.00 +- 0.10. Control = the same ratio with "
           "no reference, which must be >> 1.", MARKS)
    prereg("B1b", ("none", None),
           "The first-order residual scales as sqrt(2(1-rho)) and the second-"
           "order term is negligible.",
           "measured residual noise vs rho must follow "
           "sqrt(add^2 + 2(1-rho) mult^2) within 10%.", MARKS)
    prereg("B2a", ("none", None),
           "Interpolated baseline (FREE) sees delta only below 1/T_event.",
           "PREDICTED WEAK: removes <15% of flicker amplitude, so accuracy "
           "gain over 'none' < 0.05.", MARKS)
    prereg("B2b", ("none", None),
           "Reference pore: full bandwidth, correlation rho unmeasured.",
           "PREDICTED STRONG but rho-limited; report the rho required for "
           "0.90.", MARKS)
    prereg("B2c", ("none", None),
           "Two-frequency ratiometric. For an OHMIC pore both carriers see the "
           "same conductance, so the k-mer signal cancels with the noise.",
           "PREDICTED DEAD at s_share=1: accuracy collapses to chance. Only "
           "useful if the second carrier sees delta but not the signal.",
           MARKS)
    prereg("B2d", ("none", None),
           "Internal reference blocks in a DESIGNED template sample delta at "
           "v/(l_pay+l_ref) Hz.",
           "PREDICTED MODERATE: removes ln(f_ref/f_lo)/ln(f_hi/f_lo) of the "
           "flicker power; price the read-length cost.", MARKS)
    prereg("B2e", ("none", None),
           "Self-normalisation by a running window is FREE but its window mean "
           "contains signal. This is the direct test of whether report9's "
           "ADDITIVE baseline negative carries over to a MULTIPLICATIVE "
           "normalisation.",
           "PREDICTED TO LOSE at every window length; if it wins anywhere, "
           "report9's negative does NOT carry over.", MARKS)
    prereg("B2f", ("none", None),
           "Head-to-head control: DIVIDING by a reference vs SUBTRACTING the "
           "same reference, at identical rho. If delta is small these must be "
           "nearly identical, and claiming ratiometric novelty over report9's "
           "differential subtraction would then be unfounded.",
           "PREDICTED near-identical (|delta acc| < 0.02) at the spec, because "
           "sigma_delta ~ 0.008.", MARKS)
    prereg("B3", ("ge", 0.90),
           "THE HEADLINE GATE. A BUILDABLE ratiometric route reaches >= 0.90 "
           "base accuracy at f_c = 5 kHz with mult_frac = 1.0 -- i.e. in "
           "exactly the regime the literature says we are in.",
           "metric = best accuracy over buildable routes (oracle EXCLUDED) at "
           "that point. Control = the 'none' route at the same point.", MARKS)
    prereg("B4", ("ge", 0.90),
           "THE COMBINATION. Lock-in suppresses additive noise, ratiometric "
           "suppresses multiplicative noise. Together the architecture should "
           "be IMMUNE to mult_frac.",
           "metric = the WORST accuracy anywhere on mult_frac in [0,1] for the "
           "best combined arm. >= 0.90 everywhere means the unmeasured "
           "parameter stops mattering. Control = worst accuracy of the best "
           "single-mechanism arm over the same range.", MARKS)
    prereg("B5a", ("gt_control", 0.0),
           "Breakthrough verification on 3 FRESH seeds, with the seed verified "
           "to actually change the realisation (report9 found this silently "
           "failing).",
           "three metrics must NOT be bit-identical, and their mean must clear "
           "the original gate.", MARKS)
    prereg("B5b", ("none", None),
           "Local log-space refinement around the winning point.",
           "refined metric reported; a refinement that finds nothing better is "
           "reported as such.", MARKS)
    prereg("B5c", ("none", None),
           "One-at-a-time robustness at +-50% on every front-end parameter.",
           "metric = WORST accuracy anywhere in the sweep.", MARKS)
    prereg("B5d", ("lt_control", 0.05),
           "TRUE ABLATION: remove the ratiometric reference and nothing else. "
           "No non-ablated arm is left in the comparison.",
           "ablated accuracy must fall back to the 'none' control.", MARKS)


# ---------------------------------------------------------------------------
def b0():
    t0 = time.time()
    sc = selfcheck()
    record("B0", "B", 1.0 if sc["ALL_PASS"] else 0.0, 1.0, sc,
           note="multiplicative-channel invariants", t_wall=time.time() - t0)
    return sc


def b1a(reads):
    """Numeric verification of (3): oracle reference -> additive floor."""
    t0 = time.time()
    rows = []
    for m in (0.25, 0.5, 1.0):
        pore = MPore(**sp(mult_frac=m))
        f_lo, f_hi = pore.band(200)
        add_floor = float(np.sqrt(pore.add_psd().var_in_band(f_lo, f_hi)))
        jobs = [dict(tag=f"m{m}|{r}", route=r, pore=sp(mult_frac=m),
                     n_reads=N_SWEEP, seed=SEED)
                for r in ("none", "oracle")]
        rr = run(jobs, reads, f"B1a m={m}", quiet=True)
        d = {x["route"]: x for x in rr}
        rows.append({
            "mult_frac": m, "add_floor_pA": add_floor,
            "resid_none_pA": d["none"]["resid_sd_pA"],
            "resid_oracle_pA": d["oracle"]["resid_sd_pA"],
            "ratio_oracle_to_floor": d["oracle"]["resid_sd_pA"] / add_floor,
            "ratio_none_to_floor": d["none"]["resid_sd_pA"] / add_floor,
            "acc_none": d["none"]["acc"], "acc_oracle": d["oracle"]["acc"],
            "ctrl_none": d["none"]["acc_shuffled_control"]})
    metric = float(np.max([r["ratio_oracle_to_floor"] for r in rows]))
    control = float(np.min([r["ratio_none_to_floor"] for r in rows]))
    record("B1a", "B", metric, control, {"rows": rows}, rows=rows,
           lower_is_better=True,
           note="worst-case oracle residual / analytic additive floor",
           t_wall=time.time() - t0)
    return rows


def b1b(reads):
    """Residual vs rho: check the first-order scaling of (4)(i)."""
    t0 = time.time()
    pore = MPore(**sp(mult_frac=1.0))
    f_lo, f_hi = pore.band(200)
    add = float(np.sqrt(pore.add_psd().var_in_band(f_lo, f_hi)))
    from src.s10.mchannel import pink_var_in_band
    mult = float(pore.i_dc() * pore.delta_gain_blocked()
                 * np.sqrt(pink_var_in_band(pore.delta_coeff(), pore.alpha,
                                            f_lo, f_hi)))
    rhos = [0.0, 0.5, 0.8, 0.9, 0.95, 0.98, 0.99, 0.999]
    jobs = [dict(tag=f"rho{r}", route="refpore", route_kw={"rho": r},
                 pore=sp(mult_frac=1.0), n_reads=N_SWEEP, seed=SEED)
            for r in rhos]
    rr = {x["route_kw"]["rho"]: x for x in run(jobs, reads, "B1b", quiet=True)}
    rows = []
    for r in rhos:
        # predicted: measurement additive + reference additive + 2(1-rho) mult
        pred = float(np.sqrt(2 * add ** 2 + 2 * (1 - r) * mult ** 2))
        rows.append({"rho": r, "resid_pA": rr[r]["resid_sd_pA"],
                     "predicted_pA": pred,
                     "ratio": rr[r]["resid_sd_pA"] / pred,
                     "acc": rr[r]["acc"]})
    err = float(np.max([abs(x["ratio"] - 1) for x in rows]))
    record("B1b", "B", err, 0.0,
           {"add_pA": add, "mult_pA": mult, "rows": rows}, rows=rows,
           note="max fractional error of the first-order residual model",
           lower_is_better=True, t_wall=time.time() - t0)
    return rows


def b2a(reads):
    """(a) interpolated baseline -- FREE."""
    t0 = time.time()
    jobs = []
    for fl in (0.25, 0.5, 1.0, 2.0):
        for af in (0.1, 0.25, 0.5, 1.0):
            jobs.append(dict(tag=f"fl{fl}|af{af}", route="interp",
                             route_kw={"avg_frac": af}, flank=fl, avg=af,
                             pore=sp(mult_frac=1.0), n_reads=N_SWEEP,
                             seed=SEED))
    jobs.append(dict(tag="none", route="none", pore=sp(mult_frac=1.0),
                     n_reads=N_SWEEP, seed=SEED, flank=0.0, avg=0.0))
    rr = run(jobs, reads, "B2a", quiet=True)
    base = [x for x in rr if x["route"] == "none"][0]
    rows = sorted([{"flank_frac": x.get("flank"), "avg_frac": x.get("avg"),
                    "acc": x["acc"], "sem": x["acc_sem"],
                    "resid_pA": x["resid_sd_pA"],
                    "gain_over_none": x["acc"] - base["acc"]}
                   for x in rr if x["route"] == "interp"],
                  key=lambda z: -z["acc"])
    metric = rows[0]["acc"]
    record("B2a", "B", metric, base["acc"], {"none": base["acc"], "rows": rows},
           rows=rows, note="best interpolated-baseline accuracy at m=1",
           t_wall=time.time() - t0)
    return rows, base["acc"]


def b2b(reads):
    """(b) reference pore -- sweep rho, report the rho required for 0.90."""
    t0 = time.time()
    rhos = [0.0, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.98, 0.99, 0.995, 0.999]
    jobs = [dict(tag=f"rho{r}", route="refpore", route_kw={"rho": r},
                 pore=sp(mult_frac=1.0), n_reads=N_SWEEP, seed=SEED)
            for r in rhos]
    jobs.append(dict(tag="none", route="none", pore=sp(mult_frac=1.0),
                     n_reads=N_SWEEP, seed=SEED))
    rr = run(jobs, reads, "B2b", quiet=True)
    base = [x for x in rr if x["route"] == "none"][0]
    rows = sorted([{"rho": x["route_kw"]["rho"], "acc": x["acc"],
                    "sem": x["acc_sem"], "resid_pA": x["resid_sd_pA"],
                    "ctrl": x["acc_shuffled_control"]}
                   for x in rr if x["route"] == "refpore"],
                  key=lambda z: z["rho"])
    req = None
    for i in range(1, len(rows)):
        if rows[i]["acc"] >= 0.90 and rows[i - 1]["acc"] < 0.90:
            a0, a1 = rows[i - 1]["acc"], rows[i]["acc"]
            r0, r1 = rows[i - 1]["rho"], rows[i]["rho"]
            req = r0 + (0.90 - a0) / max(a1 - a0, 1e-9) * (r1 - r0)
            break
    metric = float(max(x["acc"] for x in rows))
    record("B2b", "B", metric, base["acc"],
           {"rho_required_for_0.90": req, "none": base["acc"], "rows": rows},
           rows=rows,
           note=f"best refpore accuracy; rho required for 0.90 = {req}",
           t_wall=time.time() - t0)
    return rows, req, base["acc"]


def b2c(reads):
    """(c) two-frequency -- the ohmic-pore case must be dead."""
    t0 = time.time()
    jobs = []
    for kappa in (0.0, 0.5, 0.9, 1.0):
        for ss in (0.0, 0.1, 0.5, 1.0):
            jobs.append(dict(tag=f"k{kappa}|s{ss}", route="twofreq",
                             route_kw={"kappa": kappa, "s_share": ss},
                             kappa=kappa, s_share=ss, pore=sp(mult_frac=1.0),
                             n_reads=N_SWEEP, seed=SEED))
    jobs.append(dict(tag="none", route="none", pore=sp(mult_frac=1.0),
                     n_reads=N_SWEEP, seed=SEED, kappa=-1, s_share=-1))
    rr = run(jobs, reads, "B2c", quiet=True)
    base = [x for x in rr if x["route"] == "none"][0]
    rows = sorted([{"kappa": x["kappa"], "s_share": x["s_share"],
                    "acc": x["acc"], "ctrl": x["acc_shuffled_control"]}
                   for x in rr if x["route"] == "twofreq"],
                  key=lambda z: (-z["kappa"], z["s_share"]))
    ohmic = [x for x in rows if x["kappa"] == 1.0 and x["s_share"] == 1.0][0]
    metric = float(max(x["acc"] for x in rows))
    record("B2c", "B", metric, base["acc"],
           {"ohmic_case_kappa1_sshare1": ohmic, "none": base["acc"],
            "rows": rows}, rows=rows,
           note=f"ohmic (kappa=1, s_share=1) accuracy {ohmic['acc']:.4f} vs "
                f"none {base['acc']:.4f}", t_wall=time.time() - t0)
    return rows, ohmic, base["acc"]


def b2d(reads):
    """(d) internal reference blocks -- designed templates only."""
    t0 = time.time()
    jobs = []
    for lp, lr in ((32, 4), (16, 4), (8, 4), (8, 2), (4, 2), (4, 4), (2, 2)):
        jobs.append(dict(tag=f"p{lp}r{lr}", route="intref",
                         route_kw={"l_pay": lp, "l_ref": lr},
                         l_pay=lp, l_ref=lr, pore=sp(mult_frac=1.0),
                         n_reads=N_SWEEP, seed=SEED))
    jobs.append(dict(tag="none", route="none", pore=sp(mult_frac=1.0),
                     n_reads=N_SWEEP, seed=SEED, l_pay=0, l_ref=0))
    rr = run(jobs, reads, "B2d", quiet=True)
    base = [x for x in rr if x["route"] == "none"][0]
    pore = MPore(**sp(mult_frac=1.0))
    f_lo, f_hi = pore.band(200)
    rows = []
    for x in rr:
        if x["route"] != "intref":
            continue
        lp, lr = x["l_pay"], x["l_ref"]
        f_ref = pore.v_bases / (lp + lr)
        rows.append({
            "l_pay": lp, "l_ref": lr,
            "f_ref_Hz": f_ref,
            "flicker_power_removed": float(
                min(1.0, max(0.0, np.log(max(f_ref / f_lo, 1.0))
                             / np.log(f_hi / f_lo)))),
            "read_len_multiplier": (lp + lr) / lp,
            "acc": x["acc"], "sem": x["acc_sem"],
            "acc_per_base_of_template": x["acc"] * lp / (lp + lr),
            "gain_over_none": x["acc"] - base["acc"]})
    rows.sort(key=lambda z: -z["acc"])
    metric = rows[0]["acc"]
    record("B2d", "B", metric, base["acc"], {"none": base["acc"], "rows": rows},
           rows=rows,
           note="best internal-reference accuracy; DESIGNED TEMPLATES ONLY, "
                "not available for de novo sequencing", t_wall=time.time() - t0)
    return rows, base["acc"]


def b2e(reads):
    """(e) self-normalisation -- the FREE route, predicted to lose."""
    t0 = time.time()
    wins = [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2]
    jobs = [dict(tag=f"w{w}", route="selfwin", route_kw={"win_s": w}, win=w,
                 pore=sp(mult_frac=1.0), n_reads=N_SWEEP, seed=SEED)
            for w in wins]
    jobs.append(dict(tag="none", route="none", pore=sp(mult_frac=1.0),
                     n_reads=N_SWEEP, seed=SEED, win=0.0))
    rr = run(jobs, reads, "B2e", quiet=True)
    base = [x for x in rr if x["route"] == "none"][0]
    rows = sorted([{"win_s": x["win"], "win_bases": x["win"] * 1000.0,
                    "acc": x["acc"], "sem": x["acc_sem"],
                    "resid_pA": x["resid_sd_pA"],
                    "gain_over_none": x["acc"] - base["acc"]}
                   for x in rr if x["route"] == "selfwin"],
                  key=lambda z: z["win_s"])
    metric = float(max(x["acc"] for x in rows))
    record("B2e", "B", metric, base["acc"], {"none": base["acc"], "rows": rows},
           rows=rows, note="best self-normalisation accuracy at m=1",
           t_wall=time.time() - t0)
    return rows, base["acc"]


def b2f(reads):
    """Divide vs subtract, at identical rho. The anti-novelty control."""
    t0 = time.time()
    from src.s10.mchannel import (apply_ratio, decode_read, make_reference,
                                  prepare, simulate_mult)
    from src.reg.align import error_profile
    from src.reg.levels import level_table
    from src.reg.s8_decoders2 import prep_stats
    rows = []
    lv = level_table(4, "full4", 0.55)
    for m in (0.5, 1.0):
        pore = MPore(**sp(mult_frac=m))
        for rho in (0.5, 0.9, 0.98):
            acc_d, acc_s = [], []
            rng = np.random.default_rng(SEED)
            for bases in reads[:32]:
                sim = simulate_mult(bases, pore, rng, lv)
                ref, _ = make_reference("refpore", sim, pore, rng, rho=rho)
                x_div = apply_ratio(sim, ref, pore)
                sl = slice(sim["n_fl"], sim["n_fl"] + sim["n_in"])
                x_sub = sim["trace_full"][sl] - (ref - sim["i_dc"])
                for x, acc in ((x_div, acc_d), (x_sub, acc_s)):
                    r = prepare(sim, x, pore)
                    call = decode_read(r, pore, lv, "hmm_tuned", prep_stats(r))
                    acc.append(error_profile(bases, call)["acc"])
            rows.append({"mult_frac": m, "rho": rho,
                         "acc_divide": float(np.mean(acc_d)),
                         "acc_subtract": float(np.mean(acc_s)),
                         "delta": float(np.mean(acc_d) - np.mean(acc_s))})
    metric = float(np.max([abs(r["delta"]) for r in rows]))
    record("B2f", "B", metric, 0.0, {"rows": rows}, rows=rows,
           note="max |divide - subtract| accuracy difference at equal rho",
           t_wall=time.time() - t0)
    return rows


def b3(reads, best_routes):
    """THE HEADLINE GATE, at 96 reads. Buildable routes only."""
    t0 = time.time()
    jobs = [dict(tag="none", route="none", pore=sp(mult_frac=1.0),
                 n_reads=N_GATE, seed=SEED),
            dict(tag="oracle", route="oracle", pore=sp(mult_frac=1.0),
                 n_reads=N_GATE, seed=SEED)]
    for name, kw in best_routes:
        jobs.append(dict(tag=name, route=name.split("|")[0], route_kw=kw,
                         pore=sp(mult_frac=1.0), n_reads=N_GATE, seed=SEED))
    rr = run(jobs, reads, "B3", quiet=True)
    by = {x["tag"]: x for x in rr}
    build = {k: v for k, v in by.items() if k not in ("none", "oracle")}
    best = max(build.values(), key=lambda x: x["acc"])
    rows = sorted([{"arm": k, "acc": v["acc"], "sem": v["acc_sem"],
                    "ctrl": v["acc_shuffled_control"],
                    "resid_pA": v["resid_sd_pA"],
                    "buildable": k not in ("none", "oracle")}
                   for k, v in by.items()], key=lambda z: -z["acc"])
    record("B3", "B", best["acc"], by["none"]["acc"],
           {"best_arm": best["tag"], "oracle_bound": by["oracle"]["acc"],
            "rows": rows}, rows=rows,
           note=f"best BUILDABLE route {best['tag']} at f_c=5kHz, mult_frac=1; "
                f"unbuildable oracle bound {by['oracle']['acc']:.4f}",
           t_wall=time.time() - t0)
    return rows, best


def b4(reads, ref_kw):
    """THE COMBINATION across the full mult_frac range."""
    t0 = time.time()
    mfs = [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]
    arms = {
        "none": dict(route="none", lockin=None),
        "lockin": dict(route="none", lockin=LI_BUILDABLE),
        "ratio": dict(route="refpore", route_kw=ref_kw, lockin=None),
        "lockin+ratio": dict(route="refpore", route_kw=ref_kw,
                             lockin=LI_BUILDABLE),
    }
    jobs = []
    for m in mfs:
        for a, spec in arms.items():
            jobs.append(dict(tag=f"{a}|m{m}", arm=a, mult_frac_x=m,
                             route=spec["route"],
                             route_kw=spec.get("route_kw", {}),
                             lockin=spec["lockin"], pore=sp(mult_frac=m),
                             n_reads=N_GATE, seed=SEED))
    rr = run(jobs, reads, "B4", quiet=True)
    tab = {}
    for x in rr:
        tab.setdefault(x["arm"], {})[x["mult_frac_x"]] = x["acc"]
    rows = [{"mult_frac": m, **{a: tab[a][m] for a in arms}} for m in mfs]
    worst = {a: min(tab[a].values()) for a in arms}
    best_single = max(worst["lockin"], worst["ratio"])
    record("B4", "B", worst["lockin+ratio"], best_single,
           {"worst_by_arm": worst, "rows": rows, "ref_kw": ref_kw,
            "lockin": LI_BUILDABLE}, rows=rows,
           note="worst accuracy anywhere on mult_frac in [0,1] for the "
                "combined arm; >=0.90 would mean mult_frac stops mattering",
           t_wall=time.time() - t0)
    return rows, worst


def b5(reads, best_arm_kw, gate_metric):
    """The full breakthrough protocol on whatever B3/B4 produced."""
    out = {}

    # --- B5a: three FRESH seeds, verified non-degenerate ------------------
    t0 = time.time()
    seeds = [11, 23, 47]
    jobs = [dict(tag=f"s{s}", route="refpore", route_kw=best_arm_kw,
                 pore=sp(mult_frac=1.0), n_reads=N_GATE, seed=s)
            for s in seeds]
    rr = run(jobs, reads, "B5a", quiet=True)
    ms = [x["acc"] for x in sorted(rr, key=lambda z: z["seed"])]
    identical = len(set(round(v, 12) for v in ms)) < len(ms)
    ctrl_jobs = [dict(tag=f"n{s}", route="none", pore=sp(mult_frac=1.0),
                      n_reads=N_GATE, seed=s) for s in seeds]
    cr = [x["acc"] for x in run(ctrl_jobs, reads, "B5a-c", quiet=True)]
    record("B5a", "B", float(np.mean(ms)), float(np.mean(cr)),
           {"seeds": seeds, "metrics": ms, "controls": cr,
            "metrics_bit_identical": identical,
            "reseeding_reached_the_jobs": not identical,
            "original_gate_metric": gate_metric}, rows=None,
           note=f"metrics {['%.4f' % v for v in ms]}; identical={identical}",
           t_wall=time.time() - t0)
    out["b5a"] = {"metrics": ms, "identical": identical}

    # --- B5b: local log-space refinement ---------------------------------
    t0 = time.time()
    rho0 = best_arm_kw["rho"]
    grid = sorted(set([float(np.clip(1 - (1 - rho0) * f, 0.0, 0.9995))
                       for f in (0.25, 0.5, 1.0, 2.0, 4.0)]))
    jobs = [dict(tag=f"r{r}", route="refpore", route_kw={"rho": r},
                 pore=sp(mult_frac=1.0), n_reads=N_GATE, seed=SEED)
            for r in grid]
    rr = sorted(run(jobs, reads, "B5b", quiet=True),
                key=lambda z: -z["acc"])
    rows = [{"rho": x["route_kw"]["rho"], "acc": x["acc"]} for x in rr]
    record("B5b", "B", rr[0]["acc"], gate_metric, {"rows": rows}, rows=rows,
           note=f"log-space refinement around rho={rho0}",
           t_wall=time.time() - t0)
    out["b5b"] = rows

    # --- B5c: OAT robustness at +-50% ------------------------------------
    t0 = time.time()
    jobs, keys = [], []
    for k in ("i_white", "f_c", "spread_frac", "i_open", "blockade",
              "dwell_cv", "v_bases"):
        for f in (0.5, 1.5):
            pk = sp(mult_frac=1.0)
            pk[k] = pk[k] * f
            jobs.append(dict(tag=f"{k}x{f}", oat_key=k, oat_f=f,
                             route="refpore", route_kw=best_arm_kw, pore=pk,
                             n_reads=N_SWEEP, seed=SEED))
            keys.append(k)
    jobs.append(dict(tag="nominal", oat_key="nominal", oat_f=1.0,
                     route="refpore", route_kw=best_arm_kw,
                     pore=sp(mult_frac=1.0), n_reads=N_SWEEP, seed=SEED))
    rr = run(jobs, reads, "B5c", quiet=True)
    nom = [x for x in rr if x["oat_key"] == "nominal"][0]["acc"]
    rows = sorted([{"param": x["oat_key"], "factor": x["oat_f"],
                    "acc": x["acc"], "delta": x["acc"] - nom}
                   for x in rr if x["oat_key"] != "nominal"],
                  key=lambda z: z["acc"])
    record("B5c", "B", rows[0]["acc"], nom,
           {"nominal": nom, "rows": rows}, rows=rows,
           note="worst accuracy anywhere in the +-50% OAT sweep",
           t_wall=time.time() - t0)
    out["b5c"] = rows

    # --- B5d: TRUE ablation ----------------------------------------------
    t0 = time.time()
    jobs = [dict(tag="live", route="refpore", route_kw=best_arm_kw,
                 pore=sp(mult_frac=1.0), n_reads=N_GATE, seed=SEED),
            dict(tag="ablated", route="none", pore=sp(mult_frac=1.0),
                 n_reads=N_GATE, seed=SEED)]
    rr = {x["tag"]: x for x in run(jobs, reads, "B5d", quiet=True)}
    record("B5d", "B", rr["ablated"]["acc"], rr["live"]["acc"],
           {"live": rr["live"]["acc"], "ablated": rr["ablated"]["acc"],
            "note": "the ONLY difference between the two arms is the presence "
                    "of the reference channel; no other mechanism is in "
                    "either arm"},
           note=f"live {rr['live']['acc']:.4f} -> ablated "
                f"{rr['ablated']['acc']:.4f}", lower_is_better=True,
           t_wall=time.time() - t0)
    out["b5d"] = {"live": rr["live"]["acc"], "ablated": rr["ablated"]["acc"]}
    return out


# ---------------------------------------------------------------------------
def main():
    register()
    reads = get_reads()
    log(f"Part B: {len(reads)} molecules, {len(reads[0])} bases each")
    sc = b0()
    if not sc["ALL_PASS"]:
        raise SystemExit("mchannel selfcheck FAILED -- aborting before science")

    res = {}
    res["B1a"] = b1a(reads)
    res["B1b"] = b1b(reads)
    res["B2a"] = b2a(reads)
    b2b_rows, rho_req, none_acc = b2b(reads)
    res["B2b"] = {"rows": b2b_rows, "rho_required": rho_req}
    res["B2c"] = b2c(reads)
    res["B2d"] = b2d(reads)
    res["B2e"] = b2e(reads)
    res["B2f"] = b2f(reads)

    # the best BUILDABLE candidates found by B2, carried into the gate
    best_rho = max(b2b_rows, key=lambda z: z["acc"])["rho"]
    cand = [("refpore|rho0.9", {"rho": 0.9}),
            ("refpore|rho0.98", {"rho": 0.98}),
            (f"refpore|rho{best_rho}", {"rho": best_rho}),
            ("intref|8-4", {"l_pay": 8, "l_ref": 4}),
            ("interp|af0.25", {"avg_frac": 0.25})]
    seen, cand2 = set(), []
    for n, k in cand:
        if n in seen:
            continue
        seen.add(n)
        cand2.append((n, k))
    b3_rows, b3_best = b3(reads, cand2)
    res["B3"] = b3_rows

    ref_kw = {"rho": 0.98}
    res["B4"] = b4(reads, ref_kw)
    res["B5"] = b5(reads, ref_kw, b3_best["acc"])

    write_json(RES10 / "partB_summary.json", res)
    log("Part B complete")
    return res


if __name__ == "__main__":
    main()
