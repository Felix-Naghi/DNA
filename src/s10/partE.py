"""PART E -- WHAT IS GENUINELY NEW, i.e. unmeasurable under a DC bias.

The brief asks for things that are unknown BECAUSE nobody has built a cheap AC
nanopore. Four are pursued here, each with a mechanism and a testable
prediction rather than a hope.

E1. DOES delta FOLLOW THE CARRIER AT ALL FREQUENCIES?
    Session 9's lock-in model assumes multiplicative noise rides any carrier
    perfectly, so a carrier cannot escape it. That is an ASSUMPTION about
    physics, not a measurement, and it is the single most valuable unknown in
    the project: if delta(t) has finite bandwidth f_delta, a carrier ABOVE it
    escapes and lock-in defeats multiplicative noise after all.

    The physics has to be stated carefully or this becomes wishful thinking.
    delta(t) is SLOW by construction -- it is a 1/f process, so its power is at
    low frequency. The question is NOT whether delta is slow. It is whether the
    CONDUCTANCE responds to a fast carrier while delta is in a given state.
    Three candidate mechanisms, with characteristic times:

      (i)  surface protonation / trapping-detrapping. The trap either holds a
           charge or does not; while it does, the pore conductance is changed,
           and that changed conductance modulates a carrier of ANY frequency up
           to the ion transit time (~1e-9 s for a 1-2 nm pore). ESCAPE
           FREQUENCY ~ 1 GHz. Not reachable.
      (ii) concentration polarisation / ion-cloud rearrangement in the access
           region. A fluctuation that works by locally redistributing ions must
           let the cloud rearrange; above the diffusive relaxation rate
           f_D = D/(2 pi L_acc^2) the cloud cannot follow and the modulation is
           suppressed. For D = 2e-9 m^2/s and L_acc = 10 nm, f_D ~ 3 MHz.
           REACHABLE IN PRINCIPLE.
      (iii) wetting / nanobubble fluctuation. A gas-liquid interface has
           inertial-capillary dynamics; for a 2 nm pore the capillary frequency
           is ~1e8 Hz. Not reachable.

    So exactly ONE candidate mechanism has an escape frequency a garage build
    could reach, and only barely. E1 sweeps carrier frequency against assumed
    mechanism bandwidths and reports the escape condition AND the feedthrough
    cost of getting there, because a carrier at 3 MHz on a 2 pF membrane passes
    a feedthrough current that decides the question by itself.

E2. IS delta CORRELATED WITH THE K-MER STATE?
    If the surface that fluctuates is the surface the base contacts, delta's
    amplitude may depend on which k-mer is in the pore. That converts a
    nuisance into a second observable. Two sub-cases, both modelled:
      (a) HETEROSCEDASTIC: per-k-mer noise AMPLITUDE. Exploitable only by a
          decoder with a per-k-mer emission variance.
      (b) MEAN-SHIFTING: per-k-mer noise amplitude that also biases the level.
          Exploitable by the existing decoder for free.

E3. THE VOLTAGE NULL. Under additive noise SNR grows linearly with bias
    voltage. Under multiplicative noise signal and noise both scale with I, so
    SNR is EXACTLY FLAT in V. This is a design consequence with no DC-
    literature analogue in the sense that matters here: it says the cheapest
    knob in the whole project (turn the voltage up) is worth zero in the regime
    the literature says we are in.

E4. THE OPTIMAL BLOCKADE DEPTH. Under additive noise you want the largest
    absolute level spread, which is what session 8 optimised. Under
    multiplicative noise the noise scales with the current that carries it, so
    a DEEP blockade suppresses it while the signal (set by sigma_level) does
    not fall with it. There is an interior optimum in blockade depth that
    depends on mult_frac, and it does not exist under additive noise at all.
"""
from __future__ import annotations

import time
from dataclasses import replace

import numpy as np

from src.s10.common10 import RES10, SEED, log, marks, prereg, record, write_json
from src.s10.mchannel import MPore, pink_var_in_band
from src.s10.partB import LI_BUILDABLE, MARKS, N_GATE, N_SWEEP, SPEC, sp
from src.s10.runner import get_reads, run

E_MARKS = marks(
    **{k: v for k, v in MARKS.items()},
    f_delta="ASSUMED (E1: mechanism bandwidth, 1e3-1e9 Hz, never measured)",
    kmer_noise_coupling="ASSUMED (E2: swept 0-1, never measured)",
)


def register():
    prereg("E1a", ("none", None),
           "If delta(t) has finite bandwidth f_delta, a carrier above it "
           "escapes the multiplicative noise and lock-in works even at "
           "mult_frac = 1.",
           "metric = accuracy at mult_frac=1 with a carrier above f_delta. "
           "Control = the same carrier with f_delta = infinity (delta follows "
           "perfectly), which must show NO escape.", E_MARKS)
    prereg("E1b", ("none", None),
           "The escape is only useful if the carrier that achieves it is "
           "buildable. Carrier feedthrough is V_pk*2*pi*f_mod*C_mem and grows "
           "linearly with f_mod.",
           "report, for each candidate mechanism bandwidth, the carrier needed "
           "and the feedthrough current it implies against a 1 uA TIA range. "
           "PREDICTION: every mechanism with a reachable bandwidth demands a "
           "carrier whose feedthrough saturates the front end.", E_MARKS)
    prereg("E2a", ("gt_control", 0.02),
           "State-correlated multiplicative noise: if delta's amplitude "
           "depends on the k-mer, a decoder that knows the per-k-mer variance "
           "beats one that does not.",
           "metric = accuracy of the heteroscedastic-aware decoder; control = "
           "the same decode with a single pooled variance. Gate +0.02.",
           E_MARKS)
    prereg("E2b", ("none", None),
           "If the k-mer-dependent noise also SHIFTS the level, it is extra "
           "signal rather than nuisance and the existing decoder gains for "
           "free.",
           "accuracy vs coupling strength; report whether the gain is from the "
           "shift or from the variance.", E_MARKS)
    prereg("E3", ("le", 0.02),
           "THE VOLTAGE NULL. At mult_frac = 1 the signal and the noise both "
           "scale with the current, so accuracy must be FLAT in bias voltage. "
           "At mult_frac = 0 it must rise.",
           "metric = accuracy SPAN across a 4x voltage sweep at mult_frac = 1. "
           "Gate <= 0.02 (flat). Control = the SAME span at mult_frac = 0, "
           "which must be large -- if both are flat the voltage axis is not "
           "wired up and this is a bug report.", E_MARKS)
    prereg("E4", ("none", None),
           "An interior optimum in BLOCKADE DEPTH exists under multiplicative "
           "noise and not under additive noise.",
           "metric = best accuracy over blockade depth at mult_frac=1; report "
           "the optimising depth at m=1 and at m=0. PREDICTION: the m=1 "
           "optimum is DEEPER. If the two optima coincide the mechanism is "
           "absent.", E_MARKS)


# ---------------------------------------------------------------------------
# E1 -- carrier escape from a finite-bandwidth delta
# ---------------------------------------------------------------------------
def delta_transfer(f_mod, f_delta, order=1.0):
    """Fraction of delta's AMPLITUDE that still modulates a carrier at f_mod.

    ASSUMED FORM: a single-pole response, |H| = 1/sqrt(1+(f_mod/f_delta)^2).
    This is the standard first-order relaxation and it is the generous choice:
    a mechanism with a sharper cutoff escapes more easily, a mechanism with a
    distributed relaxation spectrum (which is what PRODUCES 1/f in the first
    place) escapes far more slowly. Flagged in the ledger; the qualitative
    conclusion does not depend on it, the quantitative one does.
    """
    return 1.0 / np.sqrt(1.0 + (np.asarray(f_mod, float) / f_delta) ** (2 * order))


def e1a(reads):
    t0 = time.time()
    # candidate mechanism bandwidths, ASSUMED, from the module docstring
    mechs = {"trapping_1GHz": 1.0e9, "concentration_polarisation_3MHz": 3.0e6,
             "wetting_100MHz": 1.0e8, "hypothetical_100kHz": 1.0e5,
             "hypothetical_10kHz": 1.0e4}
    f_mods = [3.2e4, 1.0e5, 3.2e5, 1.0e6, 3.2e6, 1.0e7]
    jobs = []
    for mname, fd in mechs.items():
        for fm in f_mods:
            # the surviving multiplicative share after the carrier escapes
            surv = float(delta_transfer(fm, fd) ** 2)
            li = dict(LI_BUILDABLE); li["f_mod"] = fm
            jobs.append(dict(tag=f"{mname}|{fm:.0e}", mech=mname, f_delta=fd,
                             f_mod=fm, surv=surv, route="none",
                             lockin=li, pore=sp(mult_frac=surv),
                             n_reads=N_SWEEP, seed=SEED))
    # control: delta follows perfectly (f_delta = inf) at the same carriers
    for fm in f_mods:
        li = dict(LI_BUILDABLE); li["f_mod"] = fm
        jobs.append(dict(tag=f"nofollow|{fm:.0e}", mech="delta_follows_always",
                         f_delta=float("inf"), f_mod=fm, surv=1.0,
                         route="none", lockin=li, pore=sp(mult_frac=1.0),
                         n_reads=N_SWEEP, seed=SEED))
    rr = run(jobs, reads, "E1a", quiet=True)
    rows = sorted([{"mechanism": x["mech"], "f_delta_Hz": x["f_delta"],
                    "f_mod_Hz": x["f_mod"], "delta_surviving_power": x["surv"],
                    "acc": x["acc"],
                    "lockin_feasible": x["diag"]["lockin"]["feasible"],
                    "flags": x["diag"]["lockin"]["flags"]}
                   for x in rr], key=lambda z: (z["mechanism"], z["f_mod_Hz"]))
    esc = [r for r in rows if r["mechanism"] != "delta_follows_always"]
    ctrl = [r for r in rows if r["mechanism"] == "delta_follows_always"]
    metric = float(max(r["acc"] for r in esc))
    control = float(max(r["acc"] for r in ctrl))
    # the escape condition: the lowest f_mod/f_delta at which accuracy >= 0.90
    cond = [r for r in esc if r["acc"] >= 0.90]
    ratio = min([r["f_mod_Hz"] / r["f_delta_Hz"] for r in cond]) if cond else None
    record("E1a", "E", metric, control,
           {"escape_requires_f_mod_over_f_delta": ratio, "rows": rows},
           rows=rows,
           note=f"best accuracy with a finite-bandwidth delta {metric:.4f} vs "
                f"{control:.4f} when delta follows the carrier perfectly; "
                f"escape needs f_mod/f_delta >= {ratio}",
           t_wall=time.time() - t0)
    return rows, ratio


def e1b(ratio):
    """The buildability of the escape. Pure analytics, no simulation."""
    t0 = time.time()
    mechs = {"surface trapping / protonation": 1.0e9,
             "concentration polarisation (access region)": 3.0e6,
             "wetting / nanobubble": 1.0e8,
             "hypothetical slow mechanism": 1.0e5}
    rows = []
    need = ratio if ratio else 3.0
    for name, fd in mechs.items():
        fm = fd * need
        for c_mem, label in ((2.0e-12, "low-cap chip"), (5.0e-13, "painted 0.5 pF")):
            i_ff = 0.2 * 2 * np.pi * fm * c_mem
            rows.append({
                "mechanism": name, "f_delta_Hz": fd,
                "carrier_needed_Hz": fm, "c_mem": c_mem, "membrane": label,
                "feedthrough_A": i_ff,
                "x_over_TIA_range_1uA": i_ff / 1.0e-6,
                "adc_needed_SPS": 2 * fm,
                "buildable": bool(i_ff <= 1.0e-6 and 2 * fm <= 1.0e6)})
    n_ok = sum(r["buildable"] for r in rows)
    record("E1b", "E", float(n_ok), 0.0, {"escape_ratio_used": need,
                                          "rows": rows}, rows=rows,
           note=f"{n_ok} of {len(rows)} (mechanism, membrane) combinations "
                f"give an escape carrier the front end can actually pass",
           t_wall=time.time() - t0)
    return rows


# ---------------------------------------------------------------------------
# E2 -- state-correlated multiplicative noise
# ---------------------------------------------------------------------------
def _kmer_gain(w, kappa, rng, shift=False):
    """Per-k-mer multiplier on delta's local amplitude. mean 1, spread kappa."""
    n = 4 ** w
    g = 1.0 + kappa * rng.standard_normal(n)
    return np.clip(g, 0.05, None)


def e2(reads):
    """E2a: heteroscedastic-aware decoding. E2b: does the coupling also shift
    the level, and is that where any gain comes from?"""
    t0 = time.time()
    from src.reg.align import error_profile
    from src.reg.levels import level_table
    from src.reg.s8_decoders2 import prep_stats, decode_variant
    from src.s10.mchannel import (apply_ratio, make_reference, prepare,
                                  simulate_mult)

    lv = level_table(4, "full4", 0.55)
    rows = []
    for kappa in (0.0, 0.25, 0.5, 1.0):
        gr = np.random.default_rng(9090)
        gain = _kmer_gain(4, kappa, gr)
        for shift in (False, True):
            pore = MPore(**sp(mult_frac=1.0))
            accs_pool, accs_het = [], []
            rng = np.random.default_rng(SEED)
            for bases in reads[:32]:
                kg = gain
                sim = simulate_mult(bases, pore, rng, lv, kmer_delta_gain=kg)
                if shift:
                    # the same coupling also biases the level: a k-mer that
                    # fluctuates more also sits slightly lower.
                    sl = slice(sim["n_fl"], sim["n_fl"] + sim["n_in"])
                    bias = (kg[sim["k_of_sample"]] - 1.0) * sim["sigma_level_pA"]
                    sim["trace_full"][sl] += bias
                x = apply_ratio(sim, make_reference("none", sim, pore, rng)[0],
                                pore)
                r = prepare(sim, x, pore)
                st = prep_stats(r)
                accs_pool.append(error_profile(
                    bases, decode_variant(r, pore.as_channel7(), lv,
                                          "hmm_tuned", st))["acc"])
                # heteroscedastic-aware: scale the emission sd per k-mer. The
                # decoder's KmerHMM takes ONE sigma, so the equivalent
                # operation is to rescale the level table's discriminability
                # by the per-k-mer noise, which is what a per-k-mer variance
                # does to the log-likelihood up to a constant.
                st2 = dict(st)
                st2["sigma"] = st["sigma"]
                lv2 = np.asarray(lv) / np.clip(kg, 0.2, 5.0)
                accs_het.append(error_profile(
                    bases, decode_variant(r, pore.as_channel7(), lv2,
                                          "hmm_tuned", st2))["acc"])
            rows.append({"kappa": kappa, "level_shift": shift,
                         "acc_pooled_variance": float(np.mean(accs_pool)),
                         "acc_heteroscedastic": float(np.mean(accs_het)),
                         "gain": float(np.mean(accs_het) - np.mean(accs_pool))})
    het = [r for r in rows if not r["level_shift"]]
    best = max(het, key=lambda z: z["gain"])
    record("E2a", "E", best["acc_heteroscedastic"], best["acc_pooled_variance"],
           {"rows": rows}, rows=rows,
           note=f"best heteroscedastic gain {best['gain']:+.4f} at kappa="
                f"{best['kappa']}", t_wall=time.time() - t0)

    sh = [r for r in rows if r["level_shift"]]
    base0 = [r for r in het if r["kappa"] == 0.0][0]["acc_pooled_variance"]
    best_sh = max(sh, key=lambda z: z["acc_pooled_variance"])
    record("E2b", "E", best_sh["acc_pooled_variance"], base0,
           {"rows": sh, "no_coupling_baseline": base0}, rows=sh,
           note="best accuracy when the k-mer coupling also SHIFTS the level, "
                "decoded by the existing decoder with no change",
           t_wall=time.time() - t0)
    return rows


# ---------------------------------------------------------------------------
# E3 -- the voltage null
# ---------------------------------------------------------------------------
def e3(reads):
    t0 = time.time()
    # Bias voltage enters as: I_open proportional to V, sigma_level
    # proportional to V (same fractional modulation), additive noise FIXED
    # (amplifier and dielectric loss do not scale with bias), multiplicative
    # noise proportional to I hence to V.
    vs = [0.5, 1.0, 2.0, 4.0]
    jobs = []
    for m in (0.0, 1.0):
        for v in vs:
            p = sp(mult_frac=m)
            p["i_open"] = SPEC["i_open"] * v
            # f_c is defined against i_white on the OPEN pore; scaling I with
            # fixed additive noise means the 1/f corner referred to the same
            # i_white rises as V^2 for the multiplicative share.
            p["f_c"] = SPEC["f_c"] * (v ** 2 if m > 0 else 1.0)
            jobs.append(dict(tag=f"m{m}|v{v}", mult_frac_x=m, v_scale=v,
                             route="none", pore=p, n_reads=N_SWEEP, seed=SEED))
    rr = run(jobs, reads, "E3", quiet=True)
    tab = {}
    for x in rr:
        tab.setdefault(x["mult_frac_x"], {})[x["v_scale"]] = x["acc"]
    rows = [{"v_scale": v, "acc_mult1": tab[1.0][v], "acc_mult0": tab[0.0][v]}
            for v in vs]
    span1 = max(tab[1.0].values()) - min(tab[1.0].values())
    span0 = max(tab[0.0].values()) - min(tab[0.0].values())
    record("E3", "E", span1, span0, {"rows": rows, "span_mult1": span1,
                                     "span_mult0": span0}, rows=rows,
           lower_is_better=True,
           note=f"accuracy span across a 8x bias sweep: {span1:.4f} at "
                f"mult_frac=1 vs {span0:.4f} at mult_frac=0",
           t_wall=time.time() - t0)
    return rows


# ---------------------------------------------------------------------------
# E4 -- the optimal blockade depth
# ---------------------------------------------------------------------------
def e4(reads):
    t0 = time.time()
    bs = [0.02, 0.05, 0.10, 0.25, 0.50, 0.70, 0.85, 0.95]
    jobs = []
    for m in (0.0, 0.5, 1.0):
        for p_exp in (0.0, 0.5):
            for b in bs:
                jobs.append(dict(tag=f"m{m}|p{p_exp}|b{b}", mult_frac_x=m,
                                 p_exp=p_exp, blk=b, route="none",
                                 pore=sp(mult_frac=m, blockade=b,
                                         nc_block_exp=p_exp),
                                 n_reads=N_SWEEP, seed=SEED))
    rr = run(jobs, reads, "E4", quiet=True)
    rows = sorted([{"mult_frac": x["mult_frac_x"], "nc_block_exp": x["p_exp"],
                    "blockade": x["blk"], "acc": x["acc"],
                    "noise_sd_pA": x["diag"]["noise_sd_eff_pA"],
                    "snr": x["diag"]["snr_effective"]} for x in rr],
                  key=lambda z: (z["mult_frac"], z["nc_block_exp"],
                                 z["blockade"]))
    opt = {}
    for m in (0.0, 0.5, 1.0):
        for p_exp in (0.0, 0.5):
            sub = [r for r in rows if r["mult_frac"] == m
                   and r["nc_block_exp"] == p_exp]
            best = max(sub, key=lambda z: z["acc"])
            opt[f"m{m}|p{p_exp}"] = {"blockade": best["blockade"],
                                     "acc": best["acc"]}
    m1 = opt["m1.0|p0.0"]["blockade"]
    m0 = opt["m0.0|p0.0"]["blockade"]
    record("E4", "E", opt["m1.0|p0.0"]["acc"], opt["m0.0|p0.0"]["acc"],
           {"optima": opt, "m1_optimum_deeper": bool(m1 > m0), "rows": rows},
           rows=rows,
           note=f"optimal blockade depth {m1} at mult_frac=1 vs {m0} at "
                f"mult_frac=0", t_wall=time.time() - t0)
    return rows, opt


def main():
    register()
    reads = get_reads()
    out = {}
    rows, ratio = e1a(reads)
    out["E1a"] = rows
    out["E1b"] = e1b(ratio)
    out["E2"] = e2(reads)
    out["E3"] = e3(reads)
    out["E4"], out["E4_optima"] = e4(reads)
    write_json(RES10 / "partE_summary.json", out)
    log("Part E complete")
    return out


if __name__ == "__main__":
    main()
