"""PART E, second queue -- two repairs and the corrected blockade experiment.

E2a IS WITHDRAWN AS A TEST OF ITS HYPOTHESIS. Its "heteroscedastic-aware"
decoder rescaled the level table by the per-k-mer noise gain, which changes the
level MEANS, not the emission VARIANCES. That corrupts the level model, so its
-0.19 result measures the damage done by a wrong decoder and says nothing about
whether per-k-mer noise structure is exploitable. The row stands in the log,
marked withdrawn here.

E2a2 replaces it with a DECODER-FREE information bound, which answers the
underlying question better than any single decoder could: how many bits per
base does the local noise AMPLITUDE carry about the k-mer, against the bits the
level already carries? If the answer is a small fraction of a bit the avenue is
closed whatever decoder is used.

E4 CONTAINED A MISSING-PHYSICS BUG AND ITS HEADLINE NUMBER IS WITHDRAWN. It
swept blockade depth while holding sigma_level = spread_frac * I_open fixed, so
at blockade 0.95 it modelled a 45 pA level spread on a 75 pA residual current:
the k-mer levels swing through zero and below. That is not a deep-blockade
pore, it is an arithmetic artefact, and it is exactly the failure mode the
brief names -- a clean monotone win with no countervailing term. The corrected
experiment E4b specifies the level spread relative to the RESIDUAL current,
which is both physical and the form in which published pore numbers compare,
and reports level headroom on every row.

PREDICTION, RECORDED BEFORE E4b RUNS: under the corrected parameterisation the
blockade-depth win DISAPPEARS, because SNR under pure multiplicative noise is
sigma_level/(I_dc * sigma_delta) = spread_of_blocked/sigma_delta, which does not
contain the blockade depth at all. What survives is not "block more current" but
"have a larger FRACTIONAL modulation of the residual current" -- which is a
different claim, is the one that discriminates pore classes, and is Part D.
"""
from __future__ import annotations

import time

import numpy as np

from src.s10.common10 import RES10, SEED, log, prereg, record, write_json
from src.s10.partE import E_MARKS
from src.s10.partB import N_SWEEP, SPEC, sp
from src.s10.mchannel import MPore
from src.s10.runner import get_reads, run


def register():
    prereg("E2a2", ("none", None),
           "WITHDRAWS E2a. Decoder-free bound: how much information does the "
           "local noise AMPLITUDE carry about the k-mer, if delta's amplitude "
           "is k-mer-dependent with coupling kappa?",
           "metric = bits/base available from the noise-amplitude statistic. "
           "Control = bits/base available from the LEVEL statistic on the same "
           "reads, computed identically. A ratio well below 1 closes the "
           "avenue for every decoder, not just for one.", E_MARKS)
    prereg("E4b", ("none", None),
           "WITHDRAWS E4's headline. With the level spread specified relative "
           "to the RESIDUAL current -- the physical parameterisation -- is "
           "there still an interior optimum in blockade depth under "
           "multiplicative noise?",
           "PREDICTED NO: SNR under pure multiplicative noise is "
           "spread_of_blocked/sigma_delta, independent of blockade depth, so "
           "the m=1 curve must be FLAT in blockade. If it is not flat, either "
           "the prediction or the model is wrong and both are reported. "
           "Control = the m=0 curve, which must RISE with residual current, "
           "i.e. prefer a SHALLOW blockade.", E_MARKS)
    prereg("E4c", ("none", None),
           "The figure of merit that replaces blockade depth: fractional "
           "modulation of the RESIDUAL current.",
           "sweep spread_of_blocked from 0.02 to 0.15 at mult_frac=1 and "
           "report the accuracy. ONT-class protein pores sit at 0.10-0.15 and "
           "solid-state SiN at ~0.033 [EXTERNAL EVIDENCE], so the gap between "
           "those two points is the whole Part D question.", E_MARKS)


# ---------------------------------------------------------------------------
def e2a2(reads):
    """Decoder-free information bound on k-mer-correlated noise amplitude.

    For each base's dwell, two statistics are formed from the SAME samples:
        LEVEL      the dwell mean of the trace
        AMPLITUDE  the dwell log-variance of the residual about that mean
    For each, the information about the k-mer identity is bounded by the
    between-k-mer to within-k-mer variance ratio of that statistic:

        I <= 0.5 * log2( 1 + var_between / var_within )     bits/base

    which is the Gaussian channel capacity of a statistic with that
    discriminability. Both are computed by the identical code path, so the
    RATIO is the meaningful number even though each bound is loose.
    """
    t0 = time.time()
    from src.reg.levels import level_table
    from src.s10.mchannel import (apply_ratio, make_reference, prepare,
                                  simulate_mult)
    from src.s10.partE import _kmer_gain

    lv = level_table(4, "full4", 0.55)
    rows = []
    for kappa in (0.0, 0.1, 0.25, 0.5, 1.0):
        gain = _kmer_gain(4, kappa, np.random.default_rng(9090))
        pore = MPore(**sp(mult_frac=1.0))
        rng = np.random.default_rng(SEED)
        stats = {"level": [], "amp": [], "k": []}
        for bases in reads[:24]:
            sim = simulate_mult(bases, pore, rng, lv, kmer_delta_gain=gain)
            x = apply_ratio(sim, make_reference("none", sim, pore, rng)[0],
                            pore)
            k = sim["k_of_sample"]
            # dwell boundaries from the TRUE path (an oracle segmentation --
            # this is a BOUND on the available information, not an achievable
            # decoder, and is labelled as such)
            chg = np.flatnonzero(np.diff(k) != 0) + 1
            bnds = np.concatenate([[0], chg, [k.shape[0]]])
            for a, b in zip(bnds[:-1], bnds[1:]):
                if b - a < 4:
                    continue
                seg = x[a:b]
                stats["level"].append(float(np.mean(seg)))
                stats["amp"].append(float(np.log(max(np.var(seg), 1e-12))))
                stats["k"].append(int(k[a]))
        kk = np.array(stats["k"])
        out = {"kappa": kappa, "n_dwells": int(kk.shape[0])}
        for name in ("level", "amp"):
            v = np.array(stats[name])
            grand = v.mean()
            vb, vw, n = 0.0, 0.0, 0
            for kv in np.unique(kk):
                sel = v[kk == kv]
                if sel.shape[0] < 2:
                    continue
                vb += sel.shape[0] * (sel.mean() - grand) ** 2
                vw += ((sel - sel.mean()) ** 2).sum()
                n += sel.shape[0]
            nk = len(np.unique(kk))
            var_b = vb / max(nk - 1, 1)
            var_w = vw / max(n - nk, 1)
            out[f"{name}_var_between"] = float(var_b)
            out[f"{name}_var_within"] = float(var_w)
            out[f"{name}_bits"] = float(
                0.5 * np.log2(1 + max(var_b - var_w, 0.0) / max(var_w, 1e-12)))
        out["amp_over_level_bits"] = (out["amp_bits"]
                                      / max(out["level_bits"], 1e-9))
        rows.append(out)
    best = max(rows, key=lambda z: z["amp_bits"])
    ctrl = float(np.mean([r["level_bits"] for r in rows]))
    record("E2a2", "E", best["amp_bits"], ctrl, {"rows": rows,
                                                 "withdraws": "E2a"},
           rows=rows,
           note=f"noise-amplitude channel carries at most {best['amp_bits']:.3f} "
                f"bits/base at kappa={best['kappa']} against {ctrl:.3f} "
                f"bits/base from the level; ORACLE dwell segmentation, so this "
                f"is an upper bound", t_wall=time.time() - t0)
    return rows


def e4b(reads):
    """The corrected blockade-depth experiment."""
    t0 = time.time()
    bs = [0.05, 0.10, 0.25, 0.50, 0.70, 0.85, 0.95]
    jobs = []
    for m in (0.0, 1.0):
        for p_exp in (0.0, 0.5):
            for b in bs:
                jobs.append(dict(
                    tag=f"m{m}|p{p_exp}|b{b}", mult_frac_x=m, p_exp=p_exp,
                    blk=b, route="none",
                    pore=sp(mult_frac=m, blockade=b, nc_block_exp=p_exp,
                            spread_ref="blocked", spread_frac=0.033),
                    n_reads=N_SWEEP, seed=SEED))
    rr = run(jobs, reads, "E4b", quiet=True)
    rows = sorted([{"mult_frac": x["mult_frac_x"], "nc_block_exp": x["p_exp"],
                    "blockade": x["blk"], "acc": x["acc"],
                    "i_dc_pA": x["diag"]["i_dc_pA"],
                    "sigma_level_pA": x["diag"]["sigma_level_pA"],
                    "level_headroom": x["diag"]["level_headroom"],
                    "physical": x["diag"]["physical"],
                    "snr": x["diag"]["snr_effective"]} for x in rr],
                  key=lambda z: (z["mult_frac"], z["nc_block_exp"],
                                 z["blockade"]))
    spans = {}
    for m in (0.0, 1.0):
        for p_exp in (0.0, 0.5):
            sub = [r for r in rows if r["mult_frac"] == m
                   and r["nc_block_exp"] == p_exp and r["physical"]]
            if sub:
                spans[f"m{m}|p{p_exp}"] = {
                    "span": max(r["acc"] for r in sub) - min(r["acc"] for r in sub),
                    "best_blockade": max(sub, key=lambda z: z["acc"])["blockade"],
                    "best_acc": max(r["acc"] for r in sub)}
    span_m1 = spans["m1.0|p0.0"]["span"]
    span_m0 = spans["m0.0|p0.0"]["span"]
    record("E4b", "E", span_m1, span_m0,
           {"spans": spans, "prediction": "m=1 span flat, m=0 span large",
            "prediction_held": bool(span_m1 < 0.5 * span_m0),
            "withdraws": "E4 headline", "rows": rows}, rows=rows,
           lower_is_better=True,
           note=f"accuracy span across blockade depth: {span_m1:.4f} at "
                f"mult_frac=1 vs {span_m0:.4f} at mult_frac=0",
           t_wall=time.time() - t0)
    return rows, spans


def e4c(reads):
    """The figure of merit that actually discriminates pore classes."""
    t0 = time.time()
    sfs = [0.02, 0.033, 0.05, 0.075, 0.10, 0.125, 0.15]
    jobs = []
    for m in (0.0, 1.0):
        for s in sfs:
            jobs.append(dict(tag=f"m{m}|s{s}", mult_frac_x=m, sf=s,
                             route="none",
                             pore=sp(mult_frac=m, blockade=0.70,
                                     spread_ref="blocked", spread_frac=s),
                             n_reads=N_SWEEP, seed=SEED))
    rr = run(jobs, reads, "E4c", quiet=True)
    tab = {}
    for x in rr:
        tab.setdefault(x["mult_frac_x"], {})[x["sf"]] = x
    rows = [{"spread_of_blocked": s, "acc_mult1": tab[1.0][s]["acc"],
             "acc_mult0": tab[0.0][s]["acc"],
             "headroom": tab[1.0][s]["diag"]["level_headroom"],
             "physical": tab[1.0][s]["diag"]["physical"]} for s in sfs]
    sin_pt = [r for r in rows if r["spread_of_blocked"] == 0.033][0]
    prot_pt = [r for r in rows if r["spread_of_blocked"] == 0.125][0]
    record("E4c", "E", prot_pt["acc_mult1"], sin_pt["acc_mult1"],
           {"solid_state_SiN_0.033": sin_pt,
            "protein_pore_0.125": prot_pt, "rows": rows}, rows=rows,
           note=f"at mult_frac=1, fractional modulation 0.125 (protein-pore "
                f"class) gives {prot_pt['acc_mult1']:.4f} against "
                f"{sin_pt['acc_mult1']:.4f} at 0.033 (SiN class)",
           t_wall=time.time() - t0)
    return rows


def main():
    register()
    reads = get_reads()
    out = {"E2a2": e2a2(reads)}
    out["E4b"], out["E4b_spans"] = e4b(reads)
    out["E4c"] = e4c(reads)
    write_json(RES10 / "partE2_summary.json", out)
    log("Part E (second queue) complete")
    return out


if __name__ == "__main__":
    main()
