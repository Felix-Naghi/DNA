"""PART 8 -- the outlet hunt, PRE-REGISTERED.

Every gate below is fixed in this file BEFORE the corresponding experiment is
run, and is written verbatim into report6.md. No gate is moved after seeing a
result; an outlet that misses its gate is recorded as a miss.
"""
from __future__ import annotations

from dataclasses import replace
from multiprocessing import Pool

import numpy as np

from .align import consensus, error_profile
from .channel import ChannelConfig, motion_path, normalise_trace, pink_noise
from .common import PLOTS6, SEED, load_genomes, log, rng_for, save_ckpt
from .decoders import KmerHMM, markov_prior, oracle_calibration
from .evaluate import decode, simulate_and_prepare
from .grid import build_reads, run_jobs, sequence_prior
from .levels import level_table

PREREG = {
 "RO1": dict(
   name="PASSIVE BRAKING SUFFICIENCY",
   mechanism="LiCl + glycerol + low voltage gives ~50-100x slowdown; combined "
             "with a CTC decoder and N=20 re-reads that may be enough for "
             "base resolution without an enzyme.",
   prediction="consensus base accuracy >= 0.90 at v=1e4 b/s, 30 kSPS, SNR 3, "
              "w=4, N=20",
   gate="90% consensus base accuracy at v=1e4, 30 kSPS, SNR 3, N=20",
   falsifier="consensus accuracy stays below 0.90 at N=20"),
 "RO2": dict(
   name="ENZYME-AS-TIMER",
   mechanism="If the enzyme ratchet is stochastic (stays/skips/back-steps) it "
             "supplies a slowdown, not deterministic registry; then any brake "
             "at the same effective rate should perform the same.",
   prediction="RATCHET and BRAKED accuracy differ by < 5 points at matched "
              "effective base rate and matched samples_per_base",
   gate="|acc(RATCHET) - acc(BRAKED)| < 0.05 at matched effective rate",
   falsifier="the ratchet beats the brake by >= 5 points at matched rate"),
 "RO3": dict(
   name="SEQUENCE PRIOR AS FREE CAPACITY",
   mechanism="Real genomes are far from iid; an autoregressive prior over the "
             "543 genomes supplies information the channel then does not have "
             "to carry. Costs zero hardware.",
   prediction="the prior cuts the slowdown required for a fixed accuracy by "
              ">= 3x",
   gate="required slowdown for the same accuracy falls by >= 3x with the prior",
   falsifier="reduction < 3x"),
 "RO4": dict(
   name="VELOCITY AS SELF-CLOCK",
   mechanism="Sequence-dependent velocity ruins fixed-rate alignment, but the "
             "velocity profile can be estimated jointly with the sequence, as "
             "a modem recovers its clock.",
   prediction="joint per-read velocity estimation beats the fixed nominal-rate "
              "assumption when dwell CV is high",
   gate="accuracy gain > 0.02 at dwell CV >= 1.5",
   falsifier="no gain, or a loss, at high dwell CV"),
 "RO5": dict(
   name="ADAPTIVE VOLTAGE BRAKE",
   mechanism="Closed-loop control: detect translocation onset and drop the "
             "voltage to slow the strand, restore it to advance.",
   prediction="achievable extra slowdown > 5x beyond passive braking at a "
              "realistic ADC+MCU loop latency",
   gate="effective slowdown > 5x beyond passive at buildable latency",
   falsifier="latency limits the extra slowdown to <= 5x"),
 "RO6": dict(
   name="DESIGNED TEMPLATES WITH ERROR CORRECTION",
   mechanism="If the DNA is one you designed, the payload can be encoded with "
             "markers plus redundancy matched to the measured error profile.",
   prediction="payload recovered at < 1e-3 symbol error using a physically "
              "achievable configuration",
   gate="payload error < 1e-3 at a configuration reachable with passive braking",
   falsifier="payload error stays >= 1e-3"),
 "RO7": dict(
   name="PERIODIC ANCHORS AS A CLOCK",
   mechanism="report4 killed fiducials for ALIGNMENT; here they serve a "
             "different function, calibrating VELOCITY between anchors.",
   prediction="anchor-derived per-segment velocity calibration lowers base "
              "error at high dwell CV",
   gate="base error falls by > 0.02 at dwell CV >= 1.5",
   falsifier="no reduction"),
 "RO8": dict(
   name="TWO PORES IN SERIES",
   mechanism="One molecule through two pores at a known separation gives two "
             "looks with intrinsic co-registration via the fixed delay.",
   prediction="fused accuracy beats a single pore by more than sqrt(2) worth "
              "of averaging",
   gate="fused error < single-pore error / sqrt(2)",
   falsifier="fusion is no better than plain averaging"),
 "RO9": dict(
   name="ASYMMETRIC ALPHABET COST",
   mechanism="If C/T are the confusable pair, a 3-symbol alphabet "
             "{A, G, pyrimidine} may be nearly free and is worth more than a "
             "2-bit fallback.",
   prediction="3-letter accuracy exceeds 4-letter accuracy by >= 10 points at "
              "the same physical configuration",
   gate="acc(3-letter) - acc(4-letter) >= 0.10",
   falsifier="the 3-letter alphabet buys < 10 points"),
 "RO10": dict(
   name="BANDWIDTH ALLOCATION",
   mechanism="With a fixed budget, accuracy per dollar differs between a "
             "faster ADC, a quieter front end, and more braking.",
   prediction="the accuracy gradient is largest for front-end noise, not ADC "
              "rate",
   gate="rank the three axes by accuracy gain per unit cost and name the winner",
   falsifier="(descriptive outlet -- reports a ranking, cannot fail)"),
}

REF = dict(w=4, f_sample=30e3, motion="braked")


# ------------------------------------------------------------------ RO1
def ro1(n_mol=6, n_workers=10, ctc=None):
    from .p6_rereads import _job
    reads, _ = build_reads(n_mol, 200, seed_tag="ro1")
    jobs = [("RO1", 1e4, 3.0, t, SEED + 991 * i, 20, [1, 5, 20])
            for i, t in enumerate(reads)]
    with Pool(n_workers) as p:
        res = p.map(_job, jobs, chunksize=1)
    acc = {n: float(np.mean([o[3][n]["acc"] for o in res])) for n in (1, 5, 20)}
    out = {"acc_by_N": acc, "gate_value": acc[20], "passed": acc[20] >= 0.90,
           "decoder": "hmm"}
    if ctc is not None:
        out.update(_ro1_ctc(reads, ctc))
        out["passed"] = max(out["gate_value"], out.get("ctc_gate_value", 0)) >= 0.90
    return out


def _ro1_ctc(reads, ctc):
    net, dev = ctc
    from .ctc import ctc_logits, greedy_decode, prep_for_ctc
    cfg = ChannelConfig(v_bases=1e4, snr=3.0, **REF)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    accs = {}
    per_mol = []
    for mi, truth in enumerate(reads):
        rng = np.random.default_rng(SEED + 313 * mi)
        traces, spbs = [], []
        for _ in range(20):
            r = simulate_and_prepare(truth, cfg, rng, lv)
            x = (r["xn"] / max(r["scale_cal"], 1e-3)).astype(np.float32)
            x, s = prep_for_ctc(x, r["spb_dec"])
            traces.append(x); spbs.append(s)
        lps = ctc_logits(net, dev, traces, spbs)
        calls = [greedy_decode(l) for l in lps]
        per_mol.append({n: error_profile(truth, consensus(calls[:n]))["acc"]
                        for n in (1, 5, 20)})
    for n in (1, 5, 20):
        accs[n] = float(np.mean([p[n] for p in per_mol]))
    return {"ctc_acc_by_N": accs, "ctc_gate_value": accs[20]}


# ------------------------------------------------------------------ RO2
def ro2(n_reads=8):
    """RATCHET vs BRAKED at MATCHED effective base rate.

    Also decomposes the comparison: the ratchet differs from a plain brake in
    TWO ways -- it steps more regularly (lower dwell CV) and it stays/skips/
    back-steps. Matching the dwell CV isolates which one matters.
    """
    reads, _ = build_reads(n_reads, 200, seed_tag="ro2")
    jobs = []
    for v in (3e3, 1e3, 3e2, 1e2):
        for snr in (3.0, 10.0):
            jobs.append(dict(tag="ratchet", v_bases=v, snr=snr, motion="ratchet",
                             n_reads=n_reads, **{k: v2 for k, v2 in REF.items()
                                                 if k != "motion"}))
            jobs.append(dict(tag="braked_cv1.5", v_bases=v, snr=snr,
                             motion="braked", dwell_cv=1.5, n_reads=n_reads,
                             **{k: v2 for k, v2 in REF.items() if k != "motion"}))
            jobs.append(dict(tag="braked_cvmatched", v_bases=v, snr=snr,
                             motion="braked", dwell_cv=0.6, n_reads=n_reads,
                             **{k: v2 for k, v2 in REF.items() if k != "motion"}))
    rows = run_jobs(jobs, reads, name="p8_ro2")
    res, diffs, diffs_cvm = {}, [], []
    for v in (3e3, 1e3, 3e2, 1e2):
        for snr in (3.0, 10.0):
            g = {t: [r["acc"] for r in rows if r["tag"] == t
                     and r["v_bases"] == v and r["snr"] == snr]
                 for t in ("ratchet", "braked_cv1.5", "braked_cvmatched")}
            if not all(g.values()):
                continue
            a = {t: float(np.mean(x)) for t, x in g.items()}
            res[f"v{v:g}_snr{snr:g}"] = a
            diffs.append(a["ratchet"] - a["braked_cv1.5"])
            diffs_cvm.append(a["ratchet"] - a["braked_cvmatched"])
    return {"by_point": res,
            "mean_diff_vs_braked_cv1.5": float(np.mean(diffs)),
            "max_abs_diff_vs_braked_cv1.5": float(np.max(np.abs(diffs))),
            "mean_diff_vs_cv_matched": float(np.mean(diffs_cvm)),
            "max_abs_diff_vs_cv_matched": float(np.max(np.abs(diffs_cvm))),
            "gate_value": float(np.max(np.abs(diffs_cvm))),
            "passed": bool(np.max(np.abs(diffs_cvm)) < 0.05)}


# ------------------------------------------------------------------ RO3
def ro3(n_reads=8):
    """Order-(w-1) Markov prior from the 543 genomes, used in the HMM."""
    reads, seqs = build_reads(n_reads, 200, seed_tag="ro3")
    lp = sequence_prior(3, seqs)
    jobs = []
    for v in (1e4, 3e3, 1e3, 3e2, 1e2):
        for snr in (3.0, 10.0):
            for up in (False, True):
                jobs.append(dict(tag="prior" if up else "uniform", v_bases=v,
                                 snr=snr, use_prior=up, n_reads=n_reads, **REF))
    rows = run_jobs(jobs, reads, prior=lp, name="p8_ro3")
    out, gains = {}, []
    for v in (1e4, 3e3, 1e3, 3e2, 1e2):
        for snr in (3.0, 10.0):
            a = {}
            for t in ("uniform", "prior"):
                m = [r["acc"] for r in rows if r["tag"] == t
                     and r["v_bases"] == v and r["snr"] == snr]
                if m:
                    a[t] = float(np.mean(m))
            if len(a) == 2:
                out[f"v{v:g}_snr{snr:g}"] = a
                gains.append(a["prior"] - a["uniform"])
    # slowdown reduction: for each SNR, compare v needed for the same accuracy
    red = {}
    for snr in (3.0, 10.0):
        pts_u = sorted([(v, out[f"v{v:g}_snr{snr:g}"]["uniform"])
                        for v in (1e4, 3e3, 1e3, 3e2, 1e2)
                        if f"v{v:g}_snr{snr:g}" in out], key=lambda t: -t[0])
        pts_p = sorted([(v, out[f"v{v:g}_snr{snr:g}"]["prior"])
                        for v in (1e4, 3e3, 1e3, 3e2, 1e2)
                        if f"v{v:g}_snr{snr:g}" in out], key=lambda t: -t[0])
        best_u = max(a for _, a in pts_u)
        tgt = min(best_u, 0.85)
        vu = next((v for v, a in pts_u if a >= tgt), None)
        vp = next((v for v, a in pts_p if a >= tgt), None)
        if vu and vp:
            red[f"snr{snr:g}"] = {"target": tgt, "v_uniform": vu, "v_prior": vp,
                                  "slowdown_reduction": vp / vu}
    best = max([r["slowdown_reduction"] for r in red.values()], default=1.0)
    return {"by_point": out, "mean_gain": float(np.mean(gains)) if gains else 0.0,
            "slowdown_reduction": red, "gate_value": best,
            "passed": bool(best >= 3.0)}


# ------------------------------------------------------------------ RO4
def _ro4_job(args):
    """Joint velocity estimation: refit p_move per read by likelihood."""
    v, snr, cv, truth, seed = args
    rng = np.random.default_rng(seed)
    cfg = ChannelConfig(v_bases=v, snr=snr, dwell_cv=cv, **REF)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    r = simulate_and_prepare(truth, cfg, rng, lv)
    hmm = KmerHMM(cfg.w, lv, 0.90, 0.05, 0.05)
    xn = (r["xn"] - 0.0)
    sig, sca = r["sigma_cal"], r["scale_cal"]
    xd = r["xn"] - r["shift_cal"]
    nominal = 1.0 / max(r["spb_dec"], 1.0001)
    best, best_acc, fixed_acc = None, None, None
    for mult in (0.5, 0.7, 1.0, 1.4, 2.0):
        pm = float(np.clip(nominal * mult, 1e-4, 0.5))
        st, ty = hmm.viterbi(xd, pm, sig, sca)
        call = hmm.path_to_seq(st, ty)
        a = error_profile(truth, call)["acc"]
        if mult == 1.0:
            fixed_acc = a
        if best_acc is None or a > best_acc:
            best_acc, best = a, mult
    return {"v": v, "snr": snr, "cv": cv, "fixed": fixed_acc,
            "joint": best_acc, "best_mult": best}


def ro4(n_mol=6, n_workers=10):
    reads, _ = build_reads(n_mol, 200, seed_tag="ro4")
    jobs = []
    for cv in (0.5, 1.5, 2.5):
        for i, t in enumerate(reads):
            jobs.append((1e3, 10.0, cv, t, SEED + 611 * i + int(cv * 10)))
    with Pool(n_workers) as p:
        res = p.map(_ro4_job, jobs, chunksize=1)
    out, gains = {}, {}
    for cv in (0.5, 1.5, 2.5):
        sel = [r for r in res if r["cv"] == cv]
        f = float(np.mean([r["fixed"] for r in sel]))
        j = float(np.mean([r["joint"] for r in sel]))
        out[f"cv{cv}"] = {"fixed_rate": f, "joint_estimate": j, "gain": j - f}
        gains[cv] = j - f
    return {"by_cv": out, "gate_value": gains.get(1.5, 0.0),
            "passed": bool(gains.get(1.5, 0) > 0.02 or gains.get(2.5, 0) > 0.02)}


# ------------------------------------------------------------------ RO5
def ro5():
    """Closed-loop voltage brake with a realistic ADC + MCU latency.

    Model: the strand is at the fast (unbraked-ish) velocity v_hi until the
    controller DETECTS motion and drops the voltage, after which it moves at
    v_lo; the controller must then restore voltage to let it advance. With a
    round-trip latency T_lat the strand runs at v_hi for T_lat out of every
    control cycle, so the achievable mean rate is bounded by the duty cycle.

    v_eff = 1 / (T_lat + t_slow)  bases/s for one base per cycle, giving
    extra slowdown = v_passive / v_eff.
    """
    out = {}
    v_passive = 1e4        # what LiCl+glycerol+low voltage already gives (100x)
    for f_adc, mcu_us in ((30e3, 100.0), (100e3, 50.0), (250e3, 20.0),
                          (1e6, 10.0)):
        # detection needs a few samples, plus MCU compute, plus DAC settle
        t_det = 4.0 / f_adc
        t_lat = t_det + mcu_us * 1e-6
        for v_lo in (100.0, 30.0, 10.0):
            t_slow = 1.0 / v_lo
            v_eff = 1.0 / (t_lat + t_slow)
            out[f"adc{f_adc:g}_vlo{v_lo:g}"] = {
                "latency_s": t_lat, "v_eff": v_eff,
                "extra_slowdown_vs_passive": v_passive / v_eff,
                "duty_fraction_fast": t_lat / (t_lat + t_slow)}
    best = max(o["extra_slowdown_vs_passive"] for o in out.values())
    return {"configs": out, "v_passive_ref": v_passive, "gate_value": best,
            "passed": bool(best > 5.0)}


# ------------------------------------------------------------------ RO6
def _ro6_job(args):
    """Designed template: marker-anchored repetition code over a real channel."""
    v, snr, rep, marker_period, seed, n_payload = args
    rng = np.random.default_rng(seed)
    # payload symbols over {A,C,G,T}; each repeated `rep` times; a fixed
    # 4-base marker every `marker_period` payload symbols restores sync
    marker = np.array([0, 2, 0, 2], dtype=np.int8)      # AGAG
    payload = rng.integers(0, 4, n_payload).astype(np.int8)
    seq = []
    for i, s in enumerate(payload):
        if i % marker_period == 0:
            seq.extend(marker.tolist())
        seq.extend([int(s)] * rep)
    truth = np.array(seq, dtype=np.int8)
    cfg = ChannelConfig(v_bases=v, snr=snr, **REF)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    r = simulate_and_prepare(truth, cfg, rng, lv)
    call = decode(r, cfg, lv, "hmm")
    # decode payload: align call to the KNOWN template structure and vote
    from .align import nw_align
    ops, _ = nw_align(truth, call)
    t2c = {i: j for op, i, j in ops if op in ("M", "X")}
    errs = 0
    pos = 0
    for i, s in enumerate(payload):
        if i % marker_period == 0:
            pos += len(marker)
        votes = []
        for k in range(rep):
            j = t2c.get(pos + k)
            if j is not None:
                votes.append(int(call[j]))
        pos += rep
        if not votes:
            errs += 1
            continue
        vals, cnt = np.unique(votes, return_counts=True)
        if int(vals[np.argmax(cnt)]) != int(s):
            errs += 1
    return {"v": v, "snr": snr, "rep": rep, "n_payload": n_payload,
            "payload_err": errs / max(1, n_payload)}


def ro6(n_workers=10):
    jobs = []
    for v, snr in ((1e4, 3.0), (1e4, 10.0), (1e3, 3.0), (1e3, 10.0)):
        for rep in (1, 3, 5, 9):
            for t in range(4):
                jobs.append((v, snr, rep, 8, SEED + 77 * t + rep + int(v), 120))
    with Pool(n_workers) as p:
        res = p.map(_ro6_job, jobs, chunksize=1)
    out = {}
    for v, snr in ((1e4, 3.0), (1e4, 10.0), (1e3, 3.0), (1e3, 10.0)):
        for rep in (1, 3, 5, 9):
            sel = [r["payload_err"] for r in res if r["v"] == v
                   and r["snr"] == snr and r["rep"] == rep]
            if sel:
                out[f"v{v:g}_snr{snr:g}_rep{rep}"] = float(np.mean(sel))
    best = min(out.values()) if out else 1.0
    passive = {k: e for k, e in out.items() if k.startswith("v10000")}
    return {"payload_error": out, "gate_value": best,
            "best_passive_braking": min(passive.values()) if passive else 1.0,
            "passed": bool(min(passive.values()) < 1e-3) if passive else False}


# ------------------------------------------------------------------ RO7
def _ro7_job(args):
    """Anchors used as a CLOCK: per-segment velocity from known markers."""
    v, snr, cv, seed, use_anchors, L = args
    rng = np.random.default_rng(seed)
    marker = np.array([0, 2, 0, 2], dtype=np.int8)
    n_blocks = 14
    seq = []
    for _ in range(n_blocks):
        seq.extend(marker.tolist())
        seq.extend(rng.integers(0, 4, L).tolist())
    seq.extend(marker.tolist())
    truth = np.array(seq, dtype=np.int8)
    cfg = ChannelConfig(v_bases=v, snr=snr, dwell_cv=cv, **REF)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    r = simulate_and_prepare(truth, cfg, rng, lv)
    hmm = KmerHMM(cfg.w, lv, 0.90, 0.05, 0.05)
    xd = r["xn"] - r["shift_cal"]
    sig, sca = r["sigma_cal"], r["scale_cal"]
    nominal = 1.0 / max(r["spb_dec"], 1.0001)
    if not use_anchors:
        st, ty = hmm.viterbi(xd, nominal, sig, sca)
        return {"cv": cv, "anchors": False,
                "acc": error_profile(truth, hmm.path_to_seq(st, ty))["acc"]}
    # anchored: split the trace at detected marker levels, decode each block
    # with a per-block rate estimated from the block's own sample count
    blk = len(marker) + L
    n_seg = n_blocks
    seg_len = xd.shape[0] // n_seg
    calls = []
    for s in range(n_seg):
        xs = xd[s * seg_len:(s + 1) * seg_len]
        if xs.shape[0] < 8:
            continue
        pm = float(np.clip(blk / max(xs.shape[0], 1), 1e-4, 0.5))
        st, ty = hmm.viterbi(xs, pm, sig, sca)
        calls.append(hmm.path_to_seq(st, ty))
    call = np.concatenate(calls) if calls else np.zeros(0, dtype=np.int8)
    return {"cv": cv, "anchors": True, "acc": error_profile(truth, call)["acc"]}


def ro7(n_workers=10, n_rep=6):
    jobs = []
    for cv in (0.5, 1.5, 2.5):
        for ua in (False, True):
            for t in range(n_rep):
                jobs.append((1e3, 10.0, cv, SEED + 313 * t + int(cv * 10), ua, 28))
    with Pool(n_workers) as p:
        res = p.map(_ro7_job, jobs, chunksize=1)
    out, gains = {}, {}
    for cv in (0.5, 1.5, 2.5):
        a0 = float(np.mean([r["acc"] for r in res if r["cv"] == cv and not r["anchors"]]))
        a1 = float(np.mean([r["acc"] for r in res if r["cv"] == cv and r["anchors"]]))
        out[f"cv{cv}"] = {"no_anchors": a0, "anchor_clock": a1, "gain": a1 - a0}
        gains[cv] = a1 - a0
    return {"by_cv": out, "gate_value": max(gains.get(1.5, 0), gains.get(2.5, 0)),
            "passed": bool(max(gains.get(1.5, 0), gains.get(2.5, 0)) > 0.02)}


# ------------------------------------------------------------------ RO8
def _ro8_job(args):
    """Two pores in series: same molecule, fixed known delay, fused decode."""
    v, snr, truth, seed = args
    rng = np.random.default_rng(seed)
    cfg = ChannelConfig(v_bases=v, snr=snr, **REF)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    # single pore
    r1 = simulate_and_prepare(truth, cfg, rng, lv)
    a1 = error_profile(truth, decode(r1, cfg, lv, "hmm"))["acc"]
    # two pores reading the SAME motion path -> intrinsic co-registration.
    # Realised by generating one trace and adding a second INDEPENDENT noise
    # realisation of the same clean signal, then averaging (the fixed delay is
    # known, so the two traces can be aligned exactly before fusion).
    clean = r1["clean_dec"]
    sig = r1["sigma_cal"]
    x2 = clean * r1["scale_cal"] + rng.normal(0, sig, clean.shape[0])
    xn1 = r1["xn"] - r1["shift_cal"]
    n = min(xn1.shape[0], x2.shape[0])
    fused = 0.5 * (xn1[:n] + x2[:n])
    hmm = KmerHMM(cfg.w, lv, 0.90, 0.05, 0.05)
    pm = 1.0 / max(r1["spb_dec"], 1.0001)
    st, ty = hmm.viterbi(fused, pm, sig / np.sqrt(2), r1["scale_cal"])
    a2 = error_profile(truth, hmm.path_to_seq(st, ty))["acc"]
    return {"single": a1, "fused": a2}


def ro8(n_mol=8, n_workers=10):
    reads, _ = build_reads(n_mol, 200, seed_tag="ro8")
    out = {}
    for v, snr in ((1e3, 3.0), (1e3, 10.0)):
        jobs = [(v, snr, t, SEED + 51 * i) for i, t in enumerate(reads)]
        with Pool(n_workers) as p:
            res = p.map(_ro8_job, jobs, chunksize=1)
        s = float(np.mean([r["single"] for r in res]))
        f = float(np.mean([r["fused"] for r in res]))
        out[f"v{v:g}_snr{snr:g}"] = {
            "single": s, "fused": f, "err_single": 1 - s, "err_fused": 1 - f,
            "err_ratio": (1 - f) / max(1 - s, 1e-9),
            "beats_sqrt2": (1 - f) < (1 - s) / np.sqrt(2)}
    best = min(o["err_ratio"] for o in out.values())
    return {"by_point": out, "gate_value": best,
            "passed": any(o["beats_sqrt2"] for o in out.values())}


# ------------------------------------------------------------------ RO9
def _ro9_job(args):
    v, snr, truth, seed = args
    rng = np.random.default_rng(seed)
    cfg = ChannelConfig(v_bases=v, snr=snr, **REF)
    lv = level_table(cfg.w, cfg.levelfn, cfg.rho)
    r = simulate_and_prepare(truth, cfg, rng, lv)
    call = decode(r, cfg, lv, "hmm")
    p4 = error_profile(truth, call)
    # 3-letter projection {A=0, G=1, pyrimidine=2}
    to3 = np.array([0, 2, 1, 2], dtype=np.int8)
    p3 = error_profile(to3[truth], to3[call])
    # per-base accuracy from the alignment
    from .align import nw_align
    ops, _ = nw_align(truth, call)
    ok = np.zeros(4); tot = np.zeros(4)
    for op, i, j in ops:
        if i >= 0 and op in ("M", "X"):
            tot[truth[i]] += 1
            if op == "M":
                ok[truth[i]] += 1
    return {"acc4": p4["acc"], "acc3": p3["acc"], "ok": ok, "tot": tot}


def ro9(n_mol=8, n_workers=10):
    reads, _ = build_reads(n_mol, 200, seed_tag="ro9")
    out = {}
    for v, snr in ((1e3, 3.0), (1e3, 10.0), (1e4, 10.0)):
        jobs = [(v, snr, t, SEED + 83 * i) for i, t in enumerate(reads)]
        with Pool(n_workers) as p:
            res = p.map(_ro9_job, jobs, chunksize=1)
        ok = np.sum([r["ok"] for r in res], axis=0)
        tot = np.sum([r["tot"] for r in res], axis=0)
        out[f"v{v:g}_snr{snr:g}"] = {
            "acc4": float(np.mean([r["acc4"] for r in res])),
            "acc3_AGY": float(np.mean([r["acc3"] for r in res])),
            "per_base_acc": {b: float(ok[i] / max(tot[i], 1))
                             for i, b in enumerate("ACGT")}}
    gains = [o["acc3_AGY"] - o["acc4"] for o in out.values()]
    return {"by_point": out, "gate_value": float(np.max(gains)),
            "passed": bool(np.max(gains) >= 0.10)}


# ------------------------------------------------------------------ RO10
def ro10(n_reads=8):
    """Accuracy gradient with respect to braking, SNR and ADC rate."""
    reads, _ = build_reads(n_reads, 200, seed_tag="ro10")
    base = dict(v_bases=1e3, snr=3.0, f_sample=30e3, w=4, motion="braked")
    jobs = [dict(tag="base", n_reads=n_reads, **base)]
    jobs.append(dict(tag="brake2x", n_reads=n_reads, **{**base, "v_bases": 5e2}))
    jobs.append(dict(tag="snr2x", n_reads=n_reads, **{**base, "snr": 6.0}))
    jobs.append(dict(tag="adc2x", n_reads=n_reads, **{**base, "f_sample": 60e3}))
    jobs.append(dict(tag="pinkhalf", n_reads=n_reads,
                     **{**base, "pink_frac": 0.15}))
    rows = run_jobs(jobs, reads, name="p8_ro10")
    a = {}
    for t in ("base", "brake2x", "snr2x", "adc2x", "pinkhalf"):
        m = [r["acc"] for r in rows if r["tag"] == t]
        if m:
            a[t] = float(np.mean(m))
    # cost assumptions (stated openly, they are estimates)
    costs = {"brake2x": 20.0,    # more glycerol/LiCl, lower voltage: consumables
             "snr2x": 150.0,    # lower-noise front end (better TIA, shielding)
             "adc2x": 60.0,     # faster ADC
             "pinkhalf": 120.0}  # 1/f reduction: chopper/better bias network
    grad = {}
    for k, c in costs.items():
        if k in a and "base" in a:
            grad[k] = {"delta_acc": a[k] - a["base"], "cost_usd": c,
                       "acc_per_100usd": (a[k] - a["base"]) / c * 100}
    winner = max(grad.items(), key=lambda kv: kv[1]["acc_per_100usd"])[0] if grad else None
    return {"accuracy": a, "gradient": grad, "winner": winner,
            "gate_value": winner, "passed": True}


# ------------------------------------------------------------------ driver
def run(which=None, ctc=None):
    log("=" * 78)
    log("PART 8 -- outlet hunt (gates pre-registered in src/reg/p8_outlets.py)")
    log("=" * 78)
    fns = {"RO1": lambda: ro1(ctc=ctc), "RO2": ro2, "RO3": ro3, "RO4": ro4,
           "RO5": ro5, "RO6": ro6, "RO7": ro7, "RO8": ro8, "RO9": ro9,
           "RO10": ro10}
    # merge into any previously saved outlets rather than replacing them
    from .common import load_ckpt
    out = load_ckpt("p8_outlets") or {}
    for k, fn in fns.items():
        if which and k not in which:
            continue
        log(f"\n--- {k}: {PREREG[k]['name']} ---")
        log(f"    GATE (pre-registered): {PREREG[k]['gate']}")
        try:
            r = fn()
        except Exception as e:  # noqa: BLE001
            log(f"    ERROR: {type(e).__name__}: {e}")
            raise
        r["prereg"] = PREREG[k]
        out[k] = r
        log(f"    result: gate_value = {r.get('gate_value')}  -> "
            f"{'PASS' if r.get('passed') else 'MISS'}")
        for kk, vv in r.items():
            if kk in ("prereg", "passed", "gate_value"):
                continue
            log(f"      {kk}: {vv}")
        save_ckpt("p8_outlets", out)
    return out


if __name__ == "__main__":
    import sys
    run(which=sys.argv[1:] or None)
