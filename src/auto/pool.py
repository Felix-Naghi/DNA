"""The parallel worker every session-9 experiment goes through.

One worker function, one contract. Every experiment in the night is expressed
as a list of job dicts handed to `run_jobs`, so a methodology change cannot
silently differ between Q2.1 and Q3.4.

A job dict:
    tag         str, free-form label carried through to the result row
    cfg         dict of Channel7 kwargs -- the DC/baseband channel
    lockin      dict of LockIn kwargs, or None. If present, the channel is
                mapped through `lockin_equivalent` INSIDE the worker.
    diff_rho    float or None. If present, `differential_equivalent` is applied
                BEFORE the lock-in mapping (the physical order -- see
                lockin.combined_equivalent).
    decoders    list of decoder names to run on the SAME simulated reads
    n_reads     how many reads
    seed        int
    target_spb  decoder-side decimation target (default 32, session 8's choice)
    baseline_kw dict for the Q2.4 decoder
    shuffle_truth  bool -- LEAKAGE AUDIT. If True the decoder is given the real
                trace but scored against a SHUFFLED truth, and the run must
                collapse to chance. Used automatically on any result > 0.98.

Accuracy is always reported alongside `acc_shuffled_control`, the same control
session 6/7/8 used: the same call scored against a shuffled sequence of
identical composition.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from src.reg.align import error_profile
from src.reg.channel7 import Channel7
from src.reg.evaluate import decode as decode6
from src.reg.evaluate7 import simulate_and_prepare7
from src.reg.levels import level_table
from src.reg.s8_decoders import eval_ceilings
from src.reg.s8_decoders2 import decode_variant, prep_stats
from src.auto.basedec import decode_baseline_hmm, drift_rate_from_cfg
from src.auto.common import SEED, log
from src.auto.lockin import LockIn, differential_equivalent, lockin_equivalent

_READS = None
_PRIOR = None
_LV = {}

S8_VARIANTS = ("hmm_tuned", "erlang", "erlang4", "whiten", "denoise", "events")
CEILINGS = ("oracle_clock", "genie")


def _init(reads, prior=None):
    global _READS, _PRIOR
    _READS = [np.asarray(r, dtype=np.int8) for r in reads]
    _PRIOR = None if prior is None else np.asarray(prior, dtype=np.float64)
    os.environ.setdefault("OMP_NUM_THREADS", "1")


def _lv(w, levelfn, rho):
    key = (w, levelfn, round(float(rho), 4))
    if key not in _LV:
        _LV[key] = level_table(w, levelfn, rho)
    return _LV[key]


def build_channel(job, n_bases=200):
    """Apply the front-end mappings to a job's channel. Returns (cfg, diag)."""
    cfg = Channel7(**{k: v for k, v in job.get("cfg", {}).items()
                      if k in Channel7.__dataclass_fields__})
    diag = {"snr_base": float(cfg.snr(n_bases)), "f_c_base": cfg.f_c}
    if job.get("diff_rho") is not None:
        cfg, d = differential_equivalent(cfg, float(job["diff_rho"]), n_bases,
                                         bool(job.get("diff_ref_signal", False)))
        diag["differential"] = d
    if job.get("lockin") is not None:
        li = LockIn(**job["lockin"])
        cfg, d = lockin_equivalent(cfg, li, n_bases)
        diag["lockin"] = d
    diag["snr_effective"] = float(cfg.snr(n_bases))
    diag["f_c_effective"] = cfg.f_c
    diag["spread_frac_effective"] = cfg.spread_frac
    return cfg, diag


def _job(job):
    t0 = time.time()
    cfg, diag = build_channel(job)
    lv = _lv(cfg.w, cfg.levelfn, cfg.rho)
    n_reads = int(job.get("n_reads", 8))
    reads = _READS[:n_reads]
    if job.get("reads") is not None:
        reads = [np.asarray(b, dtype=np.int8) for b in job["reads"]]
    rng = np.random.default_rng(int(job.get("seed", SEED)))
    target_spb = float(job.get("target_spb", 32.0))
    want = list(job.get("decoders", ["hmm_tuned"]))
    bkw = dict(job.get("baseline_kw", {}))
    prior = _PRIOR if job.get("use_prior", False) else None
    if prior is not None and prior.shape[0] != 4 ** (cfg.w - 1):
        prior = None
    shuffle_truth = bool(job.get("shuffle_truth", False))

    acc = {k: [] for k in want}
    prof = {k: {"ins": [], "del": [], "sub": []} for k in want}
    ctrl, spbs, fracs = [], [], []

    for bases in reads:
        r = simulate_and_prepare7(bases, cfg, rng, lv, target_spb)
        truth = bases
        if shuffle_truth:
            truth = bases.copy()
            rng.shuffle(truth)
        st = None
        for k in want:
            if k in CEILINGS:
                continue
            if k == "hmm":
                call = decode6(r, cfg, lv, "hmm", prior, False)
            elif k == "threshold":
                call = decode6(r, cfg, lv, "threshold", prior, False)
            elif k in S8_VARIANTS:
                st = st if st is not None else prep_stats(r)
                call = decode_variant(r, cfg, lv, k, st, prior)
            elif k == "baseline":
                st = st if st is not None else prep_stats(r)
                dr = drift_rate_from_cfg(cfg, r["spb_dec"])
                dr *= float(bkw.get("drift_scale", 1.0))
                call = decode_baseline_hmm(
                    st["xn"], st["spb"], cfg.w, lv, st["sigma"], st["scale"],
                    log_prior=prior,
                    n_bins=int(bkw.get("n_bins", 9)),
                    span=float(bkw.get("span", 1.5)),
                    drift_rate=dr)
            else:
                raise ValueError(f"unknown decoder {k}")
            p = error_profile(truth, call)
            acc[k].append(p["acc"])
            prof[k]["ins"].append(p["ins_rate"])
            prof[k]["del"].append(p["del_rate"])
            prof[k]["sub"].append(p["sub_rate"])
            if k == want[0]:
                sh = bases.copy(); rng.shuffle(sh)
                ctrl.append(error_profile(sh, call)["acc"])
        if any(k in CEILINGS for k in want):
            c = eval_ceilings(r, cfg, lv, truth)
            for k in CEILINGS:
                if k in want:
                    acc[k].append(c[f"acc_{k}"])
        spbs.append(r["spb_dec"])
        fracs.append(r["frac_bases_presented"])

    nb = int(np.mean([len(b) for b in reads]))
    out = {
        "tag": job.get("tag", ""),
        "n_reads": len(reads),
        "seed": int(job.get("seed", SEED)),
        "snr_raw": float(cfg.snr(nb)),
        "snr_decimated": float(cfg.snr_decimated(nb, target_spb)),
        "f_c": float(cfg.f_c),
        "spread_frac": float(cfg.spread_frac),
        "i_white": float(cfg.i_white),
        "samples_per_base": float(cfg.samples_per_base()),
        "spb_decoded": float(np.mean(spbs)),
        "frac_bases_presented": float(np.mean(fracs)),
        "diag": diag,
        "secs": time.time() - t0,
        "shuffle_truth": shuffle_truth,
        # the sampled/assigned channel is kept on the row so downstream
        # attribution (Q3.4's variance ranking) never has to re-derive it
        "cfg": dict(job.get("cfg", {})),
    }
    for k in want:
        if acc[k]:
            out[f"acc_{k}"] = float(np.mean(acc[k]))
            out[f"acc_{k}_sd"] = float(np.std(acc[k]))
            out[f"acc_{k}_sem"] = float(np.std(acc[k])
                                        / max(np.sqrt(len(acc[k])), 1.0))
            if prof[k]["ins"]:
                out[f"ins_{k}"] = float(np.mean(prof[k]["ins"]))
                out[f"del_{k}"] = float(np.mean(prof[k]["del"]))
                out[f"sub_{k}"] = float(np.mean(prof[k]["sub"]))
    if ctrl:
        out["acc_shuffled_control"] = float(np.mean(ctrl))
    for k, v in job.items():
        if k in ("cfg", "lockin", "decoders", "reads", "baseline_kw"):
            continue
        if k not in out:
            out[k] = v
    return out


def run_jobs(jobs, reads, n_workers=None, label="", quiet=False, prior=None):
    if not jobs:
        return []
    n_workers = n_workers or max(1, min(22, (os.cpu_count() or 4) - 2))
    t0 = time.time()
    rows = []
    if not quiet:
        log(f"    [{label}] {len(jobs)} jobs on {n_workers} workers")
    with Pool(n_workers, initializer=_init, initargs=(reads, prior)) as pool:
        for i, r in enumerate(pool.imap_unordered(_job, jobs, 1)):
            rows.append(r)
            if not quiet:
                step = max(1, len(jobs) // 5)
                if (i + 1) % step == 0 or i + 1 == len(jobs):
                    el = time.time() - t0
                    log(f"      [{label}] {i+1}/{len(jobs)} "
                        f"{el:.0f}s eta {el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows
