"""Session-8 parallel sweep engine.

Same contract as grid7.run_jobs7 -- a list of job dicts -> a list of measured
rows, checkpointed to results/ckpt8/ -- but each job can additionally request
the Part V ceiling decoders (oracle_clock, genie) on the SAME simulated reads,
so the ladder rungs are paired rather than independently sampled.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from .align import error_profile
from .channel7 import Channel7
from .common import SEED, load_genomes, stable_hash
from .evaluate import decode, read_sampler
from .evaluate7 import simulate_and_prepare7
from .levels import level_table
from .s8_common import load_ckpt8, log, save_ckpt8
from .s8_decoders import eval_ceilings

_READS = None
_PRIOR = None
_LV = {}

# Part D' decoder variants dispatched through s8_decoders2.decode_variant.
D2_KINDS = ("hmm_tuned", "erlang", "erlang4", "whiten", "denoise", "events")


def _init(reads, prior):
    global _READS, _PRIOR
    _READS = [np.asarray(r, dtype=np.int8) for r in reads]
    _PRIOR = None if prior is None else np.asarray(prior, dtype=np.float64)
    os.environ.setdefault("OMP_NUM_THREADS", "1")


def _lv(w, levelfn, rho):
    key = (w, levelfn, round(float(rho), 4))
    if key not in _LV:
        _LV[key] = level_table(w, levelfn, rho)
    return _LV[key]


def _run_job(job):
    t0 = time.time()
    kw = {k: v for k, v in job.items() if k in Channel7.__dataclass_fields__}
    cfg = Channel7(**kw)
    lv = _lv(cfg.w, cfg.levelfn, cfg.rho)
    reads = _READS[:int(job.get("n_reads", 8))]
    prior = _PRIOR if job.get("use_prior", False) else None
    if prior is not None and prior.shape[0] != 4 ** (cfg.w - 1):
        prior = None
    rng = np.random.default_rng(
        SEED + (stable_hash(job.get("tag", ""), 10 ** 6))
        + int(job.get("rep", 0)) * 7919)
    target_spb = float(job.get("target_spb", 32.0))
    want = list(job.get("decoders", ["hmm"]))

    acc = {k: [] for k in want}
    subs, inss, dels, ctrl, spbs, dwl = [], [], [], [], [], []
    fracs = []
    for bases in reads:
        r = simulate_and_prepare7(bases, cfg, rng, lv, target_spb)
        if "hmm" in want:
            call = decode(r, cfg, lv, "hmm", prior, job.get("blind", False),
                          q_skip=float(job.get("q_skip", 0.05)),
                          q_back=float(job.get("q_back", 0.05)),
                          posterior=bool(job.get("posterior", False)))
            p = error_profile(bases, call)
            acc["hmm"].append(p["acc"])
            subs.append(p["sub_rate"]); inss.append(p["ins_rate"])
            dels.append(p["del_rate"])
            sh = bases.copy(); rng.shuffle(sh)
            ctrl.append(error_profile(sh, call)["acc"])
        if "threshold" in want:
            call = decode(r, cfg, lv, "threshold", prior, job.get("blind", False))
            acc["threshold"].append(error_profile(bases, call)["acc"])
        d2 = [k for k in want if k in D2_KINDS]
        if d2:
            from .s8_decoders2 import decode_variant, prep_stats
            st = prep_stats(r, oracle=not job.get("blind_noise", False))
            for k in d2:
                call = decode_variant(r, cfg, lv, k, st, prior)
                p = error_profile(bases, call)
                acc[k].append(p["acc"])
                if k == job.get("primary", ""):
                    subs.append(p["sub_rate"]); inss.append(p["ins_rate"])
                    dels.append(p["del_rate"])
                    sh = bases.copy(); rng.shuffle(sh)
                    ctrl.append(error_profile(sh, call)["acc"])
        if "oracle_clock" in want or "genie" in want:
            c = eval_ceilings(r, cfg, lv, bases)
            if "oracle_clock" in want:
                acc["oracle_clock"].append(c["acc_oracle_clock"])
            if "genie" in want:
                acc["genie"].append(c["acc_genie"])
            dwl.append(c.get("mean_dwell_samples", np.nan))
        spbs.append(r["spb_dec"])
        fracs.append(r["frac_bases_presented"])

    nb = int(np.mean([len(b) for b in reads]))
    res = {k: job[k] for k in job if k not in ("tag", "decoders")}
    res.update({
        "tag": job.get("tag", ""),
        "n_reads": len(reads),
        "samples_per_base": cfg.samples_per_base(),
        "spb_decoded": float(np.mean(spbs)),
        "snr_raw": cfg.snr(nb),
        "snr_decimated": cfg.snr_decimated(nb, target_spb),
        "pink_white_ratio": cfg.pink_white_ratio(nb),
        "pink_frac": cfg.pink_frac(nb),
        "sigma_level_pA": cfg.sigma_level(),
        "frac_bases_presented": float(np.mean(fracs)),
        "secs": time.time() - t0,
    })
    for k in want:
        if acc[k]:
            res[f"acc_{k}"] = float(np.mean(acc[k]))
            res[f"acc_{k}_sd"] = float(np.std(acc[k]))
    if subs:
        res.update(sub_rate=float(np.mean(subs)), ins_rate=float(np.mean(inss)),
                   del_rate=float(np.mean(dels)),
                   acc_shuffled_control=float(np.mean(ctrl)))
    if dwl:
        res["mean_dwell_samples"] = float(np.nanmean(dwl))
    return res


def build_reads8(n_reads=24, read_len=200, seed_tag="s8"):
    _, seqs = load_genomes()
    rng = np.random.default_rng(SEED + stable_hash(seed_tag, 10 ** 6))
    return read_sampler(seqs, n_reads, read_len, rng), seqs


def run_jobs8(jobs, reads, prior=None, n_workers=None, name=None, resume=True,
              chunksize=1):
    if name and resume:
        prev = load_ckpt8(name)
        if prev is not None and len(prev.get("rows", [])) == len(jobs):
            log(f"  [{name}] loaded {len(prev['rows'])} cached rows")
            return prev["rows"]
    n_workers = n_workers or max(1, min(20, (os.cpu_count() or 4) - 4))
    t0 = time.time()
    rows = []
    log(f"  [{name}] running {len(jobs)} jobs on {n_workers} workers ...")
    with Pool(n_workers, initializer=_init, initargs=(reads, prior)) as pool:
        for i, r in enumerate(pool.imap_unordered(_run_job, jobs, chunksize)):
            rows.append(r)
            step = max(1, len(jobs) // 20)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                eta = el / (i + 1) * (len(jobs) - i - 1)
                log(f"    {i+1:5d}/{len(jobs)}  elapsed {el:6.0f}s  eta {eta:6.0f}s")
    if name:
        save_ckpt8(name, {"rows": rows, "n_jobs": len(jobs)})
    return rows
