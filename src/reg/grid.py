"""Parallel sweep engine: a list of job dicts -> measured error profiles.

All parts that need a sweep go through this so the methodology (reads, seeds,
controls, calibration) is identical everywhere. Jobs are executed across the
CPU cores with multiprocessing; the GPU is left free for the CTC training.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from .channel import ChannelConfig
from .common import load_ckpt, load_genomes, log, save_ckpt, SEED, stable_hash
from .decoders import markov_prior
from .evaluate import eval_config, read_sampler
from .levels import level_table

_READS = None
_LV = {}
_PRIOR = None


def _init(reads, prior):
    global _READS, _PRIOR
    _READS = [np.asarray(r, dtype=np.int8) for r in reads]
    _PRIOR = None if prior is None else np.asarray(prior, dtype=np.float64)
    os.environ.setdefault("OMP_NUM_THREADS", "1")


def _lv(w, levelfn, rho):
    key = (w, levelfn, round(rho, 4))
    if key not in _LV:
        _LV[key] = level_table(w, levelfn, rho)
    return _LV[key]


def _run_job(job):
    t0 = time.time()
    cfg_kw = {k: v for k, v in job.items()
              if k in ChannelConfig.__dataclass_fields__}
    cfg = ChannelConfig(**cfg_kw)
    lv = _lv(cfg.w, cfg.levelfn, cfg.rho)
    decoder = job.get("decoder", "hmm")
    n_reads = job.get("n_reads", 6)
    reads = _READS[:n_reads]
    prior = _PRIOR if job.get("use_prior", False) else None
    if prior is not None and prior.shape[0] != 4 ** (cfg.w - 1):
        prior = None            # prior order must match the state space
    rng = np.random.default_rng(SEED + (stable_hash(job.get("tag", ""), 10 ** 6))
                                + int(job.get("rep", 0)) * 7919)
    res = eval_config(reads, cfg, rng, decoder=decoder, lv=lv,
                      log_prior=prior, blind=job.get("blind", False),
                      shuffled_control=True,
                      spb_cap=job.get("spb_cap", None))
    res.update({k: job[k] for k in job if k not in ("tag",)})
    res["tag"] = job.get("tag", "")
    res["secs"] = time.time() - t0
    return res


def build_reads(n_reads=8, read_len=200, seed_tag="grid"):
    _, seqs = load_genomes()
    rng = np.random.default_rng(SEED + stable_hash(seed_tag, 10 ** 6))
    return read_sampler(seqs, n_reads, read_len, rng), seqs


def run_jobs(jobs, reads, prior=None, n_workers=None, name=None, resume=True,
             chunksize=1):
    """Execute jobs in parallel with progress + checkpointing."""
    if name and resume:
        prev = load_ckpt(name)
        if prev is not None and len(prev.get("rows", [])) == len(jobs):
            log(f"  [{name}] loaded {len(prev['rows'])} cached rows")
            return prev["rows"]
    # 12 workers, not 20: each worker holds its own numpy/level tables and the
    # HMM backpointer arrays, and the box also has to hold the GPU trainer.
    n_workers = n_workers or max(1, min(12, (os.cpu_count() or 4) - 2))
    t0 = time.time()
    rows = []
    log(f"  running {len(jobs)} jobs on {n_workers} workers ...")
    with Pool(n_workers, initializer=_init, initargs=(reads, prior)) as pool:
        for i, r in enumerate(pool.imap_unordered(_run_job, jobs, chunksize)):
            rows.append(r)
            if (i + 1) % max(1, len(jobs) // 20) == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                eta = el / (i + 1) * (len(jobs) - i - 1)
                log(f"    {i+1:5d}/{len(jobs)}  elapsed {el:6.0f}s  eta {eta:6.0f}s")
    if name:
        save_ckpt(name, {"rows": rows, "n_jobs": len(jobs)})
    return rows


def sequence_prior(order, seqs=None, tag="prior"):
    """Order-N Markov log-prior from the 543 cached genomes (outlet RO3)."""
    ck = load_ckpt(f"prior_order{order}")
    if ck is not None:
        return np.asarray(ck["log_prior"], dtype=np.float64)
    if seqs is None:
        _, seqs = load_genomes()
    lp = markov_prior(seqs, order)
    save_ckpt(f"prior_order{order}", {"log_prior": lp.tolist(), "order": order})
    return lp
