"""Session-7 parallel sweep engine over Channel7 configs.

Same contract as `grid.py`: a list of job dicts -> a list of measured rows,
checkpointed to results/ckpt7/. Every job carries its own shuffled-sequence
control, and every row records the DERIVED snr / pink ratio so the phase
diagram can be plotted against physical axes.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from .channel7 import Channel7
from .common import SEED, stable_hash
from .common7 import load_ckpt7, log, save_ckpt7
from .evaluate import read_sampler
from .evaluate7 import eval_config7
from .levels import level_table
from .common import load_genomes

_READS = None
_PRIOR = None
_LV = {}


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
    res = eval_config7(reads, cfg, rng, decoder=job.get("decoder", "hmm"),
                       lv=lv, log_prior=prior, blind=job.get("blind", False),
                       target_spb=float(job.get("target_spb", 32.0)),
                       shuffled_control=True)
    res.update({k: job[k] for k in job if k != "tag"})
    res["tag"] = job.get("tag", "")
    res["secs"] = time.time() - t0
    return res


def build_reads7(n_reads=8, read_len=200, seed_tag="s7"):
    _, seqs = load_genomes()
    rng = np.random.default_rng(SEED + stable_hash(seed_tag, 10 ** 6))
    return read_sampler(seqs, n_reads, read_len, rng), seqs


def run_jobs7(jobs, reads, prior=None, n_workers=None, name=None, resume=True,
              chunksize=1):
    if name and resume:
        prev = load_ckpt7(name)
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
            step = max(1, len(jobs) // 25)
            if (i + 1) % step == 0 or i + 1 == len(jobs):
                el = time.time() - t0
                eta = el / (i + 1) * (len(jobs) - i - 1)
                log(f"    {i+1:5d}/{len(jobs)}  elapsed {el:6.0f}s  eta {eta:6.0f}s")
    if name:
        save_ckpt7(name, {"rows": rows, "n_jobs": len(jobs)})
    return rows
