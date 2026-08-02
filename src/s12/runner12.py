"""Pool-aware runner: the session-10 worker with the molecule pool as a JOB
FIELD instead of a process-global.

WHY. `src/s10/runner.run` hands ONE `reads` list to the Pool initialiser, so
every job in a batch shares one molecule pool and a pool-averaged measurement
degenerates into one job per `run()` call -- 22 workers idle while one job
runs. Session 12 averages every headline over 8 pools, so the pool has to be
per-job.

WHAT IS UNCHANGED. `_one` below is `src/s10/runner._one` verbatim except for
the single line that selects the reads. Same simulate_mult, same reference
routes, same prepare, same decoder, same shuffled control, same rng
consumption order -- so a job on pool p here is bit-identical to the same job
run through the session-10 runner on that pool's reads. `selfcheck()` asserts
exactly that, and Part 1's harness runs it.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from src.reg.align import error_profile
from src.reg.levels import level_table
from src.reg.s8_decoders2 import prep_stats
from src.s10.common10 import log
from src.s10.mchannel import (apply_ratio, decode_read, make_reference,
                              prepare, simulate_mult)
from src.s10.runner import build_pore
from src.s11.reads11 import pool as _pool

SEED = 1337
_POOLS = {}
_LV = {}


def _init(pool_ids):
    global _POOLS
    _POOLS = {int(p): [np.asarray(r, dtype=np.int8) for r in _pool(int(p))]
              for p in pool_ids}
    os.environ.setdefault("OMP_NUM_THREADS", "1")


def _lv(w, levelfn, rho):
    key = (w, levelfn, round(float(rho), 4))
    if key not in _LV:
        _LV[key] = level_table(w, levelfn, rho)
    return _LV[key]


def _one(job):
    t0 = time.time()
    pore, diag = build_pore(job)
    lv = _lv(pore.w, pore.levelfn, pore.rho_lv)
    n_reads = int(job.get("n_reads", 16))
    n_cons = int(job.get("n_consensus", 1))
    route = job.get("route", "none")
    rkw = dict(job.get("route_kw", {}))
    dec = job.get("decoder", "hmm_tuned")
    seed = int(job.get("seed", SEED))
    rng = np.random.default_rng(seed)
    reads = _POOLS[int(job.get("pool", 0))][:n_reads]     # <-- the only change
    if len(reads) < n_reads:
        raise RuntimeError(f"molecule pool holds {len(reads)} < {n_reads}")

    accs, ctrls, snr_emp, resid = [], [], [], []
    cfg7 = pore.as_channel7()
    for bases in reads:
        calls, posts = [], []
        for _ in range(n_cons):
            sim = simulate_mult(bases, pore, rng, lv)
            ref, cost = make_reference(route, sim, pore, rng, **rkw)
            x = apply_ratio(sim, ref, pore)
            resid.append(float(np.std(x - sim["clean_in"] - np.mean(x))))
            r = prepare(sim, x, pore)
            if n_cons == 1:
                calls.append(decode_read(r, pore, lv, dec, prep_stats(r)))
            else:
                from src.reg.s8_partB import soft_calls
                c, p = soft_calls(r, cfg7, lv)
                calls.append(c)
                posts.append(p)
        if n_cons == 1:
            call = calls[0]
        else:
            from src.reg.s8_partB import soft_consensus
            call = soft_consensus(calls, posts)
        p = error_profile(bases, call)
        accs.append(p["acc"])
        sh = bases.copy()
        rng.shuffle(sh)
        ctrls.append(error_profile(sh, call)["acc"])

    out = {
        "tag": job.get("tag", ""), "route": route, "route_kw": rkw,
        "pool": int(job.get("pool", 0)),
        "n_reads": len(reads), "n_consensus": n_cons, "seed": seed,
        "acc": float(np.mean(accs)), "acc_sd": float(np.std(accs)),
        "acc_sem": float(np.std(accs) / max(np.sqrt(len(accs)), 1.0)),
        "acc_shuffled_control": float(np.mean(ctrls)),
        "resid_sd_pA": float(np.mean(resid)),
        "diag": diag, "secs": time.time() - t0,
        "pore": dict(job.get("pore", {})),
    }
    for k, v in job.items():
        if k not in out and k not in ("pore", "lockin", "route_kw"):
            out[k] = v
    return out


def run(jobs, label="", n_workers=None, quiet=False):
    if not jobs:
        return []
    pool_ids = sorted({int(j.get("pool", 0)) for j in jobs})
    n_workers = n_workers or max(1, min(22, (os.cpu_count() or 4) - 2))
    t0 = time.time()
    rows = []
    if not quiet:
        log(f"    [{label}] {len(jobs)} jobs / {n_workers} workers / "
            f"{len(pool_ids)} pools")
    with Pool(n_workers, initializer=_init, initargs=(pool_ids,)) as pl:
        for i, r in enumerate(pl.imap_unordered(_one, jobs, 1)):
            rows.append(r)
            if not quiet:
                step = max(1, len(jobs) // 4)
                if (i + 1) % step == 0 or i + 1 == len(jobs):
                    el = time.time() - t0
                    log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s "
                        f"eta {el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


def selfcheck(verbose=False):
    """runner12 on pool p == session-10 runner on pool p's reads, bit-for-bit."""
    from src.s10.runner import run as run10
    from src.s11.part1 import win_pore
    kw, _ = win_pore()
    job = dict(tag="sc", route="none", pore=dict(kw), n_reads=8, seed=SEED)
    out = {}
    for pid in (0, 3):
        a = run([dict(job, pool=pid)], "sc", quiet=True)[0]
        b = run10([dict(job)], _pool(pid), "sc", quiet=True)[0]
        out[f"acc_pool{pid}"] = (repr(a["acc"]), repr(b["acc"]))
        out[f"identical_pool{pid}"] = bool(
            a["acc"] == b["acc"]
            and a["acc_shuffled_control"] == b["acc_shuffled_control"]
            and a["resid_sd_pA"] == b["resid_sd_pA"])
    ok = all(v for k, v in out.items() if k.startswith("identical"))
    if verbose:
        for k, v in out.items():
            print(f"  {k:24s} {v}")
    return bool(ok), out


if __name__ == "__main__":
    ok, o = selfcheck(verbose=True)
    print("runner12 selfcheck", ok)
