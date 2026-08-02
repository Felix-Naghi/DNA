"""The one parallel worker every session-10 accuracy number goes through.

Contract, deliberately identical in shape to session 9's `src/auto/pool.py` so
a methodology change cannot silently differ between experiments:

A job dict:
    tag        free-form label, carried to the result row
    pore       dict of MPore kwargs
    route      reference route name ('none' | 'oracle' | 'interp' | 'refpore'
               | 'twofreq' | 'selfwin' | 'intref')
    route_kw   kwargs for the route
    lockin     dict of LockIn kwargs, or None -- composed onto the ADDITIVE
               noise only (see mchannel.lockin_pore)
    n_reads    reads to average
    seed       int -- CHANGES the realisation. Verified non-degenerate in B5.
    decoder    decoder variant name (default 'hmm_tuned', session 8's best)
    n_consensus  re-reads per molecule, soft-consensus combined (default 1)

Every row carries `acc_shuffled_control`: the same decode scored against a
shuffled sequence of identical base composition. A row whose accuracy does not
beat its shuffled control is not a result.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from src.reg.align import error_profile
from src.reg.levels import level_table
from src.reg.s8_decoders2 import prep_stats
from src.s10.common10 import SEED, log
from src.s10.mchannel import (MPore, apply_ratio, decode_read, make_reference,
                              prepare, simulate_mult, lockin_pore)

_READS = None
_LV = {}


def _init(reads):
    global _READS
    _READS = [np.asarray(r, dtype=np.int8) for r in reads]
    os.environ.setdefault("OMP_NUM_THREADS", "1")


def _lv(w, levelfn, rho):
    key = (w, levelfn, round(float(rho), 4))
    if key not in _LV:
        _LV[key] = level_table(w, levelfn, rho)
    return _LV[key]


def build_pore(job):
    pore = MPore(**{k: v for k, v in job.get("pore", {}).items()
                    if k in MPore.__dataclass_fields__})
    diag = {"snr_base": pore.snr(200), "noise_sd_pA": pore.noise_sigma_in_band(200),
            "sigma_level_pA": pore.sigma_level(), "i_dc_pA": pore.i_dc(),
            "level_headroom": pore.level_headroom(),
            "physical": pore.physical()}
    if job.get("lockin") is not None:
        pore, d = lockin_pore(pore, job["lockin"])
        diag["lockin"] = {k: d[k] for k in ("f_mod", "carrier_atten",
                                            "i_white_eff_pA_rtHz", "f_c_eff_Hz",
                                            "spread_frac_eff", "flags",
                                            "feasible")}
    diag["snr_effective"] = pore.snr(200)
    diag["noise_sd_eff_pA"] = pore.noise_sigma_in_band(200)
    return pore, diag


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
    reads = _READS[:n_reads]
    if len(reads) < n_reads:
        raise RuntimeError(f"molecule pool holds {len(reads)} < {n_reads} asked")

    accs, ctrls, snr_emp, resid = [], [], [], []
    cfg7 = pore.as_channel7()
    for bases in reads:
        calls, posts = [], []
        for _ in range(n_cons):
            sim = simulate_mult(bases, pore, rng, lv)
            ref, cost = make_reference(route, sim, pore, rng, **rkw)
            x = apply_ratio(sim, ref, pore)
            # empirical residual noise AFTER the reference operation, in pA:
            # the honest measure of what the front end achieved.
            resid.append(float(np.std(x - sim["clean_in"] - np.mean(x))))
            r = prepare(sim, x, pore)
            if n_cons == 1:
                calls.append(decode_read(r, pore, lv, dec, prep_stats(r)))
            else:
                # session 8's soft consensus needs per-base posteriors, so the
                # multi-read path decodes with `soft_calls`. It uses the SAME
                # tuned-HMM constants as `hmm_tuned`, so the N=1 and N>1 arms
                # remain the same decoder.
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


def _consensus(calls):
    """Majority-vote consensus over equal-length calls after simple length
    reconciliation. Session 8's soft consensus needs per-read posteriors that
    `decode_variant` does not return; a plain vote is used instead and is
    applied IDENTICALLY to every arm, so the comparison stands."""
    from src.reg.align import error_profile  # noqa: F401
    L = int(np.median([len(c) for c in calls]))
    mat = []
    for c in calls:
        c = np.asarray(c)
        if len(c) >= L:
            mat.append(c[:L])
        else:
            mat.append(np.concatenate([c, np.zeros(L - len(c), dtype=c.dtype)]))
    mat = np.stack(mat)
    out = np.zeros(L, dtype=np.int8)
    for i in range(L):
        out[i] = np.bincount(mat[:, i], minlength=4).argmax()
    return out


def run(jobs, reads, label="", n_workers=None, quiet=False):
    if not jobs:
        return []
    n_workers = n_workers or max(1, min(22, (os.cpu_count() or 4) - 2))
    t0 = time.time()
    rows = []
    if not quiet:
        log(f"    [{label}] {len(jobs)} jobs / {n_workers} workers")
    with Pool(n_workers, initializer=_init, initargs=(reads,)) as pool:
        for i, r in enumerate(pool.imap_unordered(_one, jobs, 1)):
            rows.append(r)
            if not quiet:
                step = max(1, len(jobs) // 4)
                if (i + 1) % step == 0 or i + 1 == len(jobs):
                    el = time.time() - t0
                    log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s "
                        f"eta {el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


def get_reads(n=None, read_len=None):
    from src.reg.s8_grid import build_reads8
    from src.s10.common10 import N_MOL, READ_LEN
    reads, _ = build_reads8(n or N_MOL, read_len or READ_LEN, "s10")
    return reads
