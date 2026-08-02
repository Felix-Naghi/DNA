"""Session-12 continuation: a runner that can draw the k-mer LEVEL MAP itself.

WHY THIS FILE EXISTS. `coherent._one` can select one of two named level maps
(`level_spec = (kind, draw)`, kind in {"s10", "span"}). X5 needs exactly that.
Q8d needs more: it sweeps the level map's GENERATIVE PARAMETERS -- the
idiosyncratic fraction rho, the constriction profile's spread in bases, and the
shape of the position weighting -- because if some maps clear 0.90 and others do
not then a fabricated pore is a lottery ticket and has to be priced as one.

`coherent.py` is NOT edited: a driver was running against it when this file was
written, and changing a module under a live worker pool would mean two items in
one session were measured with different code. `_one2` is therefore a copy of
`coherent._one` with one branch added, and `W0` (part_q8) asserts that the copy
reproduces `coherent._one` bit-for-bit on the shared path before any Q8 number
is scored.

THE MAP MODEL (unchanged from `reg/levels.level_table`, only parameterised):

    level(kmer) = sqrt(1 - rho^2) * standardise( sum_j g_j c[base_j] )
                + rho * eps(kmer)                       eps ~ N(0,1) iid
    then standardised to zero mean / unit variance across k-mers.

    g_j   position weighting over the w window slots
    rho   idiosyncratic (non-additive) fraction
    eps   the DRAW: default_rng(1337 + 991 w + 7919 draw)

  draw 0 with weighting = gauss(sd 0.9 bases, centred) reproduces
  `levels.level_table(w, "full4", rho)` EXACTLY -- that is the map every
  accuracy number in sessions 6 to 12 was measured on.
"""
from __future__ import annotations

import os
import time
from multiprocessing import Pool

import numpy as np

from src.reg.align import error_profile
from src.reg.levels import C_VEC, kmer_bases, level_table
from src.reg.s8_decoders2 import prep_stats
from src.s10.common10 import log
from src.s10.mchannel import (apply_ratio, decode_read, make_reference,
                              prepare, simulate_mult)
from src.s10.runner import build_pore
from src.s11.geom11 import BASE_RISE_NM, profile_sd
from src.s12.coherent import _init, cells, coherent_pore, prepare_blind  # noqa
from src.s12.coherent import _one as _one_ref
from src.s12.coherent import level_draw_table

SEED = 1337
DRAW_STRIDE = 7919


# ---------------------------------------------------------------------------
# the map
# ---------------------------------------------------------------------------
def weights(w: int, mode: str = "gauss", spread_bases: float = None,
            center_frac: float = 0.5) -> np.ndarray:
    """Position weighting over the w window slots, normalised to sum 1.

    gauss    one Gaussian bump (the model every prior session used)
    uniform  every base in the window read equally -- the limit a long
             constriction approaches
    edge     two bumps, at the first and last slot: a pore whose sensitivity
             peaks where the strand enters and leaves the constriction
    """
    j = np.arange(int(w), dtype=np.float64)
    sd = float(profile_sd(int(w)) if spread_bases is None else spread_bases)
    sd = max(sd, 1e-6)
    if mode == "uniform":
        g = np.ones(int(w), dtype=np.float64)
    elif mode == "edge":
        g = (np.exp(-0.5 * (j / sd) ** 2)
             + np.exp(-0.5 * ((j - (w - 1)) / sd) ** 2))
    elif mode == "gauss":
        c = float(center_frac) * (int(w) - 1)
        g = np.exp(-0.5 * ((j - c) / sd) ** 2)
    else:
        raise ValueError(f"unknown weighting mode {mode!r}")
    return g / g.sum()


def map_spec(kind="span", draw=0, rho=0.55, mode="gauss", spread_bases=None,
             center_frac=0.5) -> dict:
    """A fully explicit level-map specification. `kind` is a shorthand:

      s10    the historical map: gauss, sd 0.9 bases, centred
      span   the session-12 spanning profile: gauss, sd w/4, centred
      custom whatever the remaining fields say
    """
    if kind == "s10":
        mode, spread_bases, center_frac = "gauss", 0.9, 0.5
    elif kind == "span":
        mode, spread_bases, center_frac = "gauss", None, 0.5
    return {"kind": kind, "draw": int(draw), "rho": float(rho), "mode": mode,
            "spread_bases": (None if spread_bases is None
                             else float(spread_bases)),
            "center_frac": float(center_frac)}


def map_table(w: int, spec: dict) -> np.ndarray:
    """The level map for one spec. Deterministic in (w, spec)."""
    w = int(w)
    rho = float(spec.get("rho", 0.55))
    g = weights(w, spec.get("mode", "gauss"), spec.get("spread_bases"),
                spec.get("center_frac", 0.5))
    kb = kmer_bases(w)
    add = (C_VEC[kb] * g).sum(axis=1)
    add = (add - add.mean()) / (add.std() + 1e-12)
    eps = np.random.default_rng(SEED + 991 * w
                                + DRAW_STRIDE * int(spec.get("draw", 0))
                                ).normal(0, 1, 4 ** w)
    lv = np.sqrt(max(1e-12, 1.0 - rho ** 2)) * add + rho * eps
    # standardise EXACTLY as `levels.level_table` does -- dividing by
    # (std + 1e-12) instead, as `coherent.level_draw_table` does, shifts every
    # level by ~2.5e-12 and breaks bit-equality with the historical map. That is
    # far below any measurable effect, but "byte-identical to the map sessions
    # 6-12 used" is a claim this session makes in writing, so it is made true
    # here rather than approximately true.
    s = lv.std()
    return (lv - lv.mean()) / (s if s > 1e-12 else 1.0)


def map_properties(lv: np.ndarray, sigma_lv: float) -> dict:
    """Properties of a level map computable WITHOUT running the simulator.

    If one of these predicts accuracy, a fabricated pore can be graded from a
    level histogram instead of from a sequencing run -- which is the whole
    point of asking which map properties make a good pore.
    """
    from src.reg.levels import separable_fraction
    lv = np.asarray(lv, dtype=np.float64)
    order = np.sort(lv)
    gaps = np.diff(order)
    sep = separable_fraction(lv, float(sigma_lv), dmin=2.0)
    sep_half = separable_fraction(lv, float(sigma_lv), dmin=0.5)
    nn = np.minimum(np.r_[gaps, np.inf], np.r_[np.inf, gaps])
    return {"n_kmers": int(lv.size),
            "sd": float(lv.std()),
            "iqr": float(np.subtract(*np.percentile(lv, [75, 25]))),
            "kurtosis": float(((lv - lv.mean()) ** 4).mean()
                              / max(lv.var() ** 2, 1e-12)),
            "mean_gap": float(gaps.mean()),
            "median_gap": float(np.median(gaps)),
            "min_gap": float(gaps.min()),
            "mean_nn_over_sigma": float(nn[np.isfinite(nn)].mean()
                                        / max(sigma_lv, 1e-12)),
            "n_clusters": int(sep["n_clusters"]),
            "clusters_per_kmer": float(sep["n_clusters"] / lv.size),
            "pair_frac_sep": float(sep["pair_frac_sep"]),
            "isolated_frac": float(sep["isolated_frac"]),
            # dmin = 2 sigma merges almost every k-mer at the operating point,
            # so the cluster count there is degenerate; the half-sigma version
            # is the one with resolution left in it.
            "n_clusters_halfsigma": int(sep_half["n_clusters"]),
            "pair_frac_sep_halfsigma": float(sep_half["pair_frac_sep"]),
            "isolated_frac_halfsigma": float(sep_half["isolated_frac"]),
            "sigma_lv": float(sigma_lv)}


# ---------------------------------------------------------------------------
# worker
# ---------------------------------------------------------------------------
_MAPS = {}


def _mt(w, spec):
    key = (int(w), spec["kind"], int(spec["draw"]), round(spec["rho"], 6),
           spec["mode"], spec["spread_bases"], round(spec["center_frac"], 6))
    if key not in _MAPS:
        _MAPS[key] = map_table(w, spec)
    return _MAPS[key]


def _one2(job):
    """`coherent._one` with an explicit level-map spec.

    Jobs WITHOUT a "map" field are delegated to `coherent._one` unchanged, so
    architecture arms and reference-channel routes keep exactly one
    implementation. Jobs WITH one take the table path: the map is built in the
    child process from (w, spec), used by the simulator AND by the decoder, and
    `w_phys == pore.w` by construction (an exact 4**w decoder on its own
    window). A job whose physical window exceeds `pore.w` is refused rather
    than silently truncated -- H3's w > 6 rows were withdrawn for exactly that.
    """
    spec = job.get("map")
    if spec is None:
        return _one_ref(job)
    t0 = time.time()
    from src.s12.coherent import _POOLS
    pore, diag = build_pore(job)
    w_declared = int(job.get("w_phys", pore.w))
    if w_declared != int(pore.w):
        raise RuntimeError(
            f"map path needs w_phys == pore.w, got {w_declared} vs {pore.w}: "
            f"an exact 4**w decoder cannot represent a longer window, and a "
            f"silently truncated one is what H3's withdrawn rows measured")
    lv = _mt(pore.w, spec)
    n_reads = int(job.get("n_reads", 16))
    n_cons = int(job.get("n_consensus", 1))
    dec = job.get("decoder", "hmm_tuned")
    seed = int(job.get("seed", SEED))
    rng = np.random.default_rng(seed)
    reads = _POOLS[int(job.get("pool", 0))][:n_reads]
    if len(reads) < n_reads:
        raise RuntimeError(f"molecule pool holds {len(reads)} < {n_reads}")
    blind = bool(job.get("blind", False))
    shuffle_truth = bool(job.get("shuffle_truth", False))
    accs, ctrls, resid = [], [], []
    for bases in reads:
        if shuffle_truth:
            bases_sim = bases.copy()
            rng.shuffle(bases_sim)
        else:
            bases_sim = bases
        calls, posts = [], []
        for _ in range(n_cons):
            sim = simulate_mult(bases_sim, pore, rng, lv)
            ref, _ = make_reference(job.get("route", "none"), sim, pore, rng,
                                    **dict(job.get("route_kw", {})))
            x = apply_ratio(sim, ref, pore)
            resid.append(float(np.std(x - sim["clean_in"] - np.mean(x))))
            r = (prepare_blind(sim, x, pore,
                               detrend_first=bool(job.get("detrend", True)))
                 if blind else prepare(sim, x, pore))
            if n_cons == 1:
                calls.append(decode_read(r, pore, lv, dec,
                                         prep_stats(r, oracle=not blind)))
            else:
                from src.reg.s8_partB import soft_calls
                c, p = soft_calls(r, pore.as_channel7(), lv)
                calls.append(c)
                posts.append(p)
        if n_cons == 1:
            call = calls[0]
        else:
            from src.reg.s8_partB import soft_consensus
            call = soft_consensus(calls, posts)
        accs.append(error_profile(bases, call)["acc"])
        sh = bases.copy()
        rng.shuffle(sh)
        ctrls.append(error_profile(sh, call)["acc"])
    out = {"tag": job.get("tag", ""), "pool": int(job.get("pool", 0)),
           "w_phys": int(pore.w), "w_dec": int(pore.w), "spanning": False,
           "n_reads": len(reads), "seed": seed,
           "acc": float(np.mean(accs)), "acc_sd": float(np.std(accs)),
           "per_read_acc": ([float(a) for a in accs]
                            if job.get("return_per_read") else None),
           "acc_sem": float(np.std(accs) / max(np.sqrt(len(accs)), 1.0)),
           "acc_shuffled_control": float(np.mean(ctrls)),
           "resid_sd_pA": float(np.mean(resid)),
           "decoder_matched": True, "map": dict(spec),
           "diag": diag, "secs": time.time() - t0}
    for k, v in job.items():
        if k not in out and k not in ("pore", "lockin", "route_kw", "map"):
            out[k] = v
    return out


def run2(jobs, label="", n_workers=None, quiet=False):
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
        for i, r in enumerate(pl.imap_unordered(_one2, jobs, 1)):
            rows.append(r)
            if not quiet:
                step = max(1, len(jobs) // 4)
                if (i + 1) % step == 0 or i + 1 == len(jobs):
                    el = time.time() - t0
                    log(f"      [{label}] {i+1}/{len(jobs)} {el:.0f}s eta "
                        f"{el/(i+1)*(len(jobs)-i-1):.0f}s")
    return rows


# ---------------------------------------------------------------------------
def pore_for(d, L_eff, C, boost, w=None, salt="KCl", rho=None):
    """`coherent_pore` with the decoder window pinned to the PHYSICAL window,
    so the map path is always exact. Returns (kw, w, diag)."""
    w_phys = int(np.clip(round(L_eff / BASE_RISE_NM), 2, 64)) if w is None \
        else int(w)
    kw, _, dg = coherent_pore(d, L_eff, C, boost, salt=salt, w_dec_max=w_phys)
    kw["w"] = w_phys
    if rho is not None:
        kw["rho_lv"] = float(rho)
    dg["w_phys"] = dg["w_dec"] = w_phys
    dg["decoder_matched"] = True
    return kw, w_phys, dg


def sigma_lv_of(diag):
    """Noise in LEVEL units: the level table is unit variance by construction,
    so 1/snr IS the noise sigma the level map is read through."""
    return float(1.0 / max(diag.get("snr_effective", diag.get("snr_base", 1.0)),
                           1e-9))


def _delegates_source_check():
    """`_one2` must call `coherent._one` for a job with no map -- checked on the
    source, so the claim cannot rot if the branch is edited later."""
    import inspect
    src = inspect.getsource(_one2)
    return bool("spec is None" in src and "return _one_ref(job)" in src)


def equivalence_check():
    """W0's assertion set: the copy is not a fork.

    1. `map_table(w, s10 draw 0)` is byte-identical to `levels.level_table`.
    2. `map_table(w, span draw d)` is byte-identical to
       `coherent.level_draw_table(w, rho, "span", d)`.
    3. `_one2` on a job WITHOUT a map is `coherent._one` (same object).
    """
    out = {"tables": [],
           "no_map_delegates_to_coherent": _delegates_source_check()}
    for w in (3, 4, 5):
        a = map_table(w, map_spec("s10", 0, 0.55))
        b = level_table(w, "full4", 0.55)
        c = map_table(w, map_spec("span", 2, 0.55))
        d = level_draw_table(w, 0.55, "span", 2)
        e = map_table(w, map_spec("s10", 3, 0.55))
        f = level_draw_table(w, 0.55, "s10", 3)
        out["tables"].append({
            "w": w,
            "s10_draw0_vs_level_table_max_abs": float(np.abs(a - b).max()),
            "s10_draw0_identical": bool(np.array_equal(a, b)),
            "span_draw2_vs_level_draw_table_max_abs": float(np.abs(c - d).max()),
            "span_draw2_within_1e11": bool(np.abs(c - d).max() <= 1e-11),
            "s10_draw3_vs_level_draw_table_max_abs": float(np.abs(e - f).max()),
            "s10_draw3_within_1e11": bool(np.abs(e - f).max() <= 1e-11)})
    out["all_identical"] = all(r["s10_draw0_identical"]
                               and r["span_draw2_within_1e11"]
                               and r["s10_draw3_within_1e11"]
                               for r in out["tables"])
    out["note_on_1e_minus_12"] = (
        "`coherent.level_draw_table` (stage 1, X5) standardises by "
        "(std + 1e-12) where `levels.level_table` divides by std. The two maps "
        "therefore differ by ~2.5e-12 per level -- 10 orders of magnitude below "
        "the level spacing, and it changes no accuracy number, but X5's phrase "
        "'byte-identical' is accurate only to that tolerance. `map_table` here "
        "matches `level_table` exactly, so the s10/draw-0 anchor is exact.")
    return out
