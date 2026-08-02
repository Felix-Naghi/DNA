"""Q14 supplement -- the tolerance under the OTHER blockade convention.

WHY THIS EXISTS. Y1 measured the length sweep, and Y2 turned it into a
fabrication yield of 0.0 because no effective sensing length in the sweep
cleared 0.90. Both were run at the session-12 blockade convention (0.50).
B1 has since shown that the convention is worth +0.058 of accuracy and that
NEITHER form is derived -- so a tolerance measured at one of them is a
tolerance conditional on an assumption, and the report cannot quote it as
the tolerance.

  E1  the same length sweep at the session-10 convention (blockade 0.95),
      draw-averaged, so the tolerance is quoted for BOTH conventions and the
      reader can see which of the two the answer depends on.
  E2  the JOINT yield: the fraction of fabricated pores that land inside the
      length tolerance AND draw a level map that clears 0.90. Q14d asks for
      the product, because a pore that is geometrically perfect and drew a bad
      map is not a usable pore.

PRE-REGISTERED BEFORE RUNNING.
"""
from __future__ import annotations

import json
import time

import numpy as np

from src.s11.geom11 import BASE_RISE_NM
from src.s12.coh2 import cells, map_spec, pore_for, run2
from src.s12.common12 import (POOL_IDS, RAW12, S12_MARKS, SEED, log, prereg,
                              record, wilson)

N_GATE = 96
N_DRAWS = 6
W_SWEEP = [3, 4, 5, 6, 7]
BLOCKADE_S10 = 0.95
WIN = dict(d=1.5, C=4.0, boost=3.0)


def register() -> None:
    prereg("E1", ("none", None),
           "The effective-sensing-length tolerance is CONDITIONAL ON THE "
           "BLOCKADE CONVENTION. At the session-10 convention (0.95) some "
           "length in the sweep clears 0.90 draw-averaged, where at the "
           "session-12 convention (0.50) none did -- so Y2's yield of zero is "
           "a statement about an assumption, not about fabrication.",
           "the Y1 length sweep repeated with blockade fixed at 0.95 "
           "(session-10 convention) and everything else held: w in {3,4,5,6,7} "
           "i.e. L_eff 1.02-2.38 nm, decoder-exact at every point, 6 level-map "
           "draws x 8 pools x 96 reads. DELIVERABLE: draw-averaged accuracy vs "
           "L_eff with sd over draws, the fraction of draws clearing 0.90 at "
           "each length, and the maximum length clearing 0.90 both on the mean "
           "and at the strict lower 2-sem bound. Control = the shuffled "
           "control on every row; a row failing it is not a result. No gate: "
           "the tolerance is the finding, and if no length clears 0.90 that is "
           "the answer.", S12_MARKS)
    prereg("E2", ("none", None),
           "The JOINT yield -- inside the geometric tolerance AND holding a "
           "level map that clears -- is small enough that it, and not the "
           "accuracy of a nominal pore, is the buy gate.",
           "combine E1's per-length map-clearing fraction with Y2's three "
           "ASSUMED d -> L_eff models over CBD's reported 1.3 +- 0.6 nm "
           "diameter precision, 20 000 simulated pores per model. "
           "DELIVERABLE: P(inside the length tolerance), P(map clears | "
           "inside), their product, and the expected number of fabricated "
           "pores per usable pore, quoted as a RANGE across the three models "
           "and for BOTH blockade conventions. No gate: the joint yield is the "
           "finding.", S12_MARKS)


# ---------------------------------------------------------------------------
def e1():
    t0 = time.time()
    jobs, meta = [], {}
    for w in W_SWEEP:
        L = round(w * BASE_RISE_NM, 4)
        for dr in range(N_DRAWS):
            kw, ww, dg = pore_for(WIN["d"], L, WIN["C"], WIN["boost"], w=w)
            kw["blockade"] = BLOCKADE_S10
            dg["blockade"] = BLOCKADE_S10
            meta[(w, dr)] = (L, dg)
            for p in POOL_IDS:
                jobs.append(dict(tag=f"w{w}|d{dr}|p{p}", cellkey=(w, dr),
                                 pool=p, route="none", pore=dict(kw),
                                 w_phys=ww, n_reads=N_GATE, seed=SEED,
                                 map=dict(map_spec("s10", dr, 0.55))))
    c = cells(run2(jobs, "E1"))

    rows, per_draw = [], []
    for w in W_SWEEP:
        L = meta[(w, 0)][0]
        a = np.array([c[(w, dr)]["acc"] for dr in range(N_DRAWS)])
        ct = np.array([c[(w, dr)]["ctrl"] for dr in range(N_DRAWS)])
        k = int((a >= 0.90).sum())
        lo, hi = wilson(k, N_DRAWS)
        sem = float(a.std(ddof=1) / np.sqrt(N_DRAWS))
        for dr in range(N_DRAWS):
            per_draw.append({"w": w, "L_eff_nm": L, "draw": dr,
                             "acc": float(c[(w, dr)]["acc"]),
                             "ctrl": float(c[(w, dr)]["ctrl"])})
        rows.append({
            "w": w, "L_eff_nm": L, "blockade": BLOCKADE_S10,
            "acc_draw_and_pool_averaged": float(a.mean()),
            "sd_over_draws": float(a.std(ddof=1)), "sem_over_draws": sem,
            "lower_2sem": float(a.mean() - 2 * sem),
            "ctrl": float(ct.mean()),
            "beats_control": bool(a.mean() - ct.mean() >= 0.05),
            "mean_sd_pool": float(np.mean([c[(w, dr)]["sd_pool"]
                                           for dr in range(N_DRAWS)])),
            "n_draws_clearing_090": k, "n_draws": N_DRAWS,
            "frac_draws_clearing_090": float(k / N_DRAWS),
            "wilson_95": [float(lo), float(hi)],
            "clears_on_mean": bool(a.mean() >= 0.90),
            "clears_at_lower_2sem": bool(a.mean() - 2 * sem >= 0.90)})

    clearing = [r for r in rows if r["clears_on_mean"]]
    strict = [r for r in rows if r["clears_at_lower_2sem"]]
    y1 = None
    p = RAW12 / "Y1.json"
    if p.exists():
        y1 = json.loads(p.read_text(encoding="utf-8"))["detail"].get("rows")
    detail = {
        "rows": rows, "per_draw": per_draw,
        "blockade_convention": "session-10 (0.95)",
        "max_L_clearing_090_on_mean": (max(r["L_eff_nm"] for r in clearing)
                                       if clearing else None),
        "min_L_clearing_090_on_mean": (min(r["L_eff_nm"] for r in clearing)
                                       if clearing else None),
        "max_L_clearing_090_strict": (max(r["L_eff_nm"] for r in strict)
                                      if strict else None),
        "any_length_clears": bool(clearing),
        "y1_rows_at_blockade_0.50": y1,
        "reading": "the tolerance is quoted for both conventions because "
                   "neither is derived. If the two disagree about whether ANY "
                   "length clears 0.90, then the spec's feasibility is "
                   "decided by an unmeasured clip and not by geometry -- and "
                   "the $335 blocked-level measurement is the first thing to "
                   "buy.",
    }
    best = max(rows, key=lambda r: r["acc_draw_and_pool_averaged"])
    record("E1", "Q14", best["acc_draw_and_pool_averaged"], 0.90, detail,
           rows=rows, no_artefact_check=True, sd_pool=best["mean_sd_pool"],
           n_pools=len(POOL_IDS),
           note="; ".join(f"{r['L_eff_nm']}nm {r['acc_draw_and_pool_averaged']:.4f}"
                          f"+-{r['sd_over_draws']:.4f} "
                          f"[{r['n_draws_clearing_090']}/{N_DRAWS}]"
                          for r in rows)
                + f"; at blockade 0.95 the lengths clearing 0.90 on the mean "
                  f"are {[r['L_eff_nm'] for r in clearing] or 'NONE'}",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def _pore_population(model: str, n: int, rng):
    """Simulated fabricated pores: CBD's 1.3 +- 0.6 nm DIAMETER precision put
    through one of three ASSUMED diameter -> effective-sensing-length maps.
    Y2's models, reproduced here so E2 does not depend on Y2's internals."""
    d = rng.normal(1.3, 0.6, n)
    d = np.clip(d, 0.3, None)
    if model == "double_cone_theta_N(10,3)deg":
        th = np.clip(rng.normal(10.0, 3.0, n), 1.0, 45.0)
        L = d / np.tan(np.radians(th))
    elif model == "L_eff_equals_d":
        L = d.copy()
    else:                                   # independent lognormal
        L = rng.lognormal(np.log(4.2), 0.46, n)
    return d, L


def e2():
    t0 = time.time()
    e1d = json.loads((RAW12 / "E1.json").read_text(encoding="utf-8"))["detail"]
    rows = e1d["rows"]
    Ls = np.array([r["L_eff_nm"] for r in rows])
    fr = np.array([r["frac_draws_clearing_090"] for r in rows])
    d_lo, d_hi = 1.2, 2.2
    rng = np.random.default_rng(SEED)
    n = 20000

    def clear_frac_at(L):
        """P(map clears 0.90 | this length), by nearest measured length.
        Lengths outside the measured sweep get 0.0 rather than an
        extrapolation -- H3's withdrawn rows were an extrapolation."""
        out = np.zeros_like(L)
        inside = (L >= Ls.min() - 0.17) & (L <= Ls.max() + 0.17)
        idx = np.abs(L[inside, None] - Ls[None, :]).argmin(axis=1)
        out[inside] = fr[idx]
        return out

    models = {}
    for m in ("double_cone_theta_N(10,3)deg", "L_eff_equals_d",
              "independent_lognormal_median_of_cone_cv0.46"):
        d, L = _pore_population(m, n, rng)
        in_d = (d >= d_lo) & (d <= d_hi)
        p_map = clear_frac_at(L)
        in_L = p_map > 0
        joint = float(np.mean(in_d * in_L * p_map))
        models[m] = {
            "n": n,
            "median_L_eff_nm": float(np.median(L)),
            "frac_d_inside_window": float(in_d.mean()),
            "frac_L_inside_measured_sweep": float(in_L.mean()),
            "mean_P_map_clears_given_L": float(p_map[in_L].mean())
            if in_L.any() else 0.0,
            "joint_yield": joint,
            "pores_per_usable_pore": (float(1.0 / joint) if joint > 0
                                      else None)}
    js = [v["joint_yield"] for v in models.values()]
    detail = {
        "yield_models": models,
        "joint_yield_min": float(min(js)), "joint_yield_max": float(max(js)),
        "joint_yield_median": float(np.median(js)),
        "blockade_convention": "session-10 (0.95) -- the FAVOURABLE one",
        "at_the_other_convention": "Y2 measured a joint yield of 0.000 at the "
                                   "session-12 convention (0.50), because no "
                                   "length cleared 0.90 at all",
        "d_window_nm": [d_lo, d_hi],
        "cbd_precision_external": "1.3 +- 0.6 nm DIAMETER, automated CBD in "
                                  "~10 nm SiN (EXTERNAL EVIDENCE)",
        "what_is_assumed": "the d -> L_eff map. No published precision on the "
                           "effective SENSING length exists in this tree, so "
                           "the yield is quoted as a range over three assumed "
                           "maps rather than as one number.",
        "why_the_product": "a pore that lands inside the geometric tolerance "
                           "but draws a level map below 0.90 is not usable, "
                           "and no amount of re-reading changes its map. The "
                           "buy gate is the PRODUCT.",
    }
    record("E2", "Q14", float(np.median(js)), 0.0, detail,
           rows=[{"model": k, **v} for k, v in models.items()],
           no_artefact_check=True, n_pools=len(POOL_IDS),
           note=f"joint fabrication+map yield at the session-10 blockade "
                f"convention: {min(js):.4f}-{max(js):.4f} across three "
                f"assumed d->L_eff maps (median {np.median(js):.4f}); at the "
                f"session-12 convention Y2 measured 0.000",
           t_wall=time.time() - t0)
    return detail


# ---------------------------------------------------------------------------
def queue() -> list[dict]:
    return [
        dict(id="E1", what="length sweep at the session-10 blockade (0.95)",
             fn=e1, register=register, max_reads=N_GATE, est_s=9000,
             gates=["E1"]),
        dict(id="E2", what="joint fabrication + map yield, both conventions",
             fn=e2, register=register, max_reads=0, est_s=180, gates=["E2"]),
    ]
