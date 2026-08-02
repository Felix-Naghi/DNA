"""Session-12 autonomous driver.

Runs the whole queue as code. No runtime judgement: every gate is
pre-registered by `queue_impl.register_all()` before the first job, every
branch below is a comparison against a stored constant, and anything the code
cannot resolve is appended to results/s12/blocked.jsonl and skipped.

Durability
  results/s12/state.json      per-item status, so a restart skips completed work
  results/s12/findings12.jsonl  append-only, one row per scored experiment
  results/s12/errors12.jsonl  traceback per failure; the driver CONTINUES
  results/s12/blocked.jsonl   anything genuinely undecidable
  results/s12/store/<id>.json full detail per item, reloaded on restart so a
                              later item can use an earlier item's result
                              without re-running it

Launch:  nohup python -m src.s12.driver > logs/s12.log 2>&1 &
"""
from __future__ import annotations

import json
import time
import traceback
from pathlib import Path

import numpy as np

from src.s12.common12 import (RES12, ROOT, append_jsonl, determinism_ok, log,
                              write_json)

STATE = RES12 / "state.json"
STORE = RES12 / "store"
BLOCKED = RES12 / "blocked.jsonl"
ERRORS = RES12 / "errors12.jsonl"
STORE.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
def _state():
    if STATE.exists():
        try:
            return json.loads(STATE.read_text(encoding="utf-8"))
        except Exception:                                    # noqa: BLE001
            pass
    return {"items": {}, "started": time.strftime("%Y-%m-%d %H:%M:%S")}


def _save_state(st):
    write_json(STATE, st)


def _put(key, val):
    write_json(STORE / f"{key}.json", val)


def _get(key):
    p = STORE / f"{key}.json"
    if p.exists():
        return json.loads(p.read_text(encoding="utf-8"))
    return None


def blocked(item, why, detail=None):
    append_jsonl(BLOCKED, {"item": item, "why": why, "detail": detail or {},
                           "t": time.strftime("%Y-%m-%d %H:%M:%S")})
    log(f"  BLOCKED {item}: {why}")


# ---------------------------------------------------------------------------
def run_item(st, key, fn, deps=()):
    """Run one queue item unless it is already done. Never raises."""
    if st["items"].get(key, {}).get("status") == "done":
        log(f"  [{key}] already done, skipping")
        return _get(key)
    args = []
    for d in deps:
        v = _get(d)
        if v is None:
            blocked(key, f"dependency {d} has no stored result")
            st["items"][key] = {"status": "blocked", "dep": d}
            _save_state(st)
            return None
        args.append(v)
    t0 = time.time()
    st["items"][key] = {"status": "running",
                        "t": time.strftime("%Y-%m-%d %H:%M:%S")}
    _save_state(st)
    log(f"=== {key} ===")
    try:
        out = fn(*args)
        _put(key, out)
        st["items"][key] = {"status": "done", "wall_s": time.time() - t0,
                            "t": time.strftime("%Y-%m-%d %H:%M:%S")}
        _save_state(st)
        log(f"  [{key}] done in {time.time() - t0:.0f}s")
        return out
    except Exception as e:                                   # noqa: BLE001
        append_jsonl(ERRORS, {"item": key, "type": type(e).__name__,
                              "msg": str(e),
                              "traceback": traceback.format_exc()[-6000:],
                              "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        st["items"][key] = {"status": "error", "msg": str(e)[:300],
                            "wall_s": time.time() - t0}
        _save_state(st)
        log(f"  [{key}] ERROR {type(e).__name__}: {e}")
        return None


# ---------------------------------------------------------------------------
# breakthrough protocol -- fixed code, no runtime judgement
# ---------------------------------------------------------------------------
BREAKTHROUGH_DELTA = 0.02
FRESH_SEEDS = [60013, 70241, 80809]


def breakthrough(name, pore_kw, w_phys, spanning, measured, baseline):
    """Fires only when measured >= baseline + 0.02 on >=8 pools at 96 reads."""
    from src.s12.coherent import cells, run
    from src.s12.common12 import POOL_IDS, SEED
    if measured < baseline + BREAKTHROUGH_DELTA:
        return {"fired": False, "measured": measured, "baseline": baseline,
                "delta": measured - baseline}
    log(f"  BREAKTHROUGH PROTOCOL fired for {name}")
    out = {"fired": True, "config": name, "measured": measured,
           "baseline": baseline, "delta": measured - baseline}
    base = dict(pool=0, route="none", pore=dict(pore_kw), w_phys=w_phys,
                spanning=spanning)
    # (1) fresh seeds, verified non-identical
    jobs = [dict(base, tag=f"s{s}|p{p}", cellkey=(s,), pool=p,
                 n_reads=96, seed=s) for s in FRESH_SEEDS for p in POOL_IDS]
    c = cells(run(jobs, f"BT-seeds-{name}"))
    accs = [c[(s,)]["acc"] for s in FRESH_SEEDS]
    out["fresh_seeds"] = {"seeds": FRESH_SEEDS, "accs": accs,
                          "mean": float(np.mean(accs)),
                          "non_identical":
                              len({f"{a:.17g}" for a in accs}) == len(accs)}
    # (2) 3x read count
    # (2) as many reads as the pool holds. This leg was written as 288 reads --
    # 3x the 96-read gate -- but a molecule pool holds N_MOL = 128, so the leg
    # raised "molecule pool holds 128 < 288" and aborted the whole protocol the
    # first time it fired (results/s12/errors12.jsonl, BT-K3). The multiplier is
    # therefore whatever the pool allows, and the row says which it was rather
    # than claiming 3x.
    from src.s12.common12 import N_MOL
    n_more = min(288, N_MOL)
    jobs = [dict(base, tag=f"more|p{p}", cellkey=("more",), pool=p,
                 n_reads=n_more, seed=SEED) for p in POOL_IDS]
    c = cells(run(jobs, f"BT-{n_more}reads-{name}"))
    out["more_reads"] = {**c[("more",)], "n_reads": n_more,
                         "multiplier_vs_gate": n_more / 96.0,
                         "note": f"the protocol asked for 288 reads; the "
                                 f"molecule pool holds {N_MOL}, so this leg is "
                                 f"{n_more/96.0:.2f}x the gate's read count, "
                                 f"not 3x"}
    # (3) log-space local grid, +-1 decade, 5 points per axis, on the two
    #     geometry axes and the salt axis
    from src.s12.coherent import coherent_pore
    from src.s12.queue_impl import WIN
    axes = {"d": WIN["d"], "L_eff": WIN["L"], "C": WIN["C"]}
    grid_rows = []
    for ax, nom in axes.items():
        for f in np.logspace(-1, 1, 5):
            kw, wp, _ = coherent_pore(
                nom * f if ax == "d" else WIN["d"],
                nom * f if ax == "L_eff" else WIN["L"],
                float(np.clip(nom * f, 0.05, 20.0)) if ax == "C" else WIN["C"],
                WIN["boost"])
            jobs = [dict(tag=f"{ax}x{f:.2f}|p{p}", cellkey=(ax, float(f)),
                         pool=p, route="none", pore=dict(kw), w_phys=wp,
                         spanning=True, n_reads=48, seed=SEED)
                    for p in POOL_IDS]
            cc = cells(run(jobs, f"BT-grid-{name}", quiet=True))
            v = cc[(ax, float(f))]
            grid_rows.append({"axis": ax, "factor": float(f),
                              "value": nom * f, "acc": v["acc"],
                              "sem_pool": v["sem_pool"]})
    out["local_grid"] = grid_rows
    out["grid_best"] = max(grid_rows, key=lambda z: z["acc"])
    return out


# ---------------------------------------------------------------------------
def p2_plan():
    """Q6b: the staged plan, rebuilt around whatever dominates."""
    from src.s12.common12 import record
    g2 = _get("G2") or {}
    h3 = _get("H3") or {}
    g3 = _get("G3") or {}
    n1 = _get("N1") or {}
    o3 = _get("O3") or {}
    p1 = _get("P1") or {}
    dominant = g2.get("dominant", "UNKNOWN")
    dom_class = g2.get("dominant_class", "UNKNOWN")
    tol = h3.get("tolerance_L_eff_nm_at_0.90")
    boost_thr = g3.get("boost_at_0.90")
    stages = [
        {"stage": 0, "usd": 295 + p1.get("delta_usd_total", 40),
         "what": "core rig plus the HV path for CBD",
         "measure": "fabricate ONE pore by controlled dielectric breakdown, "
                    "then open-pore conductance and blocked-level depth on a "
                    "known template",
         "decision": (f"the PAIR (G, blockade depth) gives d and L_eff (H6). "
                      f"PASS if the inferred effective sensing length is "
                      f"<= {tol if tol is None else round(tol, 2)} nm "
                      f"(H3's fabrication tolerance). FAIL -> the pore is "
                      f"unusable for base resolution however good the "
                      f"electronics.")},
        {"stage": 1, "usd": 20,
         "what": "salt, and the same pore",
         "measure": "blocked-level histogram; s_b is its sd over its mean",
         "decision": (f"PASS if s_b implies a boost >= "
                      f"{boost_thr if boost_thr is None else round(boost_thr, 2)} "
                      f"(G3's threshold). Below it the spec does not reach "
                      f"0.90 at any N -- KILL.")},
        {"stage": 2, "usd": 0,
         "what": "same rig, two buffers",
         "measure": "open-pore noise PSD at 1 M and 4 M",
         "decision": "sigma_delta must fall as 1/sqrt(C). If it is flat, the "
                     "noise is not carrier-number fluctuation and Part C's "
                     "lever is worth nothing -- KILL."},
        {"stage": 3, "usd": 0,
         "what": "re-reads on the same molecule",
         "measure": "accuracy against N on the ladder N1 measured",
         "decision": (f"the cheapest configuration clearing 0.90 at its lower "
                      f"2-sem bound is "
                      f"{(o3.get('cheapest') or {}).get('architecture', 'n/a')} "
                      f"at N={(o3.get('cheapest') or {}).get('N', 'n/a')}, "
                      f"${(o3.get('cheapest') or {}).get('total_usd', 'n/a')}.")},
    ]
    detail = {"dominant_factor": dominant, "dominant_class": dom_class,
              "fabrication_tolerance_L_eff_nm": tol,
              "boost_threshold": boost_thr, "stages": stages,
              "framing": ("the plan is built around FABRICATION RISK"
                          if dom_class in ("hard", "assumption")
                          else "the plan is built around REAGENT COST"),
              "total_to_first_decision": stages[0]["usd"]}
    record("P2", "Q6", None, None, detail, rows=stages,
           note=f"staged plan rebuilt around the dominant factor "
                f"({dominant}, class {dom_class}); first decision costs "
                f"${stages[0]['usd']} and is a pass/fail on the first pore's "
                f"effective sensing length",
           t_wall=0.0)
    return detail


def p3_kill():
    from src.s12.common12 import record
    h3 = _get("H3") or {}
    g3 = _get("G3") or {}
    s4 = _get("S4") or {}
    tol = h3.get("tolerance_L_eff_nm_at_0.90")
    thr = g3.get("boost_at_0.90")
    crits = [
        {"rank": 1,
         "criterion": (f"the first CBD pore's inferred effective sensing "
                       f"length exceeds {tol if tol is None else round(tol, 2)} nm"),
         "why": "H3: above it no salt, no N and no front end reaches 0.90",
         "measurement": "open-pore conductance + blocked-level depth (H6: the "
                        "pair, because conductance alone is degenerate)",
         "usd": 335, "hours": 4, "kills": "the whole project on this route"},
        {"rank": 2,
         "criterion": (f"s_b on the actual pore implies a boost below "
                       f"{thr if thr is None else round(thr, 2)}"),
         "why": "G3: the x3 boost is CHOSEN, not measured, and below the "
                "threshold the spec cannot reach 0.90",
         "measurement": "blocked-level histogram on a known template",
         "usd": 335, "hours": 6, "kills": "the whole project"},
        {"rank": 3,
         "criterion": "sigma_delta does not fall as 1/sqrt(C) between 1 and 4 M",
         "why": "the salt lever is Hooge's 1/N_c; if fractional noise is flat "
                "in C the mechanism is not carrier-number fluctuation",
         "measurement": "open-pore PSD at two concentrations",
         "usd": 335, "hours": 3, "kills": "the salt lever"},
    ]
    detail = {"criteria": crits, "cheapest_fastest": crits[2],
              "first_to_run": crits[0],
              "note": "criteria 1 and 2 are measured on the SAME pore in the "
                      "same afternoon, so the project's two kill conditions "
                      "cost one rig and one template between them.",
              "s4_top3": (s4 or {}).get("top3_assumed", [])}
    record("P3", "Q6", None, None, detail, rows=crits,
           note=f"kill #1: effective sensing length > "
                f"{tol if tol is None else round(tol, 2)} nm on the first "
                f"pore; kill #2: implied boost < "
                f"{thr if thr is None else round(thr, 2)}; both on one rig, "
                f"one afternoon",
           t_wall=0.0)
    return detail


# ---------------------------------------------------------------------------
def main():
    if not determinism_ok():
        blocked("ALL", "determinism harness FAILED; refusing to score gates")
        return
    from src.s12 import (part3, part_h3b, part_x5, queue_impl,
                         queue_q34, queue_q567)
    part3.register()
    queue_impl.register_all()
    st = _state()

    # ---- Q1 -------------------------------------------------------------
    run_item(st, "G0", part3.g0)
    g1 = run_item(st, "G1", part3.g1)
    run_item(st, "G2", part3.g2, deps=("G1",))
    run_item(st, "G3", part3.g3)
    run_item(st, "G4", part3.g4)
    # ---- Q2 -------------------------------------------------------------
    run_item(st, "H1", queue_impl.h1)
    run_item(st, "H2", queue_impl.h2)
    h3 = run_item(st, "H3", queue_impl.h3)
    run_item(st, "H4", queue_impl.h4)
    run_item(st, "H5", queue_impl.h5)
    run_item(st, "H6", queue_impl.h6)
    # ---- Q3 -------------------------------------------------------------
    n1 = run_item(st, "N1", queue_q34.n1)
    run_item(st, "N2", queue_q34.n2, deps=("N1",))
    run_item(st, "N3", queue_q34.n3, deps=("N1",))
    run_item(st, "N4", queue_q34.n4, deps=("N1",))
    # ---- Q4 -------------------------------------------------------------
    run_item(st, "K1", queue_q34.k1)
    run_item(st, "K2", queue_q34.k2, deps=("K1",))
    k3 = run_item(st, "K3", queue_q34.k3)
    run_item(st, "K4", queue_q34.k4, deps=("K3",))
    # breakthrough protocol on K3, mechanically
    if k3 is not None and st["items"].get("BT-K3", {}).get("status") != "done":
        try:
            from src.s12.queue_q34 import salt_pore
            from src.s12.queue_impl import WIN
            b = k3["best"]
            kw, wp, _ = salt_pore(b["d_nm"], b["L_eff_nm"], b["c_molar"],
                                  b["salt"], WIN["boost"])
            bt = breakthrough(f"{b['salt']}_{b['c_molar']}M", kw, wp, True,
                              k3["best"]["acc96"],
                              k3["c5b_control_same_batch"]["acc"])
            _put("BT-K3", bt)
            st["items"]["BT-K3"] = {"status": "done", "fired": bt["fired"]}
            _save_state(st)
        except Exception as e:                               # noqa: BLE001
            append_jsonl(ERRORS, {"item": "BT-K3", "msg": str(e),
                                  "traceback": traceback.format_exc()[-4000:]})
    # ---- Q5 -------------------------------------------------------------
    s1 = run_item(st, "S1", queue_q567.s1)
    run_item(st, "S2", queue_q567.s2)
    s3 = run_item(st, "S3", queue_q567.s3)
    run_item(st, "S4", queue_q567.s4, deps=("S3",))
    # ---- audits ---------------------------------------------------------
    run_item(st, "X1", lambda: queue_q567.x1(_get("K3")))

    def _x2():
        from src.s10.partB import sp
        from src.s12.coherent import coherent_pore
        from src.s12.queue_impl import WIN
        kw, wp, _ = coherent_pore(WIN["d"], WIN["L"], WIN["C"], WIN["boost"])
        cfgs = [("winner", kw, wp, True, _get("G0").get("spanning", {})
                 .get("acc") if _get("G0") else None)]
        # every configuration measured above 0.98 anywhere this session
        for key in ("N1", "K1", "H3", "S1"):
            d = _get(key)
            if not d:
                continue
            for r in d.get("rows", []):
                if isinstance(r, dict) and isinstance(r.get("acc"), float) \
                        and r["acc"] > 0.98:
                    cfgs.append((f"{key}:{list(r.values())[0]}", sp(), 4,
                                 False, r["acc"]))
        return queue_q567.x2(cfgs[:6])
    run_item(st, "X2", _x2)
    run_item(st, "X3", lambda: queue_q567.x3(_get("G1"), _get("S1")))

    def _x4():
        sweeps = {}
        h3d, g3d, k1d, n1d, o1d = (_get("H3"), _get("G3"), _get("K1"),
                                   _get("N1"), _get("O1"))
        if h3d:
            rs = sorted(h3d["rows"], key=lambda z: z["L_eff_nm"])
            sweeps["L_eff (expect fall)"] = (
                [r["L_eff_nm"] for r in rs], [r["acc"] for r in rs],
                "expect monotone fall")
        if g3d:
            rs = sorted(g3d["rows"], key=lambda z: z["boost"])
            sweeps["s_b boost"] = ([r["boost"] for r in rs],
                                   [r["acc"] for r in rs],
                                   "expect monotone rise")
        if k1d:
            for salt in ("KCl", "LiCl"):
                rs = sorted([r for r in k1d["rows"] if r["salt"] == salt],
                            key=lambda z: z["c_molar"])
                sweeps[f"salt {salt}"] = ([r["c_molar"] for r in rs],
                                          [r["acc"] for r in rs],
                                          "expect a turning point")
        if n1d:
            rs = sorted([r for r in n1d["rows"]
                         if r["architecture"].startswith("cheap")],
                        key=lambda z: z["N"])
            sweeps["re-read ladder (cheap)"] = ([r["N"] for r in rs],
                                                [r["acc"] for r in rs],
                                                "expect saturation")
        if o1d:
            rs = sorted(o1d["rows"], key=lambda z: z["dwell_cv"])
            sweeps["dwell_cv"] = ([r["dwell_cv"] for r in rs],
                                  [r["acc"] for r in rs],
                                  "expect monotone fall")
        return queue_q567.x4(sweeps)
    # ---- Q7 -------------------------------------------------------------
    run_item(st, "O1", queue_q567.o1)
    run_item(st, "O2", queue_q567.o2)
    run_item(st, "O3", queue_q567.o3, deps=("N1",))
    run_item(st, "X4", _x4)
    # ---- X5: the fifth fault, opened by G0 failing its own gate ---------
    run_item(st, "X5", part_x5.main)
    run_item(st, "H3b", part_h3b.main)
    # ---- Q6 -------------------------------------------------------------
    run_item(st, "P1", queue_q567.p1)
    run_item(st, "P2", p2_plan)
    run_item(st, "P3", p3_kill)

    st["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    _save_state(st)
    log("QUEUE DRAINED")
    summary = {k: v for k, v in st["items"].items()}
    write_json(RES12 / "driver_summary.json", summary)


if __name__ == "__main__":
    main()
