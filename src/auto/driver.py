"""THE OVERNIGHT DRIVER. Runs with zero model involvement.

Every branch inside this file is CODE. There is no point at which it asks for
a judgement, and the breakthrough expansion is six fixed steps, not a decision.

  python -m src.auto.driver [--hours 7.5] [--fresh]

Resumability: state.json holds every queue entry with its status. On restart,
entries already DONE are skipped and their results reloaded from
results/auto/res/<id>.json, so a crash or a kill loses at most the experiment
that was in flight.
"""
from __future__ import annotations

import argparse
import sys
import time
import traceback

import numpy as np

from src.auto.common import (AUTO, BLOCKED, ERRORS, FINDINGS, SEED, STATE,
                             append_jsonl, env_info, load_result, log,
                             log_blocked, log_error, read_json, save_result,
                             write_json_atomic)
from src.auto.experiments import REGISTRY
from src.auto import pass2  # noqa: F401  -- registers the pass-2 experiments
from src.auto import pass3  # noqa: F401  -- registers the pass-3 experiments
from src.auto.lockin import assert_mapping
from src.auto.queue_def import build_queue
from src.auto.pass3 import build_queue3
from src.auto.queue2_def import build_queue2

READ_LEN = 200
# Pass 1 ran with N_MOL = 24 while several queue entries asked for 32 reads;
# `_READS[:n_reads]` silently returned 24. Nothing was fabricated (every row
# reports the count actually used) but the error bars were wider than the queue
# implied, so pass 2 raises the pool and re-measures the headline numbers.
N_MOL = 128


# ---------------------------------------------------------------------------
# gates
# ---------------------------------------------------------------------------
def check_gate(gate, metric, control):
    """Compare a metric against its PRE-REGISTERED gate. Returns
    (verdict, gate_value_used). Cannot be influenced by the result."""
    kind, x = gate[0], gate[1]
    if kind == "none":
        return "MEASURED", None
    if metric is None or not np.isfinite(metric):
        return "MISSING", x
    if kind == "ge":
        return ("PASS" if metric >= x else "FAIL"), x
    if kind == "le":
        return ("PASS" if metric <= x else "FAIL"), x
    if kind == "gt_control":
        if control is None or not np.isfinite(control):
            return "MISSING", None
        return ("PASS" if metric >= control + x else "FAIL"), control + x
    if kind == "lt_control":
        if control is None or not np.isfinite(control):
            return "MISSING", None
        return ("PASS" if metric <= control + x else "FAIL"), control + x
    return "MISSING", None


def artefact_check(metric, control, gate, lower_is_better=False):
    """A number that does not clear its control is an ARTEFACT, whatever the
    gate says.

    Direction comes from the EXPERIMENT (`lower_is_better`, returned by the
    experiment itself) rather than being guessed from the gate: some entries
    carry no gate at all and some minimise a span or an error rate, and
    inferring direction from the gate mislabels those.
    """
    if control is None or not np.isfinite(control) or metric is None \
            or not np.isfinite(metric):
        return False
    if lower_is_better or gate[0] == "le":
        return metric > control + 1e-12
    if gate[0] in ("ge", "gt_control", "none"):
        return metric < control - 1e-12
    return False


# ---------------------------------------------------------------------------
# anti-self-deception
# ---------------------------------------------------------------------------
def leakage_audit(item, result, ctx):
    """Any accuracy above 0.98 is re-run with SHUFFLED ground truth. If the
    decoder can still score well, ground truth is reachable from its inputs and
    the number is not a measurement. Runs automatically, not on request."""
    from src.auto.pool import run_jobs
    rows = result.get("rows") or []
    cand = None
    for r in rows:
        if not isinstance(r, dict):
            continue
        for k, v in r.items():
            if k.startswith("acc_") and not k.endswith(("_sd", "_sem")) \
                    and isinstance(v, (int, float)) and np.isfinite(v) \
                    and v > 0.98:
                cand = (r, k)
                break
        if cand:
            break
    if cand is None:
        return {"triggered": False}
    row, key = cand
    dec = key[len("acc_"):]
    job = {"tag": "leak", "cfg": row.get("cfg", {}), "n_reads": 8,
           "seed": SEED + 999, "decoders": [dec], "shuffle_truth": True}
    if row.get("lockin_kw"):
        job["lockin"] = row["lockin_kw"]
    try:
        out = run_jobs([job], ctx["reads"], label="leak", quiet=True)
        shuffled = float(out[0].get(f"acc_{dec}", float("nan")))
    except Exception as e:  # noqa: BLE001
        log_error(item["id"], e, "leakage_audit")
        return {"triggered": True, "error": str(e)}
    return {"triggered": True, "original": float(row[key]),
            "decoder": dec, "accuracy_vs_shuffled_truth": shuffled,
            "collapsed_to_chance": bool(shuffled < 0.45),
            "verdict": ("CLEAN" if shuffled < 0.45 else
                        "LEAKAGE SUSPECTED -- ground truth may be reachable "
                        "from the decoder's inputs")}


def uniform_winner_check(result):
    """A mechanism that helps at EVERY setting is suspicious: real mechanisms
    have a regime where they do nothing. Looks for a swept quantity whose
    effect never changes sign."""
    rows = result.get("rows") or []
    accs = []
    for r in rows:
        if not isinstance(r, dict):
            continue
        v = [x for k, x in r.items()
             if k.startswith("acc_") and not k.endswith(("_sd", "_sem"))
             and isinstance(x, (int, float))]
        if v:
            accs.append(max(v))
    if len(accs) < 6:
        return {"checked": False}
    a = np.array(accs, dtype=float)
    a = a[np.isfinite(a)]
    if a.size < 6:
        return {"checked": False}
    span = float(a.max() - a.min())
    return {"checked": True, "n_points": int(a.size), "span": span,
            "suspicious_uniform": bool(span < 0.02),
            "note": ("a mechanism whose accuracy barely moves across its own "
                     "swept parameters is either saturated or not doing what "
                     "it appears to")}


# ---------------------------------------------------------------------------
# BREAKTHROUGH PROTOCOL -- six fixed steps, no runtime judgement
# ---------------------------------------------------------------------------
BREAKTHROUGH_DELTA = 0.10


def is_breakthrough(item, result, state):
    """PASS its gate AND improve best-known accuracy at f_c >= 1 kHz by >= 0.10
    absolute. Verification with 3 fresh seeds happens in `verify_breakthrough`."""
    if item.get("verdict") != "PASS":
        return False, "did not clear its own gate"
    m = result.get("metric")
    if m is None or not np.isfinite(m):
        return False, "no metric"
    best = state.get("best_known_high_fc")
    if best is None:
        return False, "no baseline measured yet (Q0 has not run)"
    if item["fn"] in ("q23_barcodes",):
        return False, "barcode error rate is not an accuracy at f_c >= 1 kHz"
    if not _is_high_fc(item):
        return False, "not measured at f_c >= 1 kHz"
    if m < best + BREAKTHROUGH_DELTA:
        return False, (f"metric {m:.4f} does not beat best-known {best:.4f} "
                       f"by {BREAKTHROUGH_DELTA}")
    return True, f"{m:.4f} vs best-known {best:.4f}"


def _is_high_fc(item):
    p = item.get("params", {})
    if "f_c" in p:
        return float(p["f_c"]) >= 1000.0
    for key in ("f_cs",):
        if key in p:
            return max(float(x) for x in p[key]) >= 1000.0
    return item["fn"] in ("q21_sim", "q21_brake", "q21_fcdep", "q22_rho",
                          "q25_combo", "q24_baseline")


def verify_breakthrough(item, ctx, state):
    """Re-run the SAME experiment at 3 fresh seeds. A result that does not
    reproduce is not a breakthrough, it is a lucky seed."""
    fn = REGISTRY[item["fn"]]
    metrics = []
    for s in (11, 23, 47):
        p = dict(item["params"]); p["_seed_offset"] = s
        old = globals().get("_SEED_OFFSET")
        try:
            _set_seed_offset(s)
            r = fn(p, ctx)
            metrics.append(float(r.get("metric", float("nan"))))
        except Exception as e:  # noqa: BLE001
            log_error(item["id"], e, "verify_breakthrough")
            metrics.append(float("nan"))
        finally:
            _set_seed_offset(old or 0)
    fin = [m for m in metrics if np.isfinite(m)]
    ok = bool(fin) and float(np.mean(fin)) >= \
        state.get("best_known_high_fc", 0.0) + BREAKTHROUGH_DELTA
    return {"seeds": [11, 23, 47], "metrics": metrics,
            "mean": float(np.mean(fin)) if fin else None, "verified": ok}


_SEED_OFFSET = 0


def _set_seed_offset(s):
    """Rebind SEED in EVERY module that builds job seeds from it.

    Patching only `experiments` was a bug: `pass2` does its own
    `from src.auto.common import SEED`, so pass-2 verifications silently reused
    the original seed and the three 'fresh seed' re-runs were identical. That
    is exactly the failure mode verification exists to catch, so it is caught
    here rather than papered over -- any verification run before this fix is
    marked in the report as NOT independently seeded.
    """
    global _SEED_OFFSET
    _SEED_OFFSET = int(s or 0)
    import src.auto.experiments as ex
    import src.auto.pass2 as p2
    for mod in (ex, p2):
        mod.SEED = SEED + _SEED_OFFSET


def spawn_followups(item, result):
    """The six fixed expansion steps. Returns new queue entries, to be inserted
    at the FRONT of the queue. This function contains no branching on the
    content of the result beyond reading its winning parameters."""
    base = dict(item["params"])
    fid = item["id"]
    out = []

    # 1. re-run at 3x the read count to tighten the error bar
    p1 = dict(base); p1["n_reads"] = int(base.get("n_reads", 12)) * 3
    out.append(_follow(f"{fid}-BT1", item, p1,
                       "BREAKTHROUGH step 1: 3x read count, tighter error bar"))

    # 2. log-space local grid, +/- 1 decade, 5 points per axis
    p2 = dict(base)
    if "f_mods" in base:
        w = result.get("detail", {}).get("best", {}) or {}
        c = float(w.get("f_mod", 1.0e5))
        p2["f_mods"] = list(np.logspace(np.log10(c) - 1, np.log10(c) + 1, 5))
    if "rhos" in base:
        p2["rhos"] = [0.7, 0.8, 0.9, 0.95, 0.99]
    if "v_bases" in base:
        p2["v_bases"] = list(np.logspace(1, 4, 5))
    out.append(_follow(f"{fid}-BT2", item, p2,
                       "BREAKTHROUGH step 2: local log-space refinement"))

    # 3. one-at-a-time robustness over every OTHER parameter at +/-50%
    out.append(_follow(f"{fid}-BT3", item, dict(base),
                       "BREAKTHROUGH step 3: OAT robustness at +/-50%",
                       fn="q31_oat"))

    # 4. the ablation: disable the mechanism, confirm collapse
    p4 = dict(base)
    if "mult_fracs" in base:
        p4["mult_fracs"] = [1.0]     # lock-in disabled by physics
    if "rhos" in base:
        p4["rhos"] = [0.0]           # differential disabled by physics
    out.append(_follow(f"{fid}-BT4", item, p4,
                       "BREAKTHROUGH step 4: ABLATION. Accuracy must collapse "
                       "back. If it does not, the effect is not what it "
                       "appears and the entry is flagged SUSPECT",
                       ablation=True))

    # 5. combination with the top two other passing mechanisms
    out.append(_follow(f"{fid}-BT5", item, {"f_c": base.get("f_c", 5000.0),
                                            "n_mol": 6, "Ns": [1, 5, 20]},
                       "BREAKTHROUGH step 5: combination with the other "
                       "passing mechanisms", fn="q25_combo"))

    # 6. the f_c-dependence signature at the winning parameters
    out.append(_follow(f"{fid}-BT6", item, {"n_reads": 12},
                       "BREAKTHROUGH step 6: f_c dependence at the winning "
                       "parameters", fn="q21_fcdep"))
    return out


def _follow(fid, item, params, note, fn=None, ablation=False):
    return {"id": fid, "block": item["block"], "fn": fn or item["fn"],
            # an ablation is SUPPOSED to fall back to control, so it carries no
            # gate; the dedicated collapse check below is what grades it
            "gate": ["none", None],
            "hypothesis": note, "params": params,
            "params_marks": item.get("params_marks", {}),
            "note": note, "status": "PENDING", "spawned_by": item["id"],
            "ablation": ablation}


# ---------------------------------------------------------------------------
# main loop
# ---------------------------------------------------------------------------
def load_or_build_state(fresh=False):
    st = None if fresh else read_json(STATE)
    if st and "queue" in st:
        log(f"resuming: {sum(1 for i in st['queue'] if i['status'] == 'DONE')}"
            f"/{len(st['queue'])} done")
        return st
    st = {
        "started": time.strftime("%Y-%m-%d %H:%M:%S"),
        "env": env_info(),
        "seed": SEED,
        "queue": build_queue() + build_queue2() + build_queue3(),
        "best_known_high_fc": None,
        "breakthroughs": [],
        "notes": [],
    }
    write_json_atomic(STATE, st)
    return st


def run_one(item, ctx, state):
    fn = REGISTRY.get(item["fn"])
    if fn is None:
        log_blocked(item["id"], f"no implementation for {item['fn']}",
                    "queue entry names a function that does not exist")
        item["status"] = "BLOCKED"
        return None
    t0 = time.time()
    log(f"  >> {item['id']} [{item['fn']}] gate={item['gate']}")
    try:
        res = fn(dict(item["params"]), ctx)
    except Exception as e:  # noqa: BLE001
        log_error(item["id"], e, item["fn"])
        log(f"  !! {item['id']} FAILED: {type(e).__name__}: {e}")
        item["status"] = "ERROR"
        item["error"] = f"{type(e).__name__}: {e}"
        append_jsonl(FINDINGS, {
            "id": item["id"], "block": item["block"], "fn": item["fn"],
            "hypothesis": item["hypothesis"], "params": item["params"],
            "params_marks": item.get("params_marks", {}),
            "gate": item["gate"], "verdict": "ERROR",
            "error": f"{type(e).__name__}: {e}",
            "wall_s": time.time() - t0, "seed": SEED,
            "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        return None

    wall = time.time() - t0
    metric = res.get("metric")
    control = res.get("control")
    verdict, gate_val = check_gate(item["gate"], metric, control)
    if res.get("missing"):
        verdict = "MISSING"
    is_art = (False if item.get("ablation") else
              artefact_check(metric, control, item["gate"],
                             bool(res.get("lower_is_better", False))))
    if is_art:
        verdict = "ARTEFACT"
    item["verdict"] = verdict

    audit = leakage_audit(item, res, ctx)
    uni = uniform_winner_check(res)
    if audit.get("triggered") and not audit.get("collapsed_to_chance", True):
        verdict = "SUSPECT (leakage)"
        item["verdict"] = verdict

    full = {"id": item["id"], "block": item["block"], "fn": item["fn"],
            "hypothesis": item["hypothesis"], "params": item["params"],
            "params_marks": item.get("params_marks", {}),
            "gate": item["gate"], "gate_value_used": gate_val,
            "metric": metric, "control": control, "verdict": verdict,
            "wall_s": wall, "seed": SEED,
            "note": res.get("note", ""), "detail": res.get("detail", {}),
            "rows": res.get("rows", []),
            "leakage_audit": audit, "uniform_winner_check": uni,
            "t": time.strftime("%Y-%m-%d %H:%M:%S")}
    save_result(item["id"], full)
    append_jsonl(FINDINGS, {k: v for k, v in full.items() if k != "rows"})
    item["status"] = "DONE"
    item["metric"] = metric
    item["control"] = control
    item["wall_s"] = wall
    log(f"  << {item['id']} {verdict}  metric={metric}  control={control}  "
        f"({wall:.0f}s)")
    return full


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--hours", type=float, default=7.5)
    ap.add_argument("--fresh", action="store_true")
    ap.add_argument("--only", type=str, default=None)
    ap.add_argument("--pass2-only", action="store_true",
                    help="append the pass-2 queue to an existing state")
    ap.add_argument("--pass3-only", action="store_true",
                    help="append the pass-3 queue to an existing state")
    a = ap.parse_args(argv)

    t_start = time.time()
    deadline = t_start + a.hours * 3600.0
    log("=" * 74)
    log("SESSION 9 -- AUTONOMOUS OVERNIGHT RUN")
    log(f"deadline {a.hours:.2f} h from now; seed {SEED}")
    log("=" * 74)

    # --- physics self-checks BEFORE any science ---------------------------
    chk = assert_mapping()
    log(f"lock-in mapping self-checks: ALL_PASS={chk['ALL_PASS']}")
    if not chk["ALL_PASS"]:
        append_jsonl(ERRORS, {"id": "PREFLIGHT", "msg":
                              "lock-in mapping self-checks FAILED",
                              "detail": chk})
        log("PREFLIGHT FAILED -- the lock-in mapping is not trustworthy. "
            "Q2.1 entries will still run but are marked SUSPECT.")

    state = load_or_build_state(a.fresh)
    state["preflight"] = chk
    state["deadline"] = time.strftime("%Y-%m-%d %H:%M:%S",
                                      time.localtime(deadline))
    write_json_atomic(STATE, state)

    from src.reg.s8_grid import build_reads8
    reads, _ = build_reads8(N_MOL, READ_LEN, "s9auto")
    ctx = {"reads": reads, "deadline": deadline}

    if a.pass2_only or a.pass3_only:
        have = {i["id"] for i in state["queue"]}
        extra = (build_queue2() if a.pass2_only else []) +                 (build_queue3() if a.pass3_only else [])
        for it in extra:
            if it["id"] not in have:
                state["queue"].append(it)
        write_json_atomic(STATE, state)

    if a.only:
        keep = set(a.only.split(","))
        for it in state["queue"]:
            if it["id"] not in keep and it["fn"] not in keep:
                it["status"] = "SKIPPED"

    while True:
        pend = [i for i in state["queue"] if i["status"] == "PENDING"]
        if not pend:
            log("queue drained")
            break
        if time.time() > deadline:
            log("deadline reached; stopping new work")
            for i in pend:
                i["status"] = "NOT_ATTEMPTED"
            break
        item = pend[0]
        item["status"] = "RUNNING"
        item["started"] = time.strftime("%H:%M:%S")
        write_json_atomic(STATE, state)

        prev = load_result(item["id"])
        if prev is not None and not a.fresh:
            log(f"  == {item['id']} already has a result on disk; reusing")
            item["status"] = "DONE"
            item["metric"] = prev.get("metric")
            item["control"] = prev.get("control")
            item["verdict"] = prev.get("verdict")
            res = prev
        else:
            res = run_one(item, ctx, state)

        # Q0 sets the baseline the breakthrough rule uses
        if res and item["fn"] == "q0_baseline":
            state["best_known_high_fc"] = \
                res.get("detail", {}).get("best_known_high_fc")
            log(f"  baseline set: best-known at f_c >= 1 kHz = "
                f"{state['best_known_high_fc']}")

        # --- BREAKTHROUGH PROTOCOL (mechanical) ---------------------------
        if res and not item.get("spawned_by"):
            bt, why = is_breakthrough(item, res, state)
            if bt:
                log(f"  ** BREAKTHROUGH CANDIDATE {item['id']}: {why}")
                ver = verify_breakthrough(item, ctx, state)
                log(f"  ** verification on 3 fresh seeds: {ver}")
                rec = {"id": item["id"], "why": why, "verification": ver,
                       "t": time.strftime("%Y-%m-%d %H:%M:%S")}
                state["breakthroughs"].append(rec)
                append_jsonl(FINDINGS, {"id": f"{item['id']}-VERIFY",
                                        "block": item["block"],
                                        "fn": "verify_breakthrough",
                                        "verdict": "VERIFIED" if ver["verified"]
                                        else "NOT_REPRODUCED",
                                        "detail": rec, "seed": SEED,
                                        "t": time.strftime("%Y-%m-%d %H:%M:%S")})
                if ver["verified"]:
                    subs = spawn_followups(item, res)
                    idx = state["queue"].index(item)
                    for k, s in enumerate(subs):
                        state["queue"].insert(idx + 1 + k, s)
                    log(f"  ** promoted {len(subs)} follow-ups to the front")

        # ablation bookkeeping: an ablation that does NOT collapse is loud
        if res and item.get("ablation"):
            parent = item.get("spawned_by")
            pres = load_result(parent) if parent else None
            if pres and np.isfinite(res.get("metric") or np.nan) \
                    and np.isfinite(pres.get("metric") or np.nan):
                if res["metric"] > pres["metric"] - 0.05:
                    log(f"  !! ABLATION DID NOT COLLAPSE for {parent}: "
                        f"{res['metric']:.4f} vs {pres['metric']:.4f} -- "
                        f"flagging SUSPECT")
                    append_jsonl(FINDINGS, {
                        "id": f"{parent}-SUSPECT", "block": item["block"],
                        "fn": "ablation_check", "verdict": "SUSPECT",
                        "detail": {"parent_metric": pres["metric"],
                                   "ablated_metric": res["metric"],
                                   "meaning": "disabling the mechanism did not "
                                              "remove the effect, so the effect "
                                              "is not the mechanism"},
                        "seed": SEED,
                        "t": time.strftime("%Y-%m-%d %H:%M:%S")})
                    state["notes"].append(f"ABLATION SUSPECT: {parent}")

        state["elapsed_h"] = (time.time() - t_start) / 3600.0
        write_json_atomic(STATE, state)

    state["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    state["elapsed_h"] = (time.time() - t_start) / 3600.0
    write_json_atomic(STATE, state)
    log(f"all work finished in {state['elapsed_h']:.2f} h; writing report9.md")
    try:
        from src.auto.report9 import write_report
        write_report()
        log("report9.md written")
    except Exception as e:  # noqa: BLE001
        log_error("REPORT", e, "write_report")
        log(f"report generation failed: {type(e).__name__}: {e}")
        traceback.print_exc()
    return 0


if __name__ == "__main__":
    sys.exit(main())
