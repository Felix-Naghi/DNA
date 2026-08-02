"""Session-12 continuation driver: Q8, Q9, Q10, Q11 and the second audit pass.

Same contract as `driver.py`, same append-only findings file, its own state and
store so a restart skips completed work and so nothing here can overwrite a
stage-1 result.

  results/s12/state2.json       per-item status
  results/s12/store2/<id>.json  full detail per item, reloaded on restart
  results/s12/findings12.jsonl  APPEND-ONLY, shared with stage 1
  results/s12/errors12.jsonl    traceback per failure; the driver CONTINUES
  results/s12/blocked2.jsonl    anything genuinely undecidable

Q8 runs first, as the brief requires: it is the item that decides how every
other number in the session must be quoted.

Launch:  python -m src.s12.driver2   (see chain2.py for the wait-then-run form)
"""
from __future__ import annotations

import json
import time
import traceback

from src.s12.common12 import RES12, append_jsonl, determinism_ok, log, write_json

STATE = RES12 / "state2.json"
STORE = RES12 / "store2"
BLOCKED = RES12 / "blocked2.jsonl"
ERRORS = RES12 / "errors12.jsonl"
STORE.mkdir(parents=True, exist_ok=True)


def _state():
    if STATE.exists():
        try:
            return json.loads(STATE.read_text(encoding="utf-8"))
        except Exception:                                    # noqa: BLE001
            pass
    return {"items": {}, "started": time.strftime("%Y-%m-%d %H:%M:%S")}


def _save(st):
    write_json(STATE, st)


def _put(key, val):
    write_json(STORE / f"{key}.json", val)


def _get(key):
    p = STORE / f"{key}.json"
    if p.exists():
        return json.loads(p.read_text(encoding="utf-8"))
    return None


def run_item(st, key, fn, deps=()):
    if st["items"].get(key, {}).get("status") == "done":
        log(f"  [{key}] already done, skipping")
        return _get(key)
    args = []
    for d in deps:
        v = _get(d)
        if v is None:
            append_jsonl(BLOCKED, {"item": key, "why": f"dependency {d} missing",
                                   "t": time.strftime("%Y-%m-%d %H:%M:%S")})
            log(f"  BLOCKED {key}: dependency {d} has no stored result")
            st["items"][key] = {"status": "blocked", "dep": d}
            _save(st)
            return None
        args.append(v)
    t0 = time.time()
    st["items"][key] = {"status": "running",
                        "t": time.strftime("%Y-%m-%d %H:%M:%S")}
    _save(st)
    log(f"=== {key} ===")
    try:
        out = fn(*args)
        _put(key, out)
        st["items"][key] = {"status": "done", "wall_s": time.time() - t0,
                            "t": time.strftime("%Y-%m-%d %H:%M:%S")}
        _save(st)
        log(f"  [{key}] done in {time.time() - t0:.0f}s")
        return out
    except Exception as e:                                    # noqa: BLE001
        append_jsonl(ERRORS, {"item": key, "type": type(e).__name__,
                              "msg": str(e),
                              "traceback": traceback.format_exc()[-6000:],
                              "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        st["items"][key] = {"status": "error", "msg": str(e)[:300],
                            "wall_s": time.time() - t0}
        _save(st)
        log(f"  [{key}] ERROR {type(e).__name__}: {e}")
        return None


def main():
    if not determinism_ok():
        append_jsonl(BLOCKED, {"item": "ALL", "why": "determinism harness "
                               "FAILED; refusing to score gates",
                               "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        log("  BLOCKED ALL: determinism harness FAILED")
        return
    from src.s12 import part_audit2, part_q8, part_q9, part_q10, part_q11
    part_q8.register()
    part_q9.register()
    part_q10.register()
    part_q11.register()
    part_audit2.register()
    st = _state()

    # ---- Q8: the fifth fault. Runs first, and W0 gates the rest of it. ----
    w0 = run_item(st, "W0", part_q8.w0)
    if w0 is None:
        append_jsonl(BLOCKED, {"item": "Q8", "why": "W0 equivalence check did "
                               "not pass; Q8 numbers not scored",
                               "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        log("  BLOCKED Q8: W0 failed")
    else:
        w1 = run_item(st, "W1", part_q8.w1)
        w2 = run_item(st, "W2", part_q8.w2)
        run_item(st, "W3", part_q8.w3)
        if w2 is not None:
            run_item(st, "W4", lambda: part_q8.w4(w2, w1))

    # ---- Q9: the tolerance -------------------------------------------------
    y1 = run_item(st, "Y1", part_q9.y1)
    y1b = run_item(st, "Y1b", part_q9.y1b)
    if y1 is not None:
        run_item(st, "Y2", lambda: part_q9.y2(y1, y1b))
    run_item(st, "Y3", part_q9.y3)

    # ---- Q10: the s_b boost ------------------------------------------------
    run_item(st, "Z1", part_q10.z1)
    z2 = run_item(st, "Z2", part_q10.z2)
    run_item(st, "Z3", part_q10.z3)
    run_item(st, "Z4", lambda: part_q10.z4(z2))

    # ---- Q11: finish the queue --------------------------------------------
    run_item(st, "R1", part_q11.r1)
    run_item(st, "R2", part_q11.r2)
    run_item(st, "R3", part_q11.r3)

    # ---- audits ------------------------------------------------------------
    run_item(st, "A1", part_audit2.a1)
    run_item(st, "A2", part_audit2.a2)
    run_item(st, "A3", part_audit2.a3)
    run_item(st, "A4", part_audit2.a4)

    # ---- the plan, last, because it consumes everything above -------------
    run_item(st, "R4", part_q11.r4)

    st["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    _save(st)
    log("STAGE 2 QUEUE DRAINED")
    write_json(RES12 / "driver2_summary.json", st["items"])


if __name__ == "__main__":
    main()
