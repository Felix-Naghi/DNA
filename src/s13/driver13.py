"""The session-13 run-forever driver. One writer, restartable, crash-proof.

The session-12 driver4 contract, unchanged, with its state in results/s13:

  1. SINGLE WRITER. `src.s13.lock13` holds a PID lockfile whose holder's
     liveness is checked directly by process handle, and the driver waits for
     every session-12 chain to exit before it starts. Nothing is measured under
     contention.
  2. STATE AFTER EVERY ITEM. `results/s13/state13.json` is written before and
     after each item, so a restart never repeats completed work and never
     silently skips an item that died mid-flight.
  3. EVERYTHING IN try/except. A traceback goes to `errors13.jsonl` and the
     queue CONTINUES.
  4. PRE-FLIGHT ASSERTIONS. Reads must fit the molecule pool, the wall-clock
     estimate must be sane, and every gate must already be in prereg13.jsonl.
     Failures go to `blocked13.jsonl` and are skipped.
  5. THE QUEUE IS RELOADABLE. When it drains, the driver re-imports the
     manifest and picks up anything appended since it started, re-running the
     determinism harness first because the source tree just changed.

ONE CLAUSE ADDED THIS SESSION (6). An item that has failed `MAX_ATTEMPTS`
times is marked `blocked` rather than retried forever. Session 12 spent two
state keys (D1, D2) looping on a gate-collision that no retry could fix, and a
>10 h unattended run must not spend its night on a deterministic failure.
"""
from __future__ import annotations

import importlib
import json
import time
import traceback

from src.s13 import lock13
from src.s13.common13 import (N_MOL, RES13, append_jsonl, determinism_ok, log,
                              read_jsonl, write_json)

STATE = RES13 / "state13.json"
STORE = RES13 / "store13"
BLOCKED = RES13 / "blocked13.jsonl"
ERRORS = RES13 / "errors13.jsonl"
MANIFEST = RES13 / "queue13.json"
PREREG = RES13 / "prereg13.jsonl"
STORE.mkdir(parents=True, exist_ok=True)

IDLE_EXIT_S = 45 * 60
IDLE_POLL_S = 60
MAX_EST_S = 6 * 3600
MAX_ATTEMPTS = 3


def _state() -> dict:
    if STATE.exists():
        try:
            return json.loads(STATE.read_text(encoding="utf-8"))
        except Exception:                                    # noqa: BLE001
            pass
    return {"items": {}, "started": time.strftime("%Y-%m-%d %H:%M:%S"),
            "launches": 0}


def _items():
    import src.s13.q13items as q
    q = importlib.reload(q)
    return q.items()


def preflight(spec: dict) -> tuple[bool, str]:
    rid = spec["id"]
    reads = int(spec.get("max_reads", 0))
    if reads > N_MOL:
        return False, (f"needs {reads} reads from a {N_MOL}-molecule pool "
                       f"(BT-K3's exact failure)")
    if reads < 0:
        return False, f"negative read count {reads}"
    est = float(spec.get("est_s", 0.0))
    if est < 0 or est > MAX_EST_S:
        return False, f"wall-clock estimate {est:.0f}s outside [0, {MAX_EST_S}]"
    gates = spec.get("gates") or [rid]
    have = {r["id"] for r in read_jsonl(PREREG)}
    missing = [g for g in gates if g not in have]
    if missing:
        return False, f"gate(s) not pre-registered: {missing}"
    return True, "ok"


def deps_met(st: dict, spec: dict) -> tuple[bool, list]:
    """Items that READ another item's output declare it in `needs`.

    Without this, an item whose input is not on disk yet raises, is retried
    twice more in the same pass, and is BLOCKED after three attempts -- losing
    it for the night over nothing but queue order. A deferred item's state is
    left untouched so it is retried on a later pass at no cost.
    """
    need = spec.get("needs") or []
    missing = [n for n in need
               if st["items"].get(n, {}).get("status") != "done"]
    return (not missing), missing


def run_item(st: dict, spec: dict) -> bool:
    """True if the item actually ran (or was already settled); False if it was
    DEFERRED because its inputs are not ready."""
    rid = spec["id"]
    prev = st["items"].get(rid, {})
    if prev.get("status") in ("done", "blocked"):
        return True
    ok_dep, missing = deps_met(st, spec)
    if not ok_dep:
        log(f"  [{rid}] deferred -- waiting on {missing}")
        return False
    attempts = int(prev.get("attempts", 0))
    if attempts >= MAX_ATTEMPTS:
        st["items"][rid] = {**prev, "status": "blocked",
                            "msg": f"{attempts} failed attempts: "
                                   f"{prev.get('msg', '')}"[:300],
                            "t": time.strftime("%Y-%m-%d %H:%M:%S")}
        append_jsonl(BLOCKED, {"item": rid,
                               "why": f"{attempts} failed attempts",
                               "last_msg": prev.get("msg", ""),
                               "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        write_json(STATE, st)
        log(f"  [{rid}] BLOCKED after {attempts} attempts")
        return True
    if prev.get("status") == "running":
        log(f"  [{rid}] previous launch died mid-item -- re-running")
        append_jsonl(ERRORS, {"item": rid, "type": "InterruptedRun",
                              "msg": "process died mid-item; re-running",
                              "t": time.strftime("%Y-%m-%d %H:%M:%S")})

    try:
        reg = spec.get("register")
        if reg is not None:
            reg()
    except Exception as e:                                   # noqa: BLE001
        append_jsonl(ERRORS, {"item": rid, "where": "register",
                              "type": type(e).__name__, "msg": str(e),
                              "traceback": traceback.format_exc()[-6000:],
                              "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        st["items"][rid] = {"status": "error", "attempts": attempts + 1,
                            "msg": f"register: {e}"[:300]}
        write_json(STATE, st)
        return True

    ok, why = preflight(spec)
    if not ok:
        append_jsonl(BLOCKED, {"item": rid, "why": why,
                               "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        st["items"][rid] = {"status": "blocked", "msg": why,
                            "t": time.strftime("%Y-%m-%d %H:%M:%S")}
        write_json(STATE, st)
        log(f"  [{rid}] BLOCKED pre-flight: {why}")
        return True

    t0 = time.time()
    st["items"][rid] = {"status": "running", "attempts": attempts + 1,
                        "t": time.strftime("%Y-%m-%d %H:%M:%S")}
    write_json(STATE, st)
    log(f"=== {rid} === ({spec.get('what', '')})")
    try:
        out = spec["fn"]()
        write_json(STORE / f"{rid}.json", out if out is not None else {})
        st["items"][rid] = {"status": "done", "wall_s": time.time() - t0,
                            "attempts": attempts + 1,
                            "t": time.strftime("%Y-%m-%d %H:%M:%S")}
        write_json(STATE, st)
        log(f"  [{rid}] done in {time.time()-t0:.0f}s")
    except Exception as e:                                   # noqa: BLE001
        append_jsonl(ERRORS, {"item": rid, "type": type(e).__name__,
                              "msg": str(e),
                              "traceback": traceback.format_exc()[-6000:],
                              "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        st["items"][rid] = {"status": "error", "msg": str(e)[:300],
                            "attempts": attempts + 1,
                            "wall_s": time.time() - t0,
                            "t": time.strftime("%Y-%m-%d %H:%M:%S")}
        write_json(STATE, st)
        log(f"  [{rid}] ERROR {type(e).__name__}: {e}")
    refresh_outputs()
    return True


def refresh_outputs() -> None:
    """Re-render plots13/ and report13.md after every item.

    This runs INSIDE the driver process, between items, rather than from a
    separate periodic shell loop. A second process polling on a timer would
    occasionally be alive during Y2's cost probe, and `lock13.outsiders` would
    correctly discard that probe as CONTENTION-DAMAGED -- so the convenient
    thing to build would have quietly degraded the one item that measures its
    own machine. Doing it here costs a few seconds per item and cannot collide
    with anything.

    A >10 h unattended run must leave a current report on disk at all times,
    because the session that started it may not be alive to write one.
    """
    import importlib
    for mod in ("src.s13.plots13", "src.s13.report13"):
        try:
            m = importlib.import_module(mod)
            importlib.reload(m).main()
        except Exception as e:                               # noqa: BLE001
            log(f"  refresh {mod} FAILED: {type(e).__name__}: {e}")
            append_jsonl(ERRORS, {"item": "REFRESH", "where": mod,
                                  "type": type(e).__name__, "msg": str(e),
                                  "traceback": traceback.format_exc()[-3000:],
                                  "t": time.strftime("%Y-%m-%d %H:%M:%S")})


def main() -> int:
    log("=" * 70)
    log("driver13: starting")
    if not lock13.wait_for_quiet():
        log("driver13: machine never went quiet -- exiting WITHOUT running")
        return 2
    if not lock13.acquire("driver13"):
        log("driver13: another driver holds the lock -- exiting")
        return 3
    try:
        st = _state()
        st["launches"] = int(st.get("launches", 0)) + 1
        st.pop("finished", None)
        write_json(STATE, st)
        if not determinism_ok():
            append_jsonl(BLOCKED, {"item": "ALL",
                                   "why": "determinism harness FAILED",
                                   "t": time.strftime("%Y-%m-%d %H:%M:%S")})
            log("driver13: BLOCKED ALL -- determinism harness FAILED")
            return 4
        idle_since = None
        seen_sig = None
        while True:
            try:
                specs = _items()
            except Exception as e:                           # noqa: BLE001
                append_jsonl(ERRORS, {"item": "MANIFEST",
                                      "type": type(e).__name__, "msg": str(e),
                                      "traceback":
                                          traceback.format_exc()[-4000:],
                                      "t": time.strftime("%Y-%m-%d %H:%M:%S")})
                log(f"driver13: manifest import failed: {e}")
                specs = []
            write_json(MANIFEST, [{k: v for k, v in s.items()
                                   if k not in ("fn", "register")}
                                  for s in specs])
            todo = [s for s in specs
                    if st["items"].get(s["id"], {}).get("status")
                    not in ("done", "blocked")]
            sig = tuple(s["id"] for s in specs)
            if sig != seen_sig:
                if seen_sig is not None:
                    log("driver13: manifest changed -- re-running determinism "
                        "harness before scoring anything new")
                    if not determinism_ok(force=True):
                        log("driver13: determinism FAILED after edit -- idling")
                        todo = []
                seen_sig = sig
            if todo:
                # ONE ITEM PER PASS, then re-import the manifest.
                #
                # Session 13 built `todo` once and iterated all of it. The 31
                # unstarted items carried ~52 h of estimate between them, so an
                # item appended by a later brief was in the manifest, was
                # written to queue13.json, and STILL could not run that night --
                # which is why session 13 needed a `reorder_watch` script whose
                # whole job was to kill the driver at an item boundary so the
                # re-ordered manifest could take effect. That is a supervisor
                # working around the driver.
                #
                # Breaking after the first item that actually RAN removes the
                # need for it: an append or a re-order takes effect at the very
                # next item boundary, on its own. Deferred items are still
                # skipped over within the pass (a deferral is not progress), so
                # `needs` semantics are unchanged, and the re-import costs a few
                # seconds against items that run for minutes to hours.
                progressed = False
                for spec in todo:
                    if run_item(st, spec):
                        progressed = True
                        break
                if progressed:
                    idle_since = None
                    continue
                # every remaining item is waiting on an input that will never
                # arrive in this pass: fall through to the idle branch rather
                # than spinning on them
                log(f"driver13: {len(todo)} item(s) deferred with no progress "
                    f"-- idling instead of spinning")
            if idle_since is None:
                idle_since = time.time()
                st["drained"] = time.strftime("%Y-%m-%d %H:%M:%S")
                write_json(STATE, st)
                log(f"driver13: queue drained ({len(specs)} items); watching "
                    f"the manifest for {IDLE_EXIT_S//60} min")
            if time.time() - idle_since > IDLE_EXIT_S:
                st["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
                write_json(STATE, st)
                log("QUEUE DRAINED -- CLEAN EXIT")
                return 0
            time.sleep(IDLE_POLL_S)
    finally:
        lock13.release()


if __name__ == "__main__":
    raise SystemExit(main())
