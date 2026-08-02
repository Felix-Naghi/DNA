"""The session-12 run-forever driver. One writer, restartable, crash-proof.

CONTRACT (the five clauses the session was restarted to enforce)

  1. SINGLE WRITER. `src.s12.lock` holds a PID lockfile whose holder's liveness
     is checked directly by process handle, and the driver additionally waits
     for every pre-lock chain from earlier in the session to exit. No item is
     started while another driver is alive; anything measured under contention
     is marked CONTENTION-DAMAGED and re-run rather than trusted.
  2. STATE AFTER EVERY ITEM. `results/s12/state4.json` is written before and
     after each item, so a restart never repeats completed work and never
     silently skips an item that died mid-flight.
  3. EVERYTHING IN try/except. A traceback goes to `errors12.jsonl` and the
     queue CONTINUES. A crash must not end the night.
  4. PRE-FLIGHT ASSERTIONS. Before an item is allowed to start: its reads must
     fit the molecule pool (BT-K3 asked 288 reads of a 128-read pool and died
     mid-run), its wall-clock estimate must be sane, and its gate must already
     be in `prereg.jsonl`. Failures are logged to `blocked4.jsonl` and skipped.
  5. THE QUEUE IS RELOADABLE. When the queue drains, the driver re-imports its
     manifest and picks up anything appended since it started, re-running the
     determinism harness first because the source tree just changed. It exits
     cleanly only after IDLE_EXIT_S with nothing new to do.
"""
from __future__ import annotations

import importlib
import json
import time
import traceback

from src.s12 import lock
from src.s12.common12 import (N_MOL, RES12, append_jsonl, determinism_ok, log,
                              read_jsonl, write_json)

STATE = RES12 / "state4.json"
STORE = RES12 / "store4"
BLOCKED = RES12 / "blocked4.jsonl"
ERRORS = RES12 / "errors12.jsonl"
MANIFEST = RES12 / "queue4.json"
PREREG = RES12 / "prereg.jsonl"
STORE.mkdir(parents=True, exist_ok=True)

IDLE_EXIT_S = 45 * 60          # nothing new for this long -> clean drain
IDLE_POLL_S = 60
MAX_EST_S = 6 * 3600           # a single item may not claim more than 6 h


def _state() -> dict:
    if STATE.exists():
        try:
            return json.loads(STATE.read_text(encoding="utf-8"))
        except Exception:                                    # noqa: BLE001
            pass
    return {"items": {}, "started": time.strftime("%Y-%m-%d %H:%M:%S"),
            "launches": 0}


def _items():
    """The queue manifest, re-imported fresh every pass."""
    import src.s12.q4items as q
    q = importlib.reload(q)
    return q.items()


def preflight(spec: dict) -> tuple[bool, str]:
    """Refuse an item that cannot possibly succeed. BT-K3's failure class."""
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


def run_item(st: dict, spec: dict) -> None:
    rid = spec["id"]
    prev = st["items"].get(rid, {})
    if prev.get("status") == "done":
        return
    if prev.get("status") == "blocked":
        return
    if prev.get("status") == "running":
        # A previous launch died inside this item. Re-run it: a half-written
        # item is exactly the CONTENTION-DAMAGED class we refuse to trust.
        log(f"  [{rid}] previous launch died mid-item -- re-running")
        append_jsonl(ERRORS, {"item": rid, "type": "InterruptedRun",
                              "msg": "process died mid-item; re-running",
                              "t": time.strftime("%Y-%m-%d %H:%M:%S")})

    # register the gate first: preflight requires it to already be on disk
    try:
        reg = spec.get("register")
        if reg is not None:
            reg()
    except Exception as e:                                   # noqa: BLE001
        append_jsonl(ERRORS, {"item": rid, "where": "register",
                              "type": type(e).__name__, "msg": str(e),
                              "traceback": traceback.format_exc()[-6000:],
                              "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        st["items"][rid] = {"status": "error", "msg": f"register: {e}"[:300]}
        write_json(STATE, st)
        return

    ok, why = preflight(spec)
    if not ok:
        append_jsonl(BLOCKED, {"item": rid, "why": why,
                               "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        st["items"][rid] = {"status": "blocked", "msg": why,
                            "t": time.strftime("%Y-%m-%d %H:%M:%S")}
        write_json(STATE, st)
        log(f"  [{rid}] BLOCKED pre-flight: {why}")
        return

    t0 = time.time()
    st["items"][rid] = {"status": "running",
                        "t": time.strftime("%Y-%m-%d %H:%M:%S")}
    write_json(STATE, st)
    log(f"=== {rid} === ({spec.get('what', '')})")
    try:
        out = spec["fn"]()
        write_json(STORE / f"{rid}.json", out if out is not None else {})
        st["items"][rid] = {"status": "done", "wall_s": time.time() - t0,
                            "t": time.strftime("%Y-%m-%d %H:%M:%S")}
        write_json(STATE, st)
        log(f"  [{rid}] done in {time.time()-t0:.0f}s")
    except Exception as e:                                   # noqa: BLE001
        append_jsonl(ERRORS, {"item": rid, "type": type(e).__name__,
                              "msg": str(e),
                              "traceback": traceback.format_exc()[-6000:],
                              "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        st["items"][rid] = {"status": "error", "msg": str(e)[:300],
                            "wall_s": time.time() - t0,
                            "t": time.strftime("%Y-%m-%d %H:%M:%S")}
        write_json(STATE, st)
        log(f"  [{rid}] ERROR {type(e).__name__}: {e}")


def main() -> int:
    log("=" * 70)
    log("driver4: starting")
    if not lock.wait_for_quiet():
        log("driver4: machine never went quiet -- exiting WITHOUT running")
        return 2
    if not lock.acquire("driver4"):
        log("driver4: another driver holds the lock -- exiting")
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
            log("driver4: BLOCKED ALL -- determinism harness FAILED")
            return 4
        idle_since = None
        seen_sig = None
        while True:
            try:
                specs = _items()
            except Exception as e:                           # noqa: BLE001
                append_jsonl(ERRORS, {"item": "MANIFEST",
                                      "type": type(e).__name__, "msg": str(e),
                                      "traceback": traceback.format_exc()[-4000:],
                                      "t": time.strftime("%Y-%m-%d %H:%M:%S")})
                log(f"driver4: manifest import failed: {e}")
                specs = []
            write_json(MANIFEST, [{k: v for k, v in s.items()
                                   if k not in ("fn", "register")}
                                  for s in specs])
            todo = [s for s in specs
                    if st["items"].get(s["id"], {}).get("status")
                    not in ("done", "blocked")]
            sig = tuple(s["id"] for s in specs)
            if sig != seen_sig:
                # the manifest changed under us: the source tree changed too
                if seen_sig is not None:
                    log("driver4: manifest changed -- re-running determinism "
                        "harness before scoring anything new")
                    if not determinism_ok(force=True):
                        log("driver4: determinism FAILED after edit -- idling")
                        todo = []
                seen_sig = sig
            if todo:
                idle_since = None
                for spec in todo:
                    run_item(st, spec)
                continue
            if idle_since is None:
                idle_since = time.time()
                st["drained"] = time.strftime("%Y-%m-%d %H:%M:%S")
                write_json(STATE, st)
                log(f"driver4: queue drained ({len(specs)} items); watching "
                    f"the manifest for {IDLE_EXIT_S//60} min")
            if time.time() - idle_since > IDLE_EXIT_S:
                st["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
                write_json(STATE, st)
                log("QUEUE DRAINED -- CLEAN EXIT")
                return 0
            time.sleep(IDLE_POLL_S)
    finally:
        lock.release()


if __name__ == "__main__":
    raise SystemExit(main())
