"""Stage 3: the blockade-convention items W5/W5b/W6, opened by W2.

W2 measured the coherent winner at 0.8489 on the SAME level map the historical
0.9097 was measured on. With the map held fixed the two still differ, so the
level map is not what G0 found -- and X5's pre-registered diagnosis needs
withdrawing on measured grounds rather than on argument.

Own state and store, shared append-only findings file, same contract.
"""
from __future__ import annotations

import json
import time
import traceback

from src.s12.common12 import RES12, append_jsonl, determinism_ok, log, write_json

STATE = RES12 / "state3.json"
STORE = RES12 / "store3"
BLOCKED = RES12 / "blocked3.jsonl"
ERRORS = RES12 / "errors12.jsonl"
STORE.mkdir(parents=True, exist_ok=True)


def _state():
    if STATE.exists():
        try:
            return json.loads(STATE.read_text(encoding="utf-8"))
        except Exception:                                    # noqa: BLE001
            pass
    return {"items": {}, "started": time.strftime("%Y-%m-%d %H:%M:%S")}


def run_item(st, key, fn):
    if st["items"].get(key, {}).get("status") == "done":
        log(f"  [{key}] already done, skipping")
        p = STORE / f"{key}.json"
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None
    t0 = time.time()
    st["items"][key] = {"status": "running",
                        "t": time.strftime("%Y-%m-%d %H:%M:%S")}
    write_json(STATE, st)
    log(f"=== {key} ===")
    try:
        out = fn()
        write_json(STORE / f"{key}.json", out)
        st["items"][key] = {"status": "done", "wall_s": time.time() - t0,
                            "t": time.strftime("%Y-%m-%d %H:%M:%S")}
        write_json(STATE, st)
        log(f"  [{key}] done in {time.time() - t0:.0f}s")
        return out
    except Exception as e:                                    # noqa: BLE001
        append_jsonl(ERRORS, {"item": key, "type": type(e).__name__,
                              "msg": str(e),
                              "traceback": traceback.format_exc()[-6000:],
                              "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        st["items"][key] = {"status": "error", "msg": str(e)[:300]}
        write_json(STATE, st)
        log(f"  [{key}] ERROR {type(e).__name__}: {e}")
        return None


def main():
    if not determinism_ok():
        append_jsonl(BLOCKED, {"item": "ALL", "why": "determinism harness "
                               "FAILED", "t": time.strftime("%Y-%m-%d %H:%M:%S")})
        log("  BLOCKED ALL: determinism harness FAILED")
        return
    from src.s12 import part_q8b
    part_q8b.register()
    st = _state()
    run_item(st, "W5", part_q8b.w5)
    run_item(st, "W6", part_q8b.w6)
    st["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    write_json(STATE, st)
    log("STAGE 3 QUEUE DRAINED")


if __name__ == "__main__":
    main()
