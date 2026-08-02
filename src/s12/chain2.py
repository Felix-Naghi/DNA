"""Wait for stage 1 to drain, then run stage 2.

Both stages saturate 22 workers, so running them at once would halve each and
make the wall-clock numbers on every row meaningless. This waits on stage 1's
own state file rather than on a PID, so it survives a restart of either stage.

Exit conditions, checked every 30 s:
  * state.json contains "finished"            -> run stage 2
  * state.json has not changed for 25 minutes -> stage 1 is stalled or dead;
    log it and run stage 2 anyway, because a stalled stage 1 must not silently
    cancel the rest of the session
  * 6 hours elapsed                           -> same, with a louder log line
"""
from __future__ import annotations

import json
import time

from src.s12.common12 import RES12, ROOT, log

STATE1 = RES12 / "state.json"
LOG1 = ROOT / "logs" / "s12.log"
STALL_S = 25 * 60
MAX_WAIT_S = 6 * 3600
POLL_S = 30


def wait_for_stage1():
    t0 = time.time()
    last_change = time.time()
    last_sig = None
    while True:
        try:
            txt = STATE1.read_text(encoding="utf-8")
            st = json.loads(txt)
        except Exception:                                    # noqa: BLE001
            txt, st = "", {}
        if st.get("finished"):
            log(f"  chain2: stage 1 finished at {st['finished']}")
            return "finished"
        # A single item can run for 45 minutes (N1 took 2562 s) without
        # touching state.json, so the driver's LOG is part of the liveness
        # signal -- it writes a progress line every quarter of every item.
        try:
            log_size = LOG1.stat().st_size
        except OSError:
            log_size = 0
        sig = (len(txt), log_size,
               sum(1 for v in st.get("items", {}).values()
                   if v.get("status") == "done"))
        if sig != last_sig:
            last_sig = sig
            last_change = time.time()
            running = [k for k, v in st.get("items", {}).items()
                       if v.get("status") == "running"]
            log(f"  chain2: stage 1 running {running}, "
                f"{sig[2]} items done, waited {time.time()-t0:.0f}s")
        if time.time() - last_change > STALL_S:
            log(f"  chain2: stage 1 state unchanged for {STALL_S}s -- "
                f"treating stage 1 as stalled and starting stage 2 anyway")
            return "stalled"
        if time.time() - t0 > MAX_WAIT_S:
            log("  chain2: WAITED 6 HOURS for stage 1; starting stage 2 anyway")
            return "timeout"
        time.sleep(POLL_S)


if __name__ == "__main__":
    why = wait_for_stage1()
    log(f"  chain2: starting stage 2 ({why})")
    from src.s12.driver2 import main
    main()
