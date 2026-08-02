#!/usr/bin/env bash
# ONE-SHOT: restart driver13 at a CLEAN ITEM BOUNDARY so the re-ordered
# manifest (with Q24 promoted) takes effect without interrupting anything in
# flight.
#
# WHY THIS EXISTS. `driver13.main` builds its `todo` list ONCE per pass and
# then iterates all of it before re-importing the manifest. The 31 unstarted
# original items carry ~52 h of estimate, so an item appended mid-pass would
# not be reached tonight. Re-ordering `q13items.PARTS` fixes the ORDER but only
# takes effect on the next pass -- which is what this script brings forward.
#
# THE CONTRACT, which is the whole point:
#   * it NEVER kills a running item. It waits for the currently-running item to
#     flip to "done" (or "error"/"blocked") in state13.json first.
#   * the driver writes state13.json AFTER every item, so a kill at that moment
#     costs at most the few seconds the next item has been running. The driver
#     already handles that case: it logs "previous launch died mid-item" and
#     re-runs it from the top.
#   * `lock13` checks its holder's liveness by process handle, so the stale
#     lockfile a hard kill leaves behind is reclaimed rather than deadlocking.
#   * run_forever13.sh sees the non-zero exit, finds work remaining, and
#     relaunches within its 60 s backoff. Nothing else is touched.
#   * it exits after ONE restart. It is not a supervisor and does not compete
#     with one.
#
# Launch detached:  nohup bash reorder_watch13.sh >/dev/null 2>&1 &
set -u

ROOT="C:/Users/adria/Downloads/DNA"
PY="$ROOT/venv/Scripts/python.exe"
STATE="$ROOT/results/s13/state13.json"
LOCK="$ROOT/results/s13/driver13.lock"
LOG="$ROOT/logs/reorder_watch13.log"
WATCH_ITEM="${1:-A5}"
POLL=10
MAX_WAIT=$((6 * 3600))

cd "$ROOT" || exit 1
say() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] reorder_watch13: $*" >> "$LOG"; }

settled() {
  "$PY" - "$STATE" "$WATCH_ITEM" <<'EOF' 2>/dev/null
import json, sys
try:
    st = json.load(open(sys.argv[1], encoding="utf-8"))["items"]
except Exception:
    sys.exit(1)
sys.exit(0 if st.get(sys.argv[2], {}).get("status") in
         ("done", "error", "blocked") else 1)
EOF
}

say "up (pid $$); waiting for '$WATCH_ITEM' to settle before restarting driver13"
waited=0
while [ "$waited" -lt "$MAX_WAIT" ]; do
  if settled; then
    say "'$WATCH_ITEM' has settled -- restarting driver13 to pick up the "\
"re-ordered manifest"
    pid=$("$PY" - "$LOCK" <<'EOF' 2>/dev/null
import json, sys
try:
    print(int(json.load(open(sys.argv[1], encoding="utf-8"))["pid"]))
except Exception:
    print("")
EOF
)
    if [ -n "$pid" ]; then
      say "killing driver13 pid $pid (supervisor will relaunch within 60s)"
      taskkill //PID "$pid" //T //F >> "$LOG" 2>&1
      say "taskkill returned $?"
    else
      say "could not read a pid from $LOCK -- NOT killing anything"
    fi
    say "done; exiting after one restart"
    exit 0
  fi
  sleep "$POLL"
  waited=$((waited + POLL))
done
say "gave up after ${MAX_WAIT}s without '$WATCH_ITEM' settling -- exiting "\
"WITHOUT touching the driver"
