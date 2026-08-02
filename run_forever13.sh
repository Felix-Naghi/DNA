#!/usr/bin/env bash
# Session-13 supervisor. Keeps src.s13.driver13 alive across crashes, model
# rate limits, terminal closure and a dead assistant session.
#
#   * relaunch ONLY if state13.json says work remains AND the exit was not a
#     clean drain (driver13 returns 0 and writes "finished" on a clean drain)
#   * rc=3 means another driver holds the lock: back off WITHOUT counting a
#     relaunch, so a transient lock cannot burn the cap
#   * 60 s backoff, capped at 200 relaunches
#   * every relaunch logged with its reason and the driver's exit code
#
# Launch detached:  nohup bash run_forever13.sh >/dev/null 2>&1 &
set -u

ROOT="C:/Users/adria/Downloads/DNA"
PY="$ROOT/venv/Scripts/python.exe"
STATE="$ROOT/results/s13/state13.json"
LOG="$ROOT/logs/run_forever13.log"
DRIVER_LOG="$ROOT/logs/s13_driver.log"
MAX_RELAUNCH=200
BACKOFF=60

cd "$ROOT" || exit 1
mkdir -p "$ROOT/logs" "$ROOT/results/s13"

say() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] run_forever13: $*" >> "$LOG"; }

# Clean drain = driver exited 0 and state13.json carries "finished".
clean_drain() {
  [ -f "$STATE" ] || return 1
  "$PY" - "$STATE" <<'EOF' 2>/dev/null
import json, sys
try:
    st = json.load(open(sys.argv[1], encoding="utf-8"))
except Exception:
    sys.exit(1)
sys.exit(0 if st.get("finished") else 1)
EOF
}

# Work remains = at least one manifest item is not done/blocked.
# A MISSING manifest means the driver never got far enough to write one, which
# is the OPPOSITE of "nothing to do" -- session 12's launch #1 read that the
# wrong way round and retired the supervisor with the whole queue unrun.
work_remains() {
  "$PY" - <<'EOF' 2>/dev/null
import json, sys
from pathlib import Path
res = Path(r"C:\Users\adria\Downloads\DNA/results/s13")
try:
    st = json.load(open(res / "state13.json", encoding="utf-8"))["items"]
except Exception:
    print("<no state yet>")
    sys.exit(0)
try:
    man = json.load(open(res / "queue13.json", encoding="utf-8"))
except Exception:
    print("<manifest not written yet>")
    sys.exit(0)
left = [m["id"] for m in man
        if st.get(m["id"], {}).get("status") not in ("done", "blocked")]
print(",".join(left))
sys.exit(0 if left else 1)
EOF
}

say "supervisor up (pid $$)"
n=0
while [ "$n" -lt "$MAX_RELAUNCH" ]; do
  n=$((n + 1))
  say "launch #$n of src.s13.driver13"
  echo "--- launch #$n $(date '+%Y-%m-%d %H:%M:%S') ---" >> "$DRIVER_LOG"
  nohup "$PY" -m src.s13.driver13 >> "$DRIVER_LOG" 2>&1
  rc=$?
  say "driver13 exited rc=$rc after launch #$n"

  # A driver that died mid-item never reached its own refresh, so the
  # supervisor regenerates the outputs after every exit. The report on disk is
  # then never more than one item stale, whatever killed the driver.
  "$PY" -m src.s13.plots13  >> "$DRIVER_LOG" 2>&1
  "$PY" -m src.s13.report13 >> "$DRIVER_LOG" 2>&1

  if [ "$rc" -eq 0 ] && clean_drain; then
    say "CLEAN DRAIN -- supervisor exiting after $n launch(es)"
    exit 0
  fi
  if [ "$rc" -eq 3 ]; then
    say "another driver holds the lock; backing off ${BACKOFF}s without "\
"counting this as a relaunch"
    n=$((n - 1))
    sleep "$BACKOFF"
    continue
  fi
  remaining=$(work_remains)
  if [ -z "$remaining" ]; then
    say "no work remains in the manifest (rc=$rc) -- supervisor exiting"
    exit 0
  fi
  say "work remains [$remaining]; relaunching in ${BACKOFF}s"
  sleep "$BACKOFF"
done
say "RELAUNCH CAP $MAX_RELAUNCH reached -- stopping"
