#!/usr/bin/env bash
# Session-12 supervisor. Keeps src.s12.driver4 alive across crashes, rate
# limits, terminal closure and a dead assistant session.
#
#   * relaunch ONLY if state4.json says work remains AND the exit was not a
#     clean drain (driver4 returns 0 and writes "finished" on a clean drain)
#   * 60 s backoff, capped at 200 relaunches
#   * every relaunch logged with its reason and the driver's exit code
#
# Launch detached:  nohup bash run_forever.sh >/dev/null 2>&1 &
set -u

ROOT="C:/Users/adria/Downloads/DNA"
PY="$ROOT/venv/Scripts/python.exe"
STATE="$ROOT/results/s12/state4.json"
LOG="$ROOT/logs/run_forever.log"
DRIVER_LOG="$ROOT/logs/s12_stage4.log"
MAX_RELAUNCH=200
BACKOFF=60

cd "$ROOT" || exit 1
mkdir -p "$ROOT/logs"

say() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] run_forever: $*" >> "$LOG"; }

# Clean drain = driver exited 0 and state4.json carries "finished".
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
work_remains() {
  "$PY" - <<'EOF' 2>/dev/null
import json, sys
from pathlib import Path
res = Path(r"C:\Users\adria\Downloads\DNA/results/s12")
try:
    st = json.load(open(res / "state4.json", encoding="utf-8"))["items"]
except Exception:
    sys.exit(0)          # no state yet -> everything remains
try:
    man = json.load(open(res / "queue4.json", encoding="utf-8"))
except Exception:
    # No manifest means the driver never got far enough to write one, which
    # is the OPPOSITE of "nothing to do". Launch #1 read this the wrong way
    # round and retired the supervisor with the whole queue unrun.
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
  say "launch #$n of src.s12.driver4"
  echo "--- launch #$n $(date '+%Y-%m-%d %H:%M:%S') ---" >> "$DRIVER_LOG"
  nohup "$PY" -m src.s12.driver4 >> "$DRIVER_LOG" 2>&1
  rc=$?
  say "driver4 exited rc=$rc after launch #$n"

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
