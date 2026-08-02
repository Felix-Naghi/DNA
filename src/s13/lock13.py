"""Single-writer guarantee for session 13.

Session 12's `src.s12.lock` is imported wholesale -- liveness by process
handle, PID-reuse guarded by the stored command line, legacy chains matched on
a WORD BOUNDARY rather than a substring (the substring match cost session 12
three hours by making driver4 wait for itself, since `src.s12.driver` is a
prefix of `src.s12.driver4`).

Two things are added here and nothing is changed:

  * the lock FILE moves to results/s13 so a stale session-12 lockfile cannot
    block this session, while `legacy_running` still sees session-12 drivers
    and refuses to start beside them -- the guarantee is "one driver on this
    machine", not "one driver per session".
  * the session-12 driver family joins the legacy list, so if run_forever.sh
    from session 12 ever relaunches, this driver waits instead of contending.
    Every session-13 driver name is anchored the same way and the driver's own
    process tree is excluded by pid, so it cannot wait for itself.
"""
from __future__ import annotations

import json
import os
import re
import sys
import time

from src.s12.lock import alive, _cmdline, _own_tree  # noqa: F401
from src.s13.common13 import RES13, log

LOCK = RES13 / "driver13.lock"

# Session 12's whole driver family, plus the pre-lock chains. `driver4` is
# listed explicitly BECAUSE `driver` is a prefix of it and the regex is
# anchored on a word boundary -- the prefix entry alone would not match it.
LEGACY = ("src.s12.driver", "src.s12.driver2", "src.s12.driver3",
          "src.s12.driver4", "src.s12.chain2",
          "chain3.py", "chain4.py", "chain5.py")
_LEGACY_RE = re.compile(r"(?:^|[\s\"'])(?:%s)(?![\w.])"
                        % "|".join(re.escape(w) for w in LEGACY))


def holder() -> dict | None:
    """The live lock holder, or None. Clears the file if the holder is dead."""
    if not LOCK.exists():
        return None
    try:
        st = json.loads(LOCK.read_text(encoding="utf-8"))
    except Exception:                                        # noqa: BLE001
        LOCK.unlink(missing_ok=True)
        return None
    pid = int(st.get("pid", -1))
    if not alive(pid):
        log(f"  lock13: stale holder pid {pid} ({st.get('name')}) -- clearing")
        LOCK.unlink(missing_ok=True)
        return None
    cl = _cmdline(pid)
    if cl and st.get("cmdline") and cl.strip() != st["cmdline"].strip():
        log(f"  lock13: pid {pid} was REUSED by another process -- clearing")
        LOCK.unlink(missing_ok=True)
        return None
    return st


def acquire(name: str) -> bool:
    h = holder()
    if h is not None:
        if int(h.get("pid", -1)) == os.getpid():
            return True
        log(f"  lock13: HELD by pid {h.get('pid')} ({h.get('name')}) since "
            f"{h.get('t')} -- refusing to start a second driver")
        return False
    LOCK.write_text(json.dumps({
        "pid": os.getpid(), "name": name,
        "cmdline": _cmdline(os.getpid()) or " ".join(sys.argv),
        "t": time.strftime("%Y-%m-%d %H:%M:%S"),
        "started_unix": time.time()}, indent=1), encoding="utf-8")
    h = holder()
    ok = h is not None and int(h.get("pid", -1)) == os.getpid()
    log(f"  lock13: {'ACQUIRED' if ok else 'LOST THE RACE'} by pid "
        f"{os.getpid()} ({name})")
    return ok


def release() -> None:
    h = holder()
    if h is not None and int(h.get("pid", -1)) == os.getpid():
        LOCK.unlink(missing_ok=True)
        log(f"  lock13: released by pid {os.getpid()}")


def legacy_running() -> list[str]:
    """Any session-12 driver or pre-lock chain still alive, checked directly.

    A failure to enumerate processes returns a NON-EMPTY list, so an unreadable
    process table blocks the start rather than being read as "quiet". A cost
    probe under contention is the CONTENTION-DAMAGED class this session refuses
    to trust.
    """
    import subprocess
    try:
        out = subprocess.run(
            ["powershell", "-NoProfile", "-Command",
             "Get-CimInstance Win32_Process -Filter \"Name like '%python%'\" "
             "| ForEach-Object { \"$($_.ProcessId)`t$($_.CommandLine)\" }"],
            capture_output=True, text=True, timeout=120).stdout
    except Exception:                                        # noqa: BLE001
        return ["<process query failed -- assuming busy>"]
    mine = _own_tree()
    hits = []
    for line in (out or "").splitlines():
        pid_s, _, cmd = line.partition("\t")
        try:
            pid = int(pid_s.strip())
        except ValueError:
            continue
        if pid in mine or not cmd:
            continue
        m = _LEGACY_RE.search(cmd)
        if m:
            hits.append(f"{m.group(0).strip()}(pid {pid})")
    return hits


def outsiders() -> list[int]:
    """Python pids that are NOT this process's own descendants.

    A cost probe measures seconds-per-read on a machine it assumes is otherwise
    idle, so a competing pool does not merely slow it down -- it silently
    shortens whatever sweep the probe sizes. `legacy_running` only matches
    known driver names; this catches ANY other python, including an ad-hoc
    interactive probe run from a second shell, which is the case the named
    match would miss.

    The driver's OWN worker pool is python too, so the process tree is walked
    from this pid downwards and every descendant is excluded. Returns the
    outsider pids; empty means the machine is ours.
    """
    import subprocess
    try:
        out = subprocess.run(
            ["powershell", "-NoProfile", "-Command",
             "Get-CimInstance Win32_Process -Filter \"Name like '%python%'\" "
             "| ForEach-Object { \"$($_.ProcessId)`t$($_.ParentProcessId)\" }"],
            capture_output=True, text=True, timeout=120).stdout
    except Exception:                                        # noqa: BLE001
        return [-1]                     # unreadable table -> assume contended
    parent, pids = {}, []
    for line in (out or "").splitlines():
        a, _, b = line.partition("\t")
        try:
            pid, ppid = int(a.strip()), int(b.strip())
        except ValueError:
            continue
        parent[pid] = ppid
        pids.append(pid)
    mine = _own_tree()
    # anything whose ancestor chain reaches this process (or its launcher) is
    # ours; the chain is bounded by the number of processes seen
    def _is_mine(pid: int) -> bool:
        seen = set()
        cur = pid
        for _ in range(len(parent) + 2):
            if cur in mine:
                return True
            if cur in seen or cur not in parent:
                return False
            seen.add(cur)
            cur = parent[cur]
        return False
    return [p for p in pids if not _is_mine(p)]


def quiet_now() -> tuple[bool, list[int]]:
    """(machine is ours, outsider pids). Cheap enough to call before a probe."""
    o = outsiders()
    return (not o), o


def wait_for_quiet(poll_s: int = 30, max_wait_s: int = 2 * 3600) -> bool:
    t0 = time.time()
    last = None
    while True:
        busy = legacy_running()
        if not busy:
            if last is not None:
                log(f"  lock13: machine quiet after {time.time()-t0:.0f}s")
            return True
        if busy != last:
            log(f"  lock13: waiting for legacy chains {busy}")
            last = busy
        if time.time() - t0 > max_wait_s:
            log(f"  lock13: STILL BUSY with {busy} after {max_wait_s}s -- "
                f"refusing to start anyway (contention is what broke BT-K3)")
            return False
        time.sleep(poll_s)
