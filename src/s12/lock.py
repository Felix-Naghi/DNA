"""Single-writer guarantee for the session-12 drivers.

BT-K3 and H3b were both damaged by two drivers running at once: the cost probe
that decides Y1's window set measures seconds-per-read on a machine it assumes
is otherwise idle, so a competing 22-worker pool does not merely slow a job
down -- it silently shortens the sweep. This session therefore refuses to run a
second driver at all.

Liveness is checked DIRECTLY, never inferred:

  * `alive(pid)` opens the process by handle (OpenProcess / GetExitCodeProcess)
    and asks the OS whether it is still running. `os.kill(pid, 0)` is NOT used:
    on Windows `os.kill` maps to TerminateProcess for any signal that is not a
    console control event, so the usual POSIX liveness probe would kill the
    process it was asked about.
  * PID reuse is guarded by storing the holder's command line at acquire time
    and requiring the live process with that PID to still match it.
"""
from __future__ import annotations

import ctypes
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

from src.s12.common12 import RES12, log

LOCK = RES12 / "driver.lock"

_STILL_ACTIVE = 259
_SYNCHRONIZE = 0x00100000
_QUERY_LIMITED = 0x1000


def _cmdline(pid: int) -> str:
    """Command line of a live pid, or '' if it is gone / not readable."""
    try:
        out = subprocess.run(
            ["powershell", "-NoProfile", "-Command",
             f"(Get-CimInstance Win32_Process -Filter 'ProcessId={int(pid)}')"
             f".CommandLine"],
            capture_output=True, text=True, timeout=90).stdout.strip()
        return out
    except Exception:                                        # noqa: BLE001
        return ""


def alive(pid: int) -> bool:
    """True if `pid` is a running process. Handle-based, never destructive."""
    pid = int(pid)
    if pid <= 0:
        return False
    if pid == os.getpid():
        return True
    if os.name != "nt":                                      # pragma: no cover
        try:
            os.kill(pid, 0)
            return True
        except ProcessLookupError:
            return False
        except PermissionError:
            return True
    k32 = ctypes.windll.kernel32
    h = k32.OpenProcess(_SYNCHRONIZE | _QUERY_LIMITED, False, pid)
    if not h:
        # Access denied (error 5) means the process exists but is not ours.
        return ctypes.get_last_error() == 5 or bool(_cmdline(pid))
    try:
        code = ctypes.c_ulong()
        if not k32.GetExitCodeProcess(h, ctypes.byref(code)):
            return True
        return code.value == _STILL_ACTIVE
    finally:
        k32.CloseHandle(h)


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
        log(f"  lock: stale holder pid {pid} ({st.get('name')}) -- clearing")
        LOCK.unlink(missing_ok=True)
        return None
    cl = _cmdline(pid)
    if cl and st.get("cmdline") and cl.strip() != st["cmdline"].strip():
        log(f"  lock: pid {pid} was REUSED by a different process -- clearing")
        LOCK.unlink(missing_ok=True)
        return None
    return st


def acquire(name: str) -> bool:
    """Take the driver lock, or return False if someone else holds it."""
    h = holder()
    if h is not None:
        if int(h.get("pid", -1)) == os.getpid():
            return True
        log(f"  lock: HELD by pid {h.get('pid')} ({h.get('name')}) since "
            f"{h.get('t')} -- refusing to start a second driver")
        return False
    LOCK.write_text(json.dumps({
        "pid": os.getpid(), "name": name,
        "cmdline": _cmdline(os.getpid()) or " ".join(sys.argv),
        "t": time.strftime("%Y-%m-%d %H:%M:%S"),
        "started_unix": time.time()}, indent=1), encoding="utf-8")
    # Re-read: if two processes raced, the file now holds exactly one winner.
    h = holder()
    ok = h is not None and int(h.get("pid", -1)) == os.getpid()
    log(f"  lock: {'ACQUIRED' if ok else 'LOST THE RACE'} by pid {os.getpid()} "
        f"({name})")
    return ok


def release() -> None:
    h = holder()
    if h is not None and int(h.get("pid", -1)) == os.getpid():
        LOCK.unlink(missing_ok=True)
        log(f"  lock: released by pid {os.getpid()}")


# ---------------------------------------------------------------------------
# legacy chains from earlier in this session
# ---------------------------------------------------------------------------
LEGACY = ("src.s12.driver", "src.s12.driver2", "src.s12.driver3",
          "src.s12.chain2", "chain3.py", "chain4.py", "chain5.py")
# `src.s12.driver` is a PREFIX of `src.s12.driver4`, so a substring test makes
# this driver wait for itself -- which is exactly what happened on launch #1
# and cost the run its night. Matching is anchored on a word boundary, and the
# driver's own process tree is excluded by pid.
_LEGACY_RE = re.compile(r"(?:^|[\s\"'])(?:%s)(?![\w.])"
                        % "|".join(re.escape(w) for w in LEGACY))


def _own_tree() -> set[int]:
    """This process and its parent (the venv launcher shim spawns a second
    interpreter with an identical command line; both must be excluded)."""
    pids = {os.getpid()}
    try:
        pids.add(os.getppid())
    except Exception:                                        # noqa: BLE001
        pass
    return pids


def legacy_running() -> list[str]:
    """Any pre-lock driver or waiter chain still alive, checked directly."""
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


def wait_for_quiet(poll_s: int = 30, max_wait_s: int = 3 * 3600) -> bool:
    """Block until no legacy driver is alive. True if the machine went quiet."""
    t0 = time.time()
    last = None
    while True:
        busy = legacy_running()
        if not busy:
            if last is not None:
                log(f"  lock: machine quiet after {time.time()-t0:.0f}s")
            return True
        if busy != last:
            log(f"  lock: waiting for legacy chains {busy}")
            last = busy
        if time.time() - t0 > max_wait_s:
            log(f"  lock: STILL BUSY with {busy} after {max_wait_s}s -- "
                f"refusing to start anyway (contention is what broke BT-K3)")
            return False
        time.sleep(poll_s)
