"""V2b -- V2's read-count recovery, corrected.

V2 inferred each historical experiment's read count by walking its raw json for
any key named `n_reads`, `N` or `n_mol`. `N` is wrong: in B4b/B4b2 it is the
number of RE-READS in the consensus, not the number of molecules, so those two
rows were scored against the 8-read noise floor (0.017-0.020) instead of the
32-read one (0.007-0.012), which OVERSTATES their risk. The V2 row stands in
the log; this supersedes its read-count column.

Read counts here come from the session-10 source constants where the
experiment's own code fixes them (`N_GATE = 96`, `N_SWEEP = 48`, and the
literal `n_reads=` in each function), and from a search restricted to the key
`n_reads` otherwise. Anything still unknown is marked ASSUMED and uses the
session default of 48.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from src.s12.common12 import RES12, ROOT, S12_MARKS, log, prereg, record, write_json
from src.s12.part2 import _gate_margin, floor_fn

# From the session-10 sources: the literal n_reads each experiment ran at.
KNOWN_NREADS = {
    # partB.py -- N_GATE = 96, N_SWEEP = 48
    "B0": 48, "B1a": 48, "B1b": 48, "B1b2": 48, "B2a": 48, "B2b": 48,
    "B2c": 48, "B2d": 48, "B2e": 48, "B2f": 32, "B3": 96, "B4": 48,
    "B4b": 32, "B4b2": 32, "B4c": 48, "B5a": 96, "B5b": 48, "B5c": 48,
    "B5d": 96,
    # partC / partC2
    "C1": 48, "C2": 48, "C3": 48, "C4": 48, "C5": 96, "C4b": 32, "C5b": 96,
    "C6": 96,
    # partD / partE / partF
    "D1": 96, "D2": 96, "E1": 48, "E2a": 48, "E2b": 48, "E3": 48, "E4": 48,
    "E4b": 48, "E4c": 48, "F1": 8, "F3": 8, "F5": 1,
}


def register():
    prereg("V2b", ("none", None),
           "V2's at-risk list, with each historical experiment's read count "
           "taken from the session-10 source constants rather than inferred "
           "from a key search that confused the re-read count N with the "
           "molecule count.",
           "same scan and same 3x-floor criterion as V2. Report the corrected "
           "list and, explicitly, which rows MOVED in or out of it relative to "
           "V2, so the correction is auditable. No gate.", S12_MARKS)


def nreads_of(exp_id, raw_path: Path, default=48):
    if exp_id in KNOWN_NREADS:
        return KNOWN_NREADS[exp_id], "MEASURED (session-10 source constant)"
    try:
        d = json.loads(raw_path.read_text(encoding="utf-8"))
    except Exception:                                        # noqa: BLE001
        return default, "ASSUMED (raw file unreadable; session default)"
    found = []

    def walk(o):
        if isinstance(o, dict):
            for k, v in o.items():
                if k == "n_reads" and isinstance(v, (int, float)):
                    found.append(int(v))
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
    walk(d)
    if found:
        return int(max(found)), "MEASURED (n_reads in the experiment's raw row)"
    return default, "ASSUMED (not recorded; session default 48)"


def main():
    register()
    t0 = time.time()
    floor_rows = json.loads(
        (RES12 / "v1_floor.json").read_text(encoding="utf-8"))["rows"]
    f = floor_fn(floor_rows)
    prev = {r["id"]: r for r in json.loads(
        (RES12 / "v2_at_risk.json").read_text(encoding="utf-8"))["at_risk"]}

    at_risk, allrows = [], []
    sources = [("session10", ROOT / "results" / "s10" / "findings10.jsonl",
                ROOT / "results" / "s10" / "raw"),
               ("session9", ROOT / "results" / "auto" / "findings.jsonl",
                ROOT / "results" / "auto" / "res")]
    for sess, log_path, raw_dir in sources:
        if not log_path.exists():
            continue
        for line in log_path.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            r = json.loads(line)
            m, c = r.get("metric"), r.get("control")
            if m is None or not np.isfinite(m):
                continue
            nr, mark = nreads_of(r["id"], raw_dir / f"{r['id']}.json")
            acc_like = 0.0 <= m <= 1.0
            sd, n_used = f(m if acc_like else 0.6, nr)
            gm = _gate_margin(r.get("gate", ["none"]),
                              r.get("gate_value_used"), m, c)
            cm = (abs(m - c) if (c is not None and np.isfinite(c)
                                 and 0.0 <= c <= 1.0 and acc_like) else None)
            # A control that is a PLACEHOLDER (exactly 0.0 on a row whose gate
            # is not a control gate) is not a comparison, so a small
            # metric-vs-control margin there means nothing. Same for a row
            # whose control IS its metric by construction (self-checks).
            placeholder = (c == 0.0 and r.get("gate", ["none"])[0]
                           not in ("gt_control", "lt_control"))
            selfcheck = (c is not None and abs(m - (c or 0)) < 1e-12
                         and m in (0.0, 1.0))
            row = {"session": sess, "id": r["id"], "verdict": r.get("verdict"),
                   "metric": m, "control": c, "gate": r.get("gate"),
                   "n_reads": nr, "n_reads_mark": mark,
                   "floor_sd_pool": sd, "floor_n_reads_used": n_used,
                   "gate_margin": gm, "control_margin": cm,
                   "gate_margin_in_sd": (None if gm is None
                                         else gm / max(sd, 1e-9)),
                   "control_margin_in_sd": (None if cm is None
                                            else cm / max(sd, 1e-9)),
                   "structural_control": bool(placeholder or selfcheck),
                   "note": (r.get("note") or "")[:160]}
            allrows.append(row)
            risky = []
            if gm is not None and acc_like and abs(gm) < 3 * sd:
                risky.append("gate")
            if (cm is not None and cm < 3 * sd and not row["structural_control"]):
                risky.append("control")
            if risky:
                row["at_risk"] = risky
                at_risk.append(row)

    at_risk.sort(key=lambda z: min(
        [abs(z["gate_margin_in_sd"]) if z["gate_margin_in_sd"] is not None
         else 9e9,
         z["control_margin_in_sd"] if z["control_margin_in_sd"] is not None
         else 9e9]))
    now = {r["id"] for r in at_risk}
    moved_out = sorted(set(prev) - now)
    moved_in = sorted(now - set(prev))
    detail = {"n_rows_scanned": len(allrows), "n_at_risk": len(at_risk),
              "moved_out_vs_V2": moved_out, "moved_in_vs_V2": moved_in,
              "criterion": "margin < 3 x pool sd at that row's read count and "
                           "accuracy; structural controls (placeholder 0.0, "
                           "or control == metric on a self-check) excluded "
                           "from the control test",
              "at_risk": at_risk, "all_rows": allrows}
    record("V2b", "2", None, None, detail, rows=at_risk,
           note=f"{len(at_risk)} of {len(allrows)} rows at risk after "
                f"correcting read counts; {len(moved_out)} moved out, "
                f"{len(moved_in)} moved in vs V2",
           t_wall=time.time() - t0)
    write_json(RES12 / "v2b_at_risk.json", detail)
    log("V2b complete")
    return detail


if __name__ == "__main__":
    main()
