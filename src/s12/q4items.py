"""The stage-4 queue manifest. Re-imported by driver4 on every pass, so items
appended here while the driver is running are picked up without a restart.

Each entry:
  id         state key; also the finding id unless `gates` says otherwise
  what       one line for the log
  fn         zero-argument callable that runs the item and returns a dict
  register   zero-argument callable that pre-registers the gate(s)
  max_reads  the largest per-job read count the item asks for  (pre-flight)
  est_s      wall-clock estimate                                (pre-flight)
  gates      finding ids that must be in prereg.jsonl before it starts

`_mod` reloads each part module on every pass, so an item edited while the
driver is running takes effect on the next pass rather than at the next
restart. driver4 re-runs the determinism harness whenever the manifest changes,
so nothing is scored against a stale reproducibility stamp.
"""
from __future__ import annotations

import importlib

PARTS = ("part_q12", "part_q13", "part_q14", "part_q15", "part_q16",
         "part_q17")


def _mod(name: str):
    try:
        m = importlib.import_module(f"src.s12.{name}")
        return importlib.reload(m)
    except Exception:                                        # noqa: BLE001
        return None


def items() -> list[dict]:
    out: list[dict] = []

    # ---- Q12: explain G0, or withdraw the headline ----------------------
    part_q8b = _mod("part_q8b")
    if part_q8b is not None:
        out += [
            dict(id="W5", what="blockade convention vs the historical headline",
                 fn=part_q8b.w5, register=part_q8b.register,
                 max_reads=part_q8b.N_GATE, est_s=3000, gates=["W5", "W5b"]),
            dict(id="W6", what="blockade sweep 0.30-0.95, draw-averaged",
                 fn=part_q8b.w6, register=part_q8b.register,
                 max_reads=part_q8b.N_SWEEP, est_s=3000, gates=["W6"]),
        ]

    for name in PARTS:
        m = _mod(name)
        if m is not None and hasattr(m, "queue"):
            try:
                out += m.queue()
            except Exception:                                # noqa: BLE001
                pass
    return out
