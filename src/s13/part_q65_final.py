"""Q65E -- the decision, re-taken at the very END of the manifest.

This module exists only to give ONE item a position that `part_q65` cannot
have. `part_q65` is in the ninth brief's front block, because the brief asks
for the decision; but Q65A-Q65D carry no `needs`, so they can run -- and be
marked `done` forever -- while Q54C, Q55G, Q56D and half of the ninth block are
still ahead of them in the queue.

The driver never re-runs a `done` item. Without this module a PARTIAL decision
taken at 30% completeness would be the project's final recorded recommendation.
With it, the same rule is applied again after every other block has drained, and
the later record supersedes the earlier one.

The alternative -- putting `needs` on Q65 -- was rejected for the reason the
seventh and eighth briefs both give: an item that defers on a blocked
prerequisite loses the item, and a decision is the last thing that should be
lost to an upstream failure.

No new logic lives here. `q65e` and `register` are `part_q65`'s.
"""
from __future__ import annotations

from src.s13.part_q65 import q65e, register


def queue() -> list[dict]:
    return [
        dict(id="Q65E", what="THE FINAL DECISION: the Q65B rule re-applied "
                             "after every other block has drained",
             fn=q65e, register=register, max_reads=0, est_s=180,
             gates=["Q65E"]),
    ]
