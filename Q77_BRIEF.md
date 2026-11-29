# Q77 -- can an anchored molecule be SCANNED, or only held?

_Opened 2026-11-21, carved out of Q76 rather than folded into it. Q76 is closed
without compute (Q34D); this is the part of it that survives, and it is a
different question with a different gate._

**Status: OPENED, NOT REGISTERED.** The gate below is a proposal. It is not in
`prereg13.jsonl` yet, and deliberately so -- `prereg` is immutable once written,
and this gate should be yours before it is locked. Nothing about Q77 has been
run or probed.

---

## Why it is not part of Q76

Q76 asked whether a topological stopper beats free recapture as a source of
re-reads. That question is dead: Q34D measured cross-molecule 5x minus
per-molecule N=5 at -0.0017 +- 0.0018 and passed its `ge -0.01` gate, which took
rolling circle, recapture and shuttling out of the BOM. Depth is free, so an
anchor has nothing to buy.

The eleventh brief flagged, correctly, what that does **not** settle:

> Whether an anchored molecule can be flossed back and forth without a motor and
> still be *scanned* rather than held at one register. That is a motion question,
> it belongs to W2, and this item must not be read as answering it.

That is right, and it is why this is Q77 and not a fourth arm of Q76. Running it
under a gate registered blind for the stopper-versus-recapture comparison would
put a new question under an old gate, which is the one discipline that makes a
BLIND classification in this project worth anything.

## Why it is worth asking at all

W2 is a **binding** wall, and unlike W1 it has never had a cheap idea attached to
it. From the record:

- **W2 binds, by 1.0-4.7 decades.** The neat-liquid gradient claims 3.0 decades,
  but under the series cap `1/(1-f)` that requires 90% of the path to be viscous.
- **Q55D measured what no motor costs.** `no_motor_1e5` sees 0.16 samples/base
  and reaches 0.1514 at coverage 20 -- against its own control. Depth cannot
  recover bases that were never sampled.
- **Q61A priced the ionic-liquid brake** and it is not free: EMIM-BF4 at f=1.00
  buys a 41.6x slowdown but costs `i_open` x0.0400 and noise/level x25.00.
- **BOM line 16** ($180, ionic liquid) is gated on M4 returning >= 1e5 bases/s
  *and* a cell-not-gradient brake being designed. That second clause is
  currently a hope, not a design.

So the project needs *some* route to motion control that is not an enzyme and
not a gradient that destroys the signal. Voltage reversal against a hard stop is
the one candidate that needs no new reagent and no new chemistry -- the stopper
already exists as a $60 synthetic circular oligo, and the voltage protocol is
control software on the $335 rig.

## The actual question, stated so it can fail

A molecule anchored by a trailing element that cannot pass the constriction can
be driven forward and back by reversing the bias. The optimistic reading is a
scanning instrument: each reversal advances the register and the molecule is
swept past the pore under electrical control, at a speed the protocol sets rather
than the one free transit gives you. The pessimistic reading is a rattle: the
molecule relaxes to the same mechanically-preferred register on every reversal,
so every pass re-reads the same few bases and the rest of the molecule is never
sampled at all.

Those two readings predict **the same number of passes** and **completely
different coverage of the target**, which is what makes this measurable rather
than arguable. Q76's framing could not have distinguished them, because it scored
passes and not position.

## What it must measure

Position, not passes. The deliverable is a **per-base sampling profile** across
the target under a reversal protocol, not an accuracy scalar.

- **register advance per reversal**, swept: 0 bases (pure rattle) up to the full
  fragment, with the physically-motivated middle being set by how far the
  molecule relaxes before the field re-grips it
- **the anchor's mechanical slack**, which is what sets that relaxation and is
  the one genuinely new parameter. It would be **ASSUMED** and must be swept, not
  chosen.
- **coverage uniformity over the target**, reported as the fraction of target
  bases sampled at least once and the Gini or min/median ratio of per-base
  sampling counts -- a mechanism that samples 20% of the target 50 times is not a
  scanning instrument
- **effective N per base**, which is the only honest way to connect this back to
  the consensus ladder, and it must be reported beside nominal pass count exactly
  as Q76 would have required
- the existing kinetics, at the measured blockade and the bench-measured
  solid-state `s_b` bracket, with `w`, blockade and `s_b` held at their anchors

## Proposed gate -- yours to change before it is registered

> Under a reversal protocol with ASSUMED anchor slack swept over its plausible
> range, does the fraction of target bases sampled at least once reach **0.95**
> within 10 reversals, at the measured blockade?

**Proposed kill condition.** If no slack value reaches 0.95 target coverage
within 10 reversals, then an anchored molecule is **held and not scanned**, the
stopper is a retention device and not a motion device, and W2 keeps its status as
a wall with no cheap route through it. Record that plainly; do not widen the
reversal count to rescue it.

**Proposed secondary, free from the same rows.** The sampling profile's shape
tells you whether the failure is slack-limited (fixable by designing the anchor)
or relaxation-limited (not fixable without a brake). Those are different BOM
consequences and the item should separate them.

## What it cannot settle, stated in advance

It is a simulation of a mechanism whose central parameter -- the anchor's slack
and the molecule's relaxation under field reversal -- is **ASSUMED** and has
never been measured by anyone in this project. A positive result is therefore a
*permission to measure*, not a device claim, and the measurement it licenses is
M4's dwell histogram plus a reversal test on the $335 rig. A negative result is
worth more, because it closes W2's one cheap candidate on a swept assumption
rather than on a single guess.

It also says nothing about W1. The front end and the level contrast are Q75's
business and this item must not be read as touching them.

## Cost and placement

Compute only, no money, and it reuses the existing channel and decoder
unchanged; the new code is the reversal protocol and the sampling-profile
accounting. It does **not** go ahead of the four bench measurements in
`BENCH_PROTOCOL.md` -- M1-M4 replace ASSUMED rows with measured ones and a
measured anchor beats this simulation, as it beats Q75's.

Place it after Q75 drains. It is not urgent: it bears on a protocol and on BOM
line 16's unwritten second clause, not on anything that must be bought now. The
BUY NOW list stands at $455 and this item does not touch it.
