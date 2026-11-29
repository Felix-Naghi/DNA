# Mega-prompt: the obelisk x Guerrilla Reader intersection

**Run this in `Felix-Naghi/DNA` (the Reader repo), with `Felix-Naghi/obelisk` attached
read-only for sequences and measured constraints.** The instrument is the thing being
designed, the simulator and build artifacts live here, and `HANDOFF_COMBINED.md` is here.
The obelisk side contributes small files (genomes, feature tables, measured numbers), not
compute.

Paste everything below.

---

You have two projects in scope. Orient from `HANDOFF_COMBINED.md` first, then this repo's
`HANDOFF.md`, then `obelisk/HANDOFF.md`. Do NOT read `report13.md` (~330 kB) or
`findings13.jsonl` (~540 kB) to orient — pull rows by id with grep/jq. Do not read
`obelisk/results_dump.txt` to orient either.

You have wide latitude on method and on what to investigate. You have no latitude on three
things: pre-register before running, honour kill conditions as written, and establish every
premise from a file before building on it. Both projects earned those rules the hard way —
roughly 17 documented premise problems in obelisk phases 32-37 alone, and three in session 13.

## Why this brief exists

Every attempt to connect obelisks to the **nanopore** line has failed, and correctly:

- a closed circle cannot be read in a pore (it has no end; it enters as two strands and loses
  base resolution) — physics, not a modelling choice;
- RCA off a circle does not give the re-read ladder (Q27E, common-mode polymerase error);
- a topological stopper is worth nothing (Q34D: sample depth already supplies re-reads free,
  so the stopper's best case is a tie against something that costs nothing);
- Oblin-1 is not a pore or a motor (soluble globular, ~200-260 aa, no ATPase signature).

**The tweezer line is different physics and has never been asked.** `HANDOFF_COMBINED.md`
section 0 says exactly that. This brief is about that gap, and about one structural
observation neither handoff makes:

> **A fork-unzipping tweezer physically reads base-pair strength. GC resists more force than
> AT. So the instrument's native alphabet is Strong/Weak — the same SW projection this repo's
> original 2-letter study characterised.** The obelisk rod is a long, highly paired molecule
> whose pairing constraint the obelisk project has measured only indirectly (median 21.6%
> suppression of third-codon synonymous substitution, obelisk phase 13 Task A).
>
> Three lines converge on one measurement, and nothing in either repo joins them.

Your job is to find out whether that convergence is real or whether it dies to a control.
Assume it dies. Build the control that would kill it, first.

# TASK 0. Three premises to establish before anything else

## 0.1 The SW "99%" claim in HANDOFF_COMBINED is wrong, and the error changes the plan

`HANDOFF_COMBINED.md` section 1 says the 2-letter study found "the SW (strong/weak) alphabet
keeps about 99% of four-letter performance for detecting foreign DNA." Check it against
`archive/report.md`. What that file actually reports, split by task:

| task | 4-letter | SW | SW retention |
|---|---|---|---|
| classification (which genome is this) | 0.234-0.418 across k=1..3 | 0.123-0.180 | **0.43-0.53** |
| geometry (who resembles whom), Mantel k=1 | — | **0.978** | ~0.98 |
| anomaly localisation, k6_foreign AUC | 0.689 | 0.680 | ~0.99 |
| anomaly localisation, k4_foreign AUC | 0.741 | 0.659 | ~0.89 |

So SW is **excellent** at similarity structure, **near-parity** at anomaly localisation at k=6,
and **poor** at labelling. The "99%" is real but belongs to two of the three tasks, and
HANDOFF_COMBINED attaches it to the wrong one.

**Why this matters to the plan.** H-T1 and H-T4 both assume an SW instrument can tell obelisk
windows apart. Telling windows apart is a *classification* task, which is SW's weak axis. If
the tweezer's native alphabet is SW, then it is probably good at "is this the molecule I
expect, and is anything anomalous in it" and bad at "which of these windows am I looking at."
Those are different products. Establish which one the instrument can support before designing
for either. Correct the handoff in place and record it as a premise problem.

## 0.2 H-T2's stated blocker (a) is wrong, which unblocks the most novel item here

`HANDOFF_COMBINED.md` H-T2 lists as a prerequisite: *"(a) the circle can be opened at a known
point and given handles (this runs into the same unknown seam position that killed Route A.0)."*

That is a conflation of two different problems and it should not be inherited.

Route A.0 needed the **native** seam — where the host closes the circle — because the question
was biological. Unzipping needs only **a** known opening point, and you choose it. A
guide-directed cut (RNase H with a DNA oligo, or a designed DNAzyme) opens the circle wherever
you design the guide. The native seam is irrelevant to the mechanics.

So H-T2's blocker (a) is not a blocker; it is a design choice with a cost. Verify this
reasoning against the obelisk repo rather than taking my word for it, then re-rank H-T2
accordingly. If it is right, H-T2's real prerequisites are (b) RNA nearest-neighbour
parameters, (c) RNase-free handling, (d) the force window.

## 0.3 `BUILD_SPEC_FORK.md` is missing, and nothing tweezer-side can be simulated without it

`HANDOFF_COMBINED.md` section 6 reports it absent from Documents, Downloads, Desktop and
`registry_sim`. Find it, or reconstruct the spec from
`Downloads\PROJECT_SUMMARY_cheap_dna_sequencer.md` sections 7-8, the STEP solids in Downloads,
and `registry_sim`'s phase 0-9 material — and say plainly which it is. A reconstructed spec is
usable; a reconstructed spec silently presented as the original is the provenance-decay failure
mode both projects already have a methods item about.

**Report Task 0 before starting anything else.** If 0.3 cannot be resolved, say so and stop at
Task 1, which needs no spec.

# TASK 1. H-T4, the free one: what can an SW instrument do with an obelisk?

Compute only, no hardware dependency, and it puts every downstream item on numbers.

Score obelisk genomes as targets using this repo's existing SW machinery and the decoders in
`registry_sim` (HMM/DTW/Viterbi, and the NO-CALL rule from `FINDINGS_PHASE6.md`). Use
`obelisk/OWW_genomes.fasta` for the two circularity-confirmed genomes, and the wider catalogue
for context.

Report, as three separate questions, because 0.1 says they will not have the same answer:

1. **Verification.** Given a 150 bp window and the claim "this is obelisk X at offset Y", can
   an SW read confirm or reject it, and at what error rate? This is the Tier 2 analogue.
2. **Localisation.** Can an SW read place an unknown 150 bp window within a known ~1 kb obelisk
   genome? Report the positional error distribution, not just an accuracy.
3. **Discrimination.** How many 150 bp obelisk windows are mutually distinguishable in SW at a
   stated error rate? This is the one 0.1 predicts will be weak. Report the number, and the
   degeneracy structure — which windows collapse together and why.

Pre-register a gate on question 1 before running: pick a verification error rate that would
make a Tier 2 product worthwhile and commit it. **Kill condition:** if SW verification cannot
beat chance by a stated margin on the two OWW genomes, the whole tweezer-x-obelisk line is a
labelling problem the instrument cannot support, and sections 2-4 of HANDOFF_COMBINED should be
rewritten around that.

Also report the trivial-but-necessary control: what the same three questions look like in the
full 4-letter alphabet, so the SW cost is measured rather than assumed.

# TASK 2. H-T2's first gate: does a real obelisk rod fit the instrument's force window?

Runs only if 0.3 resolved. Compute only.

This is the item worth the most, because it inverts the project: **the instrument serves the
biology instead of the biology supplying an instrument part.** Equilibrium fork-sampling reads
a free-energy landscape directly. The obelisk project has only ever inferred the rod's pairing
constraint from substitution rates. A direct landscape measurement on a real obelisk rod would
be a new result that no sequence-only method can produce, and it would be the first physical
measurement anyone has made on an obelisk.

Do this:

1. Replace the simulator's DNA nearest-neighbour parameters with RNA ones. Name the parameter
   set and its source. Mark it MEASURED or ASSUMED.
2. Simulate the unzipping landscape for the OWW-1 and OWW-2 rods, folded as circles (the
   obelisk repo folds the core circle with ViennaRNA, `md.circ = 1`; match that convention and
   say so).
3. Re-derive the force window. The existing calibration protocol assumes a B = 3 kT window at
   roughly 2-3 pN.

**Pre-registered gate:** does the simulated landscape of at least one real OWW rod sit inside
the existing calibration protocol's force window, without re-tuning the protocol?

**Kill condition:** if the rod's bulges and internal loops push the landscape outside that
window for both genomes, H-T2 needs a different instrument configuration, not a different
analysis. Say that and stop; do not widen the window to fit.

Report, regardless of the gate: how many kT the full rod represents, where the hardest barriers
sit relative to the Oblin-1 ORF, and whether the landscape is monotonic enough for equilibrium
sampling or has long-lived intermediates. Those are obelisk results in their own right and they
survive even if the gate fails.

# TASK 3. The decision HANDOFF_COMBINED says blocks everything

Section 2: three different things are called "Path C", and the two Reader lines point opposite
ways. Nanopore session 13 ends at "barcode reader only"; the tweezer pivot of Aug 18 claims it
sidesteps the nanopore conclusion entirely.

Do not decide this yourself. Lay it out for Felix in one page: what each line costs, what each
can do at its measured ceiling, what K1 (z-tracking at >= 500 fps) would have to return for the
tweezer line to proceed, and what the $455 nanopore buy returns regardless of either. Then
rename the paths so each has its own name and no document says "Path C" without a qualifier.

# What this is NOT

State this in your report, in these terms, so the next reader does not inherit the hope:

**None of this makes a cheap single-base de novo sequencer.** Session 13 settled that: de novo
on solid state is dead at the measured s_b bracket, and Q75C showed no home-buildable front end
reaches 0.90 on either pore class. The honest prize here is different and better-founded:

- a novel **biology** measurement on an obelisk rod, made with an instrument Felix built, which
  no sequence-only method can give (Task 2); and
- a measured statement about what an SW-native instrument can and cannot do with a known
  ~1 kb circular target (Task 1).

If a route to single-base resolution appears, it has to come with its own pre-registered gate
and it has to beat the session-13 numbers on their own terms. Do not reopen it on enthusiasm.

# Method rules, non-negotiable

- `PLAN.md` or a `prereg13.jsonl` row committed **before** any compute. Gates and kill
  conditions never move. Amendments additive and dated.
- Mark every number MEASURED, ASSUMED or CHOSEN, in the row rather than a footnote.
- Register gates BLIND where possible — before the item runs, with no probe on record.
- End with a consistency checker that recomputes headlines from primary tables, in the style of
  `z1_consistency.py` and the `HANDOFF.md` regeneration. Do not type statistics in from console
  output; read them from the file.
- Patch `handoff13.py` rather than editing `HANDOFF.md`, or the next session loses this work.
- Append to `HANDOFF_COMBINED.md` and commit it — section 6 notes it is not in git yet.
- Report per item: command, raw output, CLOSED / PARTIAL / DEAD. A clean DEAD beats a hedge.
- Do not edit `cell50.py` or `pocket_gate.py`.
- Do not delay or re-litigate the $455 BUY NOW list, and do not spend compute re-deriving Q34D,
  Q27E or Q75C.

# Order

Task 0, report, stop for my read. Then Task 1. Then Task 2 if 0.3 resolved. Task 3 last, as a
written decision package rather than a decision.

Assume this brief contains at least one wrong premise of its own beyond the three in Task 0. If
you find it, establish the truth from a file and tell me before proceeding. That order has
produced a better result than the original setup every time it has come up in either project.
