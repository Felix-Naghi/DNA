# Brief: could obelisks be used in a DNA sequencer?

Written 2026-11-28 for a model or person with no prior context. Read this first, then
`HANDOFF_COMBINED.md` (full detail and source paths), then `HANDOFF.md` (nanopore state).
Every number is copied from a file named in those documents. Items marked **HYPOTHESIS**
are untested.

## Honest bottom line

Nothing measured so far shows an obelisk can be part of a DNA sequencer. The obelisk
project's own estimate is "well under 1%". The results below are the ones worth knowing
because they close doors cheaply and point at the few doors left.

## The findings that matter most

1. **De novo solid-state nanopore reading is dead at the measured physics.** Best point
   anywhere in session 13 is 0.7148 +- 0.0085 per-base accuracy against a 0.90 gate, at
   bench-measured level contrast (s_b 0.0141-0.0266). Three walls: W1 level contrast
   (binds), W2 translocation speed (binds, 1.0-4.7 decades short), W3 amplifier noise
   (buyable). Q75A: a better home-built amplifier does not help solid-state, because the
   pore's own thermal noise floors the current noise at about 0.023 pA/rtHz.
2. **What the nanopore rig is still good for.** Tier 1: designed-barcode reading, vote
   accuracy 1.0000 at coverage 20 with 4 tags. Tier 2: reference-guided consensus 0.9882 at
   coverage 20. This is the only role left for an obelisk on the nanopore side: a known
   reference target, not a part.
3. **Obelisks cannot be read as circles in a pore.** A circle enters as two strands (physics,
   not a modelling choice), so there is no rolling-circle re-read ladder (Q27E: copy-1 errors
   propagate). A topological stopper is dead as well (Q34D): sample depth already supplies
   re-reads for free, cross-molecule 5x minus per-molecule N=5 = -0.0017 +- 0.0018.
4. **The 2-letter alphabet result transfers.** In this repo's original study, the strong/weak
   (G,C vs A,T) alphabet keeps about 99% of four-letter performance for detecting foreign
   DNA. It applies to any cheap instrument and to obelisk targets.
5. **Obelisk biology that is solid.** They are covalently closed monomeric circles (RNase R
   93rd percentile; ONT amplicons p99 = 1.000 units). The rod pairing removes a median 21.6%
   of third-codon synonymous substitution, so the rod is a strongly self-paired molecule of
   known length. 98.14% have no detected self-cleaving ribozyme (scan recall 0.50, so treat
   as a bound).
6. **What is not shown.** A conserved seam signature, the only route to a sequencing
   *reagent*, is unshown: the catalogue start point is an assembly artifact and there is no
   end pile-up on 1.17 M reads. KptA as the host closing enzyme has no support.

## Where a real combination could exist (all HYPOTHESIS, none registered)

- **H-T2 (most novel): unzip the obelisk rod in magnetic tweezers.** Equilibrium fork
  sampling reads the free-energy landscape of a paired molecule, and the rod is exactly
  that. It would be a new obelisk measurement no sequence-only method can give. Needs RNA
  nearest-neighbour parameters, an RNase-safe workflow, a known opening point (same unknown
  seam problem), and a rod landscape that fits the roughly 2-3 pN force window. First gate
  is compute only: simulate an RNA-NN landscape for one real OWW rod.
- **H-T1: an obelisk-derived cDNA hairpin as the tweezer's first known blind-test target**
  (OWW-1 or OWW-2). Window of about 150 bp out of about 1 kb. Adds nothing until the
  tweezer's z-tracking gate K1 (>= 500 fps) passes.
- **H-T4 (no risk, do first): score obelisk 150 bp windows in the SW alphabet** using the
  existing decoders to see how many are distinguishable at Tier 1 or Tier 2 accuracy.
- **H-T3: circularization activity as a library-prep reagent.** Long shot. Helps
  circle-based platforms only, not a tweezer hairpin or linear pore read.

## Open decision that blocks all of this

"Path C" means three different things across the projects (SiN nanopore rig, tweezer fork
sampling, an obelisk nucleic-acid channel route). Decide which instrument any obelisk
question is about before running anything. Nanopore says build the $455 SiN buy list as a
barcode reader. Tweezers (pivot of Aug 18) sidestep the nanopore wall and are in Phase 1
hardware. Q77 (can an anchored molecule be scanned rather than held, a W2 question) is
opened but deliberately not registered, see `Q77_BRIEF.md`.

## Method rules (both projects)

Pre-register gates before computing and never move them. Build the control that would kill
the attractive reading. Recompute headlines from primary tables. Never read the giant
append-only `report13.md` or `findings13.jsonl` to orient; pull rows by id with grep or jq.

## Where things are

`HANDOFF_COMBINED.md` (cross-project map and source paths), `HANDOFF.md` (auto-regenerated
nanopore state), `build/` (BOM, bench protocol, decision tree, analysis fitters),
`Q77_BRIEF.md`, `report12.md`, `report13.md`. Obelisk repo: `Felix-Naghi/obelisk`, branch
`phase14` (`HANDOFF.md`, `SEQUENCING_ARGUMENT.md`).
