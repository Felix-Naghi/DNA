# HANDOFF_COMBINED: obelisk research x the Guerrilla DNA Reader

Written 2026-11-28 for a reader (a Claude chat, Project or agent) with no prior context.
This file sits beside `HANDOFF.md` and does not replace it: `HANDOFF.md` is regenerated
automatically after every queue item, so anything written into it gets overwritten. Orient
from this file when the question spans both projects; orient from each project's own
handoff when it does not.

Every number below is copied from a named file. Anything marked **HYPOTHESIS** is a link
nobody has tested or registered yet. Treat those as candidate questions, not results.

---

## 0. The honest bottom line

- **Nothing so far shows obelisks can be part of a DNA sequencer.** The obelisk project's own
  estimate is "well under 1%" (`obelisk/phase37/REPORT.md` section 6).
- **On the nanopore side, the question is already settled:** obelisks contribute "an idea and a
  target, not a part" (`obelisk/Q75_Q76_BRIEF.md`; Q76 in this repo's `HANDOFF.md` section 8).
- **On the magnetic-tweezer side, it has never been asked.** Section 4 lists what could be
  asked there. That is where any real combination has to come from.
- **The DNA Reader has two "current" instruments that disagree.** Settle that first (section 2).

---

## 1. The three bodies of work and where they live

All paths are on Felix's laptop (`C:\Users\adria\`).

| Line | What it is | Location | Last active | Orient from |
|---|---|---|---|---|
| **Obelisk** | Biology of ~1 kb circular RNA elements (7,202-genome catalogue), aimed at a sequencing-relevant finding | `Documents\obelisk` (repo `Felix-Naghi/obelisk`, branch `phase14`, holds phases 1-37) | 2026-11-28 | `obelisk\HANDOFF.md`, then `SEQUENCING_ARGUMENT.md` |
| **DNA Reader: nanopore** | Session-13 simulator for a home-built nanopore; ends in a $455 SiN buy list | This repo, `Felix-Naghi/DNA` (`main`), `src/s13/`, `build/` | 2026-11-21 | `HANDOFF.md` (this folder), then `build/` |
| **DNA Reader: tweezers** | Equilibrium fork-sampling hairpin unzipping, read by a camera. Phase 1 optical rig under construction | Spec: `BUILD_SPEC_FORK.md` (not found on disk, see section 6). Summary: `Downloads\PROJECT_SUMMARY_cheap_dna_sequencer.md` sections 7-8. CAD: STEP files in `Downloads` | Phase 1 hardware, Nov 2026 | Project summary sections 7-8 |
| Earlier nanopore registry | Phases 0-9, front-end and registry simulation | `C:\Users\adria\registry_sim` (`Felix-Naghi/registry_sim`) | 2026-08-17 | `PROGRESS.md`, `FINDINGS_PHASE9.md` |

This repo also holds the original **2-letter alphabet study** (`README.md`, `src/`). Its main
finding was that the SW (strong/weak) alphabet keeps about 99% of four-letter performance for
detecting foreign DNA. That result carries over to both instruments and to obelisk targets.

---

## 2. The open decision that blocks everything else: which instrument?

**"Path C" means three different things across these projects:**

| Where | "Path C" / "Route C" means |
|---|---|
| This repo, `HANDOFF.md` section 4 (Q69D) | The **$335 SiN nanopore rig**, sold as a designed-barcode reader, not a sequencer |
| Tweezer line (project notes, Phase 1) | **Equilibrium fork-sampling magnetic tweezers** |
| `obelisk/SEQUENCING_ARGUMENT.md` section 3 | Route C: Oblin-1's central third as a possible nucleic-acid channel (needs purified protein) |

And the two DNA Reader lines point opposite ways:

- **Tweezers (pivot of Aug 18):** the project summary says the nanopore conclusion was
  *sidestepped*. Registry is solved by construction, the front-end noise problem disappears,
  and one camera gives thousands of channels. Phase 1 kill gate: K1 (z-tracking precision at
  >= 500 fps). Optics parts were bought or modelled (Olympus 40x/0.65, 660 nm LED, iris, RMS
  adapter; Chameleon3 camera was pending a serial-number check).
- **Nanopore session 13 (to Nov 21):** recommends building the SiN rig. De novo is dead
  (best 0.7148 +- 0.0085 against a 0.90 gate; P(useful device) de novo 0.0008, barcode
  0.575). The device's value is Tier 1 barcodes and Tier 2 reference-guided reads.

**Next step:** Felix decides whether session 13 replaced the tweezer plan or was a parallel
check of the nanopore route that ended in "barcode reader only". Record that decision here and
rename the paths so each one has its own name. Until then, any obelisk x Reader question has to
say which instrument it is about.

---

## 3. What is settled about obelisks and a sequencer

| Claim | Status | Source |
|---|---|---|
| Obelisks are covalently closed monomeric circles | **Supported** (RNase R 93rd percentile; ONT amplicons p99 = 1.000 units; signal-to-floor 70,000) | obelisk phase 12 Task D |
| 98.14% have no *detected* self-cleaving ribozyme (134/7,202 positive) | **Supported**, with the caveat that scan recall was measured at 0.50 | obelisk phase 22 |
| Closing the circle in ~7,068 genomes is done by the host | Inference, not measured | `SEQUENCING_ARGUMENT.md` |
| A conserved seam signature exists (link 7; the only route to a *reagent*) | **Unshown.** Gate A.0 died in phase 32 (catalogue start point is an assembly artifact; no end pile-up on 1.17 M reads) | obelisk phases 32, 36 |
| KptA as the host closing enzyme | Strain-variable in *S. sanguinis* (8/49 assemblies) but absent from the second host *Hydrogenobaculum* Y04AAS1, so no association | obelisk phases 34-37 |
| A circle can be **read** in a pore | **No.** It enters as two strands. That is physics, not a modelling choice | `Q75_Q76_BRIEF.md` |
| Rolling-circle copies give a re-read ladder | **No.** Copy-1 errors propagate (Q27E) | `Q75_Q76_BRIEF.md` |
| A topological stopper (obelisk-style bulky circle) is worth adding for recapture | **Dead.** Q34D: sample depth already supplies the re-reads for free, so a stopper's best case is a tie | `HANDOFF.md` section 8 (Q76) |
| An obelisk as a Tier 2 reference-guided demonstration target | **Survives.** It's the one nanopore-side role left | `HANDOFF.md` section 8 |

Shared result: rod pairing removes a median 21.6% of third-codon synonymous substitution
(obelisk phase 13 Task A). So the rod is a strongly self-paired molecule of known length. That
matters for section 4.

---

## 4. Where a real combination could exist (all untested)

Each item below needs a `PLAN.md` with gates and kill conditions fixed before any run, under
both projects' rules (section 5).

**H-T1. An obelisk-derived DNA hairpin as the tweezer's first known target. HYPOTHESIS.**
The tweezer build order wants "reproduce a known 150 bp designed barcode" (Phase 4) and then a
blind read (Phase 5). A cDNA hairpin built from a circularity-confirmed obelisk (OWW-1 or OWW-2,
`obelisk/OWW_genomes.fasta`) would be a natural, non-designed known sequence for the Phase 5
blind test. It's the tweezer version of the Tier 2 role that survived on the nanopore side.
*Limits:* simulated read length is about 150 bp (Sinai wall about 300 bp) against a ~1 kb
genome, so this is a window of the obelisk, not the whole element. It also adds nothing until
K1 passes. *Cost:* compute only (pick windows whose SW landscape is flat enough for the B = 3 kT
force window).

**H-T2. Unzip the obelisk rod itself, as a biology measurement. HYPOTHESIS, the most novel
item here.** Equilibrium fork-sampling reads the free-energy landscape of a paired molecule. The
obelisk rod *is* a long, highly paired molecule whose pairing constraint the obelisk project has
already measured indirectly (the 21.6%). Measuring that landscape directly would be a new
obelisk result that no sequence-only method can give. Mechanical unzipping of RNA hairpins has
published precedent. It also turns the project around: the instrument serves the biology,
instead of the biology providing an instrument part.
*What would have to be true:* (a) the circle can be opened at a known point and given handles
(this runs into the same unknown seam position that killed Route A.0); (b) the simulator's DNA
nearest-neighbour parameters get replaced with RNA ones, and the force window is re-derived;
(c) RNA is handled at home without RNase degradation; (d) the rod's bulges and internal loops
do not push the landscape outside the ~2-3 pN force window. *First gate:* simulate an RNA-NN
landscape for one real OWW rod and check whether its force window fits the existing
calibration protocol. Compute only, and it reuses the Path C fork simulator.

**H-T3. Circle-closing activity as a library-prep reagent. Long shot, shelved.** The obelisk
argument's original prize was a sequence-independent circularization activity. That helps
*circle-based* platforms (DNA nanoballs, HiFi). It does nothing for a tweezer hairpin or a
linear-read pore, so it is not a DNA Reader component either way. Its only live computational
test is obelisk **H.2** (5'-end pile-up in raw RNA-seq from an obelisk-positive SK36 library).
Everything after that needs a bench collaborator.

**H-T4. Shared analysis tooling. No risk, do anytime.** The SW-alphabet machinery, the
HMM/DTW/Viterbi decoders and the NO-CALL rule (`registry_sim/FINDINGS_PHASE6.md`) can score
obelisk genomes as targets. For example: how many 150 bp obelisk windows can be told apart in
SW at Tier 1 or Tier 2 accuracy? That would put H-T1 on numbers before any hardware.

**Suggested order:** settle section 2, then H-T4 (cheap), then H-T1 (once K1 passes), with H-T2
as a separate registered question. Obelisk H.2 stays on the obelisk queue and does not block
any of these.

---

## 5. Method rules that apply to both projects

These are already identical in both. Keep them that way.

- **Pre-register before running.** Every phase or question gets a `PLAN.md` (obelisk) or a
  `prereg13.jsonl` row (this repo) committed before any compute. Gates and kill conditions are
  never moved afterwards. Amendments are additive and dated.
- **Build the control that would kill the attractive reading.** Both projects repeatedly lost
  their headline to exactly that control, and wrote it up prominently. Keep doing that.
- **Recompute headlines from primary tables** (`z1_consistency.py` in obelisk; regenerating
  `HANDOFF.md` from `results/s13/raw/*.json` here).
- **Do not orient from the giant append-only files** (`report13.md` ~330 kB+,
  `findings13.jsonl` ~540 kB). Pull rows by id with `grep`/`jq`.
- **Tooling:** obelisk compute runs under WSL (minimap2, samtools, `python3`); Windows uses
  `python` (`python3` is not recognised there) and `venv\Scripts\python` for this repo. Raw obelisk
  data (~139 GB) is ignored by git in that repo. `git diff HEAD` is very slow on that mount.

---

## 6. Loose ends found while writing this

- `BUILD_SPEC_FORK.md` (the tweezer spec) was not found in Documents, Downloads, Desktop or
  `registry_sim` at top level. It may be on GitHub or in a chat. Find it and put it beside this file.
- The tweezer STEP solids are loose in `Downloads` (`02_rms_adapter_ring`, `03_led_star_20mm_660nm`,
  `04_iris_1to12mm_NOMINAL`, `06_coverslip_22x22_no1.5`, `07_optical_datum_stack_200mm`,
  `RMS40X-Step`). No 01 or 05 was found, though the notes say seven were made.
- The Chameleon3 CAD is in `Documents\Chameleon3 USB3 S-Mount Board Level ...`.
- This file has not been committed to git. Commit it with the next normal commit.
