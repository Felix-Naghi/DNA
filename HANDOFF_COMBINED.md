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
| **DNA Reader: nanopore** | Session-13 simulator for a home-built nanopore; ends in a $455 SiN buy list (**$455 omitted the amplifier and DAQ, not owned; honest totals in `build/BOM_Y0.md`**) | This repo, `Felix-Naghi/DNA` (`main`), `src/s13/`, `build/` | 2026-11-21 | `HANDOFF.md` (this folder), then `build/` |
| **DNA Reader: tweezers** | Equilibrium fork-sampling hairpin unzipping, read by a camera. Phase 1 optical rig under construction | Spec: `BUILD_SPEC_FORK.md` (not found on disk, see section 6). Summary: `Downloads\PROJECT_SUMMARY_cheap_dna_sequencer.md` sections 7-8. CAD: STEP files in `Downloads` | Phase 1 hardware, Nov 2026 | Project summary sections 7-8 |
| Earlier nanopore registry | Phases 0-9, front-end and registry simulation | `C:\Users\adria\registry_sim` (`Felix-Naghi/registry_sim`) | 2026-08-17 | `PROGRESS.md`, `FINDINGS_PHASE9.md` |

This repo also holds the original **2-letter alphabet study** (`README.md`, `src/`). Its main
finding was that SW retention depends on the task (`archive/report.md`, re-read 2026-11-28):
**geometry** (who resembles whom) Mantel r 0.978 at k=1; **anomaly localisation** 0.99 at k=6
(0.680 vs 0.689 AUC) but 0.89 at k=4 (0.659 vs 0.741); **classification** only 0.34-0.53
(0.123-0.180 vs 0.234-0.418 at k=1..3). An earlier version of this file said "99% of
four-letter performance for detecting foreign DNA", which attached the anomaly number to the
whole study. **PREMISE PROBLEM, corrected 2026-11-28.** Two limits on any transfer: (i) the
study's classification used bag-of-k-mer features of whole genomes (chance 5%) and its anomaly
test used a 1500 bp splice in 2000 bp windows, so none of its numbers transfers to a 150 bp
window or to an *ordered* trace; they are priors, not evidence. (ii) `PROJECT_SUMMARY` line 492:
SW classification falls from 0.123 to 0.055 (chance) once GC is regressed out, i.e. it is GC
content in disguise. Task 1 (`PLAN_xreader.md`) establishes its own baselines.

---

## 2. The open decision that blocks everything else: which instrument?

**"Path C" meant three different things across these projects. RENAMED 2026-11-28 (see `DECISION_PACKAGE_instrument.md`); no document should say "Path C" without a qualifier:**

| Where | old name -> NEW NAME and meaning |
|---|---|
| This repo, `HANDOFF.md` section 4 (Q69D) | **SiN-BARCODE**: the **$335 SiN nanopore rig**, sold as a designed-barcode reader, not a sequencer |
| Tweezer line (project notes, Phase 1) | **FORK-TWEEZER**: equilibrium fork-sampling magnetic tweezers |
| `obelisk/SEQUENCING_ARGUMENT.md` section 3 | **OBLIN-CHANNEL** (was Route C): Oblin-1's central third as a possible nucleic-acid channel (needs purified protein) |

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
blind read (Phase 5). A cDNA hairpin built from a catalogued obelisk (OWW-2 is read-confirmed circular; OWW-1 has only a terminal repeat,
`obelisk/OWW_genomes.fasta`) would be a natural, non-designed known sequence for the Phase 5
blind test. It's the tweezer version of the Tier 2 role that survived on the nanopore side.
*Limits:* simulated read length is about 150 bp (Sinai wall about 300 bp) against a ~1 kb
genome, so this is a window of the obelisk, not the whole element. It also adds nothing until
K1 passes. **Weight OWW-2 as primary (read-level circularity: 4 spanning reads, seam depth 5,
0.66x mean depth, `confirm5_results.tsv`). OWW-1 rests on the 55 nt terminal repeat alone and
is a re-detection (`external_lookups.md` 5.2); report it separately, never pooled.** *Cost:* compute only (pick windows whose SW landscape is flat enough for the B = 3 kT
force window).

**H-T2. Unzip the obelisk rod itself, as a biology measurement. HYPOTHESIS, the most novel
item here.** Equilibrium fork-sampling reads the free-energy landscape of a paired molecule. The
obelisk rod *is* a long, highly paired molecule whose pairing constraint the obelisk project has
already measured indirectly (the 21.6%). Measuring that landscape directly would be a new
obelisk result that no sequence-only method can give. Mechanical unzipping of RNA hairpins has
published precedent. It also turns the project around: the instrument serves the biology,
instead of the biology providing an instrument part.
*What would have to be true (REVISED 2026-11-28; premise problems struck below):*
(a) the circle is opened at a point *you choose*, not the native seam (the native seam is
irrelevant to the mechanics; Route A.0 needed it for a biological question). This is a design
cost, not a blocker: the cut must fall in an accessible apical loop at a rod terminus (a cut
inside a stem gives a nicked stem, not a hairpin), and whether any such loop exists is Task 2a;
(b) RNA nearest-neighbour parameters (there is no simulator to patch, see below);
(c) RNase-free handling; (d) the rod's barriers stay under the equilibrium-sampling ceiling at
the operating force; (e) the rod is ~450-500 bp against a stated read length of ~150 bp and a
Sinai wall of ~300 bp, and nobody has established whether that wall limits landscape
measurement or only sequence decoding.
**Struck: "it reuses the Path C fork simulator" (i.e. a FORK-TWEEZER simulator).** No fork simulator exists on this machine
(grep of `src/`, `registry_sim`, `build/`, `results/`: no unzipping, tweezer or
Cocco/Monasson code; the only hits are the word "tweezers" in two BOM strings). Task 2b is a
build from scratch. *First gate:* split into **2a** (fold the OWW circles, no spec needed) and
**2b** (the fork simulator, its own PLAN and gate, not run until 2a reports).
**Force window: RECONSTRUCTED, ASSUMED, NOT the spec** (Felix, 2026-11-28; the original spec
is lost). ~15 pN is the OPERATING POINT (`PROJECT_SUMMARY` Gate A, ~12-18 pN for dsDNA);
"2-3 pN" is the SWEEP WIDTH around it; "B = 3 kT" is a BARRIER CEILING for equilibrium
sampling (~1.8 kcal/mol). If the original spec surfaces and disagrees, the spec wins.
**Claim wording:** "first *mechanical* measurement of an obelisk rod's free-energy landscape,
on a *synthetic* copy of a catalogued sequence", not "first physical measurement on an
obelisk". It is an in-vitro-transcribed, circularised copy, not a native element. Expected
failure mode: RNA GC stems carry barriers well above 3 kT.

**H-T3. Circle-closing activity as a library-prep reagent. Long shot, shelved.** The obelisk
argument's original prize was a sequence-independent circularization activity. That helps
*circle-based* platforms (DNA nanoballs, HiFi). It does nothing for a tweezer hairpin or a
linear-read pore, so it is not a DNA Reader component either way. Its only live computational
test is obelisk **H.2** (5'-end pile-up in raw RNA-seq from an obelisk-positive SK36 library).
Everything after that needs a bench collaborator.

**H-T4. Shared analysis tooling. No risk, do anytime.** The SW-alphabet machinery can score
obelisk genomes as targets. **Premise corrections (2026-11-28):** `registry_sim`'s HMM/DTW
model nanopore translocation-velocity jitter (current traces, `forward.py`/`inference.py`) and
do not transfer to a force-controlled fork; and "the NO-CALL rule" in `FINDINGS_PHASE6.md`
section 4 is a *requirement* ("any real instrument must carry a confidence measure that can
emit no call"), not an implemented rule. Task 1 builds a matched-filter decoder and its own
margin-based NO-CALL. For example: how many 150 bp obelisk windows can be told apart in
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

- `BUILD_SPEC_FORK.md` (the tweezer spec): **searched 2026-11-28 and absent** (Downloads,
  Documents, Desktop, `registry_sim` to depth 3, this repo incl. git history of that name).
  Felix: assume it is gone. `registry_sim/BUILD_SPEC.md` is the *nanopore* Phase 8 spec, not
  this. Only `PROJECT_SUMMARY` sections 7-8 survive (gates A-C, K1-K5, build order). The
  calibration protocol, NN parameters and bead/handle parameters are not recoverable. Anything
  tweezer-side derived here is a RECONSTRUCTION and is labelled one.
- The tweezer STEP solids are loose in `Downloads` (`02_rms_adapter_ring`, `03_led_star_20mm_660nm`,
  `04_iris_1to12mm_NOMINAL`, `06_coverslip_22x22_no1.5`, `07_optical_datum_stack_200mm`,
  `RMS40X-Step`). No 01 or 05 was found, though the notes say seven were made.
- The Chameleon3 CAD is in `Documents\Chameleon3 USB3 S-Mount Board Level ...`.
- ~~This file has not been committed to git.~~ **Premise problem, corrected 2026-11-28:** it
  has been tracked since commit dc49b7ce (`git ls-files` lists it). The brief and this file
  both said otherwise; neither had checked.

<!-- XR-BEGIN -->
## 7. Obelisk x Reader run, 2026-11-28 (generated from `results/xr/headlines.json`; do not hand-edit)

### Headline: an SW read carries genuine ORDER information about an obelisk, not just GC content
In the idealised read model (an ordered 150-sample trace, no registry slip or fork hopping: an UPPER BOUND) with the GC signal removed
the verification AUC is **0.8899** (OWW-2; OWW-1 0.887) against
**0.5029** for a decoder that sees GC content only (chance 0.5), and 0.8857
with everything. **With registry slip and fork hopping added (X1, REALISTIC POINT 0.01/base and 1.0 base, both CHOSEN and
ASSUMED; warp-aware decoder) the same three numbers are 0.8227 DC-blind (OWW-1 0.8284),
0.5007 GC-only and 0.8183 with everything; the mismatched decoder gives 0.8102 ordered.**
The control (a GC-matched shuffle of the same window, which a composition-only reader cannot tell apart)
was built to kill the line and did not, before or after slip and hopping. The prediction I registered blind on this point (Q3 not weak for ordered and
DC-blind decoders) was right in direction. The prediction that the registered gate would pass was wrong, in the
unfavourable direction (below). **A2 (Latin hypercube over the same box) then found that this survival is a parameter artifact: only 0.0302 of the box clears EER<=0.05.** This is a statement about the model; whether the instrument delivers an ordered trace at
the noise and blur of the passing cells is K1 / K2 / Gate C and is not answered here.

Plan and gates: `PLAN_xreader.md` (committed before any compute; amendments A2a-1, A1-1, A2b-1, A2b-2, A1-2, Y0-1 dated and
additive). Premise ledger P1-P11 there. Checker: `python -m src.xr.xr_check` (236 checks, recomputes from primary
tables). Decision package: `DECISION_PACKAGE_instrument.md`.

**What this is NOT.** None of it makes a cheap single-base de novo sequencer (session 13; Q75C). Nothing here reopens
single-base resolution, and no result below is evidence for the combination beyond the model statement above.

| item | status | headline (MEASURED in simulation unless marked) |
|---|---|---|
| Task 0 premises | CLOSED | 11 premises corrected or sourced (P1-P11); `BUILD_SPEC_FORK.md` is DEAD (absent); the force window and the 3 kT ceiling are RECONSTRUCTIONS (ASSUMED) |
| Task 1 Q1 verification | **PARTIAL** | operating point (w=5, sigma=1.0, e=0.1, all CHOSEN): OWW-2 N3 AUC 0.8857, EER 0.1978 (UPPER BOUND, no slip/hopping; REALISTIC with slip+hopping: AUC 0.8183, EER 0.2605, see X1) against the 0.05 EER gate; the kill (AUC<0.75 on both) did NOT fire. Passes in 7/24 cells UPPER BOUND: [[1, 0.5, 0.0], [1, 0.5, 0.1], [1, 1.0, 0.0], [1, 1.0, 0.1], [3, 0.5, 0.0], [3, 0.5, 0.1], [5, 0.5, 0.0]] as [w, sigma, e]. |
| X1 slip + hopping (XR3) | **SURVIVES** (narrowly) at the hand-picked grid; **A2 below: a PARAMETER ARTIFACT** | REALISTIC POINT slip 0.01/base, hop sd 1.0 base (CHOSEN, ASSUMED, no measurement). Warp-aware decoder clears EER<=0.05 on N1,N2,N3 in **2/24** cells [[3, 0.5, 0.0], [5, 0.5, 0.0]] as [w, sigma, e] (mismatched decoder: [[3, 0.5, 0.0]]), against 7/24 in the upper bound. Every survivor needs sigma=0.5 AND e=0 (no base-flip error). Worst-class EER of the survivors {'3|0.5|0.0': 0.0315, '5|0.5|0.0': 0.045}. Operating cell N3 EER: upper bound 0.1978 -> realistic 0.2605 (warp-aware) / 0.269 (mismatched). Tolerance of the survivors (largest hop at slip 0.01 / largest slip at hop 1.0): {'3|0.5|0.0': {'max_hop_at_slip_0.01': 1.0, 'max_slip_at_hop_1.0': 0.02}, '5|0.5|0.0': {'max_hop_at_slip_0.01': 1.0, 'max_slip_at_hop_1.0': 0.01}}. |
| A2 Latin-hypercube test of the X1 survival (XR6) | **KILL** | 4000 draws over the X1 grid's own box (slip 0-0.02, hop 0-2, sigma 0.5-2 log, e 0-0.1, w 1-10, decoder slip-tracking 0-2x), OWW-2: **P(survive) = 0.0302** (121/4000; Wilson 95% [0.0254, 0.036]; noise bounds [0.023, 0.039]) against ROBUST >= 0.25 and KILL < 0.10. **KILL, in the registered words: the FORK-TWEEZER verification role is a parameter artifact of the hand-picked grid.** Elasticity of worst-class EER per 10% of each parameter's range {'p': 0.016, 'h': 0.069, 'sigma': 0.149, 'e': 0.036, 'w': 0.068, 'r': 0.001}; Spearman rho with worst EER {'p': 0.057, 'h': 0.282, 'sigma': 0.845, 'e': 0.138, 'w': 0.296, 'r': -0.004}. Survivors lie in the box {'p': [0.0, 0.02], 'h': [0.001, 0.911], 'sigma': [0.5, 1.403], 'e': [0.0, 0.096], 'w': [1.0, 5.0], 'r': [0.041, 1.988]} (w counts {'1': 42, '2': 45, '3': 19, '4': 13, '5': 2}); P(survive | sigma <= 0.7) = 0.095, | e <= 0.02 = 0.05, both = 0.175. Reported-only priors: WIDE (sigma down to 0.1) P = 0.315, TIGHT-REALISTIC P = 0.0115. |
| A4 OBLIN-CHANNEL closure (XR9, A4-1) | registered **INCONCLUSIVE**; amended (post hoc) **NEGATIVE** | Oblin-1's constrained central third (relative position 0.3-0.6): no strict Walker A or B in either OWW protein (controls Ras and RecA found); no channel (probe radius 4, 5 or 6 A) and no groove meeting the registered rule in the only OWW Oblin-1 structure (OWW-1, predicted); the registered verdict is INCONCLUSIVE because my channel positive controls failed as registered (1PLQ is a monomer in its file; 7AHL passes only at 4.0), and the amended verdict validates at 4.0 with 7AHL and 2POL. OWW-2 structure NOT ASSESSED (no model); `oblin1_af.pdb` is not an OWW Oblin-1. Other Oblin-1 clusters: channels at 4 A in ['hsObl_o13', 'hsObl_o18'] (none lined by the central third), groove-rule hits lined by the central third in ['hsObl_c3', 'hsObl_o13', 'hsObl_o']. `OBLIN_CHANNEL_CLOSURE.md`. |
| A3 bench pre-registration (XR8, A3-1, A3-2) | **DELIVERED** | predicted distributions for M1, M3, M4 and K1 under competing hypotheses, run through the project's own `build/analysis` code; `BENCH_PREDICTIONS.md`. M1 at the protocol length separates every hypothesis pair but cannot say where an additive constant comes from, and the pipeline's fitted n depends on record length ({'2.0': 2.406, '6.0': 2.171, '20.0': 1.967, '60.0': 1.903} s: mean n by record length; the registered 2 s control failed, 3 of 10 inside). M3 and M4 contaminate each other: for a true s_b of 0.10 and 0.15 at 1e4 b/s M4 reads [1.78, 3.96]x too fast, and a true 0.15 reads [0.1112, 0.0655] (1e4, 1e5 b/s) so the protocol's REOPEN verdict needs a true s_b above about 0.13 and v <= ~1e4. K1: per-frame sd cannot tell white from white + drift; at an ASSUMED 1 nm per base the 3 nm threshold excludes all seven idealised cells and the A2 box. |
| A1 protein path end to end (XR7, A1-1) | **PASS** (KILL did not fire) | amp 0.0023 with a motor clears 0.90 with >= 6/8 draws at every s_b in [0.0833, 0.1500], already at coverage 1 (single read {'0.0833': 0.926, '0.1118': 0.941, '0.1500': 0.953}; c=20 {'0.0833': 0.978, '0.1118': 0.983, '0.1500': 0.985}). Amplifiers that pass at some s_b (motor arms, coverage <= 50): {'0.0023': ['0.0833', '0.1118', '0.1500'], '0.015': ['0.1118', '0.1500'], '0.02': ['0.1500'], '0.03': []}; the built 0.030 front end never passes, so single-base resolution in this model needs the purchased front end (delta $5,154 for +{'0.0833': 0.521, '0.1118': 0.42, '0.1500': 0.238} accuracy 0.030 -> 0.0023 at c=20, about {'0.0833': 990, '0.1118': 1227, '0.1500': 2163} dollars per +0.1; pore, bilayer and motor unpriced). The free-dwell control `no_motor_1e4` also passed at 0.0023 (c=1 {'0.0833': 0.749, '0.1118': 0.813, '0.1500': 0.853}, c=20 {'0.0833': 0.919, '0.1118': 0.963, '0.1500': 0.976}; my registered prediction of < 0.75 was wrong), but **the reading 'no motor needed' is WITHDRAWN (C2, XR14)**: 1e4 b/s (1.6 samples/base) is the slowest point of the project's own unbraked range; at 1e5 b/s the same arm reaches {'1': 0.265, '20': 0.166, '50': 0.036, '5': 0.283} by coverage and a braked arm fails at 3e4 b/s, so the pass needs a retarding mechanism delivering <= 10000 b/s at 16 kS/s (1.6 samples/base); Q55D's motor conclusion stands for the unretarded range. Accuracy falls from c=20 to c=50 in every row: True. Slips (A1-1: the registered 'skip' variants ran with no slips because braked motion has none; ratchet rows added): c=1 accuracy {'ratchet_clean': 0.928, 'ratchet_default': 0.91, 'ratchet_slip3x': 0.9}, gate rows still pass: True. **Verification on the protein path passes in no row** (False): N2 and N3 are separated, N1 (shifted same-genome claim) is not, and the negative-class agreement grows with coverage. `PROTEIN_PATH_A1.md`. |
| A6 SiN-BARCODE verification simulated (XR10) | **no row passes** | a_pos at c=20 {'0.0266': 0.99, '0.0141': 0.338} reproduces the Tier 2 endpoints; HIGH end N1/N2/N3 EER [0.075, 0.0, 0.029] (N1 fails); measured negative agreement a_neg(N3) rises with coverage [0.148, 0.787] (c=1, c=20), not the CHOSEN 0.26/0.35/0.50 of X2. X2's class stays CONDITIONALLY COMPARABLE. `SIN_VERIFICATION_AND_DAQ_FILTER.md`. |
| A8 why N1 fails (XR12) | **NEAR-SHIFT EFFECT** | verification negatives shifted by fewer than 120 bases share part of the 120-base target and are not separated (EER 0.1-0.55); shifts of 120 or more are separated perfectly (EER 0.000) on both the protein and the SiN configuration. The registered N1 definition is unchanged and the A1/A6 rows still fail it; the limit is the statistic's resolution on overlapping windows, not the amplifier, motor or s_b. |
| C2 A1's unbraked pass at an unretarded velocity (XR14) | **A1's UNBRAKED pass does NOT survive at 1e5 b/s** | registered gate: the unbraked arm at 1e5 b/s must pass at s_b 0.0833 at some coverage <= 50; it does not ({'1': 0.265, '20': 0.166, '50': 0.036, '5': 0.283}). The braked pass holds up to 10000 b/s and fails at 3e4; the brief's KILL (no braked velocity passes) did not fire. |
| C1 coarse detection of a known circular RNA, presence and +-120-base placement (XR13, C1-1 = XR13A) | **KILL** (registered run also KILL, by a detector defect) | detection, not sequencing; A2 tweezer-channel prior. Registered detector (30-base claim grid): 0 of 2000 draws clear; a noiseless positive control exposed the grid defect; amended detector (step-1 scan, control DR 1.0), same draws: **P(gate cleared) = 0.002** (Wilson [0.0008, 0.0051]; WIDE 0.078, TIGHT 0.0) against KILL < 0.25; Spearman with DR {'p': 0.009, 'h': -0.255, 'sigma': -0.846, 'e': -0.175, 'w': -0.173, 'r': 0.012}. Step 1: the A8 120-base separation is a property of the signal (PROPERTY OF THE SIGNAL) but is window geometry at the HIGH operating ends only. |
| A7 ADS1256 filter proxy (XR11) | **ACCEPTABLE** | emulating the 6,106 Hz (and 4,807 Hz) -3 dB point by sampling rate costs no accuracy in any row (it rises slightly); a proxy, not a sinc response. Closes the Y0 'not simulated' item. |
| Task 1 Q2 localisation | CLOSED | OWW-2 P(err<=25) 0.1655 (DC-blind) vs chance 0.0504, median error 209 nt; OWW-1 0.1908 vs 0.0568. DC-blind shuffle null [0.043, 0.0635] (chance). Count-only and ordered nulls sit above chance by construction (A1-1). |
| Task 1 Q3 discrimination | CLOSED | simulation (reliable at every e): 192-way top-1 0.204 DC-blind vs chance 0.0052, count-only 0.01, at the operating point. Pairwise confusability (eps 0.01) exists for **e=0 only**: pooled DC-blind 0.9989 at (w=5, sigma=1.0), i.e. almost no pair is individually distinguishable at 1% error even though identification is far above chance. Confusability tracks trace signal energy (Spearman -0.973): low-complexity windows collapse onto everything. |
| Task 2a rod fold | **DEAD (single-hairpin geometry)** | circular MFE (md.circ=1, Turner 2004, 37 C; reproduces the manuscript's pairing fractions) is BRANCHED: OWW-2 4 multiloops / 9 hairpin loops, OWW-1 3 / 15; unbranched in 0.0 and 0.0 of 1000 ensemble samples. Total 485.0 kT / 444.4 kT at 37 C. Main axis 0.858 / 0.599 of pairs. |
| Task 2b-main-axis (XR2BM) | **KILL** | OWW-2, only eligible direction (cut loop dd 3.6 kcal/mol): **0.024** of fork positions have a local barrier at or under the **RECONSTRUCTED** 3 kT ceiling; gate needed 0.60. Every sensitivity setting also KILLs (range [0.024, 0.1411]). Median local barrier 11.2 kT, p90 16.3, max 20.5. Metric control: uniform helix 1.0, 5-pair AU/GC blocks 0.015. The ceiling was not relaxed. |
| Task 2b full-rod simulator (XR2B) | NOT RUN | superseded in scope by XR2BM |
| X2 matched-task comparison (XR4) | **CONDITIONALLY COMPARABLE** | Task: verify an OWW-2 150 nt window against N1-N3. FORK-TWEEZER (X1 realistic channel, K independent re-reads, CHOSEN/ASSUMED): reads needed for EER<=0.05 K* = {'5|1.0|0.1': 8, '3|0.5|0.0': 1, '5|0.5|0.0': 1, '3|0.5|0.1': 2, '5|0.5|0.1': 2} as {w|sigma|e: K*}; at the operating cell K*=8 (about 64 min serial at the ASSUMED 8 min/molecule, 8 min if the reads run in parallel on one field). SiN-BARCODE: 20 reads; the Tier 2 figure 0.9882 is the HIGH end of the interval [0.2776, 0.9882] set by the unmeasured s_b, and it is a per-base accuracy, not a verification rate; verification at EER<=0.05 needs Tier 2 accuracy a* = {'chance': 0.387, '0.35': 0.482, '0.50': 0.633} for a negative-class agreement of chance / 0.35 / 0.50 (CHOSEN stress range). The LOW end has EER {'chance': 0.415, '0.35': 0.83, '0.50': 0.998} (>0.5 means the negatives look MORE like the reference than the positives). No winner can be named: the SiN verdict flips somewhere inside an unmeasured s_b bracket, and FORK-TWEEZER's depends on unmeasured sigma_z, w, slip and hop. |
| X3 0.015 pA/rtHz sourcing (XR5) | **SOURCEABLE (price ASSUMED)** | PROTEIN-class requirement only (the SiN amplifier is inert, Q75A). A used Axopatch 200B has d_edge 0.00225 pA/rtHz (vendor 0.13 pA rms at 10 kHz, open circuit; 6.7x under 0.015); Elements e16 0.0071 (price quote-only); one published CMOS TIA 0.06 (fails). No price could be read (pages 403 or quote-only), so every price is ASSUMED ($2500 project line). Not a system figure: chip and holder capacitance add noise. |
| Y0 honest BOM re-price (premise P15: no amplifier, no DAQ owned) | **BOM-SiN $703, BOM-PROTEIN $5,857, delta $5,154** | The old $455 BUY NOW omitted both. Delta = amplifier + DAQ side only (excludes pore, bilayer, motor). Only 66% of the PROTEIN total and 5% of the SiN total is MEASURED (asking prices read 2026-11-28); the lowest MEASURED used Axopatch 200B is $3,850 (headstage inclusion not stated), not X3's ASSUMED $2,500. A DC-coupled converter meets the passing cells' 16 kS/s; an AC-coupled audio interface does not. `build/BOM_Y0.md`. |
| Task 3 | DELIVERED | `DECISION_PACKAGE_instrument.md`; paths renamed in section 2 and in `handoff13.py` |

**2b-main-axis, reported regardless.** (R1) Under the ASSUMED model the molecule balances at a mean force of
**3.83 pN** (5th-95th percentile of the position force 1.08-7.64 pN):
about 11 pN below the RECONSTRUCTED 15 pN operating point and spanning more than twice the RECONSTRUCTED 2-3 pN sweep. The
15 pN figure is a DNA number; this rod is ~40% GC with many loops. The gate does not depend on it (barriers are evaluated at
each position's own balance force). (R2) The five largest barriers all fall inside the Oblin-1 ORF
(5 of 5), but the ORF is 0.765 of the genome, so this
carries no information. (R3) The four axis branch points have local barriers [12.6, 11.4, 13.0, 12.3] kT against a
background median of 11.2 kT: they are not distinguishable from the roughness everywhere
else, so they are not special candidate intermediates here. (R4) OWW-1, ungated (neither end passes the cut-loop test):
{'OWW-1|A_to_B': 0.044, 'OWW-1|B_to_A': 0.047}; OWW-2 other direction (ineligible): 0.036.
**Consequence, as registered:** under the zipper model with native contacts only (no refolded intermediates), equilibrium
fork sampling cannot traverse this molecule and FORK-TWEEZER x obelisk-rod unzipping is CLOSED. A refolding-aware model is
unregistered and untested.

**X1 in plain words (slip + hopping).** The registered gate says SURVIVES, because 2 of 24 cells still clear EER<=0.05 on all three negative classes
with a warp-aware decoder. That is a narrow survival and it does **not** support the combination by itself: (i) both survivors need sigma=0.5 AND e=0, the least noisy corner of the grid;
at the operating cell the realistic EER is 0.2605 against the 0.05 gate, so the registered PARTIAL is unchanged and slightly worse than the upper bound (0.1978);
(ii) the slip rate (0.01/base) and hop sd (1.0 base) are CHOSEN, not measured, and so is the idea that a decoder knows the slip rate; (iii) the w=1 cells, which cleared at the upper bound, are gone: hopping scrambles single-base samples;
(iv) worst-class EER of the survivors is {'3|0.5|0.0': 0.0315, '5|0.5|0.0': 0.045}, one of them within 0.005 of the gate; (v) under the K1-reading-A conversion in `DECISION_PACKAGE_instrument.md` (ASSUMED 1 nm per unit of contrast) sigma=0.5 means ~0.5 nm per frame against K1's 3 nm.
Registered prediction accuracy: operating-cell EER predicted WA 0.23 / MM 0.25, observed 0.2605 / 0.269 (inside my stated ranges, worse than my point values); survivors predicted at w in {1,3}, observed w in {3,5} (wrong); MM survivors predicted 0, observed 1 (wrong); P(SURVIVES)=0.5 and it did.

**A2 in plain words (the registered KILL).** X1 said SURVIVES because 2 of 24 hand-picked cells cleared. Over 4000 draws covering the same box continuously, only **0.0302** of the box clears (gate: ROBUST needs 0.25, KILL is under 0.10), so under the registered rule the survival is **a parameter artifact of the hand-picked grid** and **the FORK-TWEEZER verification role is not supported as a property of the model**. What the draws add: survival is almost entirely a statement about sigma (Spearman rho 0.845 with worst-class EER; elasticity 0.149 per 10% of the log-sigma range), then fork blur w (survivors only at w <= 5, mostly w 1-2) and hop (every survivor has hop sd < 1.0 base). The decoder's knowledge of the slip rate does not matter (elasticity 0.001) and neither does slip much (0.016); X1's "every survivor needs e = 0" was a grid effect: 81 survivors have e above 0.02, but all of them have sigma <= 1.403. **The verdict is prior-conditional and the prior is CHOSEN:** if sigma could be pushed to 0.1-0.5 (the WIDE prior) P becomes 0.315, i.e. ROBUST by the same gate. So the result is not "obelisk verification is impossible" but "it needs a low-noise instrument (sigma well under the S-W contrast per base, hop under 1 base, w under 5), which nobody has measured; nothing in the model makes that likely". My registered P(survive) = 0.03 was right (0.030); my WIDE-prior range 0.10-0.30 was low (observed 0.315); my elasticity order (sigma > e > w > hop > slip > r) was partly wrong (observed sigma > hop ~ w > e > slip > r) and the survivor sigma bound (< 0.7) was wrong (survivors reach sigma 1.403 at w 1-2 with low hop).

**X2 and X3 in plain words.** (X2) The two instruments cannot be compared at a point. SiN-BARCODE's number is one end of an interval whose width is the unmeasured pore parameter s_b,
and it was never simulated as a verification test; FORK-TWEEZER's number depends on four unmeasured instrument parameters. What can be said is conditional: FORK-TWEEZER at the realistic channel needs about
8 re-reads to verify at the operating cell, 1-2 in the sigma=0.5 corner; SiN-BARCODE verifies if and only if its reference-guided accuracy at coverage 20 exceeds 0.387
(unbiased negatives) to 0.633 (strongly biased negatives), which the measured bracket straddles (it spans 0.2776 to 0.9882). Neither line is shown to be better. This result does not support the combination.
Error sources: FORK-TWEEZER operating-cell N3 EER {'noise+flips only': 0.197, '+ slip 0.01': 0.235, '+ hop 1.0': 0.255, '+ slip and hop (realistic)': 0.254}; at the best survivor {'noise only': 0.002, '+ slip 0.01': 0.006, '+ hop 1.0': 0.025, '+ slip and hop (realistic)': 0.029} (hopping, not slip, dominates once the decoder is slip-aware). SiN-BARCODE's de novo error is 97.8-113.9% systematic (`report13.md` s38.1), set by s_b, not by sampling.
(X3) The sourcing gate says SOURCEABLE (price ASSUMED), but that answers a protein-class question. It does not reopen SiN de novo (solid-state is inert to the amplifier and floored by the pore's own noise), and it does not touch the enzyme motor (Q55D). The project's own BOM line 14 ("0.020 pA/rtHz, $2500") was already
priced as "Axopatch-class instrument, used" (`part_q62.py`), whose datasheet noise implies ~0.00225 pA/rtHz, so the 0.020 spec understates that hardware and BOM line 7 already assumes one is owned.

**Deleted, so nobody quotes it (A1-2).** The analytic accuracy predictor disagreed with Monte Carlo by up to 0.49 and was
removed. The Gaussian pairwise formula behind H3a, H3b and H3c matches simulation at e=0 (max gap
0.0089) but understates pair error by a factor of 3.3 at
e=0.1, so those rows exist only for e=0. Monte Carlo rows are kept at both.

**H-T status after this run.** H-T2 as framed (unzip the rod as one hairpin) is DEAD, and its main-axis variant is DEAD under
the zipper model. H-T1 (obelisk windows as the Phase 5 blind target) is conditional on the instrument reaching the passing
corner of the Q1 grid, which is a K1/K2/Gate C question. H-T4 is done.

**Premises the brief and handoffs got wrong, newly found here:** P4 force window unsourced; P5 OWW-1 not read-confirmed; P6
no fork simulator; P7 registry_sim decoders/NO-CALL not reusable; P8 file was already tracked; P10 old study numbers do not
transfer; **P11 "rod-like" means extended and ~0.66 paired, not an unbranched hairpin**. My own errors in this run: the Q1
PASS prediction; the "must return chance" wording for the shuffle null (A1-1); a 0.10 checker threshold typed in after the
fact (replaced); an off-by-one in the OWW-1 main-axis count, 177 corrected to 176 of 294 (A2b-2, OWW-2 unaffected); and the
e>0 pairwise formula (A1-2).

**Reported, not done (obelisk repo is read-only here):** documents there that use "rod" to imply a single hairpin should say
"extended, branched fold, ~0.66 paired".
<!-- XR-END -->
