# Decision package: which instrument (written for Felix; NOT a decision)

2026-11-28. Sources are named per line. ASSUMED = reasoned, not measured. The tweezer spec is lost,
so every tweezer-side parameter here is a RECONSTRUCTION. **None of the three paths below is a
cheap single-base de novo sequencer; session 13 settled that (0.7148 +- 0.0085 vs 0.90 gate;
Q75C: no home-buildable front end reaches 0.90).**

## Names (replacing every unqualified "Path C")
| new name | was called | what it is | source |
|---|---|---|---|
| **SiN-BARCODE** | "Path C" (Q69D) | $335 SiN nanopore rig sold as a designed-barcode / coarse-task reader | `HANDOFF.md` s6 |
| **FORK-TWEEZER** | "Path C" / "Route C" (tweezer notes) | equilibrium fork-sampling magnetic-tweezer unzipping, camera read | `PROJECT_SUMMARY` s7-8 |
| **OBLIN-CHANNEL** | "Route C" (obelisk) | Oblin-1 central third as a nucleic-acid channel; needs purified protein | `obelisk/SEQUENCING_ARGUMENT.md` s3 |

## What each costs
- **SiN-BARCODE:** $455 BUY NOW = $335 rig + $120 oligos; $3,610 deferred behind named gates (`HANDOFF.md` s0, s6). **CORRECTION (Y0, 2026-11-28): that $455 left the amplifier and DAQ at "$0, already owned", and Felix owns neither. Honest two-path totals (BOM-SiN built front end, BOM-PROTEIN purchased front end, each line marked MEASURED/ASSUMED): `build/BOM_Y0.md`.** The list itself is ASSUMED prices, not MEASURED.
- **FORK-TWEEZER:** instrument $190-530, all-in $400-900 (`PROJECT_SUMMARY` s7; ASSUMED, summary-level, part prices unverified). Hard part is sample prep (hairpin + digoxigenin + biotin + length control), not electronics. Phases 0-1 cost only time; "do not order beads or oligos before Phase 1 passes" (s8).
- **OBLIN-CHANNEL:** not buildable; needs a bench collaborator and purified protein (`SEQUENCING_ARGUMENT.md`).

## What each can do at its ceiling
- **SiN-BARCODE (MEASURED in simulation):** Tier 1 designed barcodes, 4 tags, vote accuracy 1.0000 at coverage 20; Tier 2 reference-guided **0.9882 at coverage 20 is the HIGH end of an interval [0.2776, 0.9882] set by the unmeasured s_b** (`report13.md` s38.1; correction P12, 2026-11-28); Tier 3 de novo NOT: 0.7148 +- 0.0085. P(useful device): barcode 0.575, de novo 0.0008 (`HANDOFF.md` s6-7).
- **FORK-TWEEZER:** nothing is measured; K1-K5 are all unpassed. What this session adds, **in an idealised read model with no registry slip or fork hopping (so an upper bound)**:
  - verification of a 150 nt obelisk window (OWW-2 and OWW-1 each): gate PARTIAL at the registered operating point (w=5, sigma=1.0, e=0.1; **UPPER BOUND** EER 0.198, AUC 0.886 vs the 0.05 EER gate; **REALISTIC with registry slip + fork hopping (X1, slip 0.01/base, hop sd 1.0 base, both CHOSEN and ASSUMED, warp-aware decoder): EER 0.261, AUC 0.818**); at the upper bound it passes in 7 of 24 grid cells, all with fork-blur w <= 3 (or w=5 at sigma=0.5, e=0); **with slip and hopping it passes in 2 of 24 (w=3 and w=5, both sigma=0.5, e=0), and the gate is SURVIVES only narrowly** (`results/xr/headlines.json`, `results/xr/x1_summary.json`);
  - the information is order, not GC (UPPER BOUND DC-blind AUC 0.890 vs count-only 0.503; **REALISTIC DC-blind AUC 0.823 vs count-only 0.501**);
  - localisation and 192-way discrimination are weak at the operating point (P(err<=25) 0.166 vs chance 0.050; top-1 0.204 vs chance 0.005);
  - the unzip-the-rod idea (H-T2) is DEAD twice over. As one hairpin: both circular MFE folds are branched (3-4 multiloops, 9-15 hairpin loops; unbranched in 0 of 1000 ensemble samples). As a main-axis unzip with branches traversed as barriers (XR2BM): only 0.024 of fork positions sit at or under the **RECONSTRUCTED** 3 kT ceiling against a 0.60 gate (KILL; all 53 other sensitivity settings also fail; the ceiling was not relaxed). Under the ASSUMED model this rod balances at ~3.8 pN, not at the RECONSTRUCTED 15 pN operating point, so its force window would also sit elsewhere than the instrument's.
  - Real ceiling: Tier 4 protein-DNA mapping and force-extension physics (`PROJECT_SUMMARY` s10-11), which need none of the sequencing inversion.
- **OBLIN-CHANNEL:** unevidenced (`SEQUENCING_ARGUMENT.md`; Oblin-1 has no ATPase signature, no structural homolog).

## K1: two competing readings, NOT resolved here (do not pick one)
| reading | what it says K1 is | source |
|---|---|---|
| A | z-tracking precision **> 3 nm/frame at 1 kHz** kills the device | `Downloads/PROJECT_SUMMARY_cheap_dna_sequencer.md` s8 kill-gate table. The only surviving primary text, and it is itself a summary of the lost `BUILD_SPEC_FORK.md` |
| B | z-tracking precision at **>= 500 fps** is the Phase 1 gate (no precision threshold given) | `HANDOFF_COMBINED.md` s2, written 2026-11-28 from the project notes; repeated in the brief |
They cannot both be the gate: A fixes a precision threshold at 1 kHz, B fixes only a frame rate. A and B may describe different versions of the spec. Nothing on disk settles it.

**Consequence under reading A, with one ASSUMED number.** Every passing cell of the Task 1 grid has sigma <= 1.0 (sigma in units of the S-W contrast per base): five cells need sigma = 0.5 and two (both w=1) allow 1.0. The seven cells are six with w <= 3 and one with w=5 (sigma 0.5, e=0). Translating sigma into nanometres needs the per-base contrast c, with sigma_z = sigma x c. If c ~ 1 nm (Gate B's "~1 nm per opened bp"; ASSUMED, and a step height is not the same thing as an S-W contrast), K1's 3 nm is sigma ~ 3, **outside all seven passing cells**; reaching them would need about 1 nm per frame (two cells) or 0.5 nm per frame (five cells). Treat that as a conditional, not a finding. One further assumption sits inside it: the model's sample is one frame, and averaging frames per fork position trades noise against fork bandwidth, which is a K2 / Gate C question.

**What decides it.** K1 measures sigma_z (a camera and a stuck bead, before any biology). The fork blur w is a different quantity (Phase 3 / Gate C: does the fork localise, and to how many bp), so "can FORK-TWEEZER read an obelisk at all" needs the pair (sigma_z, w) against the passing cells. K1 alone can exclude cells but cannot certify any. K2-K5 are separate and unmeasured.

## What the $455 returns regardless of either decision
It is independent hardware and independent physics (current through a pore, not bead height). The first session returns open-pore conductance, noise PSD vs bias, the blocked-level histogram (settles s_b and blockade together) and the dwell histogram (settles translocation speed, the widest-uncertainty wall). **REOPEN everything if s_b >= 0.10 on a pore you made; STOP if dwell is 1e5 bases/s or faster with no brake** (`HANDOFF.md` s6). Neither outcome depends on the tweezer line.

## What the decision selects (no recommendation made)
| if you choose | you are betting on | first gate | what it leaves unspent |
|---|---|---|---|
| SiN-BARCODE only | a designed-barcode reader; obelisk stays a Tier 2 reference target | the four-step bench session above | tweezer: nothing is bought; K1 still costs only time |
| FORK-TWEEZER only | K1 passing, then Phases 2-5 | K1 (z-precision), then K2 | $455 stays unspent; the s_b measurement is not taken |
| both | independent, non-competing gates | K1 and the bench session | n/a |
Observation from the files, not a recommendation: the two gates do not share a part or a measurement, and K1 costs time only.

## Where the obelisk work now stands (for this decision)
OWW-2 is the primary target (read-level circularity); OWW-1 rests on the 55 nt terminal repeat and is a re-detection. Obelisk windows can serve as the Phase 5 blind target only if the instrument reaches the passing corner above. A rod unzip would need a branch-aware landscape, a cut site on a defined axis, and an instrument configuration that is not equilibrium single-fork sampling; none of that is registered or run.


## Queue 2 results (2026-11-28; `PLAN_xreader.md` QUEUE 2, rows XR3-XR5)
- **Matched task, CONDITIONALLY COMPARABLE only (X2).** Verify "OWW-2 at offset Y". FORK-TWEEZER at the X1 realistic channel needs K*=8 re-reads at the operating cell (1-2 in the sigma=0.5 corner); the serial wall-clock is 64 min at the ASSUMED 8 min per molecule. SiN-BARCODE verifies iff its Tier 2 accuracy at coverage 20 exceeds 0.387 (unbiased negatives) to 0.633 (strongly biased negatives), which lies between the two Tier 2 endpoints, so the answer depends on the unmeasured s_b. Neither is shown better. The first measurement that settles the SiN side is the bench blocked-level histogram (M3); the first that settles the tweezer side is K1 plus fork localisation (Gate C).
- **Front-end sourcing, SOURCEABLE (price ASSUMED) (X3), protein class only.** A used Axopatch-class headstage already sits ~6.7x under 0.015 pA/rtHz at the datasheet level; no price could be read. SiN-BARCODE does not need it.

- **X1 survival is a parameter artifact (A2, XR6, KILL).** A 4000-draw Latin hypercube over the same box that X1 sampled at 24 hand-picked cells finds P(clears EER<=0.05 on N1-N3) = 0.0302 against a ROBUST gate of 0.25 and a KILL line at 0.10. The FORK-TWEEZER verification role above should be read as: it works only if sigma is far below the S-W contrast per base (survivors sigma 0.50-1.40, mostly w 1-2, hop < 1 base), which is unmeasured; with a wider CHOSEN prior reaching sigma 0.1 the same gate gives 0.315. K1 (either reading) is therefore the measurement that decides whether the role exists at all.
