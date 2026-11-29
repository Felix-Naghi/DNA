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
- **SiN-BARCODE:** $455 BUY NOW = $335 rig + $120 oligos; $3,610 deferred behind named gates (`HANDOFF.md` s0, s6). MEASURED list, not re-opened.
- **FORK-TWEEZER:** instrument $190-530, all-in $400-900 (`PROJECT_SUMMARY` s7; ASSUMED, summary-level, part prices unverified). Hard part is sample prep (hairpin + digoxigenin + biotin + length control), not electronics. Phases 0-1 cost only time; "do not order beads or oligos before Phase 1 passes" (s8).
- **OBLIN-CHANNEL:** not buildable; needs a bench collaborator and purified protein (`SEQUENCING_ARGUMENT.md`).

## What each can do at its ceiling
- **SiN-BARCODE (MEASURED in simulation):** Tier 1 designed barcodes, 4 tags, vote accuracy 1.0000 at coverage 20; Tier 2 reference-guided 0.9882 at coverage 20; Tier 3 de novo NOT: 0.7148 +- 0.0085. P(useful device): barcode 0.575, de novo 0.0008 (`HANDOFF.md` s6-7).
- **FORK-TWEEZER:** nothing is measured; K1-K5 are all unpassed. What this session adds, **in an idealised read model with no registry slip or fork hopping (so an upper bound)**:
  - verification of a 150 nt obelisk window (OWW-2 and OWW-1 each): gate PARTIAL at the registered operating point (w=5, sigma=1.0, e=0.1; EER 0.198, AUC 0.886 vs the 0.05 EER gate); it passes only in 7 of 24 grid cells, all with fork-blur w <= 3 (or w=5 at sigma=0.5, e=0) (`results/xr/headlines.json`);
  - the information is order, not GC (DC-blind AUC 0.890 vs count-only 0.503);
  - localisation and 192-way discrimination are weak at the operating point (P(err<=25) 0.166 vs chance 0.050; top-1 0.204 vs chance 0.005);
  - the unzip-the-rod idea (H-T2) is DEAD in its single-hairpin form: both circular MFE folds are branched (3-4 multiloops, 9-15 hairpin loops; unbranched in 0-1 of 1000 ensemble samples).
  - Real ceiling: Tier 4 protein-DNA mapping and force-extension physics (`PROJECT_SUMMARY` s10-11), which need none of the sequencing inversion.
- **OBLIN-CHANNEL:** unevidenced (`SEQUENCING_ARGUMENT.md`; Oblin-1 has no ATPase signature, no structural homolog).

## What K1 would have to return for FORK-TWEEZER to proceed
- As written in the only surviving source (`PROJECT_SUMMARY` s8): **K1 kills if z-precision > 3 nm/frame at 1 kHz.** `HANDOFF_COMBINED` says ">= 500 fps"; those are different statements and the spec that would settle it is lost. **Premise conflict, unresolved.**
- Passing K1 is necessary, not sufficient. This session's grid says what the read model needs: sigma <= 1.0 at w=1, sigma <= 0.5 at w=3, i.e. noise at or below the full S-W contrast per base at single-base blur. Translating that into nm needs the per-base signal contrast c: sigma = sigma_z / c. If c were ~1 nm (Gate B's "~1 nm per opened bp"; ASSUMED, and a step is not the same thing as an S-W contrast), K1's 3 nm threshold is sigma ~ 3, outside every passing cell. That is one conditional, not a finding; it is why K1 alone does not settle the line.
- K2-K5 and Gate C (does the fork localise to one bp) are separate and unmeasured.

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
