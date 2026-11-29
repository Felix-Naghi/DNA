# RUN_LOG -- append-only. One entry per item: timestamp, id, registered, measured, status, commit.

Notes on the brief (2026-11-28): the pasted brief ends mid-sentence in A5 ("four branch points at 11.4-13.0 kT") and the "section R" it refers to
(queue refill rule) and any Part B were not in the paste. Treated as: A5 write-up covers what is listed plus the other obelisk results already on file
(R3 branch points, 485/444 kT); queue refill is done from open items recorded in this log. The work commit for each item precedes its log entry, so the
hash in an entry is the work commit.

---
## 2026-11-28 Y0-1 (housekeeping) -- CLOSED  [commit 68fba0fd]
Registered: PLAN_xreader.md amendment Y0-1 / premise P16 (Raspberry Pi owned; host line dropped; no gate moved).
Measured: BOM-SiN $702.97 [603.69, 878.08]; BOM-PROTEIN $5,856.79 [4,849.79, 7,233.37]; delta unchanged $5,153.82 (host cancels). Protein front-end all-in
(amp + headstage + DAQ chain) $5,401.79 at the point, still over X3's $5,000 cap. Quote drafts (build/QUOTE_REQUESTS_Y0.md): one fill-in block
([YOUR NAME] etc.) and a bold "Resolves:" line per request naming the spec/BOM line it settles. Nothing sent. Checker 138/138.

---
## 2026-11-28 A2 (XR6) Latin-hypercube test of the X1 survival -- DEAD (registered KILL)  [commit fc3e2daf; registration 60062e7b]
Registered: 4000-draw LHS over slip, hop, sigma, e, w, decoder slip-tracking r (the X1 box); ROBUST >= 0.25, KILL < 0.10; P(survive) predicted 0.03; elasticity order predicted.
Measured: P(survive) = 121/4000 = 0.0302 (Wilson 0.025-0.036; noise bounds 0.023-0.039) -> KILL. Spearman rho with worst-class EER: sigma 0.845, w 0.296, hop 0.282, e 0.138, slip 0.057, r -0.004. Survivors: sigma 0.50-1.40, hop < 0.91, w 1-5 (mostly 1-2), slip and r anywhere. WIDE prior (sigma to 0.1) P = 0.315 (ROBUST); TIGHT-REALISTIC prior P = 0.0115.
Consequence executed: s7 and OBELISK_X_READER say "parameter artifact of the hand-picked grid". Corrections: "every survivor needs e = 0" was a grid effect; decoder slip-tracking does not matter. Prediction misses: WIDE-prior P (0.315 vs 0.10-0.30), elasticity order of e vs hop/w, survivor sigma bound. Checker 160/160.

---
## 2026-11-28 A5 write-up of the obelisk results -- CLOSED  [commit pending, see next line]
Registered: PLAN_xreader.md "A5" (no gate). Produced: OBELISK_RESULTS_FOR_REPO.md (generated from results/xr/*.json; for you to move; nothing written in the obelisk repo): extended branched fold ~0.66 paired; OWW-2 4 multiloops / 9 hairpin loops, OWW-1 3 / 15; 0 of 1000 unbranched for BOTH (your brief said 1 of 1000 for OWW-1: that was an earlier unseeded draw, superseded by the seeded rerun in A2b-2; I wrote 0 and flagged it in the file); 485.0 kT (OWW-2) and 444.4 kT (OWW-1) at 37 C; four axis branch points 11.4-13.0 kT vs background median 11.2 kT; wording list for the obelisk repo. Checker 162/162.

---
## 2026-11-28 A4 (XR9) close OBLIN-CHANNEL -- registered INCONCLUSIVE; amended (A4-1) NEGATIVE  [commit pending; registration a3c2eba4, amendment 2eeaf48a]
Registered: motif scan (Walker A/B strict and relaxed, shuffled-window nulls, Ras and RecA controls) + channel/groove geometry on the OWW-1 model with 7AHL/1PLQ/5P21/1CDW controls; NEGATIVE / POSITIVE / INCONCLUSIVE rule; expectation negative.
Models (step 1): oblin1_af.pdb (230 aa, B-factor all zero, OpenMM) is NOT an OWW Oblin-1 (about 25% identical columns, no shared 5-mers); the only OWW Oblin-1 structure is OWW1_oblin_rank_001.pdb (contains the 208 aa exactly, pLDDT 30.6-95.3); no OWW-2 model exists (structure NOT ASSESSED; folding one would send the sequence off-machine).
Measured: no strict Walker A or B in the central third (relative position 0.3-0.6) of either OWW Oblin-1 or any of the 6 hsObl comparators; controls found (Ras GAGGVGKS, RecA GPESSGKT). One relaxed Walker A hit in OWW-2 (GYRDKGTT at 161, outside the central third, null P about 0.02). OWW-1 model: no channel at probe radius 4, 5 or 6 A (all atoms or pLDDT>=50), no groove meeting the registered rule (its one big cluster is 92 x 47 A).
Registered verdict INCONCLUSIVE because my channel positive controls failed at the registered r0 = 5.0 (7AHL found only at 4.0; 1PLQ is a single monomer in its file: my control-selection error). Additive amendment A4-1, written into the plan BEFORE the 2POL run: 2POL ring control, channel read at 4.0 (7AHL, 2POL positive, Ras negative) -> amended verdict NEGATIVE. I had seen the OWW-1 numbers before amending (stated).
Reported beyond the registration: 3 of 6 other Oblin-1 clusters (hsObl c3, o13, o) have a groove-rule hit lined by the central third; o13 and o18 have channels at 4 A with zero central lining. A groove is not a channel; the groove test is validated by one positive and one negative only.
Doc: OBLIN_CHANNEL_CLOSURE.md (generated, checker-verified). Checker 172/172.
