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
## 2026-11-28 A5 write-up of the obelisk results -- CLOSED  [commit 29fe587d]
Registered: PLAN_xreader.md "A5" (no gate). Produced: OBELISK_RESULTS_FOR_REPO.md (generated from results/xr/*.json; for you to move; nothing written in the obelisk repo): extended branched fold ~0.66 paired; OWW-2 4 multiloops / 9 hairpin loops, OWW-1 3 / 15; 0 of 1000 unbranched for BOTH (your brief said 1 of 1000 for OWW-1: that was an earlier unseeded draw, superseded by the seeded rerun in A2b-2; I wrote 0 and flagged it in the file); 485.0 kT (OWW-2) and 444.4 kT (OWW-1) at 37 C; four axis branch points 11.4-13.0 kT vs background median 11.2 kT; wording list for the obelisk repo. Checker 162/162.

---
## 2026-11-28 A4 (XR9) close OBLIN-CHANNEL -- registered INCONCLUSIVE; amended (A4-1) NEGATIVE  [commit 09eb640d; registration a3c2eba4, amendment 2eeaf48a]
Registered: motif scan (Walker A/B strict and relaxed, shuffled-window nulls, Ras and RecA controls) + channel/groove geometry on the OWW-1 model with 7AHL/1PLQ/5P21/1CDW controls; NEGATIVE / POSITIVE / INCONCLUSIVE rule; expectation negative.
Models (step 1): oblin1_af.pdb (230 aa, B-factor all zero, OpenMM) is NOT an OWW Oblin-1 (about 25% identical columns, no shared 5-mers); the only OWW Oblin-1 structure is OWW1_oblin_rank_001.pdb (contains the 208 aa exactly, pLDDT 30.6-95.3); no OWW-2 model exists (structure NOT ASSESSED; folding one would send the sequence off-machine).
Measured: no strict Walker A or B in the central third (relative position 0.3-0.6) of either OWW Oblin-1 or any of the 6 hsObl comparators; controls found (Ras GAGGVGKS, RecA GPESSGKT). One relaxed Walker A hit in OWW-2 (GYRDKGTT at 161, outside the central third, null P about 0.02). OWW-1 model: no channel at probe radius 4, 5 or 6 A (all atoms or pLDDT>=50), no groove meeting the registered rule (its one big cluster is 92 x 47 A).
Registered verdict INCONCLUSIVE because my channel positive controls failed at the registered r0 = 5.0 (7AHL found only at 4.0; 1PLQ is a single monomer in its file: my control-selection error). Additive amendment A4-1, written into the plan BEFORE the 2POL run: 2POL ring control, channel read at 4.0 (7AHL, 2POL positive, Ras negative) -> amended verdict NEGATIVE. I had seen the OWW-1 numbers before amending (stated).
Reported beyond the registration: 3 of 6 other Oblin-1 clusters (hsObl c3, o13, o) have a groove-rule hit lined by the central third; o13 and o18 have channels at 4 A with zero central lining. A groove is not a channel; the groove test is validated by one positive and one negative only.
Doc: OBLIN_CHANNEL_CLOSURE.md (generated, checker-verified). Checker 172/172.

---
## 2026-11-28 A3 (XR8) bench pre-registration -- CLOSED  [commit edead259; registration 71026dda, amendments c3bc3c69]
Registered: EXCLUDES/CANNOT criterion (5% best-threshold misclassification), hypotheses for M1 (5), M3 (5 s_b x 3 speeds + 2 confounds), M4 (4 speeds + bimodal), K1 (white / white+drift / white+50 Hz; both readings carried), predictions.
Measured (BENCH_PREDICTIONS.md, generated, checker-verified): M1 at 60 s separates every hypothesis pair (n sd 0.01-0.03) but cannot attribute an additive constant (V^2 + const is one family; curvature 0.26-0.42 vs 0.00 for a power law); the registered 2 s control FAILED (3 of 10 inside) because the pipeline's fitted n depends on record length (2.41 / 2.17 / 1.97 / 1.90 at 2 / 6 / 20 / 60 s). M3: s_b biased low 10-26% at 1e4 b/s, true 0.15 reads 0.111 at 1e4 and 0.066 at 1e5; REOPEN needs true s_b above about 0.13 and v <= 1e4. M4: saturates at 3.76e5 for a true 1e6 (19 of 100 events); reads 1.7x (s_b 0.10) to 4x (s_b 0.15) too fast at 1e4 because high contrast fragments events. fit_levels.find_events fails when events fill over half the record (NO ESTIMATE at 1e3 b/s with synth.py's 20 ms gap; gone at 200 ms: A3-2). Joint reading (s_b est, bases/s est) classifies LOW/MID/HIGH 93% (CV). K1: per-frame sd cannot separate Ka_2 / white+drift / white+50 Hz (misclass 0.24); Allan deviation separates all; at an ASSUMED 1 nm per base the 3 nm threshold excludes all 7 idealised cells and the A2 box (even 1.5 nm excludes all 7); thermal bead noise: 1.4 s per fork position at 15 pN / 1 um, 21 s at 3.8 pN. Prediction misses: M1 H1c/H1d/H1e separability; the median-baseline failure; M4 over-reading; the record-length bias. Checker 183/183.

---
## 2026-11-29 A1 (XR7) protein path end to end -- CLOSED (gate PASS; KILL did not fire)  [commit 477fd3c1; registration 2ee78f20, A1-1 cc2f6e8e]
Registered: amp {0.0023, 0.015, 0.020, 0.030} x s_b {0.0833, 0.1118, 0.1500} x motor_ont / motor_live_spec / unbraked (0.0023 and 0.030) x coverage {1, 5, 20, 50}, 256 cells per row; row passes iff mean >= 0.90 AND >= 6/8 draws; gate PASS / CONDITIONAL / KILL at amp 0.0023; KILL wording registered; verification on OWW-2; bilayer overlay; accuracy per dollar.
Measured (PROTEIN_PATH_A1.md, 254 rows): gate PASS: amp 0.0023 + a motor clears 0.90 at every s_b already at c=1 (0.926/0.941/0.953 live spec; c=20 0.978/0.983/0.985). 0.015 passes at s_b >= 0.1118 (ont c=20; live c=5 at 0.15), 0.020 only at 0.1500 (c=20), 0.030 never. Amplifier gain 0.030 -> 0.0023 at c=20: +0.52 / +0.42 / +0.24 for $5,154 (about $990 / $1,230 / $2,160 per +0.1; pore, bilayer, motor unpriced). Unbraked control passes too at 0.0023 (0.919 at c=20, s_b 0.0833): my < 0.75 prediction was WRONG (free model cannot skip: upper bound). Accuracy falls from c=20 to c=50 in every row (not predicted as universal). Bilayer lifetime is not binding (pass at c=1). Verification on the protein path: NO row passes (N1 EER 0.06-0.20 even with a_pos 0.99; N2/N3 near 0; a_neg(N3) rises 0.51 -> 0.83 with coverage): my P 0.7 pass prediction WRONG.
Premise error A1-1 (mine, found from bit-identical skip variants): braked motion has no slips/hops, so the registered "slip-and-hopping" rows ran without any; ratchet rows added (slips cost 0.018-0.028 single-read; passing rows still pass from c=5).
The central question: NOT answered negatively; in the model a purchased 0.0023 front end plus a motor opens single-base de novo on a protein pore across the assumed bracket. Conditional on ASSUMED pore numbers, no bench data, and unpriced pore/bilayer/motor. Settled list untouched (SiN de novo, obelisk-as-hardware).

## 2026-11-29 A6 (XR10) SiN-BARCODE verification simulated -- CLOSED (no gate)  [commit 477fd3c1; registration 97ecf5c5]
Measured: a_pos at c=20 0.990 (HIGH end) / 0.338 (LOW) reproduce the Tier 2 endpoints. HIGH end EER N1/N2/N3 0.075/0.000/0.029, so no row passes; LOW end at chance. a_neg(N3) rises with coverage 0.15 -> 0.79. Predictions wrong: HIGH end pass (0.65); a_neg(N3) 0.35-0.60. X2 stays CONDITIONALLY COMPARABLE.
## 2026-11-29 A7 (XR11) ADS1256 filter proxy -- CLOSED, gate ACCEPTABLE  [commit 477fd3c1; registration 97ecf5c5]
Measured: lowering f_sample to 12,212 Hz and 9,614 Hz does not cost accuracy in any protein row (deltas +0.0002 to +0.022); SiN verification N1 EER 0.075 -> 0.071 / 0.054. PROXY (hard Nyquist, not sinc). Prediction of a cost at 9,614 Hz in some row (0.4): wrong. Docs: SIN_VERIFICATION_AND_DAQ_FILTER.md. Checker 201/201.

---
## 2026-11-29 A8 (XR12) why N1 fails -- CLOSED (no gate)  [commit 9016bc51; registration 24f57be8]
Registered: N1 negatives binned by |d|; near-shift effect iff EER at |d| >= 120 <= 0.05 in both configurations; predicted near-shift effect (P 0.7).
Measured (480 trials, c=20): protein (amp 0.0023, s_b 0.15) EER by bin [10,30) 0.55, [30,60) 0.53, [60,120) 0.22, [120,250) 0.000, [250,506] 0.000; SiN HIGH end 0.55, 0.35, 0.11, 0.000, 0.000. Verdict NEAR-SHIFT EFFECT: the A1/A6 N1 failure is the statistic's resolution for claims that overlap the 120-base target (shift < 120), not the amplifier, motor or s_b. Registered N1 definition and the A1/A6 fails unchanged. Prediction misses: EER in [10,30) and [30,60) higher than predicted. Checker 205/205.
Note on the queue: the brief's "section R" was absent; A6, A7 and A8 came from open items in the record. No further open items that fit the settled-list rules remain: K1's two readings cannot be resolved from files; the refolding-aware unzip model and any SiN de novo variant are on the settled list.

---
## 2026-12-02 C1 Step 1 (XR13) is the A8 separation at |d| >= 120 a property of the signal? -- CLOSED: PROPERTY OF THE SIGNAL (C1 not void)  [registration 1be3f04d; work commit see below]
Command: `python -m src.xr.c1_step1` (reads results/xr/a8_n1.json, a1/vf_*_c20.json, a67_summary.json; writes results/xr/c1_step1.json).
Raw output: protein (amp 0.0023, s_b 0.15, live spec, c=20): N2 a_neg 0.564, far bins deviate from it by 0.050 and 0.002, EER(|d|>=120) 0.0; SiN HIGH (s_b 0.0266): N2 a_neg 0.571, deviations 0.059 and 0.010, EER 0.0; both rules (i) within 0.10 of N2 and (ii) EER <= 0.05 hold -> VERDICT PROPERTY OF THE SIGNAL.
What the profile says beyond the rule (reported, not hidden): a_neg tracks the geometric overlap of the 200-base fragment with the 120-base target (overlap 0.46 at |d| = 100 -> a_neg 0.79/0.80; 0.29 at 120 -> 0.62/0.66; 0.16 at 140 -> 0.64/0.54; zero overlap from 200). So "120" is not a discovered constant: it is where the claimed window stops overlapping the read, set by the 120-base target and the fragment geometry (and it would move with either). In the tweezer model the window is 150, so the boundary there is 150. The separation is also conditional on the operating point: it exists only at the HIGH ends (protein s_b 0.15 at amp 0.0023; SiN s_b 0.0266), where a_pos is 0.99; the SiN LOW end sits at chance (A6).
Prediction vs outcome: PROPERTY OF THE SIGNAL (P 0.8): right; transition between |d| = 60 and 130 (P 0.7): the 10-base-bin first-within-0.10-of-N2 is |d| = 120 in both: right.
Consequence: C1 proceeds to Step 2 on the A2 tweezer channel (the A8 evidence is nanopore-only and does not transfer).
