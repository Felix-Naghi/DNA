# HANDOFF -- orient from this file

_Regenerated 2026-12-02 17:30:28 after every queue item, from results/s13/raw/*.json. Under 150 lines by construction._

**Standing rule (Q66d).** Agents orient from HANDOFF.md. Never read report13.md or findings13.jsonl to orient -- report13.md is ~330 kB and findings13.jsonl ~540 kB, both append-only. Pull specific rows with `grep`/`jq` by id; never `cat` a findings file.

## 0. Act on this -- build/

**`build/` IS THE OPERATIONAL OUTPUT. Open it before the report.**

* `build/BOM.md` -- what to buy. **The $455 EXCLUDES the amplifier and DAQ, which are NOT owned; honest two-path totals: `build/BOM_Y0.md`.** ($3610 deferred behind named gates) 
* `build/BENCH_PROTOCOL.md` -- chip screen, M2, M1, M3, M4, each with pass/fail 
* `build/analysis/` -- 10 fitters that ingest raw traces; 1.0 of them recover their own ground truth from synthetic data. Run: `python build/analysis/run_all.py <dir>`
* `build/DECISION_TREE.md` -- what each outcome selects, and the kill 

## 1. Headline

**0.7148 +- 0.0085** per-base de-novo accuracy -- the BEST solid-state point measured anywhere in this session, at coverage 20, s_b 0.0266.

- Provenance: Q54C over Q49C/Q50A/Q52A/Q54A, at the BENCH-MEASURED solid-state s_b bracket [0.0141, 0.0266] (Q49B, EXTERNAL EVIDENCE), blockade 0.25 MEASURED (Lee 2014).
- Against the 0.90 gate: **FAILS**. 0 of 63 scanned rows clear, 0 are unresolved, 0 have any single level-map draw clearing.
- Interval is sem over 8 level-map draws; the session's combined sd over pool/seed/draw/corpus is 0.00723.

## 2. The live claim

The cheap $20 arm at N = 3 re-reads: **0.8974 +- 0.0014**, blockade 0.25 MEASURED, 96 reads, 8 level-map draws x 8 pools.

- Its pre-registered `ge 0.90` gate is **FAILED**; -0.4 combined sd from the gate, i.e. UNRESOLVED on the +-2 sem rule, 2/8 draws clearing.
- It is measured at L_eff 1.36 nm (CHOSEN) and an x3 s_b boost. Q54 re-measured the same class at the MEASURED 2.4 nm and the measured s_b bracket; that is the headline above. **The live claim is superseded as a device claim and is retained only as the number the project last advertised.**

## 3. The three walls

| wall | what it is | status | the number |
|---|---|---|---|
| W1 | s_b (level contrast) | **BINDS** | gap 5.77x solid-state vs protein; a 1-base head buys 2.65x (46% of it); NET of the thin-membrane 1/f cost the head buys only 1.67x, i.e. 29% (Q67A) |
| W2 | motion (translocation speed) | **BINDS** | 1.0-4.7 decades to close; the neat-liquid gradient claims 3.0, but under the series cap 1/(1-f) that needs 90% of the path viscous |
| W3 | amplifier (front-end noise) | **BUYABLE** | a 0.020 pA/rtHz front end is the ONLY configuration in session 13 where depth helps; it moves the protein path to [0.6218, 0.9117] |

## 4. Blocking

- **2D path:** ELECTROCHEMICAL PORE FORMATION IN MONOLAYER MoS2 IS UNVERIFIED. CBD -- the process this entire project was built around -- does not transfer to a monolayer (Q64B). Its replacement needs no new equipment, which is why the verdict is GARAGE rather than WET LAB, but this report has REASONED it from the
- **Protein path:** the ENZYME MOTOR. Q55D measured that free coverage does not substitute for it: depth cannot recover bases that were never sampled, and without a motor an unretarded transit samples almost none of them. An enzyme means ex
- **Joint region (Q67B):** NON-EMPTY (conditionally, and not for a monolayer)
- **Decision (Q69D):** SiN-BARCODE [Q69D 'Path C'] -- SiN coarse tasks and designed barcodes

## 5. Queue position

- Manifest 279 items: **274 done**, 2 blocked, 3 not done.
- Running now: none.
- Next up: Q71D, Q71E, Q71F.
- Blocked: Q71C, Q73C.
- Driver reported CLEAN DRAIN at 2026-11-21 13:18:11.

## 6. The single next decision

**BUILD SiN-BARCODE [Q69D 'Path C'] -- the $335 SiN rig, sold as a designed-barcode reader and coarse-task instrument, not as a sequencer.**

**Buy:** nothing new for the decision. $120 of oligos for the first measurement (one poly-dA 40-mer, one defined mixed 40-mer). The rig, the chips, the salt and the electrodes are already counted in the $335. Do NOT buy the $2500 front end, the MoS2 film or the ionic liquid until the first measurement is back.

**Measure first, in this order, one session:**
1. Open-pore conductance and its linearity in V (25-200 mV). Rejects a bad chip in ten minutes. PASS: G within 10% of the L_eff = 2.4 nm prediction, linear in V, stable between records.
2. Noise PSD vs bias, 8 points x 2 polarities x 60 s, plus a sealed-chip control at every bias. Fit S_I ~ V^n. n = 2 confirms the ledger; n = 0 means every accuracy curve needs re-measuring.
3. **Blocked-level histogram**, poly-dA control FIRST, then the mixed template. 100 single-file events. This is the measurement -- it settles s_b and the blockade together.
4. **Dwell histogram from the same events.** Free. It settles the translocation speed, which spans five decades and is the wall with the largest uncertainty.

**What means STOP:** a dwell histogram at 1e5 bases/s or faster with no accessible brake -- the card sees 0.16 samples per base and the measured accuracy there is 0.171, its own control. Also stop if the open-pore current drifts upward between records (pore growth): nothing measured that day is trustworthy.

**What means REOPEN everything:** s_b >= 0.10 on a pore you made. 3.8x the highest bench-measured solid-state endpoint. It overturns the de-novo kill in one afternoon and it is the only result on any of these lists that can.

**What the device is good for, by tier:**
- Tier 1 (works now, measured): presence/absence and coarse discrimination; designed-barcode reading at 4 distinguishable tags, vote accuracy 1.0000 at coverage 20.
- Tier 2 (works with a reference): reference-guided consensus 0.9882 at coverage 20. You must already know what you are looking at.
- Tier 3 (does NOT work): de-novo base resolution. Best solid-state point measured anywhere this session is 0.7148 +- 0.0085 against a 0.90 gate, at the bench-measured s_b bracket. Do not sell this tier.

## 7. Session 13, eleventh brief (Q70-Q74)

* **Q70A the w surface:** NO -- the gain stops at or before w = 3 in the majority of series. Best point 0.9860677083333333 at w 7, s_b 0.15, coverage 20 (protein_2D).
* **Q70B the SiN re-kill:** SOLID-STATE DE NOVO STAYS DEAD. The kill was first computed at w = 4 (CHOSEN head), re-run by Q54A at the MEASURED w = 7, and re-run here at the Q70A optimum. Best 0.6299479166666666.
* **Q70D what binds:** degeneracy saturation (the effective window closes at w = 5; past it the head is longer but no more informative) (context stops paying at w = 5).
* **Q70E the structural fix:** the contrast term is now DERIVED from the position-weight profile, not assumed. The assumed sqrt term over-penalises a wide head; both arms are reported and never summed.
* **Q70F the 2D inversion fault:** corrected; the Q67B w = 3 survivor SURVIVES the correction.
* **Q72 the product:** 0.796875 worst-case identification at coverage 50; {'0.001': 0, '0.0001': 0, '1e-06': 0} tags.
* **Q73E P(useful device):** de novo 0.0008, barcode 0.575, over 5000 ledger draws.

## 8. Session 13, twelfth brief (Q75-Q76)

* **Q75C THE GATE (whether to solder): NO HOME-BUILDABLE FRONT END REACHES 0.90.** No i_white >= 0.03 pA/rtHz reaches 0.90 on either class at any N <= 10. 120 rows scanned, 0 met the 6-of-8 draw rule; best ignoring that rule 0.756. KILL CONDITION FIRED: build the front end to REPLACE ASSUMED ROWS WITH MEASUREMENTS, not as a de-novo route.
* **Q75A solid-state is INERT in the front end.** The whole 8x amplifier sweep (0.120 -> 0.015) spans 0.0165 = 2.3 combined sd; 0 of 84 rows clear 0.90. The pore's OWN thermal noise floors i_white at ~0.023 pA/rtHz, so soldering cannot go below it. This class binds on s_b, not the amp.
* **Q75B protein is steep, and the threshold is BELOW BOM line 14's spec.** At the bracket top 0.020 pA/rtHz is UNRESOLVED even at N=10 (0.9076, 7/8 draws); 0.015 clears (N=3 0.9066 7/8, N=5 0.9305 8/8, N=10 0.9533 8/8). HARNESS CHECK: section 40b replicated EXACTLY, delta 0.0000 at all four overlapping amps.
* **Q75D BOM line 14 ($2500): KEEP line 14 DEFERRED** on the registered max-over-classes metric (0.2079 = 28.8 combined sd). BUT IT SPLITS BY CLASS: protein 28.8 sd vs solid-state 0.7 sd. **On SiN-BARCODE [Q69D 'Path C'] (SiN, the chosen build) line 14 buys under one combined sd -- i.e. nothing.** It is only a real purchase if the protein path is revived.
* **Q76 CLOSED WITHOUT COMPUTE; C3 is DEAD.** Q34D already measured cross-molecule 5x minus per-molecule N=5 at -0.0017 +- 0.0018 and PASSED its `ge -0.01` gate, which took rolling circle, recapture and shuttling OUT of the BOM: N=5 is delivered by SAMPLE DEPTH. A topological stopper's best case is a TIE with something already free. No 0.90 gate was registered -- the item was not run. Separately, C2 misread Q27E, whose common-mode penalty is 0.0055 (0.76 combined sd) with N=5 HIGHER at common-mode sd 0.05 than at 0.0. The obelisk survives ONLY as the Tier 2 reference target; the $455 BUY NOW list is unchanged.
* **Q77 OPENED, NOT REGISTERED** (`Q77_BRIEF.md`): can an anchored molecule be SCANNED or only held? W2 motion, measures POSITION not passes. Its gate is a proposal and is deliberately not yet in prereg13.jsonl.

## 9. Obelisk x Reader (2026-11-28; read from results/xr/headlines.json)

* Plan + premise ledger: `PLAN_xreader.md` (P1-P15, amendments dated), rows XR0/XR1/XR2A/XR2B/XR2BM/XR3/XR4/XR5/Y0 in prereg13.jsonl; synthesis `HANDOFF_COMBINED.md` s7; decision package `DECISION_PACKAGE_instrument.md`. Checker: 236 checks, `python -m src.xr.xr_check`.
* **Order, not GC (model statement):** DC-blind verification AUC 0.8899 vs count-only 0.5029 (chance 0.5), OWW-2; OWW-1 0.887. Idealised read model (no slip, no hopping), so an UPPER BOUND. **REALISTIC (X1, slip 0.01/base + hop 1.0 base, CHOSEN/ASSUMED, warp-aware decoder): DC-blind 0.8227 (OWW-1 0.8284) vs count-only 0.5007.**
* **Task 1 Q1 (verification) PARTIAL** at the registered operating point (w=5, sigma=1.0, e=0.1, CHOSEN): OWW-2 EER 0.1978 (UPPER BOUND) vs gate 0.05; REALISTIC with slip+hopping EER 0.2605 (warp-aware) / 0.269 (mismatched). Passes in 7/24 cells at the upper bound [w, sigma, e]: [[1, 0.5, 0.0], [1, 0.5, 0.1], [1, 1.0, 0.0], [1, 1.0, 0.1], [3, 0.5, 0.0], [3, 0.5, 0.1], [5, 0.5, 0.0]].
* **X1 (XR3): SURVIVES, narrowly.** At the REALISTIC POINT (slip 0.01/base, hop sd 1.0 base; CHOSEN, ASSUMED) the warp-aware decoder clears EER<=0.05 in 2/24 cells [[3, 0.5, 0.0], [5, 0.5, 0.0]] (mismatched: [[3, 0.5, 0.0]]); all need sigma=0.5 and e=0. Tolerance and caveats in HANDOFF_COMBINED s7.
* **X2 (XR4) CONDITIONALLY COMPARABLE.** FORK-TWEEZER at the X1 realistic channel needs K*=8 re-reads at the operating cell (K* by cell {'5|1.0|0.1': 8, '3|0.5|0.0': 1, '5|0.5|0.0': 1, '3|0.5|0.1': 2, '5|0.5|0.1': 2}); SiN-BARCODE verifies iff its Tier 2 accuracy at coverage 20 exceeds a*={'chance': 0.387, '0.35': 0.482, '0.50': 0.633} (negatives at chance / 0.35 / 0.50 agreement), and the Tier 2 figure 0.9882 is only the HIGH end of [0.2776, 0.9882]. No point comparison exists; neither line is shown better.
* **X3 (XR5) SOURCEABLE (price ASSUMED)**, protein-class only. Used Axopatch 200B d_edge 0.00225 pA/rtHz (6.7x under 0.015, vendor spec, open circuit); no price readable, all prices ASSUMED. Does not reopen SiN de novo (amplifier inert, Q75A).
* **Y0 (BOM re-price, premise P15: no amplifier, no DAQ owned):** BOM-SiN $703 [604-878], BOM-PROTEIN $5,857 [4,850-7,233], delta $5,154 (amplifier + DAQ side only). MEASURED share 5% / 66%. `build/BOM_Y0.md`.
* Q2 (OWW-2, op point): P(err<=25) 0.1655 DC-blind vs chance 0.0504. Q3: 192-way top-1 0.204 vs chance 0.0052; analytic pairwise rows e=0 only (A1-2).
* **Task 2a: DEAD (single-hairpin geometry).** Circular MFE folds (md.circ=1, Turner 2004) are BRANCHED: OWW-2 4 multiloops / 9 hairpin loops, OWW-1 3 / 15. Total 485.0 kT (OWW-2), 444.4 kT (OWW-1) at 37 C.
* **Task 2b-main-axis (XR2BM): KILL.** OWW-2 0.024 of fork positions under the RECONSTRUCTED 3 kT ceiling (gate 0.60); mean balance force 3.83 pN (RECONSTRUCTED operating point 15 pN). FORK-TWEEZER x obelisk-rod unzipping closed under the zipper model.
* **A2 (XR6) KILL: the X1 survival is a parameter artifact of the hand-picked grid.** 4000 Latin-hypercube draws over the same box: P(survive EER<=0.05 on N1-N3) = 0.0302 (Wilson 0.025-0.036) vs ROBUST >= 0.25 / KILL < 0.10. Driven by sigma (rho 0.845), then w and hop; slip and decoder slip-tracking barely matter. Conditional: a WIDE CHOSEN prior reaching sigma 0.1 gives P = 0.315. `results/xr/a2_summary.json`.
* **A3 bench pre-registration (XR8) DELIVERED:** `BENCH_PREDICTIONS.md`. M3 and M4 contaminate each other (a high-contrast pore reads 4x too fast in M4; the REOPEN s_b verdict needs a true s_b above ~0.13 at <= 1e4 b/s), M1's fitted n depends on record length (2.4 at 2 s, 1.9 at 60 s), K1 per-frame sd cannot separate white from white + drift; both K1 readings carried.
* **A4 OBLIN-CHANNEL (XR9):** registered verdict INCONCLUSIVE (my channel controls failed as registered), amended A4-1 verdict NEGATIVE; no strict Walker A/B in the central third of either OWW Oblin-1, no channel or groove in the OWW-1 model; OWW-2 structure NOT ASSESSED; `oblin1_af.pdb` is not an OWW Oblin-1. `OBLIN_CHANNEL_CLOSURE.md`.
* **A5:** `OBELISK_RESULTS_FOR_REPO.md` (for you to move; nothing written in the obelisk repo).
* **A1 (XR7) protein path: gate PASS (KILL did not fire), AMENDED by C2 (XR14).** In the model, amp 0.0023 (purchased Axopatch-class) + a retarding mechanism delivering <= 10000 b/s at 16 kS/s (>= 1.6 samples/base) clears 0.90 at every s_b in [0.0833, 0.1500] (at coverage 1 at the slow end); 0.030 (built) never; 0.015/0.020 only at the upper s_b. **The 'unbraked control also passes' statement is WITHDRAWN (C2):** that arm was a free-dwell transit at 1e4 b/s, the slowest point of the project's own unbraked range; at 1e5 b/s (0.16 samples/base) it reaches {'1': 0.265, '20': 0.166, '50': 0.036, '5': 0.283} by coverage 1/5/20/50 against the 0.90 gate, and a braked arm fails at 3e4 b/s too: a velocity requirement, Q55D's motor conclusion restored. Verification on this path fails on shifted claims (A8: a near-shift effect). Premise error A1-1: braked motion has no slips (ratchet rows added). `PROTEIN_PATH_A1.md`. Pore, bilayer and motor are unpriced and all protein numbers ASSUMED.
* **A6/A7:** SiN verification simulated (no row passes; N1 fails; measured a_neg rises with coverage); ADS1256 filter proxy ACCEPTABLE. `SIN_VERIFICATION_AND_DAQ_FILTER.md`.
* **A8 (XR12):** the N1 verification failure is a near-shift effect (EER 0.000 for shifts >= 120 bases in both configurations, 0.1-0.55 below); C1 Step 1 shows the boundary is the 120-base target / 200-base fragment geometry and exists only at the HIGH operating ends. `results/xr/a8_n1.json`.
* **C1 (XR13 / C1-1 = XR13A) coarse detection (presence + +-120-base placement of a known circular RNA; NOT sequencing): KILL.** On the A2 tweezer-channel prior the registered detector cleared 0 of 2000 draws (a detector defect, shown by a noiseless control); the amended detector (control DR 1.0) gives P(gate cleared) = 0.002 over 2000 paired draws (Wilson [0.0008, 0.0051]; WIDE 0.078, TIGHT 0.0) against a registered KILL below 0.25. See OBELISK_X_READER.md s1/s3 for the consequence executed. Not tested on the SiN rig.
* **C2 (XR14):** A1's unbraked pass does not survive 1e5 b/s (verdict: A1's UNBRAKED pass does NOT survive at 1e5 b/s); the braked pass tolerates up to 10000 b/s (1.6 samples/base at 16 kS/s) and fails at 3e4. The KILL clause (no braked velocity passes) did not fire.
* **Part B (build/):** SiN rig designed, not built: `cad/FLOWCELL.md` (NT005X is a 30 nm membrane, not the 5 nm class), `frontend/FRONTEND.md` (predicted i_white below 1 pA/rtHz, above 0.030; bandwidth caveat), `firmware/` + `DECODER.md` (simulated ADC only; design-point recovery {'recall': 1.0, 'call_rate': 0.631, 'acc_called': 0.95, 'recovery': 0.6}), `ASSEMBLY_AND_CALIBRATION.md`, `render/`, `ORDER_SHEET.md` (total $903.47, mostly ASSUMED prices). Nothing ordered, nothing built.

---

Sections in report13.md, for when a specific number is needed: (51) joint-region verdict, (52) bench protocol + EVI, (53) MoS2 sourcing, (54) the four-way decision, (55) the w inversion and the SiN re-kill, (56) the neural decoder, (57) the barcode product, (58) ceilings and P(useful device), (59) the build package.
