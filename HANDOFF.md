# HANDOFF -- orient from this file

_Regenerated 2026-08-01 12:07:31 after every queue item, from results/s13/raw/*.json. Under 150 lines by construction._

**Standing rule (Q66d).** Agents orient from HANDOFF.md. Never read report13.md or findings13.jsonl to orient -- report13.md is ~330 kB and findings13.jsonl ~540 kB, both append-only. Pull specific rows with `grep`/`jq` by id; never `cat` a findings file.

## 0. Act on this -- build/

**`build/` IS THE OPERATIONAL OUTPUT. Open it before the report.**

* `build/BOM.md` -- what to buy ($455 now; $3610 deferred behind named gates) 
* `build/BENCH_PROTOCOL.md` -- chip screen, M2, M1, M3, M4, each with pass/fail 
* `build/analysis/` -- 7 fitters that ingest raw traces; 1.0 of them recover their own ground truth from synthetic data. Run: `python build/analysis/run_all.py <dir>`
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
- **Decision (Q69D):** PATH C -- SiN coarse tasks and designed barcodes

## 5. Queue position

- Manifest 274 items: **269 done**, 2 blocked, 3 not done.
- Running now: none.
- Next up: Q71D, Q71E, Q71F.
- Blocked: Q71C, Q73C.
- Driver reported CLEAN DRAIN at 2026-08-01 12:07:27.

## 6. The single next decision

**BUILD PATH C -- the $335 SiN rig, sold as a designed-barcode reader and coarse-task instrument, not as a sequencer.**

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

---

Sections in report13.md, for when a specific number is needed: (51) joint-region verdict, (52) bench protocol + EVI, (53) MoS2 sourcing, (54) the four-way decision, (55) the w inversion and the SiN re-kill, (56) the neural decoder, (57) the barcode product, (58) ceilings and P(useful device), (59) the build package.
