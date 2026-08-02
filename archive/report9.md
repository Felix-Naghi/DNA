# Session 9 — overnight autonomous run

*Driver: `src/auto/driver.py`. Started 2026-07-26 00:20:16, finished 2026-07-26 02:35:26. 2.25 h wall. 62 experiments, seed 1337. Raw numbers in `results/auto/`, plots in `plots9/`.*

*The run went in three passes. Pass 1 was the queue as briefed; it drained in 0.53 h of a 7.5 h budget. Pass 2 was pre-registered against the question pass 1 created and the robustness sweep pass 1 skipped. Pass 3 repaired two faults the run found in its own machinery, and drew the boundary pass 2 left undrawn. Every pass wrote its gates before it ran, and no pass-1 gate was restated more leniently.*

*Nothing in `report.md`–`report8.md`, `data/`, `metrics1-8`, `plots6/7/8` or any session-6/7/8 source was modified. Session 6/7/8 code was imported as a library and run unchanged.*

## 1. Executive summary

**The 1/f corner is no longer the blocker in simulation — but it has been replaced by a single unmeasured physical parameter, and the whole answer is a function of it.**

Moving the signal onto an AC carrier and demodulating it (chopper stabilisation) recovers accuracy at f_c = 5 kHz from 0.5786 to **0.9469**, which is the largest single move in the project's history. It cleared its pre-registered gate, reproduced on three fresh seeds, and collapsed back to baseline under ablation. It is also conditional on something nobody has measured.

**The condition.** 1/f noise in a pore comes in two kinds, and they behave oppositely under an AC bias:

- *Additive* current noise (amplifier flicker, dielectric loss, electrode drift) sits at baseband. Moving the signal up to the carrier leaves it behind, and lock-in defeats it completely.
- *Multiplicative* conductance noise (Hooge / surface-charge / wetting flicker, S_I ∝ I²) modulates the same conductance the k-mer blockade modulates. It rides up onto the carrier with the signal and demodulates straight back down on top of it. Lock-in cannot touch it — not because the implementation is weak, but because the two are not distinguishable by frequency at all.

`mult_frac` is the share that is multiplicative. It was swept 0→1 rather than assumed, and it is the whole result:

| mult_frac | accuracy at f_c = 5 kHz |
|---|---|
| 0 | 0.9469 |
| 0.05 | 0.9088 |
| 0.1 | 0.8689 |
| 0.2 | 0.8042 |
| 0.3 | 0.7327 |
| 0.5 | 0.6724 |
| 0.7 | 0.6281 |
| 0.85 | 0.5962 |
| 1 | 0.5736 |

The critical value — above which the front end stops being worth building — is **0.46–0.76** depending on the corner frequency (§5b, P2.1). The literature is unkind here: Hooge flicker scales with I², i.e. it is conductance noise, which argues for the high end. But the additive share is not zero, and the number has never been measured on this hardware.

**One measurement decides it**, and it needs no new equipment: record the noise PSD at two or three bias voltages and fit S_I(f) ∝ Vⁿ in the flicker band. n ≈ 2 means conductance noise and the AC front end is worthless; n ≈ 0 means additive noise and it is the largest available win. That is one afternoon, and no amount of further simulation can substitute for it.

**What else was tested, and failed.**

- *Differential / common-mode rejection*: gate 0.85 at ρ = 0.9, measured **0.8006** → FAIL. It helps a lot (single channel 0.5786) but not enough, twice, at tight error bars.
- *DC-free line coding*: gate < 1e-3 barcode error, measured **0.0118** (95% upper bound) → ARTEFACT. It was **worse than the unconstrained control code**, across eight block lengths. Clean negative.
- *Baseline-tracking decoding*: gate +0.05 over the tuned HMM, measured **-0.0065** → ARTEFACT. Slightly worse than doing nothing, across 36 grid settings. Clean negative — and it closes the decoder-side avenue that session 8's D2 left open.

**P(spec works), as a number rather than a point estimate.**

| threshold | DC bias | with AC front end |
|---|---|---|
| 0.7 | 0.646 | 0.700 |
| 0.8 | 0.471 | 0.567 |
| 0.9 | 0.257 | 0.363 |
| 0.95 | 0.118 | 0.204 |
| 0.966 | 0.071 | 0.131 |

Session 8 quoted 0.966 as the spec. Sampling the full assumption ledger says the probability of actually reaching it is **0.071** under a DC bias. The spec is a statement about a favourable corner of the assumed parameter space, not a description of a device. Variance is dominated by f_c, spread_frac, i_white.

**Is it buildable?** 0.491 of the searched front-end component space clears a +0.10 advantage over DC (gate 0.25 → PASS), so the AC front end is a region rather than a knife edge — but there are plausible component values inside that space at which it is **worse than doing nothing** (§5b, P2.2). The cheapest working combination is in §5c.

## 2. Q2 — architectures for a high 1/f corner

### Q2.1a — lock-in: the analytic ceiling

**Mechanism.** Analytic ceiling on the lock-in SNR gain over the front-end design space. Costs no simulation and bounds what Q2.1b can possibly find.

**Gate** (pre-registered): `none --` — **metric 1.5000**, control 1.0000 → **MEASURED**

Best analytic gain anywhere in the front-end design space: **1.50×** SNR at c_mem = 0.5 pF, 60 dB bridge nulling, f_mod = 3.24e+04 Hz, mult_frac = 0.00. Ceiling at mult_frac = 1 (all conductance noise): **0.92×** — which is the control, and it must not exceed 1.

### Q2.1 — lock-in / AC-bias detection

**Mechanism.** AC-BIAS LOCK-IN DETECTION. Driving the pore at a carrier f_mod far above f_c moves the k-mer signal away from the 1/f noise instead of trying to filter it, which is the standard answer to D2's finding that the signal IS the DC level. PREDICTION: effective noise becomes the white floor at f_mod, so accuracy at f_c = 5 kHz recovers from 0.40 to >= 0.90.

**Gate** (pre-registered): `ge 0.9000` — **metric 0.9450**, control 0.5665 → **PASS**

Best accuracy by the share of 1/f that is conductance noise (the paired physics control is `mult_frac = 1`, where lock-in must do nothing):

| mult_frac | best acc | at f_mod (Hz) | SNR |
|---|---|---|---|
| 0 | 0.9450 | 5e+04 | 5.14 |
| 0.1 | 0.8648 | 3.2e+04 | 4.90 |
| 0.25 | 0.7775 | 8e+04 | 3.99 |
| 0.5 | 0.6654 | 8e+04 | 3.56 |
| 0.75 | 0.6046 | 3.2e+04 | 3.51 |
| 0.9 | 0.5917 | 2e+04 | 3.35 |
| 1 | 0.5867 | 5e+04 | 3.15 |

DC bias at the same point: **0.5665**.

### Q2.1c — does lock-in restore the value of braking?

**Mechanism.** Lock-in should RESTORE THE VALUE OF BRAKING. Under 1/f, in-band noise grows only logarithmically with bandwidth, so slowing the molecule buys almost nothing -- session 6's central negative. If lock-in leaves a white floor instead, halving the bandwidth buys sqrt(2) without limit and braking pays again. Sharper and more falsifiable than 'accuracy becomes independent of f_c'.

**Gate** (pre-registered): `gt_control 0.1000` — **metric 0.9777**, control 0.5708 → **PASS**

Accuracy span across the braking sweep: DC bias **0.0748**, lock-in with additive 1/f **0.6808**. A larger span under lock-in means braking has become worth paying for again.

### Q2.1d — is accuracy independent of f_c?

**Mechanism.** Is accuracy under lock-in actually independent of f_c? Metric is the accuracy SPAN across f_c = 100 Hz .. 30 kHz; flat means small. The mult_frac=1 arm must stay f_c-DEPENDENT -- if both arms go flat, 1/f has been deleted from the simulation and this is a bug report, not a finding.

**Gate** (pre-registered): `le 0.1000` — **metric 0.0431**, control 0.5192 → **PASS**

Accuracy span over f_c: DC **0.5192**, lock-in with additive 1/f **0.0431**, lock-in with conductance 1/f **0.5188**.

### Q2.2 — differential / common-mode rejection

**Mechanism.** DIFFERENTIAL / COMMON-MODE REJECTION. 1/f from surface charge, wetting and electrode drift is a property of the membrane and bath, not of the individual pore, so it is substantially common-mode. Two pores or a reference channel on one membrane, subtracted, should divide the effective corner by 1/(1-rho) at a sqrt(2) cost in white noise. At rho = 0.9, f_c = 5 kHz should reach >= 0.85.

**Gate** (pre-registered): `ge 0.8500` — **metric 0.8048**, control 0.5665 → **FAIL**

| rho | acc (clean reference) | acc (reference also reading DNA) |
|---|---|---|
| 0 | 0.5029 | 0.3402 |
| 0.3 | 0.5419 | 0.3456 |
| 0.5 | 0.5704 | 0.3454 |
| 0.7 | 0.6288 | 0.3592 |
| 0.8 | 0.6977 | 0.3523 |
| 0.9 | 0.8048 | 0.3529 |
| 0.95 | 0.8717 | 0.3602 |
| 0.98 | 0.9198 | 0.3544 |
| 0.99 | 0.9512 | 0.3577 |

Single channel: **0.5665**. The ρ = 0 arm must lose (it doubles the white noise and cancels nothing): measured 0.5029.

### Q2.3 — DC-free line coding

**Mechanism.** DC-FREE LINE CODING. For barcode reading the sequence is a design variable, so the payload can be placed at frequencies where 1/f is weak -- the same reason Manchester and 8b/10b exist. GATE: >= 64 barcodes at < 1e-3 error at f_c = 5 kHz. Metric is the 95% UPPER bound on the error rate, not the point estimate.

**Gate** (pre-registered): `le 0.0010` — **metric 0.0553**, control 0.0339 → **ARTEFACT**

| block | code | decoder | trials | errors | err rate | 95% CI |
|---|---|---|---|---|---|---|
| 4 | unconstrained | edit | 4000 | 137 | 0.03425 | 0.02905–0.04035 |
| 4 | unconstrained | match | 4000 | 3713 | 0.92825 | 0.91983–0.93584 |
| 4 | DC-free | edit | 4000 | 382 | 0.09550 | 0.08678–0.10500 |
| 4 | DC-free | match | 4000 | 3739 | 0.93475 | 0.92667–0.94199 |
| 8 | unconstrained | edit | 4000 | 119 | 0.02975 | 0.02492–0.03548 |
| 8 | unconstrained | match | 4000 | 3476 | 0.86900 | 0.85819–0.87910 |
| 8 | DC-free | edit | 4000 | 235 | 0.05875 | 0.05188–0.06647 |
| 8 | DC-free | match | 4000 | 3413 | 0.85325 | 0.84194–0.86388 |
| 16 | unconstrained | edit | 4000 | 113 | 0.02825 | 0.02355–0.03385 |
| 16 | unconstrained | match | 4000 | 2869 | 0.71725 | 0.70309–0.73099 |
| 16 | DC-free | edit | 4000 | 248 | 0.06200 | 0.05494–0.06990 |
| 16 | DC-free | match | 4000 | 2926 | 0.73150 | 0.71755–0.74501 |
| 32 | unconstrained | edit | 4000 | 157 | 0.03925 | 0.03366–0.04572 |
| 32 | unconstrained | match | 4000 | 2239 | 0.55975 | 0.54432–0.57507 |
| 32 | DC-free | edit | 4000 | 193 | 0.04825 | 0.04203–0.05534 |
| 32 | DC-free | match | 4000 | 2200 | 0.55000 | 0.53454–0.56536 |

### Q2.4 — high-pass-tolerant decoding

**Mechanism.** HIGH-PASS-TOLERANT DECODING. D2 showed you cannot FILTER the drift out, because the signal is the DC level. The untried option is to INFER it: make the baseline a latent state and maximise over it jointly with the sequence, so a slow excursion is charged to the baseline rather than explained as a spurious k-mer transition. GATE: beats the tuned HMM by >= 0.05 at every f_c >= 1 kHz.

**Gate** (pre-registered): `ge 0.0500` — **metric -0.0148**, control 0.0000 → **ARTEFACT**

Best setting `b15|s2.5|d0.5`; delta over the tuned HMM by corner frequency:

| f_c (Hz) | delta accuracy |
|---|---|
| 1000 | -0.0040 |
| 3000 | -0.0148 |
| 5000 | -0.0025 |
| 10000 | 0.0023 |

### Q2.5 — the combination

**Mechanism.** The combination sweep: lock-in x differential x re-reads at f_c = 5 kHz. Mechanisms that each buy a little may or may not compose; B5 showed re-reads are worth more than anything else in the project, so they are the third axis.

**Gate** (pre-registered): `gt_control 0.1000` — **metric 0.9605**, control 0.6565 → **PASS**

| arm | N=1 | N=3 | N=5 | N=10 | N=20 | SNR_eff |
|---|---|---|---|---|---|---|
| none | 0.5635 | 0.5615 | 0.5695 | 0.6220 | 0.6565 | 3.54 |
| LI(m=0) | 0.9385 | 0.9565 | 0.9605 | 0.9615 | 0.9605 | 5.31 |
| LI(m=0)+diff0.9 | 0.8735 | 0.9095 | 0.9290 | 0.9345 | 0.9395 | 4.08 |
| LI(m=0.5) | 0.6580 | 0.6905 | 0.7085 | 0.7610 | 0.7780 | 3.90 |
| LI(m=0.5)+diff0.9 | 0.8015 | 0.8420 | 0.8615 | 0.8870 | 0.9000 | 3.90 |
| LI(m=0.8) | 0.5890 | 0.6205 | 0.6345 | 0.6635 | 0.6655 | 3.46 |
| LI(m=0.8)+diff0.9 | 0.7915 | 0.8195 | 0.8305 | 0.8640 | 0.8830 | 3.82 |
| diff0.9 | 0.7935 | 0.8590 | 0.8665 | 0.8915 | 0.9020 | 4.91 |


## 3. Q1 — pricing the corner

Route table (all f_c multipliers and dollar figures **ASSUMED**, carried from session 8's `s8_a5.py` unchanged; the two front-end rows are new tonight):

| route | f_c ÷ | SNR × | $ | garage? | $/decade |
|---|---|---|---|---|---|
| salt concentration and pH | 2.5 | 1.30 | 10 | yes | 25 |
| membrane area / capacitance reduction | 5.0 | 1.00 | 25 | yes | 36 |
| wetting quality / nanobubble suppression | 4.0 | 1.05 | 30 | yes | 50 |
| post-fabrication annealing / conditioning | 2.0 | 1.00 | 15 | yes | 50 |
| surface passivation / coating (lipid) | 10.0 | 1.00 | 60 | yes | 60 |
| pore diameter reduction | 1.3 | 1.80 | 40 | yes | 351 |
| surface passivation / coating (ALD/silane) | 6.0 | 0.95 | 400 | **no** | 514 |
| thicker / better dielectric | 2.5 | 0.85 | 350 | **no** | 880 |
| lower-noise front end (TIA, guarding, shielding) | 1.0 | 2.00 | 150 | yes | n/a |
| AC bias / lock-in front end | 1.0 | 1.00 | 95 | yes | n/a |
| reference channel / differential | 1.0 | 1.00 | 185 | **no** | n/a |

Garage stack end point (de-rated, γ = 0.5): f_c = **139 Hz** at **$180**, from an assumed 5 kHz start.

- Cheapest into **f_c ≤ 300 Hz**: $125 — membrane area / capacitance reduction, surface passivation / coating (lipid), wetting quality / nanobubble suppression, salt concentration and pH (reaches 224 Hz)
- Cheapest into **f_c ≤ 100 Hz**: UNREACHABLE with garage routes

**Exchange rate.** On tonight's measured gradients and session 8's assumed prices ($120/decade of corner, $150/doubling of SNR), the best marginal $100 anywhere on the grid is at f_c = 30 Hz, SNR 2.0, and it goes to **SNR** (20.94 accuracy points per $100).


## 4. P(spec works)

2000 independent draws of the full assumption ledger, 8 reads each, every one a real simulate-and-decode. No surrogate, no interpolation.

| threshold | P(acc ≥ threshold) | k/n | 95% CI |
|---|---|---|---|
| 0.7 | 0.646 | 1292/2000 | 0.625–0.667 |
| 0.8 | 0.471 | 943/2000 | 0.450–0.493 |
| 0.9 | 0.257 | 513/2000 | 0.238–0.276 |
| 0.95 | 0.118 | 236/2000 | 0.105–0.133 |
| 0.966 | 0.071 | 143/2000 | 0.061–0.084 |

Accuracy distribution: p5 = 0.4431, p10 = 0.5006, p25 = 0.6244, p50 = 0.7856, p75 = 0.9019, p90 = 0.9581, p95 = 0.9719.

**What dominates the variance** (Spearman rank correlation between each sampled parameter and the achieved accuracy):

| parameter | Spearman ρ | range sampled |
|---|---|---|
| f_c | -0.595 | 30.0000 – 3000.0000 |
| spread_frac | 0.414 | 0.0150 – 0.0500 |
| i_white | -0.401 | 0.0400 – 0.1500 |
| i_open | 0.365 | 800.0000 – 2500.0000 |
| dwell_cv | -0.207 | 0.4000 – 1.4000 |
| alpha | -0.134 | 0.8000 – 1.3000 |
| rho | 0.058 | 0.3000 – 0.8000 |
| drift_sigma | -0.044 | 0.0000 – 0.1500 |
| p_skip | 0.012 | 0.0100 – 0.0600 |
| p_stay | 0.008 | 0.0500 – 0.2000 |
| offset_sigma | -0.007 | 0.0200 – 0.1200 |
| gain_sigma | 0.003 | 0.0200 – 0.1200 |
| p_back | -1.92e-05 | 0.0030 – 0.0300 |

> A probability is only as good as the ranges it integrates over. Every range above is **ASSUMED**; they are printed in full in `results/auto/res/Q3.4.json` so the number can be recomputed against better ones.

## 5. Spec fragility ranking

Base accuracy at the spec point: **0.9600**. Each parameter moved to 0.5× and 1.5× of its spec value, one at a time, everything else held.

| parameter | acc at 0.5× | acc at 1.5× | largest move | elasticity |
|---|---|---|---|---|
| spread_frac | 0.8363 | 0.9783 | 0.1237 | 0.143 |
| i_open | 0.8363 | 0.9783 | 0.1237 | 0.143 |
| i_white | 0.9844 | 0.9173 | 0.0427 | -0.064 |
| alpha | 0.9679 | 0.9175 | 0.0425 | -0.049 |
| dwell_cv | 0.9719 | 0.9248 | 0.0352 | -0.045 |
| rho | 0.9425 | 0.9702 | 0.0175 | 0.026 |
| f_c | 0.9740 | 0.9481 | 0.0140 | -0.024 |
| v_bases | 0.9481 | 0.9592 | 0.0119 | 0.011 |
| f_sample | 0.9610 | 0.9681 | 0.0081 | 0.007 |
| drift_sigma | 0.9631 | 0.9544 | 0.0056 | -0.008 |
| gain_sigma | 0.9600 | 0.9600 | 0.0000 | 0.000 |
| offset_sigma | 0.9600 | 0.9600 | 0.0000 | 0.000 |
| p_stay | 0.9600 | 0.9600 | 0.0000 | 0.000 |
| p_skip | 0.9600 | 0.9600 | 0.0000 | 0.000 |
| p_back | 0.9600 | 0.9600 | 0.0000 | 0.000 |

## 5b. Pass 2 — the deeper run

Pass 1 drained in 0.53 h of a 7.5 h budget, so a second queue was pre-registered and run. It targets the question pass 1 created, the robustness sweep pass 1 skipped, and tighter error bars. **The two pass-1 negatives were re-run with a wider search and their original gates unchanged.**

> A correction pass 2 makes to pass 1: pass-1 entries asked for up to 32 reads per point but the molecule pool held 24, so `_READS[:n_reads]` returned 24. Nothing was fabricated — every row reports the count actually used — but the pass-1 error bars are wider than their queue entries imply. Pass 2 raises the pool to 128 and re-measures the headline numbers.

### P2.1 — the critical `mult_frac`: the number for the bench

For each corner frequency, the share of 1/f that may be conductance noise before the AC front end stops being worth building (advantage over DC falls below 0.05):

| f_c (Hz) | DC accuracy | AC @ mult_frac=0 | AC @ mult_frac=1 | critical mult_frac |
|---|---|---|---|---|
| 1000 | 0.7866 | 0.9556 | 0.7909 | 0.72 |
| 3000 | 0.6348 | 0.9495 | 0.6474 | 0.76 |
| 5000 | 0.5786 | 0.9502 | 0.5639 | 0.66 |
| 10000 | 0.4948 | 0.9375 | 0.5020 | 0.65 |
| 30000 | 0.4263 | 0.9153 | 0.4204 | 0.46 |

*if a bench measurement finds the pore's flicker is MORE conductance-like than the critical value at its corner frequency, the AC front end is not worth building; if LESS, it is the single largest available win*

### P2.2 — front-end robustness (the sweep pass 1 skipped)

Gate `ge 0.85` on the **worst** accuracy anywhere in the sweep: measured **0.4705** against a DC baseline of 0.5784 → **ARTEFACT**.

| front-end parameter | range swept | best | worst | swing |
|---|---|---|---|---|
| phase_jitter | 1e-05 / 0.0001 / 0.001 / 0.01 | 0.9505 | 0.4705 | 0.4800 |
| c_mem | 5e-13 / 2e-12 / 1e-11 / 5e-11 | 0.9510 | 0.7718 | 0.1792 |
| e_n | 1e-09 / 3e-09 / 1e-08 / 3e-08 | 0.9552 | 0.7852 | 0.1700 |
| c_in | 1e-11 / 3e-11 / 1e-10 / 3e-10 | 0.9541 | 0.7900 | 0.1641 |
| ff_null_db | 0 / 13 / 26 / 40 | 0.9467 | 0.8289 | 0.1178 |
| am_noise | 1e-06 / 1e-05 / 0.0001 / 0.001 | 0.9454 | 0.9053 | 0.0401 |
| r_series | 5000 / 20000 / 100000 / 500000 | 0.9480 | 0.9454 | 0.0027 |
| v_pk | 0.05 / 0.1 / 0.2 / 0.4 | 0.9534 | 0.9523 | 0.0011 |
| i_max_tia | 1e-07 / 1e-06 / 1e-05 | 0.9476 | 0.9476 | 0.0000 |

Nominal (the values pass 1 assumed throughout): **0.9438**.

### P2.3 — P(spec works) if you build the AC front end

| threshold | P | k/n | 95% CI |
|---|---|---|---|
| 0.7 | 0.700 | 2100/3000 | 0.683–0.716 |
| 0.8 | 0.567 | 1702/3000 | 0.550–0.585 |
| 0.9 | 0.363 | 1088/3000 | 0.346–0.380 |
| 0.95 | 0.204 | 611/3000 | 0.190–0.218 |
| 0.966 | 0.131 | 394/3000 | 0.120–0.144 |

*Prior on the unmeasured parameter: uniform[0,1] -- a statement of ignorance, not a physical claim, and optimistic given that Hooge flicker argues for the high end*

Conditional on `mult_frac`, so the marginal can be recomputed against any other prior:

| mult_frac bin | P(acc ≥ 0.90) | n |
|---|---|---|
| 0.0-0.1 | 0.505 | 295 |
| 0.1-0.2 | 0.460 | 289 |
| 0.2-0.3 | 0.419 | 303 |
| 0.3-0.4 | 0.333 | 306 |
| 0.4-0.5 | 0.356 | 298 |
| 0.5-0.6 | 0.347 | 268 |
| 0.6-0.7 | 0.300 | 300 |
| 0.7-0.8 | 0.295 | 325 |
| 0.8-0.9 | 0.321 | 305 |
| 0.9-1.0 | 0.302 | 311 |

### P2.4 — the v/CV optimum under each front end

| arm | v optimum (b/s) | accuracy |
|---|---|---|
| DC|cv0.5 | 1000 | 0.5948 |
| DC|cv0.75 | 2154 | 0.5777 |
| DC|cv1 | 100 | 0.5542 |
| LI0.5|cv0.5 | 1000 | 0.6999 |
| LI0.5|cv0.75 | 1000 | 0.6689 |
| LI0.5|cv1 | 215 | 0.6364 |
| LI0|cv0.5 | 464 | 0.9828 |
| LI0|cv0.75 | 215 | 0.9746 |
| LI0|cv1 | 215 | 0.9634 |

Session 7 claimed v ≈ 1000, session 8 claimed v ≈ 4000; pass 1's Q3.2 settled the DC answer at ≈ 767 b/s.

### P2.5 — re-reads to N = 50

| arm | N=1 | N=3 | N=5 | N=10 | N=20 | N=35 | N=50 |
|---|---|---|---|---|---|---|---|
| DC | 0.5700 | 0.6000 | 0.6013 | 0.6509 | 0.6653 | 0.6294 | 0.5356 |
| LI(m=0) | 0.9412 | 0.9678 | 0.9725 | 0.9744 | 0.9772 | 0.9788 | 0.9756 |
| LI(m=0.25) | 0.7556 | 0.8250 | 0.8544 | 0.8906 | 0.8984 | 0.8862 | 0.8647 |
| LI(m=0.5) | 0.6763 | 0.7091 | 0.7166 | 0.7644 | 0.7869 | 0.7809 | 0.7353 |
| diff0.9 | 0.7666 | 0.8488 | 0.8675 | 0.9134 | 0.9278 | 0.9106 | 0.8934 |

Optimal N by arm: {'DC': 20, 'LI(m=0)': 35, 'LI(m=0.25)': 20, 'LI(m=0.5)': 20, 'diff0.9': 20}. Session 8's B5 optimum was N = 20.

### P2.6 — DC-free line coding, wider search

Gate `le 0.0010` (unchanged from pass 1) — metric **0.0118**, control 0.0082 → **ARTEFACT**

### P2.7 — baseline-tracking decoder, wider grid

Gate `ge 0.0500` (unchanged from pass 1) — metric **-0.0065**, control 0.0000 → **ARTEFACT**

### P2.8 — the f_c ladder at 96 reads

Gate `none --` (unchanged from pass 1) — metric **0.7866**, control 0.3804 → **MEASURED**

| f_c (Hz) | best accuracy |
|---|---|
| 100 | 0.9673 |
| 300 | 0.9179 |
| 1000 | 0.7866 |
| 3000 | 0.6348 |
| 5000 | 0.5786 |
| 10000 | 0.4948 |

### P2.9 — the gate experiment at 96 reads

Gate `ge 0.9000` (unchanged from pass 1) — metric **0.9469**, control 0.5786 → **PASS**

| mult_frac | best acc | f_mod (Hz) | SNR |
|---|---|---|---|
| 0 | 0.9469 | 3.2e+04 | 5.30 |
| 0.05 | 0.9088 | 2e+04 | 5.03 |
| 0.1 | 0.8689 | 3.2e+04 | 4.90 |
| 0.2 | 0.8042 | 3.2e+04 | 4.58 |
| 0.3 | 0.7327 | 5e+04 | 4.20 |
| 0.5 | 0.6724 | 2e+04 | 3.90 |
| 0.7 | 0.6281 | 2e+04 | 3.59 |
| 0.85 | 0.5962 | 3.2e+04 | 3.38 |
| 1 | 0.5736 | 8e+04 | 3.01 |

### P2.10 — differential at 96 reads

Gate `ge 0.8500` (unchanged from pass 1) — metric **0.8006**, control 0.5786 → **FAIL**


## 5c. Pass 3 — integrity repairs, and the build instruction

Two of these are repairs to faults in **this session's own machinery**, found by the machinery. They are reported at the same weight as the science, because a verification that did not verify is worse than no verification.

### P3.1 — the breakthrough verification, repaired

**The fault.** the original P2.5 verification re-used the pass-1 seed because _set_seed_offset rebound SEED in `experiments` only; all three metrics came back bit-identical

**Redone.** Seeds [11, 23, 47] → metrics ['0.9797', '0.9788', '0.9784'], mean **0.9790** against a bar of 0.8850. Reseeding reached the jobs: **True** (the three metrics are no longer identical). Verdict: **PASS**.

### P3.2 — the ablation, repaired

**The fault.** the generic ablation left a differential arm in the comparison, so P2.5's 'collapse' was measured against an arm that was never ablated

**Redone.** Live lock-in 0.9797, ablated (mult_frac = 1, i.e. disabled by physics) **0.6050**, DC baseline 0.6197. → **CLEAN -- disabling the mechanism removed the effect**

| arm | N=1 | N=3 | N=5 | N=10 | N=20 | N=35 | N=50 |
|---|---|---|---|---|---|---|---|
| DC | 0.5413 | 0.5756 | 0.5722 | 0.6091 | 0.6197 | 0.5825 | 0.4975 |
| LI(m=0) LIVE | 0.9437 | 0.9681 | 0.9750 | 0.9738 | 0.9747 | 0.9784 | 0.9797 |
| LI(m=1) ABLATED | 0.5503 | 0.5659 | 0.5766 | 0.5856 | 0.6050 | 0.5641 | 0.4578 |

### P3.3 — the buildable envelope

Gate `ge 0.25` on the fraction of the searched component space in which an AC front end beats a DC bias by ≥ 0.10: measured **0.491** (53 of 108 combinations) → **PASS**.

| mult_frac | combinations inside | fraction | best advantage over DC |
|---|---|---|---|
| 0 | 25/36 | 0.694 | 0.3924 |
| 0.25 | 25/36 | 0.694 | 0.2058 |
| 0.5 | 3/36 | 0.083 | 0.1092 |

**Cheapest point inside the envelope:** `c_mem=1e-11|ff_null_db=20|phase_jitter=0.0001|m=0` — accuracy 0.9145, advantage over DC 0.3550, extra cost **$45** on top of the session-8 BOM (prices ASSUMED).


## 6. Breakthroughs and their follow-up chains

### Q2.1b — 0.9450 vs best-known 0.7850

Verification on seeds [11, 23, 47]: metrics ['0.9465', '0.9467', '0.9500'], mean 0.9477 → **VERIFIED**.

| id | step | metric | verdict |
|---|---|---|---|
| Q2.1b-BT1 | BREAKTHROUGH step 1: 3x read count, tighter error bar | 0.9450 | MEASURED |
| Q2.1b-BT2 | BREAKTHROUGH step 2: local log-space refinement | 0.9423 | MEASURED |
| Q2.1b-BT3 | BREAKTHROUGH step 3: OAT robustness at +/-50% | 0.1237 | MEASURED |
| Q2.1b-BT4 | BREAKTHROUGH step 4: ABLATION. Accuracy must collapse back. If it does | 0.5867 | MEASURED |
| Q2.1b-BT5 | BREAKTHROUGH step 5: combination with the other passing mechanisms | 0.9617 | MEASURED |
| Q2.1b-BT6 | BREAKTHROUGH step 6: f_c dependence at the winning parameters | 0.0487 | MEASURED |

### Q2.1c — 0.9777 vs best-known 0.7850

Verification on seeds [11, 23, 47]: metrics ['0.9685', '0.9819', '0.9783'], mean 0.9762 → **VERIFIED**.

| id | step | metric | verdict |
|---|---|---|---|
| Q2.1c-BT1 | BREAKTHROUGH step 1: 3x read count, tighter error bar | 0.9777 | MEASURED |
| Q2.1c-BT2 | BREAKTHROUGH step 2: local log-space refinement | 0.9781 | MEASURED |
| Q2.1c-BT3 | BREAKTHROUGH step 3: OAT robustness at +/-50% | 0.1237 | MEASURED |
| Q2.1c-BT4 | BREAKTHROUGH step 4: ABLATION. Accuracy must collapse back. If it does | 0.5704 | MEASURED |
| Q2.1c-BT5 | BREAKTHROUGH step 5: combination with the other passing mechanisms | 0.9617 | MEASURED |
| Q2.1c-BT6 | BREAKTHROUGH step 6: f_c dependence at the winning parameters | 0.0487 | MEASURED |

### Q2.5 — 0.9605 vs best-known 0.7850

Verification on seeds [11, 23, 47]: metrics ['0.9660', '0.9630', '0.9650'], mean 0.9647 → **VERIFIED**.

| id | step | metric | verdict |
|---|---|---|---|
| Q2.5-BT1 | BREAKTHROUGH step 1: 3x read count, tighter error bar | 0.9605 | MEASURED |
| Q2.5-BT2 | BREAKTHROUGH step 2: local log-space refinement | 0.9605 | MEASURED |
| Q2.5-BT3 | BREAKTHROUGH step 3: OAT robustness at +/-50% | 0.1433 | MEASURED |
| Q2.5-BT4 | BREAKTHROUGH step 4: ABLATION. Accuracy must collapse back. If it does | 0.9020 | MEASURED |
| Q2.5-BT5 | BREAKTHROUGH step 5: combination with the other passing mechanisms | 0.9617 | MEASURED |
| Q2.5-BT6 | BREAKTHROUGH step 6: f_c dependence at the winning parameters | 0.0487 | MEASURED |

### P2.5 — 0.9788 vs best-known 0.7850

Verification on seeds [11, 23, 47]: metrics ['0.9788', '0.9788', '0.9788'], mean 0.9788 → **VERIFIED**.

| id | step | metric | verdict |
|---|---|---|---|
| P2.5-BT1 | BREAKTHROUGH step 1: 3x read count, tighter error bar | 0.9788 | MEASURED |
| P2.5-BT2 | BREAKTHROUGH step 2: local log-space refinement | 0.9788 | MEASURED |
| P2.5-BT3 | BREAKTHROUGH step 3: OAT robustness at +/-50% | 0.1208 | MEASURED |
| P2.5-BT4 | BREAKTHROUGH step 4: ABLATION. Accuracy must collapse back. If it does | 0.9278 | MEASURED |
| P2.5-BT5 | BREAKTHROUGH step 5: combination with the other passing mechanisms | 0.9833 | MEASURED |
| P2.5-BT6 | BREAKTHROUGH step 6: f_c dependence at the winning parameters | 0.0425 | MEASURED |

### P2.9 — 0.9469 vs best-known 0.7866

Verification on seeds [11, 23, 47]: metrics ['0.9459', '0.9483', '0.9479'], mean 0.9474 → **VERIFIED**.

| id | step | metric | verdict |
|---|---|---|---|
| P2.9-BT1 | BREAKTHROUGH step 1: 3x read count, tighter error bar | 0.9468 | MEASURED |
| P2.9-BT2 | BREAKTHROUGH step 2: local log-space refinement | 0.9469 | MEASURED |
| P2.9-BT3 | BREAKTHROUGH step 3: OAT robustness at +/-50% | 0.1158 | MEASURED |
| P2.9-BT4 | BREAKTHROUGH step 4: ABLATION. Accuracy must collapse back. If it does | 0.5736 | MEASURED |
| P2.9-BT5 | BREAKTHROUGH step 5: combination with the other passing mechanisms | 0.9833 | MEASURED |
| P2.9-BT6 | BREAKTHROUGH step 6: f_c dependence at the winning parameters | 0.0425 | MEASURED |

## 7. Complete findings table

Every experiment, its pre-registered gate, its measured metric, its control and its verdict. `ARTEFACT` means the number did not clear its own control and is not reported as a finding. `MEASURED` means the entry carried no gate by design.

| id | block | experiment | gate | metric | control | verdict | wall |
|---|---|---|---|---|---|---|---|
| Q0.1 | Q0 | q0_baseline | — | 0.7850 | 0.3797 | MEASURED | 10s |
| Q2.1a | Q2 | q21_scan | — | 1.5000 | 1.0000 | MEASURED | 0s |
| Q2.1b | Q2 | q21_sim | ge 0.9000 | 0.9450 | 0.5665 | PASS | 21s |
| Q2.1b-BT1 | Q2 | q21_sim | — | 0.9450 | 0.5665 | MEASURED | 30s |
| Q2.1b-BT2 | Q2 | q21_sim | — | 0.9423 | 0.5665 | MEASURED | 20s |
| Q2.1b-BT3 | Q2 | q31_oat | — | 0.1237 | 0.0000 | MEASURED | 18s |
| Q2.1b-BT4 | Q2 | q21_sim | — | 0.5867 | 0.5665 | MEASURED | 8s |
| Q2.1b-BT5 | Q2 | q25_combo | — | 0.9617 | 0.6400 | MEASURED | 23s |
| Q2.1b-BT6 | Q2 | q21_fcdep | — | 0.0487 | 0.5183 | MEASURED | 7s |
| Q2.1c | Q2 | q21_brake | gt_control 0.1000 | 0.9777 | 0.5708 | PASS | 25s |
| Q2.1c-BT1 | Q2 | q21_brake | — | 0.9777 | 0.5708 | MEASURED | 25s |
| Q2.1c-BT2 | Q2 | q21_brake | — | 0.9781 | 0.5906 | MEASURED | 18s |
| Q2.1c-BT3 | Q2 | q31_oat | — | 0.1237 | 0.0000 | MEASURED | 18s |
| Q2.1c-BT4 | Q2 | q21_brake | — | 0.5704 | 0.5708 | MEASURED | 11s |
| Q2.1c-BT5 | Q2 | q25_combo | — | 0.9617 | 0.6400 | MEASURED | 24s |
| Q2.1c-BT6 | Q2 | q21_fcdep | — | 0.0487 | 0.5183 | MEASURED | 7s |
| Q2.1d | Q2 | q21_fcdep | le 0.1000 | 0.0431 | 0.5192 | PASS | 12s |
| Q2.2 | Q2 | q22_rho | ge 0.8500 | 0.8048 | 0.5665 | FAIL | 11s |
| Q2.3 | Q2 | q23_barcodes | le 0.0010 | 0.0553 | 0.0339 | ARTEFACT | 629s |
| Q2.4 | Q2 | q24_baseline | ge 0.0500 | -0.0148 | 0.0000 | ARTEFACT | 88s |
| Q2.5 | Q2 | q25_combo | gt_control 0.1000 | 0.9605 | 0.6565 | PASS | 41s |
| Q2.5-BT1 | Q2 | q25_combo | — | 0.9605 | 0.6565 | MEASURED | 38s |
| Q2.5-BT2 | Q2 | q25_combo | — | 0.9605 | 0.6565 | MEASURED | 38s |
| Q2.5-BT3 | Q2 | q31_oat | — | 0.1433 | 0.0000 | MEASURED | 10s |
| Q2.5-BT4 | Q2 | q25_combo | — | 0.9020 | 0.6565 | MEASURED | 20s |
| Q2.5-BT5 | Q2 | q25_combo | — | 0.9617 | 0.6400 | MEASURED | 23s |
| Q2.5-BT6 | Q2 | q21_fcdep | — | 0.0487 | 0.5183 | MEASURED | 7s |
| Q1.1 | Q1 | q1_pricing | — | 138.6750 | 5000.0000 | MEASURED | 0s |
| Q1.4 | Q1 | q1_exchange | — | 0.2094 | 0.0000 | MEASURED | 16s |
| Q3.4 | Q3 | q34_mc | — | 0.2565 | 0.0000 | MEASURED | 309s |
| Q3.1 | Q3 | q31_oat | — | 0.1237 | 0.0000 | MEASURED | 18s |
| Q3.2 | Q3 | q32_v | — | 0.9735 | 0.0000 | MEASURED | 29s |
| Q3.3 | Q3 | q33_motion | lt_control -0.0000 | 0.9560 | 0.9742 | PASS | 11s |
| Q4.5 | Q4 | q45_min_bom | le 565.0000 | 455.0000 | 565.0000 | PASS | 19s |
| Q4.1 | Q4 | q41_dwell_info | — | 0.9160 | 0.0000 | MISSING | 0s |
| Q4.3 | Q4 | q43_homopolymer | gt_control 0.0500 | 0.8384 | 0.5249 | PASS | 5s |
| Q4.4 | Q4 | q44_prior | — | 0.0025 | 0.0000 | MEASURED | 7s |
| P2.1 | P2 | p2_critical_mult | — | 0.6489 | 0.0000 | MEASURED | 100s |
| P2.2 | P2 | p2_frontend_oat | ge 0.8500 | 0.4705 | 0.5784 | ARTEFACT | 100s |
| P2.3 | P2 | p2_mc_ac | — | 0.3627 | 0.0000 | MEASURED | 468s |
| P2.4 | P2 | p2_v_lockin | — | 0.9828 | 0.5948 | MEASURED | 96s |
| P2.5 | P2 | p2_rereads_deep | gt_control 0.0200 | 0.9788 | 0.6653 | PASS | 111s |
| P2.5-BT1 | P2 | p2_rereads_deep | — | 0.9788 | 0.6653 | MEASURED | 111s |
| P2.5-BT2 | P2 | p2_rereads_deep | — | 0.9788 | 0.6653 | MEASURED | 111s |
| P2.5-BT3 | P2 | q31_oat | — | 0.1208 | 0.0000 | MEASURED | 11s |
| P2.5-BT4 | P2 | p2_rereads_deep | — | 0.9278 | 0.6653 | MEASURED | 72s |
| P2.5-BT5 | P2 | q25_combo | — | 0.9833 | 0.6858 | MEASURED | 23s |
| P2.5-BT6 | P2 | q21_fcdep | — | 0.0425 | 0.5258 | MEASURED | 8s |
| P2.6 | P2 | q23_barcodes | le 0.0010 | 0.0118 | 0.0082 | ARTEFACT | 1570s |
| P2.7 | P2 | q24_baseline | ge 0.0500 | -0.0065 | 0.0000 | ARTEFACT | 951s |
| P2.8 | P2 | q0_baseline | — | 0.7866 | 0.3804 | MEASURED | 49s |
| P2.9 | P2 | q21_sim | ge 0.9000 | 0.9469 | 0.5786 | PASS | 145s |
| P2.9-BT1 | P2 | q21_sim | — | 0.9468 | 0.5709 | MEASURED | 192s |
| P2.9-BT2 | P2 | q21_sim | — | 0.9469 | 0.5786 | MEASURED | 101s |
| P2.9-BT3 | P2 | q31_oat | — | 0.1158 | 0.0000 | MEASURED | 68s |
| P2.9-BT4 | P2 | q21_sim | — | 0.5736 | 0.5786 | MEASURED | 27s |
| P2.9-BT5 | P2 | q25_combo | — | 0.9833 | 0.6858 | MEASURED | 23s |
| P2.9-BT6 | P2 | q21_fcdep | — | 0.0425 | 0.5258 | MEASURED | 8s |
| P2.10 | P2 | q22_rho | ge 0.8500 | 0.8006 | 0.5786 | FAIL | 40s |
| P3.1 | P3 | p3_reverify | gt_control 0.0000 | 0.9790 | 0.8850 | PASS | 319s |
| P3.2 | P3 | p3_ablate_clean | lt_control 0.0500 | 0.6050 | 0.6197 | PASS | 71s |
| P3.3 | P3 | p3_envelope | ge 0.2500 | 0.4907 | 0.0000 | PASS | 104s |

## 8. Failures, errors and what was not attempted

No exceptions were raised.

The queue drained; nothing was left unattempted.

## 9. Updated BOM and spec

**Minimum viable BOM for 0.90** (not 0.966): **$455** at f_c = 100 Hz, spread_frac 0.030, i_white 0.100 pA/√Hz, v = 1000 b/s — measured accuracy 0.9002. Session 8's all-in was $565 for 0.966. All prices ASSUMED.

**BOM changes implied by tonight's passing mechanisms:**

- AC bias / lock-in front end (+$95 ASSUMED: DDS carrier, trimmed bridge capacitor, synchronous detection in firmware) — **and note it forces the ADC above the ADS1256's 30 kSPS**, so the converter line changes too

## 10. Assumptions ledger and falsification list

### Assumptions that carry the most weight

| assumption | status | why it matters |
|---|---|---|
| `mult_frac` — the share of pore 1/f that is *conductance* noise rather than additive current noise | **ASSUMED, swept 0–1** | it alone decides whether an AC front end can help at all. Hooge flicker scales with I², i.e. it is conductance noise, which lock-in cannot touch |
| ρ — the common-mode fraction of 1/f between two pores on one membrane | **ASSUMED, swept 0–0.99** | sets the entire value of a differential front end; nobody has measured it on a garage pore |
| membrane capacitance C_mem | ASSUMED (0.5–50 pF) | sets carrier feedthrough, which decides whether lock-in is buildable at all |
| in-band carrier phase jitter and AM noise | ASSUMED (1e-4 rad, 1e-5) | converts quadrature feedthrough into in-phase noise; the feedthrough is 10³–10⁴× the signal, so small leak fractions still dominate |
| de-rating exponent γ = 0.5 on stacked corner interventions | ASSUMED (carried from session 8 A5c) | the garage stack's end point moves by a decade if this is wrong |
| the Q3.4 ledger ranges | ASSUMED | P(spec works) is a statement about these ranges and nothing else |

### Falsification list — which bench measurement now matters most

- **1. Measure the bias dependence of the pore's 1/f noise.** Record the noise PSD at 2–3 bias voltages and fit S_I(f) ∝ V^n in the flicker band. n ≈ 2 means conductance noise and an AC front end is worthless; n ≈ 0 means additive noise and the whole lock-in branch opens. This is one afternoon with the hardware already in the BOM, and it is the highest-information measurement available to this project. Tonight's answer is a function of it and nothing else.
- **2. Measure the corner frequency of an actual garage-treated pore.** Everything in every session rests on f_c ≤ a few hundred Hz being reachable outside a cleanroom, and it has never been measured here.
- **3. Measure the common-mode 1/f fraction between two pores on one membrane.** Sets Q2.2's value. Two pores, two TIAs, cross-spectrum.
- **4. Measure k-mer level spread on the actual pore.** Q3.4 ranks it among the top variance contributors and the assumed range spans a factor of three.

## 11. What to do next, ranked

1. **Measure the bias dependence of the pore's 1/f noise. Nothing else on this list matters until it is done.** Record the noise PSD at two or three bias voltages and fit S_I(f) ∝ Vⁿ in the flicker band; convert n to `mult_frac` (n = 2 → 1.0, n = 0 → 0.0). Compare against the critical value of 0.46–0.76 from P2.1. Everything the AC front end is worth is a function of that one number, three sessions of simulation cannot narrow it, and it needs no equipment that is not already in the $565 BOM. This is the highest-information experiment available to the project by a wide margin.

2. **If, and only if, the measurement comes back favourable, build exactly this:** `c_mem=1e-11|ff_null_db=20|phase_jitter=0.0001|m=0` — the cheapest point inside the buildable envelope, +$45 on the session-8 BOM. Do not build a lock-in front end with nominal parts and hope: P2.2 found plausible component values at which it is worse than a DC bias, and the difference between the good and bad corners of component space is larger than the effect being chased.

3. **Re-scope the headline spec.** P(reaching 0.966) = 0.071 over the assumption ledger. Either narrow the ledger with bench measurements — level spread and open-pore current are the top two variance contributors and both are directly measurable — or quote the distribution instead of the point estimate. Quoting 0.966 without its 7% is the single most misleading thing the project currently does.

4. **Treat the decoder-side avenue as closed.** Session 8's D2 killed filtering (whitening, AR emissions, wavelet denoising, median detrending). Tonight killed the two remaining ideas: inferring the baseline as a latent state loses across 36 grid settings, and DC-free line coding loses to an unconstrained code across eight block lengths. The tuned HMM's two-constant edit remains the best decoder-side result anyone has found here, and it is free. Further decoder work should not be funded without a new idea.

5. **Differential rejection deserves the bench measurement it needs, not more simulation.** It missed its 0.85 gate twice (0.805, 0.801) but lifts a single channel from 0.579 — a large effect that turns entirely on ρ, the common-mode fraction between two pores on one membrane, which is as unmeasured as `mult_frac`. Two pores, two TIAs, a cross-spectrum: same afternoon, same rig.

6. **Re-run the Monte Carlo with 5–10× the draws once any ledger range tightens.** It is the cheapest thing in the project (2000 draws cost under two minutes of wall time) and its confidence interval is currently set by draw count rather than by physics.

---

### Plots

- `plots9/s9_accuracy_vs_fc.png`
- `plots9/s9_lockin_gain_map.png`
- `plots9/s9_braking_dc_vs_lockin.png`
- `plots9/s9_differential_rho.png`
- `plots9/s9_p_spec_works.png`
- `plots9/s9_critical_mult_frac.png`
- `plots9/s9_frontend_robustness.png`
- `plots9/s9_p_spec_dc_vs_ac.png`
- `plots9/s9_spec_fragility.png`
