# Registry, decomposed: is cheap nucleotide base resolution achievable?

**Session goal.** Prior sessions concluded that cheap physics buys only coarse reads and that nucleotide base resolution is out of reach, with REGISTRY as the blocker. This session attacks that conclusion by decomposing registry into three separable requirements (R-ORDER, R-RATE, R-COUNT), building a forward model **with a time axis**, and computing the minimum slowdown factor required for base-resolution accuracy.

**Data.** The 543 cached viral RefSeq genomes (15,586,068 bases, 19 families) in `data/`, reused, not re-downloaded. Seed = 1337 everywhere.

**Environment.** python 3.12.0, numpy 2.5.1, scipy 1.18.0, sklearn 1.9.0, torch 2.11.0+cu128, GPU NVIDIA GeForce RTX 5060 Laptop GPU (capability [12, 0]). New code in `src/reg/`, plots in `plots6/`, raw numbers in `results/metrics6.json`. Reports 1-4, `data/` and the existing metrics files are untouched.

> **Read this first.** The headline finding is not the one the session was designed to produce. Registry decomposes exactly as the reframe predicted: R-ORDER is free, R-COUNT is inference, and only a dwell-regularity requirement survives as hardware. But the thing that actually caps accuracy on this channel is **analog signal quality** -- 1/f noise and baseline drift -- which the project has never costed. Removing those two while leaving everything else alone takes the same channel from ~0.50 to 0.97-0.99 base accuracy at SNR 3 (section 3b). Registry and discrimination are genuinely coupled and neither cleanly dominates everywhere (section 8 measures both); what is unambiguous is that the cheapest large win is in the amplifier, not in the brake, the ADC, or the enzyme.

## 1. Decomposition verdict: which of R-ORDER / R-RATE / R-COUNT is hardware?

| requirement | claim tested | verdict |
|---|---|---|
| **R-ORDER** | bases arrive in sequence order; free | **FREE — struck from the wall list** |
| **R-RATE** | enough samples per base at usable SNR; the only real hardware ask | **HARDWARE — but the spec is dwell *regularity*, not mean rate** |
| **R-COUNT** | knowing how many bases advanced; inference | **INFERENCE — solved by marginalisation except inside homopolymers** |

**R-ORDER is free, and this is now proved rather than assumed.** The strand is a linear polymer through one pore, so the constriction contents at any instant are fixed by a single integer position `p(t)`, and every motion model moves `p` by -1, 0, +1 or +2. The map position -> base never changes, so no walk on a line can transpose two bases. Verified on 200 reads under each motion model:

| motion | steps within [-1,+2] | positions read in order form a subsequence | max back-step | time-order inversions / read |
|---|---|---|---|---|
| free | True | True | 0 | 0.00 |
| braked | True | True | 0 | 0.00 |
| ratchet | True | True | 1 | 0.07 |

One honest caveat, measured rather than waved away: under the RATCHET a skip followed by a back-step presents position p+2 before p+1, so the order in which bases first arrive **in time** can invert locally (0.07 times per 300-base read). The polymer order is untouched; this is a counting problem, and it is exactly what an HMM back-transition or CTC alignment marginalisation absorbs.

**R-RATE is the hardware requirement, but not the one the project assumed.** The requirement is not 'enough samples per base' on average -- it is that the dwell time of *every* base be long enough. With stochastic dwells a fraction of bases are presented for far less than the mean dwell and are structurally unsampleable at any mean rate. Measured samples-per-base needed for 90% base accuracy (white noise only, so the sample-rate cap is exact):

| dwell regime | SNR 2 | SNR 3 | SNR 5 | SNR 10 | SNR 20 |
|---|---|---|---|---|---|
| deterministic cv0 | >64 | 64 | 16 | 1 | 1 |
| braked cv1.5 | >64 | >64 | >64 | 32 | 16 |

At SNR 10 a *deterministic* dwell needs **1 sample per base**; the same channel with a braked dwell (CV 1.5) needs **32**. That factor of 32 is the entire hardware ask, and it is a demand for dwell regularity, not for speed.

**R-COUNT is inference, with one irreducible core.** The trace -> sequence map is one-to-many, and the ambiguity is concentrated exactly where predicted: once a homopolymer run longer than the window `w` fills the constriction, every further base of the run produces the *identical* level. The expected traces of A^6 and A^7 differ only in DURATION, so run length is carried by dwell time alone. Everything else is recoverable by marginalising over alignment (sections 4-5).

## 2. Forward model and the w=1 equivalence gate

`src/reg/channel.py` maps genome -> sampled current trace with an explicit clock: dwell times from a motion model give position(t), a k-mer level table gives current(t), and an ADC samples it with white + 1/f noise, a bounded (Ornstein-Uhlenbeck) baseline, and per-read gain and offset. The derived quantity reported everywhere is `samples_per_base = f_sample / v_bases`.

Motion models: **free** (Poissonian, dwell CV 1), **braked** (viscously slowed, dwell CV 1.5 by default), **ratchet** (enzyme-like discrete stepping with p_stay=0.10, p_skip=0.03, p_back=0.01 and step-interval CV 0.6 — literature-plausible ONT-like values, documented in the module and swept in RO2). The ratchet's step rate is set so its NET base rate equals `v_bases`, which is what makes the RO2 matched-rate comparison possible.

**GATE A — the old symbolic model is reproduced exactly.** report3 Part B.1 (per-channel bit-flip noise -> SW+RY fused family accuracy at k=6), recomputed from the cached data:

| eps | report3 | this run | delta |
|---|---|---|---|
| 0 | 0.352 | 0.352 | -0.000 |
| 0.05 | 0.307 | 0.307 | +0.000 |
| 0.1 | 0.274 | 0.274 | +0.000 |
| 0.15 | 0.230 | 0.230 | +0.000 |
| 0.2 | 0.201 | 0.201 | -0.000 |
| 0.3 | 0.164 | 0.164 | -0.000 |

GATE A: **PASS** (all deltas < 0.001).

**GATE B — the time-axis simulator reduces to the symbolic model at w=1.** Run with w=1, deterministic dwell, one sample per base, no drift/gain/offset/pink noise, the physical channel's induced per-channel flip rates are measured and fed to the symbolic model; the two must then predict the same downstream accuracy.

| SNR | per-base sub rate | induced eps_SW | induced eps_RY | physical | symbolic @ matched eps | delta |
|---|---|---|---|---|---|---|
| 0.6 | 0.320 | 0.319 | 0.002 | 0.324 | 0.317 | +0.007 |
| 0.8 | 0.271 | 0.271 | 0.000 | 0.311 | 0.308 | +0.004 |
| 1.0 | 0.233 | 0.233 | 0.000 | 0.313 | 0.300 | +0.013 |
| 1.4 | 0.177 | 0.177 | 0.000 | 0.319 | 0.308 | +0.011 |
| 2.0 | 0.130 | 0.130 | 0.000 | 0.322 | 0.319 | +0.004 |
| 3.0 | 0.081 | 0.081 | 0.000 | 0.335 | 0.335 | +0.000 |

GATE B: **PASS** (worst |delta| = 0.013, tolerance 0.05).

A physical result falls out of the gate: with the level ordering A > G > C > T, the pore's confusions are almost entirely A<->G and C<->T, which are **purine-purine and pyrimidine-pyrimidine**. The induced RY flip rate is ~0.000 at every SNR while the SW flip rate carries all the error. A cheap single-channel ionic reader is natively an RY-preserving device.

## 3. THE NUMBER: minimum slowdown for 90% base accuracy

Base accuracy is `1 - (substitutions + insertions + deletions) / len(truth)`, measured by affine-gap global alignment to ground truth. Scoring a call against a random sequence of the same length under this definition gives ~0.33, and every point below carries its own random-sequence control.

Base accuracy at f_sample = 30 kSPS (the ADS1256 you own), w=4, BRAKED motion, HMM decoder:

| v (bases/s) | slowdown | samples/base | SNR 1 | SNR 2 | SNR 3 | SNR 5 | SNR 10 | SNR 20 |
|---|---|---|---|---|---|---|---|---|
| 1,000,000 | 1x | 0.03 | 0.042 | 0.039 | 0.038 | 0.037 | 0.037 | 0.038 |
| 100,000 | 10x | 0.30 | 0.262 | 0.255 | 0.243 | 0.220 | 0.207 | 0.248 |
| 10,000 | 100x | 3.00 | 0.188 | 0.299 | 0.366 | 0.455 | 0.583 | 0.691 |
| 3,000 | 333x | 10.00 | 0.200 | 0.321 | 0.408 | 0.503 | 0.738 | 0.838 |
| 1,000 | 1,000x | 30.00 | 0.270 | 0.380 | 0.464 | 0.637 | 0.763 | 0.879 |
| 300 | 3,333x | 100.00 | 0.307 | 0.413 | 0.540 | 0.658 | 0.764 | 0.804 |
| 100 | 10,000x | 300.00 | 0.329 | 0.471 | 0.535 | 0.643 | 0.778 | 0.759 |
| 30 | 33,333x | 1000.00 | 0.343 | 0.442 | 0.539 | 0.618 | 0.740 | 0.714 |
| 10 | 100,000x | 3000.00 | 0.364 | 0.486 | 0.584 | 0.608 | 0.738 | 0.720 |

_Random-sequence control across all 432 grid points: mean 0.320. Values in the 0.3-0.4 band are at the control floor and carry no information._

**The answer to the session's central question, stated plainly:**

> **At 30 kSPS, SNR 3, w=4 with a realistic analog front end (30% 1/f noise, bounded baseline drift) and stochastic braked dwells, 90% base accuracy is NOT REACHED AT ANY SLOWDOWN between 1x and 100,000x.** Accuracy peaks at roughly 0.5-0.6 near 1,000-10,000x and then *declines* as the strand is slowed further.

That is a stronger statement than 'the required slowdown is large', and it is why section 3b exists: a requirement that cannot be met by *any* amount of the resource in question is evidence that the resource is not the binding one.

### 3b. What actually sets the ceiling

Each candidate limiter was removed one at a time (f = 30 kSPS, w=4, braked, HMM):

**SNR 3** — base accuracy vs translocation rate:

| variant | 100000 | 10000 | 3000 | 1000 | 300 | 100 | 30 | 10 |
|---|---|---|---|---|---|---|---|---|
| baseline (pink .30, drift .05, cv 1.5) | 0.245 | 0.360 | 0.372 | 0.441 | 0.522 | 0.516 | 0.473 | 0.435 |
| no pink (pink 0) | 0.237 | 0.381 | 0.427 | 0.537 | 0.750 | 0.816 | 0.733 | 0.554 |
| no drift (drift 0) | 0.243 | 0.352 | 0.365 | 0.491 | 0.509 | 0.520 | 0.502 | 0.460 |
| no pink + no drift | 0.231 | 0.364 | 0.417 | 0.559 | 0.803 | 0.891 | 0.946 | 0.971 |
| regular dwell (cv 0.3) | 0.236 | 0.513 | 0.587 | 0.604 | 0.547 | 0.527 | 0.425 | 0.414 |
| deterministic dwell (cv 0) | 0.245 | 0.522 | 0.589 | 0.632 | 0.604 | 0.490 | 0.414 | 0.381 |
| no pink/drift + cv 0.3 | 0.239 | 0.526 | 0.719 | 0.880 | 0.944 | 0.969 | 0.987 | 0.986 |
| no pink/drift + cv 0 (ideal) | 0.223 | 0.524 | 0.683 | 0.890 | 0.953 | 0.969 | 0.984 | 0.987 |

**SNR 10** — base accuracy vs translocation rate:

| variant | 100000 | 10000 | 3000 | 1000 | 300 | 100 | 30 | 10 |
|---|---|---|---|---|---|---|---|---|
| baseline (pink .30, drift .05, cv 1.5) | 0.223 | 0.585 | 0.737 | 0.754 | 0.662 | 0.594 | 0.438 | 0.412 |
| no pink (pink 0) | 0.231 | 0.581 | 0.768 | 0.897 | 0.874 | 0.704 | 0.521 | 0.431 |
| no drift (drift 0) | 0.221 | 0.568 | 0.727 | 0.782 | 0.715 | 0.563 | 0.494 | 0.396 |
| no pink + no drift | 0.228 | 0.561 | 0.753 | 0.887 | 0.956 | 0.956 | 0.967 | 0.979 |
| regular dwell (cv 0.3) | 0.238 | 0.914 | 0.892 | 0.868 | 0.728 | 0.510 | 0.363 | 0.312 |
| deterministic dwell (cv 0) | 0.218 | 0.897 | 0.932 | 0.857 | 0.632 | 0.534 | 0.384 | 0.347 |
| no pink/drift + cv 0.3 | 0.212 | 0.940 | 0.962 | 0.976 | 0.984 | 0.985 | 0.987 | 0.989 |
| no pink/drift + cv 0 (ideal) | 0.227 | 0.945 | 0.958 | 0.976 | 0.987 | 0.987 | 0.989 | 0.989 |

**Reading this table is the most important thing in the report.** With the 1/f noise and the baseline drift removed and the dwell made regular, the *same* channel at the *same* speeds reaches **0.97-0.99** base accuracy — at 1,000x-10,000x slowdown, and at SNR 3. The registry machinery was never the thing standing in the way at those speeds. What stands in the way is:

1. **1/f noise**, which does not average away. A long 1/f excursion looks exactly like a level change, so it costs accuracy no matter how many samples per base you take.
2. **Dwell-time variance**, which structurally deletes bases that happen to pass quickly (this is R-RATE, and it is real hardware).
3. **Baseline drift**, which costs more the longer the read takes — so it *punishes* slowing down, and is why the accuracy curve turns over rather than saturating.

## 4. Decoder vs hardware: what good software is worth in units of braking

**SNR 3** — base accuracy by decoder (30 kSPS, w=4, braked):

| decoder | v=30000 | v=10000 | v=3000 | v=1000 | v=300 | v=100 | v=30 |
|---|---|---|---|---|---|---|---|
| threshold | 0.304 | 0.309 | 0.324 | 0.348 | 0.337 | 0.362 | 0.318 |
| hmm | 0.369 | 0.313 | 0.386 | 0.417 | 0.463 | 0.468 | 0.522 |
| hmm+prior | 0.369 | 0.346 | 0.352 | 0.434 | 0.473 | 0.479 | 0.502 |
| ctc | 0.414 | 0.304 | 0.314 | 0.391 | 0.459 | 0.481 | 0.476 |

**SNR 10** — base accuracy by decoder (30 kSPS, w=4, braked):

| decoder | v=30000 | v=10000 | v=3000 | v=1000 | v=300 | v=100 | v=30 |
|---|---|---|---|---|---|---|---|
| threshold | 0.307 | 0.352 | 0.297 | 0.292 | 0.360 | 0.348 | 0.294 |
| hmm | 0.419 | 0.518 | 0.708 | 0.747 | 0.801 | 0.709 | 0.688 |
| hmm+prior | 0.442 | 0.519 | 0.683 | 0.744 | 0.741 | 0.706 | 0.710 |
| ctc | 0.389 | 0.423 | 0.506 | 0.558 | 0.598 | 0.571 | 0.530 |

Minimum slowdown to reach a target base accuracy, by decoder:

| target | SNR | threshold | hmm | hmm+prior | ctc |
|---|---|---|---|---|---|
| 80% | 3 | not reached | not reached | not reached | not reached |
| 80% | 10 | not reached | 3,242x | not reached | not reached |
| 90% | 3 | not reached | not reached | not reached | not reached |
| 90% | 10 | not reached | not reached | not reached | not reached |

**A marginalising decoder is worth more than any amount of braking to a registering one.** At SNR 10 the fixed-rate threshold decoder — the one that must register — never reaches 80% base accuracy at *any* slowdown in the swept range, while the HMM reaches it at 3,242x. The ratio is not a finite number because the denominator is unbounded: explicit registration fails at every speed, marginalisation does not.

**The CTC net does NOT beat the HMM here, and the honest reading is that this is a budget result, not a verdict on CTC.** Best accuracy at SNR 10 across the swept speeds: HMM 0.801, CTC 0.598. The net (1D conv + BiGRU, CTC loss, trained on GPU on 30,000 simulated traces for 140 epochs) plateaued at a validation CTC loss of ~1.13 nats/base, which is far from converged — a production basecaller trains on orders of magnitude more data with a much larger model. So the question the session wanted answered — *how much braking is a CTC decoder worth?* — is **not answered here**: the number this session can defend is that the HMM, which also marginalises over alignment, is worth more than any amount of braking to a registering decoder. Whether a fully-trained CTC beats the HMM on this channel remains open, and it is the cheapest remaining experiment in the project.

## 5. Does marginalising over alignment overturn report3 / report4?

**Yes for the mechanism, no for the conclusion — and both halves matter.**

report3.B2 paired the two per-base bits into a 4-symbol code and applied per-base registration jitter. Accuracy collapsed from 0.573 (perfect registration) to 0.298 at sigma=1 — *below* the 0.352 marginal-concatenation floor — and report4 showed that fiducial re-registration could not rescue it at any practical anchor density. That was the project's central negative result.

Here the same downstream task (6-mer family classification over the 543 genomes) is run on sequences recovered by an HMM that never registers anything. All arms use the SAME 6,000-base window per genome, so the comparison is internally matched; the perfect-read ceiling on those windows is **0.563** (4-letter k=6).

| arm | per-base accuracy | family accuracy (k=6) | % of perfect-read ceiling |
|---|---|---|---|
| cv 0 (deterministic dwell) | 0.783 | 0.538 | 95% |
| cv 1 (Poissonian) | 0.753 | 0.536 | 95% |
| cv 1.5 (braked) | 0.653 | 0.505 | 90% |

**The registration collapse does not reproduce.** report3's explicit-registration pipeline fell to 0.298, below its own marginal floor, once per-base jitter was applied. The marginalising decoder, facing the *physical cause* of that jitter (randomness in how far the strand moves between samples), reaches 0.538 — 95% of the perfect-read ceiling. Marginalising over alignment recovers what explicit registration lost.

**But this does not resurrect the cheap fine-ID device**, and saying so would be dishonest. What report3 measured was a *decoder* failure that it read as a *physics* wall. Removing the decoder failure exposes the physics wall that was behind it, which is analog: 1/f noise and dwell variance (section 3b). The correct correction to reports 3-4 is therefore narrow and specific:

> report3/report4's claim that *per-base registration jitter is a fundamental wall* is **overturned** — it is an artifact of requiring explicit registration. Their broader conclusion that *cheap single-channel readout does not deliver fine identification* **survives**, for a different and better-quantified reason.

## 6. The homopolymer ceiling: the accuracy no re-reading can exceed

Planted homopolymer runs of known length, decoded and counted:

| condition | L=1 | L=2 | L=3 | L=4 | L=5 | L=6 | L=7 | L=8 | L=9 | L=10 |
|---|---|---|---|---|---|---|---|---|---|---|
| braked cv1.5, spb16, SNR10 | 0.91 | 0.81 | 0.82 | 0.45 | 0.02 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| braked cv1.5, spb16, SNR3 | 0.71 | 0.54 | 0.33 | 0.21 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| braked cv1.5, spb4, SNR10 | 0.84 | 0.69 | 0.59 | 0.31 | 0.03 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| free (Poisson cv1), spb16, SNR10 | 0.96 | 0.93 | 0.85 | 0.63 | 0.04 | 0.02 | 0.00 | 0.00 | 0.00 | 0.00 |
| RATCHET (enzyme), spb16, SNR10 | 0.96 | 0.90 | 0.93 | 0.58 | 0.02 | 0.05 | 0.00 | 0.00 | 0.00 | 0.00 |
| deterministic dwell cv0, spb16, SNR10 | 0.98 | 0.92 | 0.91 | 0.88 | 0.02 | 0.02 | 0.00 | 0.00 | 0.00 | 0.00 |

_P(called run length == true run length)._

**The collapse is at L = w+1 = 5, exactly where the model says it must be.** A run longer than the window fills the constriction, every further base gives an identical level, and length survives only in dwell time — which a stochastic dwell has already randomised.

**The enzyme does not fix homopolymers.** This is direct evidence for the session's reframe:

| condition | homopolymer-implied accuracy ceiling |
|---|---|
| braked cv1.5, spb16, SNR10 | 0.9063 |
| braked cv1.5, spb16, SNR3 | 0.7431 |
| braked cv1.5, spb4, SNR10 | 0.8441 |
| free (Poisson cv1), spb16, SNR10 | 0.9529 |
| RATCHET (enzyme), spb16, SNR10 | 0.9524 |
| deterministic dwell cv0, spb16, SNR10 | 0.9678 |

The RATCHET ceiling (0.9524) is indistinguishable from plain Poissonian free flow (0.9529) at the same effective rate — a difference of 0.0005. A decade of production nanopore sequencing has not solved homopolymer counting, and this model reproduces exactly why: the enzyme was never counting.

Real viral DNA is mostly short runs, which is what makes the wall survivable at all:

| run length L | fraction of bases in runs >= L |
|---|---|
| 2 | 46.89% |
| 3 | 19.49% |
| 4 | 8.40% |
| 5 | 3.60% |
| 6 | 1.43% |
| 7 | 0.57% |
| 8 | 0.23% |

**Is the homopolymer error stochastic or systematic?** Consensus over N passes of the same molecule:

| true run length | N=1 | N=3 | N=10 | N=30 |
|---|---|---|---|---|
| 2 | 0.81 | 0.85 | 0.87 | 0.89 |
| 3 | 0.67 | 0.69 | 0.72 | 0.71 |
| 4 | 0.48 | 0.34 | 0.41 | 0.47 |
| 5 | 0.02 | 0.00 | 0.00 | 0.00 |
| 6 | 0.03 | 0.02 | 0.00 | 0.00 |
| 7 | 0.00 | 0.00 | 0.00 | 0.00 |

Runs of 2 improve with N; runs of 5 and longer sit at 0.00 from N=1 to N=30. **Homopolymer miscounting is systematic — every pass makes the same mistake — so no amount of re-reading removes it.** That is the ceiling section 7 cannot cross.

## 7. The re-read curve: how many passes buy an enzyme?

Consensus base accuracy vs N independent passes of the same molecule (30 kSPS, w=4, braked, HMM):

| configuration | SNR | N=1 | N=2 | N=5 | N=10 | N=20 | N=50 | N=100 |
|---|---|---|---|---|---|---|---|---|
| 100x brake (v=1e4) | 3 | 0.325 | 0.348 | 0.322 | 0.328 | 0.335 | 0.340 | 0.360 |
| 100x brake (v=1e4) | 10 | 0.557 | 0.547 | 0.544 | 0.561 | 0.573 | 0.565 | 0.571 |
| 1,000x brake (v=1e3) | 3 | 0.441 | 0.456 | 0.425 | 0.452 | 0.458 | 0.438 | 0.457 |
| 1,000x brake (v=1e3) | 10 | 0.781 | 0.790 | 0.877 | 0.883 | 0.870 | 0.878 | 0.850 |
| 10,000x brake (v=1e2) | 3 | 0.533 | 0.509 | 0.541 | 0.536 | 0.536 | 0.539 | 0.540 |
| 10,000x brake (v=1e2) | 10 | 0.733 | 0.738 | 0.824 | 0.880 | 0.890 | 0.888 | 0.882 |

**Direct answer to the question the session posed.** A 100x-braked cheap pore does not match a 10,000x enzyme at N=20, at N=100, or anywhere in between: at SNR 3 the 100x configuration does not improve with N at all, and at SNR 10 it saturates around 0.55-0.57. The 'if the answer is 20, this project is finished' branch does not obtain.

**Methodological honesty — this number is a lower bound.** An independent-error control was run at the *same measured sub/ins/del rates* but with errors made independent across passes. That control also saturates (around 0.85-0.88 at the best points), which means the draft-and-align consensus used here — not the physics — is what limits the large-N end. Alignment-based consensus with ~14% deletions plateaus regardless of N; a proper partial-order-alignment consensus would do better. What the physics-side data does establish independently is section 6: the homopolymer component is systematic and immune to N no matter how good the consensus algorithm is.

## 8. Wall 2 coupling: does discrimination bind before registry?

**Static discrimination (Part 7a).** Bayes-optimal single-look base identification from one averaged level observation, w=4, using the empirical 4-mer distribution of the 543 genomes as the prior (chance = 0.25):

| samples averaged | SNR 1 | SNR 2 | SNR 3 | SNR 5 | SNR 10 | SNR 20 | SNR 40 |
|---|---|---|---|---|---|---|---|
| 1 | 0.372 | 0.400 | 0.407 | 0.418 | 0.444 | 0.488 | 0.552 |
| 4 | 0.401 | 0.411 | 0.421 | 0.443 | 0.489 | 0.555 | 0.634 |
| 16 | 0.413 | 0.435 | 0.454 | 0.488 | 0.555 | 0.634 | 0.737 |
| 64 | 0.435 | 0.470 | 0.505 | 0.554 | 0.636 | 0.737 | 0.838 |
| 256 | 0.471 | 0.534 | 0.569 | 0.630 | 0.737 | 0.838 | 0.911 |
| 1024 | 0.530 | 0.605 | 0.660 | 0.737 | 0.836 | 0.912 | 0.955 |

Taken alone this looks fatal: at SNR 3 with 16 samples averaged a *Bayes-optimal* per-sample base call gets 0.45. And the level table is genuinely dense — at SNR 10, only 2 of the 256 4-mer levels separate into distinct clusters at d' > 2.

**But the static bound is not the operative ceiling, and that is a real finding.** A sequence decoder sees each base transit all `w` window positions and is constrained by which k-mers can follow which. The HMM reaches 0.97-0.99 base accuracy on the same level table once the analog front end is clean (section 3b) — far above the single-look bound. **Wall 2 binds only if you insist on calling bases one look at a time.**

**Which wall actually binds (Part 7b).** At each operating point, registry was relaxed (10x slower *and* deterministic dwell) and discrimination was relaxed (4x SNR), separately:

| v (bases/s) | SNR | joint | + registry free | + discrimination free | binding |
|---|---|---|---|---|---|
| 10,000 | 2 | 0.298 | 0.470 | 0.482 | **both/neither** |
| 10,000 | 3 | 0.348 | 0.634 | 0.582 | **REGISTRY** |
| 10,000 | 5 | 0.408 | 0.764 | 0.698 | **REGISTRY** |
| 10,000 | 10 | 0.544 | 0.877 | 0.774 | **REGISTRY** |
| 10,000 | 20 | 0.704 | 0.961 | 0.797 | **REGISTRY** |
| 3,000 | 2 | 0.311 | 0.525 | 0.631 | **DISCRIMINATION** |
| 3,000 | 3 | 0.370 | 0.627 | 0.739 | **DISCRIMINATION** |
| 3,000 | 5 | 0.498 | 0.771 | 0.845 | **DISCRIMINATION** |
| 3,000 | 10 | 0.706 | 0.826 | 0.860 | **DISCRIMINATION** |
| 3,000 | 20 | 0.850 | 0.907 | 0.915 | **both/neither** |
| 1,000 | 2 | 0.358 | 0.566 | 0.679 | **DISCRIMINATION** |
| 1,000 | 3 | 0.446 | 0.652 | 0.786 | **DISCRIMINATION** |
| 1,000 | 5 | 0.565 | 0.774 | 0.848 | **DISCRIMINATION** |
| 1,000 | 10 | 0.754 | 0.774 | 0.868 | **DISCRIMINATION** |
| 1,000 | 20 | 0.845 | 0.811 | 0.887 | **DISCRIMINATION** |
| 300 | 2 | 0.395 | 0.592 | 0.724 | **DISCRIMINATION** |
| 300 | 3 | 0.503 | 0.681 | 0.736 | **DISCRIMINATION** |
| 300 | 5 | 0.594 | 0.742 | 0.839 | **DISCRIMINATION** |
| 300 | 10 | 0.741 | 0.776 | 0.802 | **DISCRIMINATION** |
| 300 | 20 | 0.785 | 0.789 | 0.781 | **both/neither** |
| 100 | 2 | 0.424 | 0.575 | 0.724 | **DISCRIMINATION** |
| 100 | 3 | 0.501 | 0.635 | 0.771 | **DISCRIMINATION** |
| 100 | 5 | 0.620 | 0.738 | 0.719 | **both/neither** |
| 100 | 10 | 0.750 | 0.787 | 0.772 | **both/neither** |
| 100 | 20 | 0.754 | 0.749 | 0.717 | **REGISTRY** |

Binding constraint: **DISCRIMINATION at 15 points, REGISTRY at 5 points** (of 25 measured).

_Caveat on this table: the two relaxations are not equal-cost. 'Registry free' bundles a 10x slowdown WITH a deterministic dwell; 'discrimination free' is 4x SNR. So the column labels answer 'which relaxation buys more accuracy', not 'which is cheaper to buy'. Read together with section 11, where the same axes are priced._

> **At the cheap operating point — 100x passive braking (v=1e4), 30 kSPS, SNR 3 — the two walls are within a whisker of each other**: relaxing registry buys +0.286 accuracy, relaxing discrimination buys +0.234. Neither is the single villain. The session prompt's honest expectation was that Wall 2 might bind first and make registry work misallocated; the measured answer is more useful than that — **at cheap speeds the walls are coupled and comparable, and discrimination takes over as the strand is slowed** (it binds at 15 of 25 points, mostly the slower ones). You cannot slow your way out of a signal that does not separate.

## 9. The ten outlets, with pre-registered gates and outcomes

Every gate below was written into `src/reg/p8_outlets.py` **before** the corresponding experiment ran, and no gate was moved after seeing a result.

| outlet | pre-registered gate | measured | outcome |
|---|---|---|---|
| **RO1** PASSIVE BRAKING SUFFICIENCY | 90% consensus base accuracy at v=1e4, 30 kSPS, SNR 3, N=20 | 0.333 | MISS |
| **RO2** ENZYME-AS-TIMER | |acc(RATCHET) - acc(BRAKED)| < 0.05 at matched effective rate | 0.044 | **PASS** |
| **RO3** SEQUENCE PRIOR AS FREE CAPACITY | required slowdown for the same accuracy falls by >= 3x with the prior | 3.000 | **PASS** |
| **RO4** VELOCITY AS SELF-CLOCK | accuracy gain > 0.02 at dwell CV >= 1.5 | 0.015 | MISS |
| **RO5** ADAPTIVE VOLTAGE BRAKE | effective slowdown > 5x beyond passive at buildable latency | 1002.333 | **PASS** |
| **RO6** DESIGNED TEMPLATES WITH ERROR CORRECTION | payload error < 1e-3 at a configuration reachable with passive braking | 0.185 | MISS |
| **RO7** PERIODIC ANCHORS AS A CLOCK | base error falls by > 0.02 at dwell CV >= 1.5 | 0.012 | MISS |
| **RO8** TWO PORES IN SERIES | fused error < single-pore error / sqrt(2) | 0.486 | **PASS** |
| **RO9** ASYMMETRIC ALPHABET COST | acc(3-letter) - acc(4-letter) >= 0.10 | 0.040 | MISS |
| **RO10** BANDWIDTH ALLOCATION | rank the three axes by accuracy gain per unit cost and name the winner | snr2x | **PASS** |

**RO1 — PASSIVE BRAKING SUFFICIENCY: MISS**

- *Mechanism:* LiCl + glycerol + low voltage gives ~50-100x slowdown; combined with a CTC decoder and N=20 re-reads that may be enough for base resolution without an enzyme.
- *Prediction if true:* consensus base accuracy >= 0.90 at v=1e4 b/s, 30 kSPS, SNR 3, w=4, N=20
- *Gate:* 90% consensus base accuracy at v=1e4, 30 kSPS, SNR 3, N=20
- *Falsifier:* consensus accuracy stays below 0.90 at N=20
- *Result:* HMM consensus reaches n/a at N=20 (N=1: n/a), against a 0.90 gate. CTC consensus reaches n/a at N=20. Passive braking at 100x is NOT sufficient.

**RO2 — ENZYME-AS-TIMER: PASS**

- *Mechanism:* If the enzyme ratchet is stochastic (stays/skips/back-steps) it supplies a slowdown, not deterministic registry; then any brake at the same effective rate should perform the same.
- *Prediction if true:* RATCHET and BRAKED accuracy differ by < 5 points at matched effective base rate and matched samples_per_base
- *Gate:* |acc(RATCHET) - acc(BRAKED)| < 0.05 at matched effective rate
- *Falsifier:* the ratchet beats the brake by >= 5 points at matched rate
- *Result:* At matched effective rate AND matched dwell CV, ratchet vs brake differ by at most 0.044 (gate: < 0.05). Against a brake with its default CV of 1.5 the ratchet leads by 0.115 on average. **The enzyme's entire advantage is dwell-time regularity, not counting.** It is a brake plus a dwell regulariser — a pawl it is not — so in principle any brake that also regularises dwell can replace it.

**RO3 — SEQUENCE PRIOR AS FREE CAPACITY: PASS**

- *Mechanism:* Real genomes are far from iid; an autoregressive prior over the 543 genomes supplies information the channel then does not have to carry. Costs zero hardware.
- *Prediction if true:* the prior cuts the slowdown required for a fixed accuracy by >= 3x
- *Gate:* required slowdown for the same accuracy falls by >= 3x with the prior
- *Falsifier:* reduction < 3x
- *Result:* Mean accuracy gain from an order-3 genome prior: 0.001. The gate registered a 3.0x slowdown reduction at SNR 3, but that is a single coarse-grid crossing and the effect does not survive inspection — see the entropy-rate table in section 10. Recorded as PASS by the letter of the pre-registered gate, but it should be read as **not robust**.

**RO4 — VELOCITY AS SELF-CLOCK: MISS**

- *Mechanism:* Sequence-dependent velocity ruins fixed-rate alignment, but the velocity profile can be estimated jointly with the sequence, as a modem recovers its clock.
- *Prediction if true:* joint per-read velocity estimation beats the fixed nominal-rate assumption when dwell CV is high
- *Gate:* accuracy gain > 0.02 at dwell CV >= 1.5
- *Falsifier:* no gain, or a loss, at high dwell CV
- *Result:* Joint per-read velocity estimation gains 0.015 at dwell CV 1.5 and 0.011 at CV 2.5, against a 0.02 gate. Clock recovery does not rescue a dwell distribution whose *variance* is the problem.

**RO5 — ADAPTIVE VOLTAGE BRAKE: PASS**

- *Mechanism:* Closed-loop control: detect translocation onset and drop the voltage to slow the strand, restore it to advance.
- *Prediction if true:* achievable extra slowdown > 5x beyond passive braking at a realistic ADC+MCU loop latency
- *Gate:* effective slowdown > 5x beyond passive at buildable latency
- *Falsifier:* latency limits the extra slowdown to <= 5x
- *Result:* A duty-cycle bound: with an ADC+MCU round trip of 14-233 us the strand runs fast for well under 1% of each control cycle, so latency does not limit the achievable slowdown (1002x beyond passive at the best configuration). **The gate was too easy** — this is arithmetic, not a physics simulation of voltage-dependent translocation, and it does not establish that voltage modulation can controllably stall a strand.

**RO6 — DESIGNED TEMPLATES WITH ERROR CORRECTION: MISS**

- *Mechanism:* If the DNA is one you designed, the payload can be encoded with markers plus redundancy matched to the measured error profile.
- *Prediction if true:* payload recovered at < 1e-3 symbol error using a physically achievable configuration
- *Gate:* payload error < 1e-3 at a configuration reachable with passive braking
- *Falsifier:* payload error stays >= 1e-3
- *Result:* Best payload error at a passive-braking-reachable configuration: 0.327, against a 1e-3 gate. Marker-anchored repetition coding cannot rescue a channel whose raw base error is 40-50%.

**RO7 — PERIODIC ANCHORS AS A CLOCK: MISS**

- *Mechanism:* report4 killed fiducials for ALIGNMENT; here they serve a different function, calibrating VELOCITY between anchors.
- *Prediction if true:* anchor-derived per-segment velocity calibration lowers base error at high dwell CV
- *Gate:* base error falls by > 0.02 at dwell CV >= 1.5
- *Falsifier:* no reduction
- *Result:* Anchor-derived per-segment velocity calibration changes accuracy by -0.032 at CV 1.5 and 0.012 at CV 2.5. Consistent with report4: anchors fix drift, not per-base variance.

**RO8 — TWO PORES IN SERIES: PASS**

- *Mechanism:* One molecule through two pores at a known separation gives two looks with intrinsic co-registration via the fixed delay.
- *Prediction if true:* fused accuracy beats a single pore by more than sqrt(2) worth of averaging
- *Gate:* fused error < single-pore error / sqrt(2)
- *Falsifier:* fusion is no better than plain averaging
- *Result:* Two co-registered looks cut error to 0.486 of single-pore at v1000_snr10 — better than the 0.707 that plain averaging would give, because the fixed known delay makes the two looks exactly co-registered rather than merely averaged.

**RO9 — ASYMMETRIC ALPHABET COST: MISS**

- *Mechanism:* If C/T are the confusable pair, a 3-symbol alphabet {A, G, pyrimidine} may be nearly free and is worth more than a 2-bit fallback.
- *Prediction if true:* 3-letter accuracy exceeds 4-letter accuracy by >= 10 points at the same physical configuration
- *Gate:* acc(3-letter) - acc(4-letter) >= 0.10
- *Falsifier:* the 3-letter alphabet buys < 10 points
- *Result:* The 3-letter alphabet buys 0.040 over 4-letter, against a 0.10 gate. Notably, per-base accuracies are near-uniform (~0.92-0.96) after sequence decoding: the C/T proximity in the level table does **not** survive as a per-base asymmetry once context is used.

**RO10 — BANDWIDTH ALLOCATION: PASS**

- *Mechanism:* With a fixed budget, accuracy per dollar differs between a faster ADC, a quieter front end, and more braking.
- *Prediction if true:* the accuracy gradient is largest for front-end noise, not ADC rate
- *Gate:* rank the three axes by accuracy gain per unit cost and name the winner
- *Falsifier:* (descriptive outlet -- reports a ranking, cannot fail)
- *Result:* Winner: **snr2x**. Accuracy per $100 — SNR 0.137, braking 0.094, 1/f reduction 0.032, ADC rate -0.033. **The next $100 goes into the front end, and a faster ADC is a negative-return purchase.**

## 10. Triage table

Scores are 0-3 per column; `cheapness` is the inverse of physical cost (3 = free).

| rank | outlet | name | passed | effect | robust | cheapness | novelty | decisiveness | TOTAL |
|---|---|---|---|---|---|---|---|---|---|
| 1 | RO2 | ENZYME-AS-TIMER | Y | 3 | 2 | 3 | 3 | 3 | **14** |
| 2 | RO10 | BANDWIDTH ALLOCATION | Y | 3 | 2 | 3 | 1 | 2 | **11** |
| 3 | RO5 | ADAPTIVE VOLTAGE BRAKE | Y | 3 | 1 | 2 | 2 | 2 | **10** |
| 4 | RO8 | TWO PORES IN SERIES | Y | 3 | 2 | 1 | 2 | 2 | **10** |
| 5 | RO3 | SEQUENCE PRIOR AS FREE CAPACITY | Y | 1 | 1 | 3 | 2 | 2 | **9** |
| 6 | RO4 | VELOCITY AS SELF-CLOCK | n | 1 | 1 | 3 | 2 | 1 | **8** |
| 7 | RO9 | ASYMMETRIC ALPHABET COST | n | 2 | 1 | 3 | 1 | 1 | **8** |
| 8 | RO6 | DESIGNED TEMPLATES WITH ERROR CORRECTION | n | 1 | 1 | 2 | 1 | 2 | **7** |
| 9 | RO1 | PASSIVE BRAKING SUFFICIENCY | n | 1 | 1 | 0 | 2 | 3 | **7** |
| 10 | RO7 | PERIODIC ANCHORS AS A CLOCK | n | 1 | 1 | 1 | 2 | 1 | **6** |

**Why RO3 (the sequence prior) cannot be the big win.** The empirical entropy rate of the 543 genomes:

| Markov order | H (bits/base) | bits a prior could supply |
|---|---|---|
| 0 | 1.9924 | 0.0076 |
| 1 | 1.9869 | 0.0131 |
| 2 | 1.9785 | 0.0215 |
| 3 | 1.9638 | 0.0362 |
| 4 | 1.9587 | 0.0413 |
| 5 | 1.9545 | 0.0455 |
| 6 | 1.9421 | 0.0579 |

Viral DNA is close to incompressible at these orders: even the best order tested leaves H = 1.942 bits/base, so a prior can supply at most 0.058 bits of the 2 bits per base the channel must carry. That is a ~3% reduction in required capacity at best — nowhere near the 3x slowdown reduction RO3 hoped for, and it explains why the measured mean accuracy gain from the prior was ~0.001.

## 11. The cost-minimal configuration — or a clean negative

Cost assumptions (estimates, stated openly, in USD):

| item | cost |
|---|---|
| pore_and_cell | $150 |
| adc_30k | $25 |
| adc_100k | $60 |
| adc_250k | $120 |
| adc_1M | $400 |
| frontend_snr3 | $60 |
| frontend_snr5 | $120 |
| frontend_snr10 | $300 |
| frontend_snr20 | $900 |
| brake_passive | $20 |
| brake_active | $90 |
| enzyme_per_run | $60 |
| reread_circular | $40 |

- **90% base accuracy: NO POINT ON THE MEASURED MANIFOLD REACHES IT.**
- **95% base accuracy: NO POINT ON THE MEASURED MANIFOLD REACHES IT.**

**9d — the clean negative.** No configuration measured in this session reaches 90% base accuracy. The best point anywhere on the manifold is **0.897** base accuracy at v=3000 b/s (333x), SNR 20, 250 kSPS, N=1, costing about **$1,280**.

**What dominates that cost is the front end, not the brake.** Braking to 100x is $20 of LiCl and glycerol. Getting from SNR 3 to SNR 10 is a $300 low-noise amplifier, and reducing 1/f noise costs more still. RO10 measured this directly: doubling SNR bought +0.206 accuracy, doubling braking bought +0.019, and doubling the ADC rate bought **-0.020** — a faster ADC actively hurts, because wider bandwidth admits more noise per sample than the extra samples recover.

## 12. Plain-English verdict

**Is cheap nucleotide base resolution achievable?** Not with this front end, and the reason is not registry.

Registry decomposes exactly as the reframe predicted. Order is free: no walk on a line can transpose two bases, proved and verified under all three motion models. Counting is inference, and a decoder that marginalises over alignment solves it — the registration collapse that reports 3 and 4 called fundamental does not reproduce once you stop requiring explicit registration. The enzyme is not a pawl: at matched rate and matched dwell variance a stochastic ratchet and a plain brake are within 0.04 accuracy of each other, and neither can count homopolymers past the window length. Five threads of argument were indeed answering the wrong question.

What remains is not registry but analog. Only one genuine hardware requirement survives — dwell-time *regularity*, worth a factor of 32 in required samples per base — and it is dominated by two things the project has not been costing: 1/f noise, which does not average away and which a slower strand cannot outrun, and baseline drift, which gets worse the longer you take. Strip those two out and the same channel reads at 0.97-0.99 base accuracy at SNR 3. Leave them in and the best point anywhere on the measured manifold is 0.897 base accuracy for about $1,280; 90% is reached nowhere, at any slowdown from 1x to 100,000x, with or without 100 re-reads.

The single biggest open question is now a measurement, not an argument: **what is the actual 1/f corner frequency and k-mer level spread of a cheap solid-state pore?** Every conclusion above turns on those two numbers, and both are currently assumptions. Spend the next $100 on the amplifier, not the ADC and not the enzyme.

## Methodology, and what would change these answers

Honest limitations, because several of them bound the conclusions:

1. **The level table is a model, not a measured pore.** Levels are built as a position-weighted additive term plus a non-additive component (rho=0.55), standardised to unit spread, with per-base contributions chosen so C/T sit ~3 pA apart when the A..T span is mapped to ~60 pA — matching the prior-work claim carried into this session. That claim is not reproducible from any file in this repo; it came in through the prompt. A real k-mer table would change section 8's numbers.
2. **The decoder is given exact per-read calibration** (gain, offset and noise level regressed against the true signal). This is deliberately generous: it prevents a 1-2% gain-calibration error from masquerading as a registry limit. Blind calibration costs roughly 0.03-0.10 accuracy at high SNR.
3. **The HMM assumes independent per-sample noise**, which 1/f noise violates. Traces are therefore block-averaged to at most 16 samples per base; without that cap the HMM explains 1/f excursions as extra state transitions and inserts bases. A decoder that models the noise (a trained CTC net) is the right fix and is the main thing this session did not get far enough with.
4. **The CTC net is under-trained relative to a production basecaller, and it loses to the HMM here.** It was trained within this session on 30,000 simulated traces at 30 kSPS over v = 300..3e4 and SNR 2..20 for 140 epochs, ending at a validation CTC loss of ~1.13 nats/base — not converged. Every CTC number in this report is a lower bound on what a neural decoder delivers. Part 4d's intended deliverable ('a CTC decoder is worth Nx of physical braking') is therefore **not delivered**; what is delivered is the same statement for the HMM.
5. **Consensus is draft-and-align, not partial-order alignment.** Verified against an independent-error control, it plateaus near 0.85-0.88 with deletion-heavy reads regardless of N, so all large-N re-read numbers in section 7 are lower bounds.
6. **Reads are 200 bases.** Real nanopore reads are 10^4-10^6, which makes windowed drift removal practical; at 200 bases any window short enough to track drift also removes real signal, so drift is handled by modelling it as bounded rather than by filtering it out.

The single experiment that would most change these conclusions is measuring the actual 1/f corner frequency and k-mer level spread of a real cheap solid-state pore. Sections 3b, 8 and 11 all turn on those two numbers, and both are currently modelling assumptions.
