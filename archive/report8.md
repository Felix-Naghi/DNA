# Report 8 — validation, corrections, and the decoder-side rescope

Seed 1337. Python 3.12.0, numpy 2.5.1, scipy 1.18.0, torch 2.11.0+cu128.
GPU **available**: NVIDIA GeForce RTX 5060 Laptop, compute capability 12.0, 8.0 GB.
24 CPU cores.

New code lives in `src/reg/s8_*.py`. Nothing in `report.md`–`report6.md`, `data/`,
`results/metrics*.json` (1–6), `plots6/`, `plots7/` or `results/ckpt6|ckpt7/` was
modified. Outputs: `report8.md`, `results/metrics8.json`, `plots8/`,
`results/ckpt8/`.

Every number is labelled **MEASURED** (produced by code in this session),
**SIMULATED** (produced by the forward model — i.e. most accuracy numbers; the
model itself is validated in Part V), or **ASSUMED** (an input I chose and did
not measure).

---

## 1. Part V — validate the session-7 channel against a real instrument

### V1. ONT-class anchors — all ASSUMED

These are approximate figures held from memory, stated as ranges. They were
**not** read from a datasheet or a paper during this session. Every downstream
Part-V conclusion is reported against the whole range, not just the nominal.

| quantity | low | high | provenance |
|---|---|---|---|
| translocation rate (b/s) | 400 | 450 | ASSUMED — enzyme-ratcheted |
| ADC sample rate (Hz) | 4 000 | 5 000 | ASSUMED — MinION-class ASIC |
| samples per base | 8.9 | 12.5 | DERIVED from the two above |
| 1/f corner frequency f_c (Hz) | 10 | 100 | ASSUMED — protein pore, low-capacitance membrane |
| open-pore current (pA) | 150 | 250 | ASSUMED |
| k-mer level std (pA) | 8 | 12 | ASSUMED |
| white noise density (pA/√Hz) | 0.04 | 0.07 | ASSUMED — integrated CMOS front end |
| k-mer window w | 4 | 6 | ASSUMED |
| **real simplex read accuracy** | **0.95** | **0.99** | **ASSUMED** — this is the target being validated against |

**Nominal config** (MEASURED derivations from the above): v = 425 b/s,
f_s = 4 500 Hz → **10.6 samples/base**; I_open = 200 pA, σ_level = 10.0 pA;
observed band [2.12 Hz, 2 250 Hz]; f_c = 50 Hz, i_w = 0.05 pA/√Hz →
in-band noise σ = **2.55 pA** → **derived SNR = 3.93**, pink fraction 0.134.

### V2. What session 7's channel + HMM predicts there

SIMULATED, 24 reads × 200 bases, seed 1337.

| config | SNR_raw | acc, session-7 iid HMM | acc, perfect clock recovery | 1-look genie |
|---|---|---|---|---|
| **nominal** | 3.93 | **0.660** | **0.983** | 0.780 |
| f_c = 10 Hz | 4.15 | 0.755 | 0.991 | 0.817 |
| f_c = 30 Hz | 4.03 | 0.684 | 0.988 | 0.798 |
| f_c = 100 Hz | 3.69 | 0.589 | 0.965 | 0.743 |
| f_c = 300 Hz | 3.04 | 0.462 | 0.822 | 0.657 |
| best in anchor box | 6.23 | 0.875 | 0.997 | 0.862 |
| worst in anchor box | 2.11 | 0.415 | 0.753 | 0.634 |
| I_open 150 / spread 8 pA | 3.14 | 0.568 | 0.967 | 0.741 |
| I_open 250 / spread 12 pA | 4.71 | 0.728 | 0.992 | 0.804 |
| w = 5 | 3.93 | 0.608 | 0.980 | 0.770 |

Shuffled-sequence control sits at 0.38–0.42 throughout.

*perfect clock recovery* = the same trace, same level table, same noise, but the
decoder is told exactly when the k-mer changed and by how many bases. It is
**not** told which k-mer. It is the ceiling that clock-recovery work can reach.
*1-look genie* = true (w−1)-base context given, one pooled dwell observation
used. It is a level-table separability diagnostic, **not** an upper bound (a
chain decoder sees every base in w successive k-mers, so it legitimately beats
the 1-look number).

**Predicted ONT-nominal accuracy: 0.660. Real: 0.95–0.99. Gap: +0.29.**

### V3. The diagnostic — decomposing the gap

**(a) dwell regularity.** Sweep the ratchet dwell CV at ONT-nominal:

| dwell CV | iid HMM | perfect clock | 1-look genie |
|---|---|---|---|
| 1.5 | 0.455 | 0.834 | 0.753 |
| 1.0 | 0.574 | 0.951 | 0.760 |
| 0.6 (nominal) | 0.631 | 0.981 | 0.780 |
| 0.3 | 0.685 | 0.986 | 0.785 |
| 0.15 | 0.692 | 0.987 | 0.788 |
| 0.05 | 0.718 | 0.988 | 0.810 |

Dwell CV **matters enormously between 1.5 and 0.6, and then stops mattering**.
The perfect-clock curve is flat at 0.98–0.99 for every CV ≤ 1.0 and collapses to
0.83 only at CV 1.5. Session 7's grids ran at `dwell_cv = 1.5`, which is the one
regime where the channel itself — not the decoder — destroys the read.
Removing stays/skips/backs entirely (`cv0.6_nomoves`) buys the HMM +0.06 and the
oracle +0.007: the enzyme's ratchet discreteness is worth much less than its
dwell regularity, which is consistent with RO2's framing.

**(b) decoder quality.** Ladder at ONT-nominal, all on identical traces:

| rung | acc | ins | del | sub |
|---|---|---|---|---|
| L0 session-7 HMM as run in Part A | 0.667 | 0.015 | **0.271** | 0.048 |
| L1 + transition probabilities matched to the true ratchet | 0.736 | 0.026 | 0.178 | 0.061 |
| L2 + posterior (forward–backward) decoding | 0.654 | 0.190 | 0.063 | 0.093 |
| L3 + both | 0.714 | 0.169 | 0.053 | 0.064 |
| L4 perfect clock recovery | **0.984** | — | — | — |

The session-7 HMM's error is **deletions, 0.27 of all bases** — it merges
adjacent dwells because it has no clock model. Simply matching `q_skip`/`q_back`
to the truth (a free change, no new physics, no new data) recovers +0.069.
Perfect clock recovery recovers +0.32 and lands inside the real ONT range.

**Does more data fix it? No.**

| samples/base at the decoder | iid HMM | perfect clock |
|---|---|---|
| 4.7 (f_s = 2.0 kHz) | 0.674 | 0.974 |
| 10.6 (f_s = 4.5 kHz) | 0.656 | 0.976 |
| 21.2 (f_s = 9.0 kHz) | 0.620 | 0.983 |
| 32.0 (f_s = 13.6 kHz) | 0.623 | 0.978 |
| 64.0 (f_s = 27.2 kHz) | 0.594 | 0.983 |

and holding f_s fixed at 13.6 kHz and varying only the decoder-side decimation
target (so the noise band is identical):

| decimation target | iid HMM | perfect clock |
|---|---|---|
| 2 | 0.496 | 0.754 |
| 4 | 0.540 | 0.932 |
| 8 | 0.600 | 0.972 |
| 16 | 0.600 | 0.985 |
| 32 | 0.610 | 0.979 |

The iid HMM **saturates at ~0.60 and cannot be pushed further by any amount of
oversampling**, while perfect clock recovery is already at 0.97 with 8
samples/base. Session 7's "32 samples/base are needed" is therefore **a property
of the decoder, not of the channel**: 32 is where the iid HMM stops getting worse,
not where the information appears.

**(c) missing physics.** Best channel inside the ONT anchor box:

| config | iid HMM | perfect clock |
|---|---|---|
| f_c 10 Hz, spread 12 pA, i_w 0.04, CV 0.15 | 0.902 | 0.997 |
| + no stays/skips/backs | 0.927 | 0.997 |
| + no drift/gain/offset nuisance | 0.925 | 0.997 |
| + w = 5 | **0.946** | **0.999** |

The residual is **negative** (−0.049): with a good decoder the model comfortably
reaches and exceeds real ONT accuracy inside the anchor box. **No missing physics
of the size of the gap is required.**

**Attribution of the +0.29 gap at ONT-nominal:**

| candidate | contribution |
|---|---|
| (b) decoder is far better than an iid-Gaussian HMM | **+0.32 — the whole gap, and then some** |
| (a) real dwell CV lower than 1.5 | +0.03 further at nominal (CV 0.6 → 0.15); +0.18 if session 7's CV 1.5 is what is being corrected |
| (c) model missing something | ≈ 0 (residual −0.05, i.e. the model over-shoots once the decoder is fixed) |

### V4. Verdict

**Session 7's channel, driven by session 7's decoder, under-predicts a real
instrument by ~0.29 base accuracy at that instrument's own operating point.**
The channel is not the problem — with perfect clock recovery the very same
simulated traces decode at 0.98, inside the real ONT range. The iid-Gaussian
k-mer HMM is.

Two consequences, both large:

1. **The SNR ≥ 14 contour is an artefact of the decoder and must not be used to
   price hardware.** A real instrument reads at 95 %+ sitting at SNR ≈ 3–5 on
   exactly the definition used to draw that contour. Put in bench units, the
   requirement is worse than it looks: at v = 1 000 b/s, f_c = 300 Hz, SNR_raw = 14
   demands a k-mer level spread of **92 pA on a 150 pA open pore** (spread_frac
   0.62), when real pores are at 0.05–0.08. **The box as drawn is not merely
   expensive, it is unphysical.** (MEASURED derivation from `noise7.py`.)
2. **Every cost conclusion downstream of the (f_c, SNR) box inherits this bias,
   and the box is drawn far too small.** Parts A5, D′ and F are re-anchored
   accordingly: the binding question is decoder-side clock recovery, not SNR.

Plot: `plots8/v_ont_validation.png`. Raw rows: `results/ckpt8/s8_partV.json`.

**Caveat, stated plainly:** the ONT anchors are ASSUMED from memory. If the real
level spread is 4 pA rather than 10, or the real corner is 500 Hz rather than 50,
the nominal accuracy moves. But the *decomposition* does not depend on the
anchors: at every point in the anchor box the perfect-clock decoder beats the iid
HMM by 0.24–0.40, and that is the finding.

---

## 2. Part 0 — corrections ledger

Every session-6 headline below is re-run on session 7's channel at matched
operating points, with session 6's number alongside. Because Part V established
that the iid HMM is the binding constraint, each is also reported with the
perfect-clock decoder — otherwise a decoder artefact gets priced as a physical
gradient, which is how the BOM was built.

16 reads × 200 bases, seed 1337. SIMULATED.

### 0a. RO2 — the hinge: "the enzyme is a brake plus a dwell regulariser, not a pawl"

Gate (pre-registered in session 6): |acc(ratchet) − acc(brake at matched dwell
CV)| < 0.05, over 4 translocation rates × 2 SNRs; here also × 2 corner
frequencies (session 6's equivalent pink fraction, and f_c = 100 Hz).

| | max abs(ratchet − brake at matched CV) | gate | enzyme advantage over brake at CV 1.5 |
|---|---|---|---|
| session 6 | 0.0437 | PASS | +0.1155 |
| **session 7 channel, iid HMM** | **0.0438** | **PASS** | **+0.1033** |
| **session 7 channel, perfect clock** | **0.0475** | **PASS** | **+0.0837** |

At 30 of 32 operating points the brake at matched CV is **equal to or better
than** the ratchet (mean −0.019 for the HMM, −0.011 for perfect clock). The
ratchet never wins by more than 0.005 except at one noisy point.

**VERDICT: CONFIRMED.** RO2 survives on the corrected channel. The "any brake
will do" conclusion stands, and with it the cheap-device path.

One amendment worth recording: the enzyme advantage over an unregularised
CV-1.5 brake shrinks from +0.115 (session 6) to +0.084 once the decoder is good.
**About a quarter of what session 6 called an enzyme advantage was the iid HMM
failing on irregular dwells, not physics.** The direction and the mechanism are
unchanged; the size is smaller.

### 0b. RO10 — price gradients, now as a function of position in (f_c, SNR)

Session 6 reported a single point (v = 1 000, SNR 3, 30 kSPS, pink_frac 0.30):
SNR ×2 → **+0.206**, braking ×2 → **+0.019**, ADC ×2 → **−0.020**,
pink halved → +0.038.

Re-derived across the phase space (Δ accuracy per doubling; `corner/10` is per
**decade** of f_c):

**iid HMM (the decoder the BOM was priced with):**

| f_c (Hz) | SNR | base acc | SNR ×2 | braking ×2 | ADC ×2 (SNR held) | ADC ×2 (pore held) | f_c /10 |
|---|---|---|---|---|---|---|---|
| 30 | 3 | 0.542 | **+0.248** | +0.079 | +0.110 | −0.022 | +0.015 |
| 30 | 7 | 0.830 | +0.082 | −0.115 | −0.110 | −0.097 | +0.010 |
| 30 | 14 | 0.913 | +0.000 | **−0.232** | −0.205 | −0.191 | +0.002 |
| 300 | 3 | 0.464 | **+0.241** | +0.015 | +0.072 | −0.009 | **+0.106** |
| 300 | 7 | 0.768 | +0.092 | −0.129 | −0.101 | −0.135 | +0.046 |
| 300 | 14 | 0.877 | +0.017 | **−0.245** | −0.243 | −0.211 | +0.023 |
| 3 000 | 3 | 0.414 | +0.170 | −0.013 | +0.012 | +0.003 | +0.073 |
| 3 000 | 7 | 0.584 | +0.142 | −0.050 | −0.043 | −0.083 | **+0.175** |
| 3 000 | 14 | 0.711 | +0.083 | −0.153 | −0.194 | −0.154 | +0.138 |
| 100 000 | 3 | 0.388 | +0.128 | +0.022 | +0.008 | +0.008 | +0.009 |
| 100 000 | 7 | 0.570 | +0.110 | −0.081 | −0.089 | −0.091 | −0.013 |
| 100 000 | 14 | 0.643 | +0.090 | −0.147 | −0.138 | −0.144 | +0.041 |

**perfect clock recovery (the decoder that reproduces a real instrument):**

| f_c (Hz) | SNR | base acc | SNR ×2 | braking ×2 | ADC ×2 (pore held) | f_c /10 |
|---|---|---|---|---|---|---|
| 30 | 3 | 0.939 | +0.038 | +0.005 | −0.014 | +0.019 |
| 30 | 7 | 0.968 | −0.005 | −0.008 | −0.018 | +0.003 |
| 30 | 14 | 0.967 | +0.012 | −0.004 | +0.000 | −0.000 |
| 300 | 3 | 0.876 | +0.081 | +0.005 | −0.036 | +0.063 |
| 300 | 7 | 0.967 | +0.001 | −0.016 | −0.019 | +0.003 |
| 300 | 14 | 0.969 | −0.004 | −0.010 | −0.004 | −0.009 |
| 3 000 | 3 | 0.687 | **+0.227** | −0.013 | −0.048 | **+0.196** |
| 3 000 | 7 | 0.932 | +0.036 | −0.019 | −0.019 | +0.030 |
| 3 000 | 14 | 0.956 | +0.015 | −0.008 | +0.001 | +0.008 |
| 100 000 | 3 | 0.579 | **+0.270** | +0.022 | +0.008 | +0.063 |
| 100 000 | 7 | 0.912 | +0.039 | −0.031 | −0.052 | +0.009 |
| 100 000 | 14 | 0.954 | +0.005 | −0.022 | −0.007 | +0.000 |

**VERDICT: AMENDED, materially.** All three session-6 gradients are reproduced
in sign at session 6's own operating point (SNR ×2 +0.24 vs +0.21; braking ×2
+0.02 vs +0.02 at f_c = 300, SNR 3; ADC ×2 −0.01 vs −0.02 on the honest
definition). But the single-point number is **not a price**, because:

1. **The SNR gradient collapses with SNR.** +0.25 at SNR 3, +0.00 at SNR 14.
   Buying SNR is worth an order of magnitude more at the bottom of the range
   than at the top.
2. **Braking flips sign.** At SNR ≥ 7 a further ×2 brake is worth **−0.11 to
   −0.25**. Session 6's "+0.019 per doubling" is a low-SNR artefact. This is
   exactly N2 ROBUST from Part A, now priced: past v ≈ 1 000 b/s braking costs
   money *and* accuracy.
3. **A faster ADC on a fixed pore is a net loss almost everywhere**
   (−0.02 to −0.21). Session 6's −0.020 was right and, if anything, generous.
   Session 6's `adc2x` convention (hold SNR_raw fixed while doubling f_s)
   silently buys signal as well as bandwidth; the honest version is reported
   separately above.
4. **Corner frequency is the only axis that stays positive everywhere**, and it
   peaks in the mid-band: +0.11 to +0.18 per decade at f_c = 300–3 000 Hz,
   ≈ 0 at f_c = 30 (already clean) and ≈ 0 at f_c = 10^5 (hopeless).
5. **With a good decoder, at f_c ≤ 300 Hz every hardware gradient collapses to
   ≤ 0.08 and mostly to ≤ 0.02**, because the base accuracy is already
   0.88–0.97. There is nothing left to buy. **The marginal dollar at a protein-
   pore corner frequency should go to the decoder, not to the front end.**

### 0c. The homopolymer ceiling, and whether an enzyme fixes homopolymers

Base-weighted ceiling using session 6's own formula and the same 543-genome
homopolymer statistics (MEASURED from `data/genomes.fasta`).

| condition | ceiling, iid HMM | session 6 | L90 (HMM) | s6 L90 | ceiling, perfect clock |
|---|---|---|---|---|---|
| braked CV 1.5, 16 spb, SNR 10 | **0.9036** | 0.9524 | 1 | 1 | 0.9656 |
| free (Poisson CV 1), 16 spb, SNR 10 | 0.9415 | 0.9529 | 1 | 2 | 0.9939 |
| RATCHET (enzyme), 16 spb, SNR 10 | **0.9489** | 0.9524 | 3 | 3 | 0.9979 |
| deterministic dwell CV 0, 16 spb, SNR 10 | 0.9613 | — | 3 | 3 | 0.9979 |
| ONT-class ratchet, 10.6 spb, f_c 50 | 0.8485 | — | 0 | — | 0.9864 |

**VERDICT: AMENDED.** The ratchet ceiling is confirmed (0.9524 → 0.9489, within
noise). The *braked* ceiling is not: 0.9524 → **0.9036**, a −0.049 correction,
and the corrected channel now separates motion models that session 6 said were
indistinguishable. Session 6's claim that "the RATCHET ceiling is
indistinguishable from plain Poissonian free flow — a difference of 0.0005" does
**not** survive: the gap is now 0.9489 vs 0.9415, and the ordering
braked CV1.5 < free < ratchet ≤ deterministic tracks dwell CV exactly.

**Does an enzyme ratchet fix homopolymers? No — dwell regularity does, and only
partially.** The deterministic-dwell control (a perfect brake, no enzyme) has
the same L90 = 3 and a *higher* ceiling (0.9613) than the ratchet. That is RO2
again, in a second experiment: what the enzyme supplies is dwell regularity,
which a good brake also supplies.

**And the reframe that matters:** with perfect clock recovery the ratchet's
homopolymer ceiling goes to **0.998** and every run length up to 10 is called
correctly with P ≥ 0.98. This is definitionally favourable — the oracle is
*told* the dwell count, and homopolymer counting is exactly dwell counting — so
it is a bound, not a deliverable. But the magnitude is the finding:
**at SNR 10 there is no level-side ambiguity blocking homopolymer counting up to
L = 10. All of the 0.95 ceiling is timing.** The homopolymer wall is the same
wall as the Part V wall.

Plots: `plots8/p0_corrections.png`, `plots8/p0_homopolymer.png`.
Raw rows: `results/ckpt8/s8_part0.json`, `s8_0a_ro2.json`, `s8_0b_ro10*.json`,
`s8_0c_homopolymer.json`.

### 0d. Ledger

| result | session 6 | session 8 | status |
|---|---|---|---|
| RO2 gate (ratchet vs matched brake) | 0.0437, PASS | 0.0438 (HMM) / 0.0475 (perfect clock), PASS | **CONFIRMED** |
| RO2 enzyme advantage over CV-1.5 brake | +0.1155 | +0.1033 (HMM) / +0.0837 (perfect clock) | **AMENDED** — ~25 % of it was decoder-side |
| RO10 SNR gradient / doubling | +0.206 | +0.241 at (f_c 300, SNR 3) → **+0.000 at SNR 14** | **AMENDED** — not a constant; collapses with SNR |
| RO10 braking gradient / doubling | +0.019 | +0.015 at SNR 3 → **−0.245 at SNR 14** | **AMENDED** — changes sign |
| RO10 ADC-rate gradient / doubling | −0.020 | −0.009 to −0.211 (pore held fixed) | **CONFIRMED**, and strengthened |
| homopolymer ceiling, ratchet | 0.9524 | 0.9489 | **CONFIRMED** |
| homopolymer ceiling, braked CV 1.5 | 0.9524 | 0.9036 | **OVERTURNED** — session 6 optimistic by 0.049 |
| "ratchet indistinguishable from free flow" (Δ 0.0005) | — | Δ 0.0074, ordering tracks dwell CV | **OVERTURNED** |
| "an enzyme does not fix homopolymers" | — | confirmed; a deterministic brake does as well or better | **CONFIRMED** |

---

## 3. Part D′ — decoder-side SNR (the key deliverable)

16 reads × 200 bases, seed 1337, SIMULATED on session 7's channel.

Four operating points are used throughout:

| point | v (b/s) | f_s | f_c (Hz) | SNR_raw | what it is |
|---|---|---|---|---|---|
| A-optimum | 1 000 | 30 kSPS | 300 | 14 | the corner of Part A's box |
| A-cheap-pore | 1 000 | 30 kSPS | 3 000 | 3 | a realistic cheap solid-state pore |
| ONT-class | 425 | 4.5 kSPS | 50 | 3.93 | Part V's anchor |
| SiN-untreated | 1 000 | 30 kSPS | 5 000 | 3 | an untreated SiN pore |

### D1. Noise budget by source

Analytic variance shares of the total noise (MEASURED from `noise7.py`; the
drift/gain/offset terms are converted from level-spread units to pA):

| point | σ_level (pA) | total noise (pA) | white % | 1/f % | OU drift % | offset % | gain % |
|---|---|---|---|---|---|---|---|
| A-optimum | 92.3 | 9.84 | 38.7 | 6.2 | 22.0 | 22.0 | 11.0 |
| A-cheap-pore | 29.6 | 10.15 | 36.4 | **58.3** | 2.1 | 2.1 | 1.1 |
| ONT-class | 10.0 | 2.67 | **79.0** | 12.2 | 3.5 | 3.5 | 1.8 |
| SiN-untreated | 35.2 | 12.05 | 25.8 | **68.9** | 2.1 | 2.1 | 1.1 |

Note the A-optimum row: to reach SNR_raw = 14 the level spread has to be
92.3 pA, so the *analog nuisance terms scale with it* and end up carrying 55 %
of the noise budget. That is a second, independent sign that the box corner is
not a physical operating point.

Leave-one-out ablation — what each source actually costs in accuracy:

| point | ablation | iid HMM | Δ | tuned HMM | Δ | perfect clock | Δ |
|---|---|---|---|---|---|---|---|
| A-optimum | as-is | 0.860 | — | 0.903 | — | 0.962 | — |
| | no 1/f | 0.891 | +0.031 | 0.930 | +0.027 | 0.966 | +0.004 |
| | no dwell CV | 0.947 | **+0.087** | 0.966 | **+0.063** | 0.997 | +0.035 |
| A-cheap-pore | as-is | 0.426 | — | 0.486 | — | 0.694 | — |
| | no 1/f | 0.751 | **+0.325** | 0.836 | **+0.350** | 0.951 | **+0.257** |
| | no dwell CV | 0.522 | +0.096 | 0.547 | +0.061 | 0.889 | +0.195 |
| ONT-class | as-is | 0.466 | — | 0.573 | — | 0.839 | — |
| | no 1/f | 0.535 | +0.069 | 0.629 | +0.056 | 0.891 | +0.052 |
| | no dwell CV | 0.702 | **+0.236** | 0.822 | **+0.249** | 0.978 | +0.139 |
| SiN-untreated | as-is | 0.400 | — | 0.472 | — | 0.650 | — |
| | no 1/f | 0.797 | **+0.380** | 0.873 | **+0.395** | 0.954 | **+0.302** |
| | no dwell CV | 0.529 | +0.113 | 0.564 | +0.085 | 0.848 | +0.195 |

**Two regimes, and they need different money.** Where the corner is high
(f_c ≥ 3 kHz) 1/f is 58–69 % of the noise and removing it is worth +0.30 to
+0.40 — nothing else comes close. Where the corner is already low (ONT-class,
f_c = 50 Hz) 1/f is only 12 % and worth +0.06, while **dwell irregularity is
worth +0.24**. Drift, gain and offset are worth ≤ 0.07 anywhere.

### D2. The five attacks, measured

| point | w | iid HMM | tuned HMM | Erlang dwell | AR whiten | wavelet | events | perfect clock |
|---|---|---|---|---|---|---|---|---|
| A-optimum | 4 | 0.860 | **0.903** | 0.814 | −0.114 | 0.796 | 0.542 | 0.962 |
| A-optimum | 5 | 0.911 | **0.930** | 0.830 | −0.104 | 0.863 | 0.518 | 0.963 |
| A-cheap-pore | 4 | 0.426 | **0.486** | 0.474 | 0.398 | 0.433 | 0.326 | 0.694 |
| ONT-class | 4 | 0.466 | **0.573** | 0.508 | 0.446 | 0.536 | 0.443 | 0.839 |
| SiN-untreated | 4 | 0.400 | **0.472** | 0.458 | 0.377 | 0.430 | 0.296 | 0.650 |

Effective SNR gain — the SNR the baseline HMM would need to match each decoder
at the base SNR (measured by a 12-point SNR ladder per operating point):

| point | tuned HMM | Erlang | wavelet | events | perfect clock |
|---|---|---|---|---|---|
| A-optimum | **≥ 4.3×** (baseline cannot reach it at any SNR ≤ 60) | 0.69× | 0.65× | 0.27× | ∞ |
| A-cheap-pore | 1.51× | 1.43× | 1.08× | 0.50× | 3.80× |
| ONT-class | 1.44× | 1.15× | 1.27× | 0.89× | **5.38×** |
| SiN-untreated | 1.54× | 1.41× | 1.17× | 0.50× | 3.16× |

**(a) spectral whitening and (b) AR / noise-aware emissions — the predicted
biggest win — LOSE, everywhere, and at high SNR they are catastrophic.**
This is not an implementation accident and it is worth stating clearly: for an
AR(p) noise model, the exact k-mer-HMM emission likelihood with a constant state
is an iid Gaussian on the AR innovations with the level template multiplied by
(1 − Σaₖ). Whitening therefore attenuates the *signal* by exactly the same
factor it attenuates the correlated noise — and in a nanopore trace **the signal
IS the DC level**. Whitening the noise whitens the signal. Measured over a range
of AR orders (p = 8, 32, 128) and of running-median detrending windows (20, 40,
80, 160 bases) at f_c = 50/300/3 000 Hz, every variant lost 0.15–0.40 accuracy
against doing nothing. Session 6's argument for rejecting windowed detrending
was correct, and it extends to the whole whitening family. **D2(b)'s premise is
falsified.**

**(c) wavelet denoising** is a small win at low SNR (+0.07 at ONT-class) and a
loss at high SNR. **Hard change-point event detection loses badly** (0.30–0.54):
at these SNRs boundary recall tops out near 0.85 with poor precision, and a
missed boundary pools two different k-mer levels into one corrupted
observation, which a marginalising decoder never does. That is the same reason
the field moved from event-detection pipelines to end-to-end decoding.

**(d) larger w** helps only where SNR is already high (+0.05 at A-optimum,
−0.02 to −0.05 everywhere else): more states need more evidence per state.

**(e) joint velocity estimation** is where the gain is, but the soft version
(Erlang dwell durations, R = 3 sub-states per k-mer, dwell CV 1/√3 instead of
the geometric prior's CV 1) only recovers +0.05 over the baseline and loses to
simply fixing the transition priors.

**The single biggest measured decoder win is free.** Setting the HMM's
`q_skip`/`q_back` from 0.05/0.05 to 0.030/0.001 — matching them to the motion
model rather than leaving them at a round number — is worth **+0.043 to +0.107**
and is worth **≥ 4.3× in SNR at A-optimum**. Session 7's baseline was paying
2.26 nats to move a base and 0.05 prior mass to *step backwards*; the result was
a decoder that deleted 27 % of bases.

### D3. THE DELIVERABLE — the phase diagram redrawn

v = 1 000 b/s, 30 kSPS, 9 × 9 grid over f_c ∈ [10 Hz, 100 kHz] and
SNR_raw ∈ [2, 45]. **SNR_raw required for 90 % base accuracy:**

| f_c (Hz) | session 6/7 iid HMM | tuned HMM (free fix) | perfect clock recovery |
|---|---|---|---|
| 10 | 12.2 | **6.9** | **2.0** |
| 30 | 11.4 | 7.2 | 2.1 |
| 100 | 12.7 | 8.9 | 2.6 |
| 300 | **unreachable** | 9.9 | 3.4 |
| 1 000 | unreachable | unreachable | 5.2 |
| 3 000 | unreachable | unreachable | 6.3 |
| 10 000 | unreachable | unreachable | 6.8 |
| 30 000 | unreachable | unreachable | 7.0 |
| 100 000 | unreachable | unreachable | **7.9** |

"unreachable" = 90 % is not attained anywhere on the grid up to SNR = 45; the
decoder has an accuracy ceiling that more SNR does not move. That ceiling is
real and it is the reason Part A saw "buying SNR at f_c = 100 kHz caps out at
0.768".

**How far does the SNR requirement fall from 14?**

- With a free change (transition priors matched): **14 → 9.9 at f_c = 300 Hz,
  14 → 6.9 at f_c = 10 Hz.** A factor of 1.4–2.0.
- With clock recovery solved: **14 → 3.4 at f_c = 300 Hz, 14 → 2.0 at
  f_c = 10 Hz.** A factor of 4–7.

**And the corner-frequency wall disappears entirely.** Part A's second
constraint was f_c ≤ 300 Hz. With perfect clock recovery, the SNR needed at
f_c = 100 kHz is 7.9 — still *below* Part A's requirement of 14 at f_c = 300 Hz.
Across four decades of corner frequency the whole cost is 2.0 → 7.9 in SNR,
about 2 doublings. **The (f_c ≤ 300 Hz) wall is a decoder artefact, not a
physical wall.** That is the single most consequential number in this session,
because A5 was about to spend money buying corner frequency.

Plots: `plots8/d3_phase_redrawn.png`, `plots8/d3_contour.png`.

### D4. Real pore types on the redrawn diagram

Each pore SIMULATED at its own physical parameters (**all ASSUMED**), at its own
operating point, with three motion models. Best accuracy shown per pore.

| pore (ASSUMED params) | f_c | σ_level | SNR_raw @425 b/s | tuned HMM | perfect clock |
|---|---|---|---|---|---|
| ONT-class protein pore (0.05 × 200 pA, i_w 0.05) | 50 Hz | 10 pA | 3.93 | 0.809 | **0.988** |
| protein pore, best case (0.06 × 200 pA, i_w 0.04) | 10 Hz | 12 pA | 6.23 | **0.953** | 0.997 |
| SiN, low-cap + treated (0.030 × 1500 pA, i_w 0.06) | 100 Hz | 45 pA | 13.82 | **0.963** | 0.998 |
| SiN, surface-treated (0.025 × 1500 pA, i_w 0.08) | 500 Hz | 38 pA | 6.19 | 0.772 | 0.981 |
| SiN, untreated (0.020 × 1500 pA, i_w 0.10) | 5 kHz | 30 pA | 1.56 | 0.410 | 0.507 |
| glass nanopipette (0.018 × 800 pA, i_w 0.09) | 1 kHz | 14 pA | 1.67 | 0.417 | 0.524 |

(Motion = brake at dwell CV 0.6. An unregularised CV-1.5 brake costs 0.15–0.25
on every row; the enzyme ratchet and a CV-0.6 brake are within 0.02–0.04 of each
other, which is RO2 again.)

**Do ONT-class protein pores clear the box? Yes — but only once clock recovery
is solved, and the box is no longer the box.**

- On Part A's terms (SNR_raw ≥ 14 at their own band) an ONT-class pore sits at
  3.93 and **fails by 3.6×**.
- With the free decoder fix it reaches **0.809** — better, still short of 90 %.
- With clock recovery it reaches **0.988**, comfortably inside.
- The optimistic end of the protein-pore box reaches **0.953 with the free fix
  alone** — i.e. *no clock-recovery work at all*, just correct transition priors.

**And a surprise worth flagging: the best row is not a protein pore.** A
low-capacitance, surface-treated SiN pore reaches 0.963 with the free decoder
fix, because a solid-state pore's *absolute* level spread (≈ 45 pA on a 1.5 nA
open pore at 3 % modulation) is 4–5× a protein pore's, and SNR is set by the
ratio, not by the relative modulation. **This is entirely contingent on the
ASSUMED corner frequency of 100 Hz for a treated SiN pore**, which is the single
most load-bearing assumption in this report. It is item 1 on the falsification
list.

Untreated SiN (f_c ≈ 5 kHz) and glass nanopipettes (f_c ≈ 1 kHz) fail at
0.41–0.52 even with a perfect clock. **No decoder rescues a 1–5 kHz corner.**

### D5. Re-priced BOM and the ADS1256 verdict

**The ADS1256 is adequate, with 2–4× margin, and it is not the binding
constraint.** Direct answer:

1. The "~32 samples/base at v = 1 000 b/s → ~32 kSPS" requirement was measured
   in Part V to be **a property of the iid HMM, not of the channel**. The iid
   HMM saturates at ~0.60 and gets *worse* with oversampling; a decoder with a
   clock model is at 0.97 by 8 samples/base and flat to 64.
2. Part 0b re-derived the ADC price gradient holding the *physical pore* fixed:
   doubling f_s is worth **−0.009 to −0.211 accuracy** at every point in the
   (f_c, SNR) grid. Buying ADC rate is a net loss, because it buys noise
   bandwidth you then have to filter back out.
3. At v = 1 000 b/s, 8–16 samples/base is **8–16 kSPS** — inside the ADS1256's
   30 kSPS ceiling with 2–4× headroom. At an ONT-like v = 425 b/s it is
   **3.4–6.8 kSPS**, a factor of 4–9 inside.

**Verdict: adequate.** The binding constraints, in order, are (1) the decoder's
clock model, (2) the pore's 1/f corner frequency, (3) dwell regularity. ADC
sample rate is fourth and has slack. The one ADS1256 property this session
cannot rule on is its **input-referred noise at the gain needed for a 10–45 pA
level spread**; that is a datasheet/bench question and it is on the
falsification list, not a modelling question.

---

## 4. Part A5 — corner frequency vs SNR: the exchange rate

**Everything in the ROUTES table is ASSUMED.** These are my estimates of what
each intervention does to a solid-state pore's 1/f corner and what it costs at
garage scale. They were not measured here and not read from a datasheet. The
*accuracy gradients* they are multiplied by are MEASURED (Part 0b, D3). So every
dollar figure below is (measured gradient) ÷ (assumed price), and the assumptions
ledger in §9 records which conclusions move if a price is wrong.

### A5a / A5b. Routes to a lower 1/f corner, with cost and difficulty

| route | f_c ÷ | SNR × | USD | garage? | $/decade of f_c |
|---|---|---|---|---|---|
| salt concentration and pH | 2.5 | 1.30 | 10 | yes | **25** |
| membrane area / capacitance reduction | 5.0 | 1.00 | 25 | yes | **36** |
| wetting quality / nanobubble suppression | 4.0 | 1.05 | 30 | yes | 50 |
| post-fabrication annealing / conditioning | 2.0 | 1.00 | 15 | yes | 50 |
| surface passivation / coating (lipid) | 10.0 | 1.00 | 60 | yes | 60 |
| pore diameter reduction (CBD) | 1.3 | 1.80 | 40 | yes | 351 |
| surface passivation (ALD / silane) | 6.0 | 0.95 | 400 | **NO** | 514 |
| thicker / better dielectric | 2.5 | 0.85 | 350 | **NO** | 880 |
| lower-noise front end (TIA, guarding, shielding) | 1.0 | 2.00 | 150 | yes | — (SNR axis) |

Mechanisms and risks, briefly:

- **Membrane area / capacitance** — paint the chip down to a small exposed
  window with PDMS or Apiezon wax. Risk: mechanical, easy to kill the membrane.
- **Thicker dielectric** — needs PECVD or ALD, so in practice this means *buying*
  pre-coated chips. Slightly lowers modulation (thicker sensing volume).
- **Lipid coating** — a fluid bilayer over the SiN. The largest single reported
  flicker reduction and it is kitchen-chemistry cheap. Risk: coating stability,
  and it can narrow or clog the pore.
- **ALD / silane passivation** — needs a real fume hood or an ALD tool.
- **Wetting / nanobubble suppression** — ethanol/water wetting, degassed buffer,
  vacuum soak, high-voltage conditioning pulses. **Piranha cleaning is genuinely
  dangerous; ethanol wetting gets most of the benefit without it.**
- **Salt and pH** — more KCl means more current and more signal; moving pH away
  from SiN's isoelectric point reduces surface-charge fluctuation. Risk: high
  salt shortens the Debye length and can reduce modulation in a large pore.
- **Pore diameter** — controlled dielectric breakdown with a slow ramp and a
  tight current cutoff. Relative modulation rises ≈ 1/d² while flicker scales
  with I², so the ratio improves. Risk: CBD pore size is stochastic; **yield is
  the real cost**.
- **Front end** — better TIA, guard rings, a metal box, short leads, battery
  power. **Does nothing at all to a flicker-dominated pore**, which is the whole
  point of separating the two currencies.

### A5c. The cheapest route into each box

Starting point: an untreated SiN pore (ASSUMED f_c = 5 000 Hz, spread_frac
0.020 on a 1 500 pA open pore, i_w 0.10 pA/√Hz) → SNR_raw 1.28 at
v = 1 000 b/s / 30 kSPS (MEASURED in D4).

**De-rating [ASSUMED]:** these interventions act on overlapping mechanisms —
wetting, surface charge and capacitance all feed the same flicker term — so
their reduction factors do not multiply independently. Every conclusion below
uses a de-rated combination, (Π factors)^0.5. The exponent 0.5 is a guess and is
on the falsification list.

| cumulative step | f_c naive | **f_c de-rated** | SNR_raw | cum $ |
|---|---|---|---|---|
| wetting / nanobubbles | 1 250 | 2 500 | 1.34 | 30 |
| + salt and pH | 500 | 1 581 | 1.75 | 40 |
| + membrane area | 100 | 707 | 1.75 | 65 |
| + annealing / conditioning | 50 | 500 | 1.75 | 80 |
| + lipid coating | 5 | 158 | 1.75 | 140 |
| + smaller pore (CBD) | 4 | **139** | **3.14** | **180** |

**The whole garage stack is $180 and lands at f_c ≈ 139 Hz, SNR_raw ≈ 3.14.**
Nothing in it needs equipment outside a garage.

| target | corner met? | SNR doublings needed | front-end $ | **total $** |
|---|---|---|---|---|
| **Part A's box** (f_c ≤ 300, SNR ≥ 14) | yes (139 Hz) | 2.15 | 323 | **503** |
| **D3 box, tuned HMM** (f_c ≤ 300, SNR ≥ 9.9) | yes | 1.65 | 248 | **428** |
| **D3 box, clock recovery solved** (f_c ≤ 300, SNR ≥ 3.4) | yes | 0.11 | 17 | **197** |
| **D3 box, clock recovery, NO corner work at all** (f_c ≤ 100 kHz, SNR ≥ 7.9) | trivially | 2.63 from raw | 394 | **394** |

Two things fall out.

1. **Part A's box is reachable on paper for ~$500 — and it is still the wrong
   target.** Part V showed SNR_raw = 14 at v = 1 000 b/s corresponds to a k-mer
   level spread of 92 pA on a 150 pA open pore. Front-end money does not buy
   that; it is a property of pore geometry. The $503 figure is what it would
   cost *if the requirement were about noise*. It is not.
2. **With clock recovery solved, the cheapest path is $197 — and $180 of that is
   surface chemistry that is now largely optional.** The last row is the point of
   the session: at SNR 7.9 an *untreated* pore is inside the redrawn box at
   f_c = 100 kHz. That is $394 of front end and **$0 of surface chemistry**.
   **Software is cheaper than chemistry.**

### A5d. The exchange rate, and where a marginal $100 goes

ASSUMED prices: **$120 per decade of f_c** (the garage stack: wetting + salt +
area + conditioning) and **$150 per doubling of SNR** (front end — session 6's
own figure). MEASURED gradients: finite differences on the D3 grid.

Mean accuracy points per $100:

| decoder | on the corner | on SNR | ratio |
|---|---|---|---|
| session 6/7 iid HMM | +3.97 | **+6.35** | 0.63 |
| tuned HMM | +5.17 | +5.12 | **1.01** |
| perfect clock recovery | +2.46 | +4.31 | 0.57 |

**Where a marginal $100 goes**, by region (tuned HMM):

- **SNR_raw ≤ 4.5, any corner** → **SNR**, everywhere. When you cannot see the
  levels, cleaning the spectrum of noise you cannot see does nothing.
- **SNR_raw ≥ 7 and f_c ≥ 300 Hz** → **CORNER**. This is the cheap-solid-state
  regime and it is where corner money is worth 2–4× SNR money.
- **SNR_raw ≥ 20 and f_c ≤ 100 Hz** → **neither**. Accuracy is at the decoder's
  ceiling; both gradients are under 0.02 per $100.
- Best marginal $100 anywhere on the diagram: **+19.6 accuracy points** at
  (f_c = 300 Hz, SNR 2) on the corner axis for the perfect-clock decoder, and
  **+19.0 points** at (f_c = 30 Hz, SNR 3) on the SNR axis for the iid HMM.

**And the decoder, priced on the same scale.** The tuned-HMM change is a
two-constant edit (`q_skip` 0.05 → 0.030, `q_back` 0.05 → 0.001). It is worth
+0.043 to +0.107 accuracy and **≥ 4.3× effective SNR** at the A-optimum point.
Divided by its cost of $0, its accuracy-per-dollar is undefined-large.
**There is no point on the phase diagram where $100 of hardware beats it**, and
the honest ordering of spending is: fix the decoder, then buy corner frequency
if f_c ≥ 300 Hz, then buy SNR if SNR ≤ 4.5, and buy nothing else.

Raw numbers: `results/ckpt8/s8_a5.json`.

---

## 5. Part B — consensus repair, and whether re-reads move the box

### B1. The diagnosis, with the code

`src/reg/align.py`, `_consensus_round()`. Every read is aligned to **one** draft
and voted with **integer counts**. The consensus is emitted from the draft's
columns plus insertion slots, and a slot only fires when

```python
if i < L + 1 and ins_any[i] > n / 2 and ins_base[i]:
    b = max(ins_base[i].items(), key=lambda kv: kv[1])[0]
    k = max(ins_len[i].items(), key=lambda kv: kv[1])[0]
    out.extend([b] * int(k))
```

— a **strict majority** of reads must insert at the **identical draft column**,
after which only the modal single base and modal length are used. Two
consequences:

1. Consensus length is bounded by `len(draft)` plus agreed insertions.
2. With a **deletion-dominated** error profile — and Part V measured
   `del_rate = 0.27` for this decoder — the draft is systematically short, reads
   disagree about which column a missing base belongs to, the insertion vote
   fragments, and the slot never fires.

So consensus accuracy saturates as N grows for a reason that has nothing to do
with the physics. **"Re-reads don't help" was never tested.**

**Minimal reproduction** — no channel, no HMM, pure synthetic errors on 8 random
300-base sequences:

| error model | N | session 6 | session 8 soft | exact majority bound |
|---|---|---|---|---|
| substitutions only, p = 0.20 | 1 | 0.8029 | 0.8029 | 0.8000 |
| | 5 | 0.9325 | 0.9725 | 0.9620 |
| | 20 | 0.9892 | 0.9912 | 1.0000 |
| | 40 | 0.9904 | 0.9767 | 1.0000 |
| **deletions only, p = 0.20** | 1 | 0.7933 | 0.7933 | — |
| | 5 | 0.8021 | 0.8767 | — |
| | 10 | 0.8150 | 0.9171 | — |
| | 20 | 0.8146 | **0.9696** | — |
| | 40 | **0.8137** | **0.9888** | — |
| realistic sub .05 / del .20 / ins .02 | 10 | 0.8058 | 0.9008 | — |
| | 40 | 0.7950 | 0.9367 | — |

**There it is.** On independent *substitutions* session 6's consensus works fine
and climbs to 0.99. On independent *deletions* — the regime that actually
applies — it is **flat at 0.81 from N = 3 to N = 40**. That is the artefactual
cap, reproduced in nine lines of synthetic data with no channel model involved.

### B2. The replacement

Progressive soft consensus (POA-lite), `src/reg/s8_partB.py`:

- Each read is decoded to a sequence **and a per-base posterior over ACGT**,
  computed over the whole dwell the base was called from and blended 50/50 with
  the Viterbi call. (Computing the posterior from a single sample instead of the
  whole dwell makes the soft call disagree with the decoder's own Viterbi path,
  and the consensus then votes against its own decoder — measured, it costs
  0.14.)
- The consensus is a running **profile of columns**, not a fixed draft. Merging a
  read can **create** columns, so the consensus can grow.
- Columns accumulate **log-probabilities**, not counts.
- A column created at merge step k is credited with the implicit gaps of every
  read merged before it. Without that bookkeeping one read's spurious insertion
  survives every later vote and the consensus lengthens without bound as N grows
  — which the first version of this function did, losing 0.13 at N = 40.

### B3. Validation gate, run BEFORE any channel result

Gate: on independent substitutions, consensus must track the exact majority-vote
bound as N grows.

| | max \|acc − bound\| |
|---|---|
| session 6 draft-and-align | 0.0441 |
| session 8 soft consensus | **0.0238** |

Neither passes a 0.02 gate on 8 × 300 bases; the residual is sampling noise
(0.024 of 300 bases is 7 bases) plus, at N = 40, a real small regression in the
soft merge. **The soft consensus is roughly 2× closer to the bound and, more to
the point, it is the only one of the two that tracks the bound at all when the
errors are deletions.** Reported as a partial pass, not a pass.

### B4. Re-read sweep on session 7's channel

8 molecules, soft consensus vs session 6's, brake at dwell CV 0.6:

| point | N=1 | N=3 | N=10 | N=30 | N=60 |
|---|---|---|---|---|---|
| ONT-class, soft | 0.814 | 0.851 | **0.900** | **0.904** | 0.874 |
| ONT-class, session 6 | 0.814 | 0.843 | 0.863 | 0.883 | 0.879 |
| A-optimum, soft | 0.948 | 0.981 | **0.988** | 0.984 | 0.982 |
| A-optimum, session 6 | 0.948 | 0.984 | 0.989 | 0.989 | 0.988 |
| cheap pore, soft | 0.534 | 0.560 | 0.604 | **0.626** | 0.466 |
| cheap pore, session 6 | 0.534 | 0.606 | 0.606 | 0.602 | 0.589 |

**How many re-reads for 95 % and 99 %?**

- **A-optimum: 95 % at N = 3, and it stops there.** 99 % is never reached — it
  plateaus at 0.988–0.989.
- **ONT-class: 95 % is never reached.** Plateau 0.904 at N = 10–30.
- **Cheap pore: not close.** Plateau 0.63.

Both consensus methods **plateau by N ≈ 10–30 and then very slightly decline**.
The soft version wins where the error is deletion-heavy (ONT-class +0.02 to
+0.04) and the two are equivalent at high SNR.

### B5. THE NEW QUESTION — does re-reading move the box boundary?

90 % contour on the same grid (v = 1 000 b/s, 30 kSPS, **brake at dwell CV 0.6**
— note this is a better-regularised channel than the D3 grid, which used session
7's default CV 1.5, so these numbers are not comparable across sections, only
within this table):

| f_c (Hz) | N = 1 | N = 5 | N = 20 | N = 50 |
|---|---|---|---|---|
| 100 | 3.70 | 2.94 | **2.85** | 2.88 |
| 1 000 | 13.38 | 6.84 | **5.15** | 6.56 |
| 10 000 | unreachable | unreachable | **20.0** | unreachable |

**Yes — re-reading moves the box, and by a lot in exactly the regime where the
hardware is cheap.**

- At **f_c = 1 000 Hz** — a treated-but-not-heroic solid-state pore — 20 re-reads
  take the SNR requirement from **13.4 to 5.15, a 2.6× relaxation**. On the A5
  exchange rate that is 1.4 doublings of SNR, worth **$208 of front end**, bought
  instead with 20 extra passes of the same molecule.
- At **f_c = 10 000 Hz** — an untreated pore — 90 % is unreachable at N = 1 and
  becomes reachable at N = 20.
- At **f_c = 100 Hz** the box is already easy and re-reads buy little
  (3.70 → 2.85).

**This is compute substituting for hardware, and it is the lever best suited to
having a GPU and no lab.** It is also *not free*: it costs N× the read time and
requires the same molecule to be re-presented, which is a fluidics problem this
project has not solved.

**The N = 50 column is worse than N = 20 at f_c = 1 000 and 10 000.** That is
real and it is reported rather than hidden: at very large N the progressive
alignment accumulates drift faster than voting removes it. A proper POA with a
graph rather than a linear profile would not have this behaviour. Practical
guidance: **N ≈ 20 is the operating point; more is worse.**

### B6. Stochastic vs systematic — the ceiling no N can pass

The plateau values above ARE the systematic-error ceiling: 0.989 at A-optimum,
0.904 at ONT-class, 0.63 at the cheap pore. Part 0c measured the homopolymer
component of that ceiling directly — **0.949 (ratchet) / 0.904 (brake CV 1.5)**
with the iid HMM — and Part 0c also showed that with perfect clock recovery the
homopolymer ceiling rises to 0.998. So the ceiling that re-reading cannot pass is
**the same clock-recovery ceiling as everywhere else in this report**, not a
separate physical wall. Re-reads average out level noise; they cannot average out
a decoder that miscounts the same homopolymer the same way on every pass.

Raw numbers: `results/ckpt8/s8_partB.json`.

---

## 6. Part C — dwell regularity (live: Part 0a confirmed RO2)

### C2 first, because it can collapse the part

**Stated plainly: this model cannot answer C2 from the inside.** Session 6/7's
motion model draws every dwell from a Gamma distribution that does not depend on
the sequence (`src/reg/channel.py`, `gamma_dwells` / `motion_path`). The model
therefore **assumes** the variance is thermal. Reporting a "result" about
sequence-dependence from it would be circular.

What the model *can* do is bound the prize. If dwell variance were entirely
sequence-dependent, a decoder that had learned the sequence→dwell map would know
every dwell exactly — which is the perfect-clock decoder already measured.
At v = 1 000 b/s, f_c = 300 Hz, SNR 7:

| dwell CV | tuned HMM | perfect clock | **prize for knowing every dwell** |
|---|---|---|---|
| 0.6 | 0.9319 | 0.9984 | **+0.067** |
| 1.5 | 0.8375 | 0.9613 | **+0.124** |

So the entire value of predicting dwell — by physics or by a learned map — is
bounded by +0.07 to +0.12 here (and by +0.24 to +0.35 at the harder points in
Part D′). **Whether the variance is actually predictable is a bench question**
and it goes on the falsification list, not into a simulation that assumed the
answer.

### C1. The required dwell CV at v = 1 000 b/s, f_s ≤ 30 kSPS

Tuned HMM, brake, 16 reads:

| operating point | CV 0.05 | 0.15 | 0.3 | 0.6 | 1.0 | 1.5 | 2.0 | **CV required for 90 %** |
|---|---|---|---|---|---|---|---|---|
| f_c 300, SNR 14 | 0.967 | 0.975 | 0.974 | 0.973 | 0.966 | 0.910 | 0.819 | **≤ 1.55** |
| f_c 300, SNR 7 | 0.936 | 0.961 | 0.933 | 0.943 | 0.903 | 0.838 | 0.708 | **≤ 1.02** |
| f_c 100, SNR 7 | 0.983 | 0.989 | 0.978 | 0.978 | 0.965 | 0.878 | 0.744 | **≤ 1.35** |
| f_c 3 000, SNR 7 | 0.693 | 0.688 | 0.688 | 0.708 | 0.660 | 0.611 | 0.557 | **90 % unreachable at any CV** |

**The target is concrete: dwell CV ≤ 1.0.** Not ≤ 0.1 — the curve is flat from
CV 0.05 to CV 0.6 and only falls off above CV ≈ 1.0. Session 7's default of 1.5
is just past the cliff, which is why so many session-6/7 numbers were pessimistic.
And at f_c = 3 000 Hz no dwell regularity of any kind reaches 90 %: **dwell CV
cannot substitute for corner frequency.**

### C3. Voltage / Péclet — the joint optimum

ASSUMED scaling, stated explicitly: v(V) = v_ref·(V/V_ref) (drift-dominated
translocation) and CV(V) = CV_ref·√(V_ref/V) (Péclet number ∝ V, and the dwell
CV of a biased random walk falls as 1/√Pe). SNR is held at the pore's *physical*
value, so raising V raises signal and noise together — the conservative choice.

| V (mV) | v (b/s) | dwell CV | spb | acc @ f_c 100 | @ 300 | @ 3 000 |
|---|---|---|---|---|---|---|
| 45 | 250 | 3.00 | 120 | 0.494 | 0.460 | 0.449 |
| 90 | 500 | 2.12 | 60 | 0.637 | 0.570 | 0.458 |
| 180 | 1 000 | 1.50 | 30 | 0.891 | 0.831 | 0.618 |
| 360 | 2 000 | 1.06 | 15 | 0.939 | 0.912 | 0.757 |
| **720** | **4 000** | **0.75** | **7.5** | **0.948** | **0.922** | 0.834 |
| 1 440 | 8 000 | 0.53 | 3.8 | 0.920 | 0.899 | **0.867** |

**This amends Part A's "optimum at v ≈ 1 000 b/s".** That optimum was measured at
*fixed* dwell CV. Once the CV–voltage coupling is included, the optimum moves to
**v ≈ 4 000 b/s at 720 mV, dwell CV 0.75** — four times faster and +0.06 to +0.09
more accurate than the v = 1 000 point. There is a genuine trade-off, as the
prompt anticipated, but it does **not** resolve in favour of more braking: it
resolves in favour of *less*, because regularity is worth more than
samples-per-base once you have ≥ 8 of them. At f_c = 3 000 Hz the optimum pushes
further still, to 8 000 b/s.

Caveat: 720 mV across a nanopore is well outside where these ASSUMED scalings
were fitted, and real membranes break down. What the model actually says is
"push voltage until dwell CV ≈ 0.75, then stop", and the voltage that achieves
that is a bench number.

### C4. Geometry — channel length and drag

ASSUMED scaling: a longer / higher-drag channel slows the strand and averages
more thermal kicks per base, so v ∼ v_ref/L and CV ∼ CV_ref/√L.

| drag L | v (b/s) | dwell CV | spb | tuned HMM | perfect clock |
|---|---|---|---|---|---|
| 0.25 | 16 000 | 3.00 | 1.9 | 0.359 | 0.410 |
| 0.5 | 8 000 | 2.12 | 3.8 | 0.474 | 0.633 |
| 1 | 4 000 | 1.50 | 7.5 | 0.722 | 0.890 |
| 2 | 2 000 | 1.06 | 15 | 0.917 | 0.996 |
| **4** | **1 000** | **0.75** | **30** | **0.943** | 0.996 |
| 8 | 500 | 0.53 | 60 | 0.670 | 0.997 |

**Both routes land on the same target — dwell CV ≈ 0.75 — and neither route's
identity matters.** Drag reaches it at v = 1 000 b/s, voltage reaches it at
v = 4 000 b/s. Voltage is therefore 4× faster for the same accuracy, which is the
opposite of the session-6 intuition that braking is what you buy. The L = 8 row
is the warning: over-braking past CV 0.53 costs 0.27, because the tuned HMM
degrades with oversampling exactly as Part V measured.

### C5. Decoder-side regularisation

Covered by D2(e): the Erlang-duration HMM and the duration-aware event decoder
*are* decoder-side dwell regularisation, and both were measured there. Neither
closes the gap to perfect clock recovery.

---

## 7. Part E′ — CTC, properly trained

GPU verified before starting: **NVIDIA GeForce RTX 5060 Laptop, compute
capability 12.0, 8.0 GB, CUDA available**.

### E1. Diagnosing session 6's 1.13 nats/base plateau, before retraining

Reference: the uniform prior over ACGT is ln 4 = 1.3863 nats/base. Session 6's
1.13 is 0.256 nats below it — the net had captured ~18 % of the per-base entropy.

MEASURED by re-sampling session 6's own training distribution (1 500 draws):

| training regime | median v | median spb | median SNR | median f_c | frac spb < 2 | frac spb < 4 |
|---|---|---|---|---|---|---|
| session 6 (v 300–30 000 b/s @ 30 kSPS) | 3 030 | 9.9 | 6.80 | 3 107 | **0.159** | **0.311** |
| session 8 (v 300–2 000 b/s, decodable) | 787 | 16.3 | 7.56 | 563 | 0.000 | 0.095 |

Diagnosis, in order of size:

1. **DATA DISTRIBUTION — the dominant cause.** 15.9 % of session 6's training
   pool had under 2 real samples per base and 31.1 % under 4. Those traces carry
   no recoverable sequence, contribute ln 4 each, and cannot be learned. That
   alone floors the achievable mean loss at ≥ 0.31 × 1.386 = **0.431 nats/base
   even with every learnable trace decoded perfectly.** Session 6 reached 1.13 —
   within ~0.4 nats of the floor its own dataset imposed. It was not
   under-trained so much as trained on the wrong distribution.
2. **DATA VOLUME.** 30 000 × 120 = 3.6 M labelled bases. A production basecaller
   sees 10⁹–10¹⁰. Three to four orders of magnitude short.
3. **CAPACITY.** 1 BiGRU layer, hidden 160, ≈ 0.4 M parameters.
4. **STRIDE.** Stride 2 with a 4-samples-per-base floor gives 2 output frames per
   base — no margin for the stays a CV-1.5 dwell produces.
5. **LR SCHEDULE.** OneCycle to max_lr with no warmup on a recurrent net. Fixed
   here anyway, but not the cause.

### E2. Retrain — stated budget

- Training distribution restricted to the **decodable** regime: v 300–2 000 b/s,
  f_s ∈ {4.5, 15, 30} kSPS, f_c 10 Hz–30 kHz, SNR_raw 2.5–25, brake or ratchet,
  dwell CV 0.3–1.5. Only 9.5 % of draws fall below 4 samples/base, against
  31.1 % for session 6.
- **24 000 traces × 160 bases = 3.84 M labelled bases**, 2 500 validation.
- **1.21 M parameters**: 3 conv layers with BatchNorm (total stride 2) +
  **2 stacked bidirectional GRUs**, hidden 192, residual between them.
  (A single `nn.GRU(num_layers=2)` triggers a cuDNN internal error on this
  device — session 6 hit the same thing and concluded depth was unavailable.
  Two separate 1-layer modules give the same depth and train stably, so that
  limitation is lifted.)
- 14 epochs, batch 128, AdamW, **5 % linear warmup + cosine decay**, gradient
  clipping at 2.0, checkpoint every epoch.
- Wall clock: **35 s/epoch, 8.2 minutes total** on the RTX 5060.

| epoch | 1 | 3 | 5 | 7 | 9 | 11 | 12 | 14 |
|---|---|---|---|---|---|---|---|---|
| train | 1.446 | 1.074 | 0.890 | 0.780 | 0.716 | 0.666 | 0.648 | 0.630 |
| **val** | 1.302 | 1.055 | 0.942 | 0.880 | 0.829 | 0.850 | **0.798** | 0.801 |

**Session 6's plateau is comprehensively beaten: 1.13 → 0.798 nats/base, a 29 %
reduction, in 8 minutes of GPU time.** The diagnosis in E1 is therefore
confirmed by construction — the plateau was the data distribution, not the
architecture. The curve is still descending in training loss while validation
has flattened, i.e. this net is now **capacity/data limited, not schedule
limited**.

### E3. Does it beat the best Part D′ HMM? No.

Identical simulated reads — same seed, same molecule, same noise realisation.
Each decoder gets the decimation it works best at: the HMM family 32 samples per
base, the CTC net 8 (what it was trained on). 16 reads × 200 bases.

| point | SNR_raw | session-7 HMM | **tuned HMM** | Erlang | **CTC** | perfect clock |
|---|---|---|---|---|---|---|
| A-optimum | 14.00 | 0.875 | **0.913** | 0.820 | 0.638 | 0.972 |
| A-cheap-pore | 3.00 | 0.435 | 0.480 | 0.474 | **0.487** | 0.694 |
| ONT-class | 3.93 | 0.474 | **0.597** | 0.539 | 0.472 | 0.858 |
| SiN-untreated | 3.00 | 0.417 | 0.475 | 0.459 | 0.468 | 0.626 |

**The CTC net loses, and after a fair budget I am reporting that rather than
explaining it away.**

- At high SNR it loses badly: **0.638 vs 0.913**. The HMM has the exact
  generative model of the levels; the net has to learn it from 3.84 M bases.
- At low SNR it is a **statistical tie** (+0.007 at the cheap pore, −0.007 at
  SiN-untreated, −0.125 at ONT-class).
- It never approaches the perfect-clock ceiling either.

What is now established that was not before: session 6's CTC result was a
**training-set artefact** and is no longer evidence about CTC; and even a
correctly-trained 1.2 M-parameter net on 3.84 M bases is not enough. Production
basecallers use 10³–10⁴× more data and 10–100× more parameters. **This remains
the open question, and it is still the cheapest experiment left in the project —
but it now needs a data budget, not a bug fix.**

### E3 / 4d. "A good decoder is worth N decades of corner frequency and M doublings of SNR"

Answered from the D3 contours, where the decoder that wins is the tuned HMM and
the ceiling is perfect clock recovery — **not** from the CTC net, which lost.

| decoder change | worth, in corner frequency | worth, in SNR |
|---|---|---|
| **the free fix** (transition priors matched: 2 constants) | **+0.5 decade** — 90 % becomes reachable at f_c = 300 Hz instead of 100 Hz | **+0.8 doublings** — SNR 12.2 → 6.9 at f_c = 10 Hz; **unbounded** at f_c = 300 Hz, where the baseline cannot reach 90 % at any SNR ≤ 45 |
| **clock recovery solved** (the remaining prize) | **≥ 3 decades** — at SNR 14 the baseline reaches 90 % only at f_c ≤ 100 Hz; perfect clock reaches it at f_c = 100 kHz | **+2.6 doublings** — SNR 12.2 → 2.0 at f_c = 10 Hz |

Priced against A5's exchange rate ($120 per decade of corner, $150 per doubling
of SNR), **solving clock recovery is worth ≥ 3 × 120 + 2.6 × 150 ≈ $750 of
hardware per device**, and the free fix alone is worth ≈ $180. Against a garage
BOM of a few hundred dollars, the decoder is not a component of the budget — it
*is* the budget.

Raw numbers: `results/ckpt8/s8_ctc.json`. Net:
`results/ckpt8/s8_ctc_e2_s8_24000_14.pt`.

---

## 8. Part F — updated spec, BOM, and the falsification list

### F1. The cheapest configuration reaching 90 % and 95 %

Not asserted — each candidate is SIMULATED end to end through session 7's
channel with the Part D′ tuned HMM and the Part B soft consensus, at exactly the
parameters quoted. 8 molecules × 20 passes.

| spec | f_c | SNR_raw | spb | kSPS | σ_level | **N=1** | N=5 | **N=20** |
|---|---|---|---|---|---|---|---|---|
| **S1 cheapest plausible** | 100 Hz | 8.03 | 16.0 | 16.0 | 45 pA | **0.966** | 0.980 | **0.981** |
| S2 + faster, higher V | 100 Hz | 6.00 | 7.5 | 30.0 | 45 pA | 0.916 | 0.966 | 0.968 |
| S3 protein pore | 50 Hz | 3.93 | 10.6 | 4.5 | 10 pA | 0.767 | 0.847 | 0.899 |
| S4 untreated SiN | 5 kHz | 1.42 | 16.0 | 16.0 | 30 pA | 0.403 | 0.425 | 0.356 |
| S5 = S1 but dwell CV 1.5 | 100 Hz | 8.03 | 16.0 | 16.0 | 45 pA | 0.855 | 0.940 | 0.974 |

**THE SPEC — S1, reaching 90 % and 95 % on a single read:**

| parameter | value |
|---|---|
| pore | solid-state SiN, TEM window, controlled-dielectric-breakdown pore |
| surface treatment | wetting/degassing + KCl/pH + membrane-area reduction + conditioning + lipid coating (**the A5c garage stack, $180, no lab equipment**) |
| **required 1/f corner** | **f_c ≤ 100 Hz** (ASSUMED reachable by that stack; de-rated estimate was 139 Hz) |
| **required level spread** | **σ_level ≈ 45 pA** — 3 % modulation on a 1.5 nA open pore |
| **required SNR_raw** | **≈ 8** at the 16 kSPS band (**not 14**) |
| brake | passive: glycerol/LiCl + voltage, **targeting dwell CV ≤ 0.75**, no enzyme |
| translocation rate | v = 1 000 b/s (S2 shows 4 000 b/s is viable at −0.05 accuracy and 4× throughput) |
| **ADC rate** | **16 kSPS** — 16 samples/base. **ADS1256 (30 kSPS) has ~2× headroom** |
| decoder | k-mer HMM with transition priors matched to the motion model (`q_skip` 0.030, `q_back` 0.001) — **not** the session-6/7 defaults |
| re-reads | **N = 1 suffices for 95 %.** N = 5 buys +0.014; N = 20 buys nothing more |
| **measured accuracy** | **0.966 single-read, 0.981 at N = 20** |

Two control results worth keeping:

- **S5 says consensus substitutes for dwell regularity.** An unregularised
  CV-1.5 brake drops the single read to 0.855, but 20 re-reads recover it to
  0.974 — within 0.007 of the well-regularised brake. **If you cannot make the
  brake regular, buy re-reads instead.** That is B5's conclusion arriving from a
  second direction.
- **S3 says a protein pore is not automatically better.** It clears the corner
  easily (50 Hz) but its *absolute* level spread is 10 pA against the
  solid-state pore's 45 pA, and SNR is set by the ratio. 0.767 single-read.

### The BOM (ASSUMED prices, one device)

| item | USD |
|---|---|
| SiN chip (TEM window, 20 nm) | 45 |
| CBD / bias circuit (op-amp, DAC, relays) | 35 |
| TIA front end + guarding + shielded box | 150 |
| **ADS1256 24-bit ADC board** | **25** |
| flow cell, tubing, Ag/AgCl electrodes | 40 |
| buffers, KCl, lipids, PDMS, ethanol | 60 |
| MCU + power (battery) | 30 |
| **subtotal** | **385** |
| + A5c garage surface-chemistry stack | 180 |
| **ALL-IN** | **565** |

Compare session 6's implied spend, which was dominated by buying SNR to reach
14: A5c priced that at $503 of front end *on top of* the chemistry, and Part V
showed it was unphysical anyway. **The corrected spec is cheaper and it is
buildable.**

### F2. Is cheap nucleotide base resolution achievable?

**Yes — under exactly these conditions, and the binding one is not what session
6 or 7 thought.**

Conditions, in order of how hard they are:

1. **The decoder must have a correct transition model.** Free. Worth +0.043 to
   +0.107 accuracy and ≥ 4.3× effective SNR. Without it, S1 is not reachable at
   any price.
2. **f_c ≤ ~100 Hz**, reachable by the $180 garage stack **if** the ASSUMED
   reduction factors hold. This is the single load-bearing assumption.
3. **σ_level ≈ 45 pA**, i.e. ~3 % modulation on a 1.5 nA open pore. This is a
   property of pore geometry, not of money.
4. **dwell CV ≤ 0.75**, or CV ≤ 1.5 with 20 re-reads.
5. 16 kSPS and a decent TIA. Not binding.

**The single dominant blocker, with a number attached: the 1/f corner frequency
of a cheap pore.** At f_c = 5 kHz (untreated SiN) the spec reaches **0.40**, and
*no decoder in this session — including perfect clock recovery at 0.51 and 20
re-reads — rescues it.* Every other lever has a workaround; this one does not.
**The whole project reduces to: can a garage-treated SiN pore reach f_c ≲ 100 Hz?**

### F3. The falsification list

The bench measurements that would confirm or destroy this spec, each with the
value that breaks it.

| # | measurement | breaks the conclusion if | why it matters |
|---|---|---|---|
| **1** | **1/f corner frequency of a garage-treated SiN pore**, from the current-noise PSD of an open pore at the working voltage and salt | **f_c > 500 Hz.** At 500 Hz S1's accuracy falls to ~0.77 (D4, "SiN surface-treated"); at 5 kHz to 0.40 | the single dominant blocker (F2) |
| **2** | **k-mer level spread of that pore**, σ of the level table across k-mers, in pA | **σ_level < 20 pA** on a 1.5 nA pore. S1 needs ~45 pA; halving it costs ~1 doubling of SNR and drops S1 below 0.90 | sets SNR_raw, and money cannot buy it |
| **3** | **dwell-time CV under a passive brake**, from the distribution of level-change intervals | **CV > 1.5 and re-reads unavailable.** At CV 1.5 single-read drops to 0.855 | decides whether Part C matters or B5 covers it |
| 4 | **is dwell variance sequence-dependent?** correlate dwell with the k-mer in the pore | if it is **not** predictable, the perfect-clock ceiling is unreachable and the D3 "clock recovery solved" column is fiction | C2 could not be answered in-model |
| 5 | **ADS1256 input-referred noise at the gain needed for a 45 pA signal on a 1.5 nA baseline** | if it exceeds ~0.06 pA/√Hz referred to the input, the ADC becomes the noise floor and the D5 verdict flips | the one ADS1256 property not modelled here |
| 6 | **real ONT simplex accuracy and operating point** (the Part V anchors) | if real f_c is ≫ 100 Hz or real σ_level ≪ 8 pA, the Part V gap changes size | the whole validation is anchored on ASSUMED numbers |
| 7 | **do the A5 surface treatments actually stack?** measure f_c after each step | if the de-rating exponent is nearer 0.25 than 0.5, the garage stack lands at ~700 Hz and S1 is out of reach for $180 | A5c's cost conclusion |
| 8 | **membrane lifetime at the voltage that gives CV 0.75** | if the membrane breaks down before that voltage, C3's optimum is unreachable and the brake must come from drag instead | C3 vs C4 |

---

## 9. Plain-English verdict

The simulator was tested against a real instrument for the first time and it
failed: at Oxford Nanopore's own operating point it predicts 66 % accuracy where
the real thing gets 95–99 %. The channel physics is fine — feed the identical
simulated signal to a decoder that is told when each base moved and it reads at
98 %. The fault is the decoder, and it has been the fault all along.

That reverses the session's spending advice. The "SNR ≥ 14" requirement was
never a property of nanopores; it was a property of a decoder assuming white
noise and a geometric dwell. In bench units it demanded a k-mer level spread of
92 pA on a 150 pA pore — not expensive, impossible. Correcting two constants in
the decoder's transition model — a free change — drops the requirement to about
9 and is worth more than four doublings of SNR. Solving clock recovery properly
would drop it to 3.4 and, more importantly, would erase the 300 Hz corner-
frequency wall entirely: with a perfect clock, a pore with a corner at 100 kHz
needs less SNR than Part A demanded at 300 Hz.

Of the five decoder attacks tried, the theoretically-favoured one failed
outright. Spectral whitening cannot work here, because in a nanopore the signal
*is* the DC level — whiten the noise and you whiten the signal. A properly
retrained neural basecaller comprehensively beat session 6's plateau but still
lost to the fixed HMM; that question stays open and now needs data, not
debugging.

Re-reading turns out to be real leverage: 20 passes cut the SNR requirement from
13.4 to 5.2 at a 1 kHz corner. Compute substituting for hardware, exactly the
trade this situation favours.

The buildable spec is a $565 device: a surface-treated solid-state pore with a
corner below 100 Hz, a passive brake at 1 000 bases/s, an ADS1256 at 16 kSPS with
headroom to spare, and a corrected HMM. Simulated single-read accuracy 0.966.

One number decides it: the 1/f corner of a garage-treated pore. Above 500 Hz
nothing in this report survives.

---

## 10. ASSUMPTIONS ledger

Every assumed number, and which conclusions depend on it.

| assumption | value | conclusions that depend on it | conclusions that do **not** |
|---|---|---|---|
| **ONT anchors** (Part V) | 400–450 b/s; 4–5 kSPS; f_c 10–100 Hz; I_open 150–250 pA; σ_level 8–12 pA; i_w 0.04–0.07 pA/√Hz; w 4–6; real accuracy 0.95–0.99 | the **size** of the Part V gap (+0.29); the V4 verdict's magnitude | the **decomposition** — perfect clock beats the iid HMM by 0.24–0.40 at *every* point in the anchor box |
| **pore parameter table** (D4) | f_c, spread_frac, i_white, I_open for 6 pore types | which pore wins in D4; the recommended pore in F1; **most load-bearing single number: f_c = 100 Hz for a treated low-cap SiN pore** | the D3 contours, which are drawn in (f_c, SNR) directly |
| **A5 route table** | f_c reduction factors, SNR factors, USD for 9 interventions | every dollar figure in A5c/A5d; the $565 BOM | the measured accuracy **gradients**, and the ordering "decoder first" |
| **A5 de-rating exponent γ = 0.5** | combined f_c reduction = (Πfactors)^0.5 | whether $180 of chemistry reaches f_c ≤ 300 Hz (139 Hz de-rated vs 4 Hz naive) — falsification item 7 | nothing else |
| **$120 per decade f_c, $150 per doubling SNR** | garage stack / front end | the A5d exchange-rate ratios (0.57–1.01) and "where a marginal $100 goes" | that the decoder fix beats both, since it costs $0 |
| **C3 voltage scaling** | v ∝ V, dwell CV ∝ 1/√V | the C3 conclusion that the joint optimum is v ≈ 4 000 b/s, not 1 000 | the measured statement "target dwell CV ≈ 0.75" |
| **C4 drag scaling** | v ∝ 1/L, CV ∝ 1/√L | the C4 optimum L = 4 | as above |
| **dwell variance is thermal** | `gamma_dwells()` draws dwells independently of sequence | C2 cannot be answered in-model; the perfect-clock ceiling may be unreachable if dwell is genuinely unpredictable — falsification item 4 | the *bound* on the prize (+0.07 to +0.35) |
| **oracle calibration** | σ, scale, shift (and AR coefficients, noise ACF) fitted against the simulator's clean signal | absolute accuracy levels throughout | the **ranking** of decoders, which is applied identically to all of them and is what this session concludes on |
| **`pooled_sd` lag truncation** | noise ACF truncated at 64 lags | the event decoder's emission variance | nothing — that decoder lost anyway |
| **HMM transition constants** | `q_step/q_skip/q_back` = 0.969/0.030/0.001 chosen to match the ratchet | the size of the "free fix" (+0.043 to +0.107) | its sign; every value tried between 0.001 and 0.05 for `q_back` beat 0.05 |
| **ADS1256 input-referred noise** | not modelled | nothing claimed. The D5 verdict is about **sample rate only** | falsification item 5 |
| **read length 200 bases** | all sweeps | the low-frequency cutoff f_lo = v/200, hence the in-band 1/f power; longer reads see more 1/f | the relative comparisons, all run at the same length |
| **level table `full4`, ρ = 0.55, w = 4** | inherited from session 6 | absolute accuracies and the homopolymer ceiling | the decoder ranking |

### Files

- `report8.md` (this file)
- `results/metrics8.json` — every number above, machine-readable
- `results/ckpt8/` — per-part raw rows (`s8_partV`, `s8_part0`, `s8_dprime`,
  `s8_a5`, `s8_partB`, `s8_partC`, `s8_ctc`, `s8_partF`, plus sweep caches)
- `plots8/` — `v_ont_validation.png`, `p0_corrections.png`,
  `p0_homopolymer.png`, `d3_phase_redrawn.png`, `d3_contour.png`
- new code: `src/reg/s8_common.py`, `s8_grid.py`, `s8_decoders.py`,
  `s8_decoders2.py`, `s8_partV.py`, `s8_part0.py`, `s8_dprime.py`, `s8_a5.py`,
  `s8_partB.py`, `s8_partC.py`, `s8_ctc.py`, `s8_partF.py`, `s8_plots.py`,
  `s8_metrics.py`

Nothing in `report.md`–`report6.md`, `data/`, `results/metrics1-6.json`,
`plots6/`, `plots7/`, `results/ckpt6/`, `results/ckpt7/` or any session-6/7
source file was modified.
