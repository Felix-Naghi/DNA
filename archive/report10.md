# Session 10 — ratiometric detection, the N_c lever, and an adversarial audit of Hooge

*New code in `src/s10/`, raw numbers in `results/s10/`, plots in `plots10/`. Seed 1337.
49 pre-registered experiments; every gate written to `results/s10/prereg.jsonl` before the
experiment it judges was allowed to run (`common10.record` refuses to score an unregistered
experiment). Nothing in `report.md`–`report9.md`, `data/`, `metrics1-8`, `plots6/7/8/9` or
`results/auto/` was modified; sessions 6–9 code was imported as a library and run unchanged.*

*Run order as briefed: B, then E, then A, then C, D, F.*

---

## 1. Executive summary

**Session 9's simulator could not express the question this session was called to answer.**
Sessions 6–9 build the trace as `x = s(t) + n(t)` — noise strictly additive. `mult_frac` lived
only inside the lock-in equivalent-baseband *mapping*, deciding how much 1/f power survived
demodulation; it never touched the simulated signal. Ratiometric detection is inexpressible
there. Part B therefore began by building a true multiplicative channel,
`I(t) = (I_dc + s(t))(1 + δ(t)) + n(t)`, calibrated so open-pore noise power is **invariant in
mult_frac** — any difference between values of m is noise *type*, not amount.

**The adversarial audit came back against the convenient answer, and I report it at full
weight.** Hooge with α = 1.1×10⁻⁴ extrapolated into the 1–2 nm sequencing regime predicts
corners of 1.0–1.4 kHz, squarely inside the 1–10 kHz that solid-state pores actually show. The
law transfers. Of five alternative mechanisms constructed to mimic 1/N_c under a salt sweep,
exactly **one** fits as well as Hooge — and it is another conductance fluctuation that lock-in
cannot touch either. Every mechanism that *would* be defeated by an AC front end fails the salt
sweep by 2.2 nepers rms. **The confounded-axis attack strengthens the literature.**

**Ratiometric detection is real physics but is not a cheaper weapon.** With a perfect
simultaneous reference the ratio cancels δ *exactly, to all orders*, and accuracy at f_c = 5 kHz,
m = 1 goes 0.582 → 0.978. But all three free routes fail for mechanistically explained reasons
(interpolated +0.010; internal reference blocks −0.148; self-normalisation −0.128 at every
window), and the one route that works is a second correlated channel — i.e. **report9's
differential front end, at report9's price, turning on report9's unmeasured ρ**. A direct control
found dividing by a reference and *subtracting* it differ by ≤ 0.0097 accuracy. The "$0 weapon"
framing does not survive.

**What did work, and it was not the headline I expected.** Sobol sensitivity over 2 304 real
simulate-and-decode runs ranks **mult_frac 8th of 10** parameters (S_T = 0.012). The unmeasured
parameter that dominated report9 barely moves the outcome once the channel is modelled
correctly — because without a reference, multiplicative and additive 1/f are nearly the same
channel. The parameters that *do* dominate are open-pore current (S_T = 0.446) and the
**fractional modulation of the residual current** (S_T = 0.302). And a 1.5 nm pore in a 1.4 nm
membrane at **4 M KCl reaches 0.9124 at mult_frac = 1.0 with no front-end changes at all** — for
$0.15 of salt.

**BUY.** Buy the $295 core rig plus $20 of salt and thin membranes. Not the lock-in, not the
reference channel. The EVI table says no measurement changes that decision.

---

## 2. Part A — what the literature does and does not constrain

### A1. Open pore vs translocating pore

Smeets measured the open pore; the decision variable is the fluctuation on the **blockade level**.
Modelled with `nc_block_exp = p`: threading displaces electrolyte, so N_c falls and δ itself grows
as `(1−b)^(−p)`. Multiplicative current noise on the blocked level is then `(1−b)^(1−p)` of the
open-pore value.

| p | mechanism | blocked/open multiplicative noise at b = 0.7 |
|---|---|---|
| 0 | fluctuation is a surface property, unchanged by threading | 0.300 |
| 0.5 | Hooge N_c ∝ free volume | 0.548 |
| 1.0 | polymer displaces carriers *and* adds its own interaction | 1.000 |

**An open-pore n = 2 does not settle the blocked-level question.** p is unmeasured; all three are
carried through every downstream experiment. At p = 1 the open-pore measurement transfers exactly;
at p = 0 it overstates the blocked-level noise by 3.3× at a deep blockade.

### A2. Pore size — and this is where the literature wins

N_c in a sequencing pore is genuinely tiny: **12–24 ions** for a 1.5–2 nm pore at 1 M KCl
(channel + access volume, both species). Hooge's 1/N_c law was validated where N_c is ~10³–10⁴.
Propagating it anyway, with α = 1.1×10⁻⁴ and a 0.060 pA/√Hz front end:

| d (nm) | L (nm) | C (M) | N_c | I_open (pA) | predicted f_c (Hz) | σ_δ in band |
|---|---|---|---|---|---|---|
| 1.5 | 5 | 1.0 | 12.8 | 641 | **968** | 0.0080 |
| 2.0 | 5 | 1.0 | 24.0 | 1 071 | **1 428** | 0.0058 |
| 2.0 | 5 | 4.0 | 95.9 | 4 284 | 5 328 | 0.0029 |
| 10 | 20 | 1.0 | 2 523 | 6 316 | 422 | 0.0006 |
| 20 | 20 | 1.0 | 12 613 | 19 708 | 649 | 0.0003 |

**Hooge extrapolated to 1–2 nm lands inside the 1–10 kHz band solid-state pores actually show.**
The law transfers into the regime we care about. This is a real strengthening of the literature's
claim and it is reported at full weight.

Note also the sign trap: f_c **rises** with concentration (S_I ∝ I²/N_c ∝ C while the amplifier
floor is fixed) even as the *fractional* noise σ_δ falls as 1/√C. A bench measurement of f_c alone
would read a 4 M pore as a *worse* pore. It is not — see Part C.

### A3. The confounded axis — five alternatives, and what survives

They varied N_c by varying salt, which simultaneously moves Debye length, screening and mobility.
I constructed five alternative mechanisms and fitted each (one free log-amplitude) to a
Hooge-generated sweep across the published 10⁻³–1.6 M range.

| mechanism | rms log residual | fits? | behaviour under AC / reference |
|---|---|---|---|
| Hooge, channel volume | 0.000 | — (the null) | conductance → rides the carrier |
| **Hooge, access region** | **0.000** | **YES** | conductance → rides the carrier |
| surface-charge fluctuation | 2.217 | no | conductance |
| **electrode / drive-voltage noise** | 2.217 | **no** | *would* be killed by a reference (ρ → 1) |
| **additive amplifier, mis-attributed** | 2.217 | **no** | *would* be killed by lock-in |
| geometric / wetting | 2.217 | no | conductance |

**Exactly one alternative fits the published salt sweep as well as Hooge: carrier-number
fluctuation in the *access region* rather than the channel.** It gives identical 1/C scaling and a
*different* size scaling (noise power up 422× from 15 nm to 2 nm, against 225× for the channel
model), so it changes Part C's pricing — but it is still a conductance fluctuation, so **it does
not rescue the AC front end.**

The two mechanisms that *would* have rescued it — additive noise mis-attributed (∝1/C²) and
electrode drive-voltage noise (∝const) — **fail the salt sweep decisively.** The published
measurement specifically excludes the mechanisms convenient to us.

I want to name this plainly: I went looking for a reason the literature might not apply, and the
adversarial test came back the other way. That is the honest result.

### A4. α is empirical, and the spread is information

| system | α range | mark |
|---|---|---|
| SiN as-drilled (Smeets) | 1.1e-4 | EXTERNAL EVIDENCE (brief) |
| SiN TEM-drilled, various groups | 1e-5 – 1e-2 | EXTERNAL EVIDENCE (UNVERIFIED) |
| SiN + surface treatment | 1e-6 – 1e-4 | EXTERNAL EVIDENCE (UNVERIFIED) |
| lipid-coated solid state | 1e-7 – 1e-5 | EXTERNAL EVIDENCE (UNVERIFIED) |
| graphene / 2D | 1e-3 – 1e-1 | EXTERNAL EVIDENCE (UNVERIFIED) |
| Hooge original, semiconductors | 2e-3 | EXTERNAL EVIDENCE (UNVERIFIED) |

**Span: 6.0 decades.** α is a fitted parameter, not a constant. Part C's whole lever, √N_c, is a
2× gain across the entire usable salt range; α moves the answer by 10³. *The lever is real but it
is small compared with the parameter it sits inside.*

Every row but the first is recalled, not checked against a paper during this session. Flagged in
§10.

### A5. Selection effects — this cuts against us

If published pores are the best of *k* fabricated and log₁₀α has spread *s* across pores:

| s | k = 3 | k = 10 | k = 30 |
|---|---|---|---|
| 0.5 | 2.6× | 5.6× | 10× |
| 1.0 | 6.6× | 31× | 98× |
| 1.5 | 17× | 180× | **1 008×** |

A typical garage pore is *noisier* than the published one. This cuts **against** us: the true α
and the true corner are both worse than quoted, and none of Part C's gains are stated against a
typical pore.

### A6. Amplifier class — and the catch, exactly as the brief predicted

| front end | $ | i_white | amp flicker corner | **mult_frac implied** | **accuracy** |
|---|---|---|---|---|---|
| research (Axopatch-class) | 25 000 | 0.040 | 10 Hz | **0.999** | 0.5994 |
| session-8 BOM TIA | 150 | 0.060 | 100 Hz | 0.980 | **0.6002** |
| cheap jellybean (TL07x) | 15 | 0.150 | 2 000 Hz | **0.286** | **0.4454** |

**The cheap front end has the lowest mult_frac and the worst accuracy.** mult_frac falls to 0.286
— comfortably below report9's critical 0.46–0.76, which would say "build the lock-in" — *because
noise was added.* mult_frac on its own is an actively misleading figure of merit. **Accuracy is
the decision variable.** And for any front end worth using, mult_frac is 0.98–1.0: the literature
is right for our build.

### A7. What the literature genuinely cannot answer

Nobody has run a lock-in nanopore. The literature is silent on, and cannot be made to speak to:

1. Whether δ still modulates a carrier at 10⁵–10⁷ Hz (E1 — never measured, only argued).
2. ρ, the common-mode fraction of δ between two pores on one membrane (no published
   cross-spectrum at the flicker band that I know of).
3. `nc_block_exp` — whether δ grows when the pore is threaded (A1).
4. Whether δ's *amplitude* is k-mer-correlated (E2).
5. The bias exponent measured on the **blockade level** rather than the open pore.

### A8. The two tables the brief asked for

**Conditions under which n < 2 in our system** (each with a testable prediction):

| condition | prediction if true |
|---|---|
| A share of flicker is amplifier/dielectric additive | S_I/I² falls as bias rises; cheap TIA shows it strongly (A6) |
| `nc_block_exp` < 1 | blocked-level flicker is `(1−b)^(1−p)` of open-pore; measurable by comparing PSDs (A1) |
| Electrode drive-voltage noise contributes | ρ → 1 between two pores sharing an electrode pair; killed by a reference. **But A3 says this fails the salt sweep** |
| δ has bandwidth below ~100 kHz | accuracy rises with carrier frequency. **E1a: no known mechanism qualifies** |

**Counter-table — conditions under which n = 2 holds and the AC front end is dead:**

| condition | evidence |
|---|---|
| Hooge transfers to 1–2 nm | **A2: it does — predicted 968–1 428 Hz against an observed 1–10 kHz** |
| No alternative mechanism fits the salt sweep and behaves differently under AC | **A3: confirmed, 1 fitting alternative, 0 escapable** |
| δ modulates any reachable carrier | **E1a/E1b: escape needs f_δ ≲ 100 kHz; trapping is ~1 GHz, wetting ~100 MHz, concentration polarisation ~3 MHz, and the last needs a 9 MHz carrier passing 5.7–22.6× the TIA range** |
| Any usable front end has mult_frac ≈ 1 | **A6: 0.98–0.999** |

**Both carried forward. On the evidence gathered, the counter-table is the stronger of the two.**

---

## 3. Part B — ratiometric detection

### B1. The algebra, and exactly where it fails

`I = (I_dc + s)(1+δ) + n`, reference `R = I_dc(1+δ_r) + n_r`, `δ_r = ρδ + √(1−ρ²)δ_i`.

**Perfect reference:** `r = (I_dc+s)(1+δ) / (I_dc(1+δ)) = 1 + s/I_dc`. δ cancels **exactly, to all
orders** — including the cross term `s·δ`, the only genuinely non-additive part of the noise. This
is the substantive claim and it is why multiplicative noise is a *different* case: an additive term
cannot be divided out because it does not multiply the signal.

**Imperfect reference**, ε = δ − δ_r:

| term | size | where it fails |
|---|---|---|
| (i) `(1 + s/I_dc)·ε` | var = 2(1−ρ)·var_δ | **first order.** Ratiometric gets *no* second-order suppression of a bad reference |
| (ii) `−ε·δ_r` | ~1e-4 of signal | genuinely negligible |
| (iii) `n/I_dc` | full | **additive noise untouched** — the exact dual of lock-in |
| (iv) `−n_r/I_dc` | full | the reference pays its own noise floor |

**B1a PASS** (metric 1.073, gate ≤ 1.10, control 1.174): with an oracle reference the residual
falls to the analytic additive floor and no further — 5.64 pA measured against 5.36 pA predicted at
m = 1. **B1b2 PASS** (2.9%): the first-order model predicts measured residual across
ρ ∈ [0, 0.999].

*One line: the ratio removes exactly the part of δ the reference sees — in correlation and in
bandwidth — and nothing else.*

### B2. The four routes (f_c = 5 kHz, m = 1.0, no-reference control 0.5759)

| route | best acc | Δ | cost | mechanism of the result |
|---|---|---|---|---|
| (a) interpolated baseline | 0.5854 | **+0.010** | **$0** | sees δ only below 1/T_event, and f_lo is *already* 1/T_read, so it adds almost nothing per-read normalisation didn't |
| (b) reference pore | 0.9557 @ ρ=0.999 | +0.380 | $185 | full bandwidth. **ρ required for 0.90 = 0.960** |
| (c) two-frequency | **0.0205** | −0.555 | $15 | **DEAD.** For an ohmic pore both carriers see the same conductance, so the k-mer signal cancels along with the noise |
| (d) internal reference blocks | 0.4283 | **−0.148** | read length ×1.13 | clean negative, and term (iv) explains it: a 4-base block gives a 64-sample reference whose own noise (26.6 pA) swamps the 38% of flicker it removes |
| (e) self-normalisation | 0.4480 | **−0.128** | **$0** | loses at every window from 2 to 200 bases |
| *(oracle — unbuildable bound)* | *0.9781* | *+0.402* | — | *the ceiling any reference route could reach* |

Route (c)'s only winning corner (κ=1, s_share=0 → 0.9637) requires a second carrier that sees δ
but *not* the k-mer signal. That is route (b) in disguise, not a new mechanism, and it has no
physical realisation on an ohmic pore.

Route (d) full table (`results/s10/raw/B2d.json`): every (l_pay, l_ref) combination loses, from
(32,4) at −0.148 to (8,2) at −0.193. The predicted flicker-power removal (23%–53%) is real; it is
simply outweighed by the reference's own white noise.

### Two negatives against my own thesis

**B2e — report9's baseline negative DOES carry over.** The brief told me not to assume it. I tested
multiplicative self-normalisation separately, at seven window lengths from 2 to 200 bases: it loses
at every one. The window mean contains signal.

**B2f — ratiometric division ≈ differential subtraction.** Head-to-head at identical ρ on identical
noise realisations:

| mult_frac | ρ | divide | subtract | Δ |
|---|---|---|---|---|
| 1.0 | 0.50 | 0.5995 | 0.5898 | +0.0097 |
| 1.0 | 0.90 | 0.8123 | 0.8081 | +0.0042 |
| 1.0 | 0.98 | 0.9367 | 0.9347 | +0.0020 |

Because σ_δ ≈ 0.008, the two operations coincide to first order. **Ratiometric detection is not a
new weapon over report9's Q2.2 differential front end — it is the same operation.** The premise
that multiplicative noise brings a cheaper weapon does not survive this control.

### B3. The headline gate — PASS, conditionally

**0.9605 against a control of 0.582 → PASS** (gate ≥ 0.90), at 96 reads. Unbuildable oracle bound
0.9781.

The winning arm is `refpore | ρ = 0.999`. **ρ is not a design choice — it is an unmeasured physical
parameter**, and Hooge noise is local to each pore's carrier population, which argues ρ is *low*.
B3 passes conditional on ρ ≥ 0.96. Calling that "buildable" would be exactly the motivated
reasoning the brief warned about, so I do not.

### B4. The combination — gate FAILED, property CONFIRMED

| mult_frac | none | lock-in | reference (ρ=0.98) | **lock-in + reference** |
|---|---|---|---|---|
| 0.0 | 0.5766 | 0.9457 | 0.4984 | **0.8829** |
| 0.25 | 0.5639 | 0.7800 | 0.5333 | **0.8868** |
| 0.5 | 0.5730 | 0.6774 | 0.5714 | **0.8857** |
| 0.75 | 0.5871 | 0.6141 | 0.6655 | **0.8830** |
| 1.0 | 0.5820 | 0.5786 | 0.9407 | **0.8815** |
| **worst** | 0.5639 | 0.5786 | 0.4984 | **0.8814** |

**FAIL at 0.90.** But the span across the full mult_frac range is **0.0075**, against 0.37 for the
best single mechanism. The architecture *is* immune; it sat below the bar.

**B4c found why.** The plateau is pinned at 0.8898 by the **m = 0 end**, not m = 1. Raising ρ lifts
the m = 1 end past 0.90 (ρ = 0.995 → 0.9012) but m = 0 never moves. **The reference channel costs
0.056 accuracy when there is nothing multiplicative to cancel** (√2 white penalty). Design
consequence: you do not want the reference always on, and an architecture that could switch it in
would beat one that cannot.

**B4b is withdrawn — my bug.** Its consensus was a plain majority vote over unequal-length calls;
it cannot handle indels and made accuracy *fall* with N (0.88 → 0.69). That is a defect of my
implementation, not a property of re-reads. The row stands in the findings log marked withdrawn.

**B4b2, repaired with session 8's `soft_calls` + `soft_consensus` unchanged — PASS:**

| N | m = 0 | m = 0.5 | m = 1 | worst | span |
|---|---|---|---|---|---|
| 1 | 0.8981 | 0.8844 | 0.8814 | 0.8814 | 0.0167 |
| 3 | 0.9241 | 0.9291 | 0.9258 | 0.9241 | 0.0050 |
| 5 | 0.9437 | 0.9344 | 0.9384 | 0.9344 | 0.0094 |
| **10** | 0.9484 | 0.9464 | 0.9481 | **0.9464** | **0.0020** |

**At N = 10 the combined arm holds 0.946–0.948 across the entire mult_frac range, span 0.002.**
That is mult_frac immunity above 0.90 — **conditional on ρ = 0.98**, which is unmeasured. The
architecture trades an unmeasured parameter (mult_frac) for a different unmeasured parameter (ρ).
It does not eliminate one.

### B5. Breakthrough protocol

- **B5a PASS** — seeds [11, 23, 47] → 0.9396 / 0.9406 / 0.9374, **not bit-identical**. Report9's
  silent-reseed fault verified absent.
- **B5b** — log-space refinement around ρ = 0.98 found nothing better (0.958 vs 0.9605).
- **B5c** — worst OAT at ±50%: **0.7156**, driven by `spread_frac`×0.5 (−0.222) and `i_open`×0.5
  (−0.221). The same two parameters F1 ranks first and second.
- **B5d PASS** — true ablation, the *only* difference between arms is the presence of the
  reference: **0.9407 → 0.5820**. No non-ablated arm left in the comparison.

---

## 4. Part C — the N_c route, with countervailing physics

### C1. The algebra

`σ_δ = √(α/N_c · ln(f_hi/f_lo))`, multiplicative current noise `= I_dc σ_δ`, signal `= s_b I_dc`:

> **SNR_mult = s_b / σ_δ = s_b √( N_c / (α ln B) )**   — **the current cancels entirely.**

Where it fails: (1) only while the multiplicative term dominates the additive floor; (2) N_c is
raised by concentration or volume and both have costs; (3) it assumes α is constant — A4 says it
spans 6 decades, so √N_c's 2× is small compared with the parameter it sits inside.

**Measured:** log-log slope of simulated SNR against N_c = **0.459** against the pure-Hooge 0.5.
The shortfall is the additive floor biting, and the mult-only prediction departs from simulation by
up to 2.5× at large N_c — which is the correct behaviour, not a defect.

### C3. The countervailing physics (six terms, all modelled)

Blockade collapse below C* = 0.37 M; activity roll-off (σ = 11.2C/(1+0.21(C−1)), giving ~27 S/m at
4 M); thermal noise ∝ √G; absolute 1/f rising with C; TIA saturation; LiCl's 10× brake against its
0.52× conductivity.

**Ablation, to prove the terms are wired up:**

| variant | 0.2 M | 1 M | 4 M | span |
|---|---|---|---|---|
| all terms on | 0.1016 | 0.6639 | 0.8582 | 0.757 |
| no blockade collapse | 0.4743 | 0.7931 | 0.8617 | 0.387 |
| no activity roll-off | 0.1016 | 0.6639 | 0.8265 | 0.725 |
| no thermal noise | 0.1019 | 0.6646 | 0.8541 | 0.752 |
| none of them | 0.4729 | 0.7925 | 0.8323 | 0.359 |

**I have to report a failed prediction here.** I pre-registered that the salt sweep would show an
*interior optimum*. It does not — it is monotone increasing to the solubility limit, with all
terms on. The brief says a clean monotone win with no countervailing term is a missing-physics bug,
so let me state the defence precisely: the terms are present and doing large work (removing
blockade collapse lifts the 0.2 M point from 0.10 to 0.47 and halves the span), but they all
penalise the **low**-salt end, so they reinforce rather than reverse the direction. The bound on
the high end is **KCl solubility (~4.8 M), not a physics turning point.** That is a weaker claim
than "there is an optimum" and it is the one the data supports.

A subtlety worth keeping: removing the activity roll-off makes 4 M *worse* (0.8265 vs 0.8582).
Raising conductance without raising carriers adds thermal noise for nothing. The lever is carriers,
not conductance.

### C2. Salt sweep

| C (M) | KCl acc | LiCl acc | N_c | σ_δ | s_b |
|---|---|---|---|---|---|
| 0.2 | 0.1016 | 0.1578 | 4.8 | 0.0130 | 0.000 |
| 0.6 | 0.4499 | 0.4660 | 14.4 | 0.0075 | 0.020 |
| 1.0 | 0.6639 | 0.5676 | 24.0 | 0.0058 | 0.033 |
| 2.0 | 0.8086 | 0.5185 | 47.9 | 0.0041 | 0.043 |
| 4.0 | **0.8582** | 0.4332 | 95.9 | 0.0029 | 0.048 |

**LiCl loses above ~0.6 M and gets worse with concentration.** Its 10× brake lengthens the read,
which lowers f_lo and admits *more* 1/f — the term that cuts against the brake — while its 0.52×
conductivity halves the signal. One knob does not buy SNR and dwell control together here.

### C4/C5 — WITHDRAWN, and C4b/C5b, repaired

**C4 swept membrane length to 20 nm and found the optimum there, because length raises N_c at no
modelled cost. There is a cost and it is the entire goal of this project: the sensing volume IS
the k-mer window.** A 20 nm membrane holds L/0.34 = 59 bases in the constriction and has no base
resolution whatever. C4's geometry and C5's 0.9835 are artefacts of a missing coupling and are
withdrawn.

Repaired with `w = round(L/0.34 nm)` and the decode run at that w with that level table:

| d (nm) | L (nm) | w | C (M) | N_c | f_c (Hz) | s_b | acc |
|---|---|---|---|---|---|---|---|
| 2.0 | 2.0 | 6 | 4.0 | 50.5 | 12 755 | 0.143 | 0.9205 |
| **1.5** | **1.4** | **4** | **4.0** | **20.4** | **19 547** | **0.143** | **0.9092** |
| 2.0 | 1.7 | 5 | 4.0 | 45.9 | 16 555 | 0.143 | 0.9006 |
| 1.5 | 1.0 | 3 | 4.0 | 17.0 | 32 391 | 0.143 | 0.8962 |

**My prediction that the optimum would move to the thinnest membrane also failed.** It sits at
L = 2.0 nm (w = 6). The two terms nearly balance across the base-resolving range: accuracy moves
only 0.025 from w = 3 to w = 6. **Length is close to neutral; concentration is the real lever.**

**C5b GATE: PASS.** At 96 reads, restricted to w ≤ 5: **d = 1.5 nm, L = 1.4 nm, 4 M KCl →
0.9124** (sem 0.0035, shuffled control 0.3895), against the session-8 spec pore at the same
mult_frac = 1.0 scoring **0.5939**. **No front-end changes: no lock-in, no reference channel, no ρ.**

Note the f_c of the winner is **19.5 kHz** — four times worse than the corner ten sessions have
been trying to reduce. It does not matter, because what binds under Hooge is σ_δ (0.0063) and s_b
(0.143), not the corner. **f_c is the wrong figure of merit in the multiplicative regime.**

### C6. Pricing the lever

1 M → 4 M KCl buys **+0.0770 accuracy** for **$0.15** of salt (2.98 g per 10 mL). Ten sessions
priced corner frequency at $120/decade; this is the cheapest accuracy in the project's history by
three orders of magnitude. What is *not* free is a membrane thin enough to resolve bases and a pore
that survives 4 M.

---

## 5. Part D — revised pore ranking

Ranking with noise **type** attached, both Part A cases, 96 reads each:

| rank | pore | s_b | σ_level (pA) | f_c (Hz) | mult_frac (L) | **acc CASE L** | **acc CASE N** | $ | garage |
|---|---|---|---|---|---|---|---|---|---|
| 1 | SiN + garage stack (session 8 S1, **the spec**) | 0.033 | 44.6 | 100 | 0.95 | **0.9683** | **0.9648** | 225 | yes |
| 2 | SiN thin membrane, 1.5 nm, 4 M (Part C) | 0.143 | 269 | 19 500 | 0.98 | 0.8483 | 0.7751 | 245 | yes |
| 3 | protein pore in triblock copolymer | 0.125 | 10.0 | 30 | 0.60 | 0.7965 | 0.7923 | 160 | no |
| 4 | protein pore in lipid (session 8 S3) | 0.125 | 10.0 | 50 | 0.60 | 0.7264 | 0.7138 | 120 | yes |
| 5 | glass nanopipette | 0.020 | 9.5 | 200 | 0.90 | 0.5186 | 0.5176 | 30 | yes |
| 6 | graphene / 2D | 0.100 | 140 | 50 000 | 0.99 | 0.5057 | 0.4613 | 400 | no |
| 7 | SiN untreated (session 8 S4) | 0.033 | 44.6 | 5 000 | 0.98 | 0.4853 | 0.4679 | 45 | yes |

**D1's pre-registered prediction FAILED and I report it as failed.** I predicted the protein pore
would overtake solid-state SiN under CASE L on the fractional-modulation argument. It does not:
0.7264 against 0.9683.

**Why, and it is the useful part.** The fractional-modulation argument (E4c: 0.9044 at s_b = 0.125
vs 0.5472 at s_b = 0.033, both at m = 1) is correct — but it only *binds* when flicker dominates.
The session-8 spec pore has f_c = 100 Hz after the garage stack, where flicker of either type is
not the binding noise, and there the absolute 45 pA spread against a fixed 0.060 pA/√Hz amplifier
floor wins outright.

**So the ranking is conditional on one thing:**

| if the garage stack delivers | winner | margin |
|---|---|---|
| f_c ≈ 100 Hz | **SiN + garage stack** (session 8 was right) | +0.242 over the protein pore |
| f_c stays ≈ 5 kHz | **protein pore in lipid** | +0.241 over untreated SiN |

**That makes report9's falsification item #2 — measure the corner of an actual garage-treated pore
— the decisive measurement, not item #1 (mult_frac).** Session 8's pore choice survives, but only
because of an assumption session 8 flagged as its own most load-bearing one.

Three classes are in the top 3 under *both* cases (SiN + garage stack, SiN thin membrane, protein
in triblock), so the pore decision is robust to Part A's outcome even though the pore *ranking*
is not.

---

## 6. Part E — genuinely new, with no DC-literature analogue

### E1. Can a carrier outrun the multiplicative mechanism? **No — and this closes the most valuable unknown in the project.**

The brief called this the single most valuable unknown. It resolves negatively, for two independent
reasons.

**Reason 1 — no known mechanism is slow enough.** δ must stop modulating the carrier above its own
relaxation rate. Candidate mechanisms and their characteristic times:

| mechanism | f_δ | escape carrier needed | feedthrough at 2 pF | ADC needed | buildable? |
|---|---|---|---|---|---|
| surface trapping / protonation | ~1 GHz | 3 GHz | 7 540× TIA range | 6 GSPS | no |
| wetting / nanobubble | ~100 MHz | 300 MHz | 754× | 600 MSPS | no |
| concentration polarisation (access region) | ~3 MHz | 9 MHz | **22.6×** | 18 MSPS | no |
| *hypothetical slow mechanism* | 100 kHz | 300 kHz | 0.75× | 600 kSPS | *yes* |

Only the hypothetical mechanism is reachable, and it has no physical basis: a conductance change is
a change in ion transport, which responds on the ion transit time (~ns for a 1–2 nm pore).

**Reason 2 — the carrier destroys the measurement before it escapes.** Simulated accuracy vs
carrier frequency, escaping arms against the "δ follows perfectly" control:

| f_mod | conc.-polarisation arm | **control (δ always follows)** |
|---|---|---|
| 32 kHz | 0.5976 | 0.5976 |
| 100 kHz | 0.5854 | 0.5854 |
| 320 kHz | 0.4852 | 0.4845 |
| 1 MHz | 0.2376 | 0.2380 |
| 3.2 MHz | 0.0425 | 0.0418 |

The two arms are **identical to three decimals at every carrier**, and both collapse, because
capacitive amplifier noise grows as f_mod. Even a real escape would be paid for at a rate that
exceeds it.

**This is a clean negative on the project's most valuable unknown, and it strengthens the
literature's position further.**

### E2. Is δ correlated with the k-mer state?

**E2a is withdrawn as a test of its hypothesis.** Its "heteroscedastic-aware" decoder rescaled the
level table by the per-k-mer noise gain — which changes the level *means*, not the emission
*variances*. Its −0.19 result measures the damage done by a wrong decoder and says nothing about
the hypothesis.

**E2a2 replaces it with a decoder-free information bound.** For each dwell, two statistics from the
same samples: the dwell mean (level channel) and the dwell log-variance (amplitude channel).
Information about the k-mer bounded by between/within variance ratio:

| coupling κ | level channel (bits/base) | **amplitude channel (bits/base)** | ratio |
|---|---|---|---|
| 0.0 | 1.788 | **0.043** | 0.024 |
| 0.10 | 1.787 | 0.431 | 0.241 |
| 0.25 | 1.786 | 1.215 | 0.680 |
| 0.50 | 1.782 | 1.965 | 1.103 |
| 1.00 | 1.771 | **2.590** | 1.463 |

The κ = 0 null returns 0.043 bits, which validates the estimator. **If the coupling exists at
κ ≳ 0.25, the noise amplitude carries information comparable to the level itself** — a second
observable from the same trace, free. κ is entirely unmeasured, and this is an upper bound using
oracle dwell segmentation, so a real decoder gets less. But it is the one Part E avenue that came
back positive, and it has no DC analogue because nobody has had a reason to look.

### E3. The voltage null — clean PASS

Under additive noise SNR grows linearly with bias. Under multiplicative noise signal and noise both
scale with I, so SNR is exactly flat in V.

| bias × | acc at mult_frac = 1 | acc at mult_frac = 0 |
|---|---|---|
| 0.5 | 0.5869 | 0.4471 |
| 1.0 | 0.5981 | 0.5614 |
| 2.0 | 0.5931 | 0.7248 |
| 4.0 | 0.5921 | 0.8225 |

**Span 0.0112 at m = 1 against 0.3754 at m = 0** (gate ≤ 0.02 → PASS, with a control that is
properly large, so the voltage axis is demonstrably wired up).

**In the regime the literature says we are in, the cheapest knob in the entire project — turn the
voltage up — is worth exactly zero.** That is a design consequence no DC-noise paper states,
because no DC-noise paper is trying to spend $20 well.

### E4. Blockade depth — the headline number is WITHDRAWN

E4 found an optimum at blockade 0.95 with accuracy 0.9735 at m = 1. **It is an arithmetic artefact
and I am withdrawing it.** It swept blockade while holding σ_level = spread_frac × I_open fixed, so
at b = 0.95 it modelled a 45 pA level spread on a 75 pA residual current — levels swinging through
zero and below. This is exactly the failure mode the brief names: a clean monotone win with no
countervailing term. `MPore` now carries `spread_ref` and reports `level_headroom` on every row so
an unphysical point cannot be quoted again.

**E4b, repaired** (spread specified against the residual current, headroom reported):

| blockade | acc at m = 1 | acc at m = 0 |
|---|---|---|
| 0.05 | 0.5924 | 0.5886 |
| 0.25 | 0.5910 | 0.5441 |
| 0.50 | 0.5830 | 0.4599 |
| 0.95 | 0.1723 | 0.1083 |

My prediction that the m = 1 curve would be **flat** was half right. It is flat from b = 0.05 to
0.25 (Δ 0.0014) where the multiplicative term dominates, then falls as the fixed additive floor
takes over. The *differential* prediction held cleanly: **over b = 0.05 → 0.50, deepening the
blockade costs 0.009 under multiplicative noise and 0.129 under additive** — a 14× difference.

**E4c is what survives, and it is Part D's mechanism:** at m = 1, fractional modulation of the
residual current 0.125 (protein-pore class) gives **0.9044** against **0.5472** at 0.033
(solid-state class). Under Hooge the figure of merit is s_b, not absolute pA.

---

## 7. Part F — staged build, EVI, kill criterion

### F1. Sobol sensitivity — 2 304 real simulate-and-decode runs, no surrogate

Session 9 ranked by Spearman correlation, which measures monotone association and misses
interaction. Total-effect indices capture interactions, which matters when the whole question is
whether mult_frac interacts with the front end.

| rank | parameter | S₁ | **S_T** | interaction share | range |
|---|---|---|---|---|---|
| 1 | i_open | 0.630 | **0.446** | 0.000 | 200–3 000 pA |
| 2 | **s_b** | 0.102 | **0.302** | **0.200** | 0.02–0.15 |
| 3 | v_bases | 0.109 | 0.138 | 0.028 | 300–3 000 b/s |
| 4 | i_white | 0.169 | 0.120 | 0.000 | 0.04–0.15 |
| 5 | blockade | 0.197 | 0.115 | 0.000 | 0.05–0.80 |
| 6 | f_c | 0.184 | 0.097 | 0.000 | 30–5 000 Hz |
| 7 | dwell_cv | −0.043 | 0.027 | 0.070 | 0.4–1.4 |
| **8** | **mult_frac** | 0.056 | **0.012** | 0.000 | 0–1 |
| 9 | nc_block_exp | −0.015 | 0.008 | 0.022 | 0–1 |
| 10 | rho | 0.000 | 0.000 | 0.000 | 0–0.99 |

**mult_frac ranks 8th of 10.** The parameter that decided report9's entire answer contributes 1.2%
of outcome variance once the channel is modelled correctly — exactly as B1 predicts, because
without a reference the multiplicative and additive channels are nearly the same channel.

**ρ's 0.000 is structural, not a finding**: this design runs `route="none"`, so there is no
reference channel for ρ to act on. Do not read it as evidence ρ is unimportant — B2b shows it is
worth 0.45 accuracy when a reference exists.

`s_b` carries the largest interaction share (0.200), i.e. two-thirds of its influence is through
interactions with other parameters — the kind of structure a rank correlation cannot see.

### F2. Cheapest measurement per top parameter

| parameter | measurement | minimum BOM subset | $ | hours |
|---|---|---|---|---|
| **s_b** | blocked-level histogram on a known template | pore + flow cell + TIA + ADC | **295** | 6 |
| **f_c** | open-pore noise PSD at the working bias | same | **295** | 3 |
| **α/N_c (salt lever)** | noise PSD at 1 M and 4 M on one pore | same + $0.15 KCl | **295** | 3 |
| mult_frac (n in S_I∝Vⁿ) | PSD at 2–3 bias voltages | + settable bias DAC | 310 | 4 |
| nc_block_exp | open-pore PSD vs blocked-level PSD | same + template | 295 | 6 |
| ρ | two pores, two TIAs, cross-spectrum | 2× pore + 2× TIA + 2-ch ADC | 480 | 8 |

The **$295 core rig resolves four of the six top parameters**, against session 8's $565 all-in.

### F3. Expected value of information — and the answer is uncomfortable

96 draws of the ledger × 5 candidate actions, every one a real simulate-and-decode:

| action | mean accuracy over the ledger | extra $ |
|---|---|---|
| A0 nothing (DC bias, tuned HMM) | 0.5799 | 0 |
| A1 lock-in front end | 0.6247 | 95 |
| A2 reference channel | 0.5704 | 185 |
| A3 both | 0.6188 | 280 |
| **A4 salt + thin membrane** | **0.7284** | **20** |

**A4 dominates in every stratum of every parameter, so the EVI of resolving any parameter is
0.0000 accuracy points.** No measurement changes the first purchase. The cheapest action is also
the best one, under every value of every parameter in the ledger.

This is the strongest single result in the session and it is also the one most dependent on an
assumption: A4's benefit is modelled as `f_c/4` and `s_b × 1.5`, taken from Part C. **If Part C's
model is wrong, A4's dominance is wrong.** That is why the C6 measurement (σ_δ vs concentration,
$295, 3 hours) is the first thing to do after buying — not before.

### F4. The kill criterion

| # | criterion | why it kills | measurement | $ | h | kills |
|---|---|---|---|---|---|---|
| **1** | **s_b < 0.02 on the actual pore** | F1 ranks it 2nd with the largest interaction share; below 0.02 nothing in this project reaches 0.90 at any corner, and money cannot buy level spread | blocked-level histogram on a known template | **295** | **6** | **the whole project** |
| 2 | f_c > 2 kHz after the full garage stack **and** ρ < 0.9 | D1: the pore ranking flips at a high corner; B2b: the only working reference route needs ρ ≥ 0.96. Both failing leaves no route to 0.90 | open-pore PSD after treatment, then two-pore cross-spectrum | 480 | 11 | the solid-state branch |
| 3 | σ_δ does **not** fall as 1/√C between 1 M and 4 M | Part C's entire lever is Hooge's 1/N_c. If fractional noise is flat in C, the noise is not carrier-number fluctuation, C is worth nothing, and A3's alternatives are back in play | noise PSD at 1 M and 4 M on one pore | **295** | **3** | Part C, and re-opens Part A |

**Cheapest, fastest kill: criterion 3 — $295, 3 hours, one pore, two buffers.** It also happens to
be the measurement that validates the thing F3 says to buy. A fast cheap kill and a fast cheap
confirmation are the same experiment here, which is the best available outcome.

### The staged plan

**Stage 0 — $315, one afternoon.** Buy the $295 core rig (pore chip, flow cell, TIA, ADS1256, Ag/AgCl
electrodes) plus $20 of KCl and thin membranes. Run three PSDs: open pore at 1 M, open pore at 4 M,
and the same pore at two bias voltages.
- *σ_δ falls as 1/√C* → Part C confirmed, Hooge confirmed, proceed to Stage 1.
- *σ_δ flat in C* → **KILL criterion 3.** Part C is worth nothing; re-open Part A; do not buy
  anything else until the mechanism is identified.
- *n ≈ 2 in the bias sweep* → mult_frac ≈ 1, as expected. **Do not buy the lock-in.**
- *n ≈ 0* → the additive branch opens and A1 becomes worth its $95; but F1 says this changes the
  outcome by 1.2% of variance, so it is not urgent.

**Stage 1 — $0 more, one day.** Translocate a known template on the same rig. Histogram the blocked
level; s_b is its sd over its mean.
- *s_b < 0.02* → **KILL criterion 1. Stop the project.**
- *s_b ≥ 0.10* → the Part C configuration is live; C5b says 0.91 at m = 1 with no front end.
- *0.02 ≤ s_b < 0.10* → proceed to Stage 2 and expect to need re-reads.

**Stage 2 — $0 more, one day.** Open-pore PSD after each step of the $180 garage stack, to test the
de-rating exponent (report8 falsification item 7) and settle D1's conditional.
- *f_c ≤ 300 Hz* → session 8's SiN spec stands; the pore question is closed.
- *f_c > 2 kHz* → the protein-pore branch wins by +0.24; re-cost around a lipid membrane.

**Stage 3 — $185, only if Stages 0–2 leave you short of 0.90.** Second pore, second TIA,
cross-spectrum for ρ. B2b: you need ρ ≥ 0.96 for this to be worth anything, and B2f says it buys
the same thing as report9's differential subtraction. Buy last.

**Never bought on current evidence: the AC lock-in front end.** A2, A3, A6 and E1 all point the
same way, and F3 prices it at −0.10 accuracy against $20 of salt.

### F5. P(spec works), both cases

400 draws of the full ledger per case, N = 1 read, lock-in + reference architecture, ρ sampled:

| threshold | **CASE L** (literature right, m ≈ 1) | 95% CI | **CASE N** (does not transfer, m ≈ 0.3) | 95% CI |
|---|---|---|---|---|
| 0.70 | 0.4375 | 0.390–0.487 | 0.5350 | 0.486–0.583 |
| 0.80 | 0.3600 | 0.315–0.408 | 0.4225 | 0.375–0.471 |
| **0.90** | **0.2350** | 0.196–0.279 | **0.3275** | 0.283–0.375 |
| 0.95 | 0.1225 | 0.094–0.158 | 0.2125 | 0.175–0.255 |
| median accuracy | 0.6362 | — | 0.7278 | — |

**These are not comparable to report9's 0.363.** The ledger is different — wider, and
re-parameterised around s_b and blockade, which session 9 did not represent. They are also
conditional on the "both front ends always on" architecture, which F3 shows is *not* the best
action: A4 (salt + thin membrane) beats it by 0.11 accuracy points on the same draws.

The honest reading: **under this ledger the AC+reference architecture reaches 0.90 about a quarter
of the time under the literature's own assumption, and the difference between the two cases is 9
percentage points** — far smaller than report9's framing implied, because F1 shows mult_frac is not
where the variance lives.

---

## 8. Updated P(spec works)

| | CASE L (literature right) | CASE N (does not transfer) |
|---|---|---|
| P(acc ≥ 0.90), AC + reference, N=1, full ledger | **0.235** | **0.328** |
| Best single (salt + thin membrane), mean accuracy | 0.728 | 0.728 |
| Part C configuration at 96 reads, m = 1, measured | **0.9124** | — |
| Combined architecture at N = 10, ρ = 0.98, measured | **0.9481** | 0.9484 |

The gap between the ledger-integrated probability (0.235) and the measured point results
(0.91–0.95) is the same gap report9 flagged: the spec describes a favourable corner of the
assumption space. The difference this session is that the corner is now **cheap** — 4 M KCl and a
thin membrane rather than a $280 front end.

---

## 9. Assumptions ledger and revised falsification list

### Load-bearing assumptions

| assumption | status | what depends on it |
|---|---|---|
| **s_b enhancement ×3 for a sub-2.2 nm pore** | **ASSUMED — the single most load-bearing number in Part C** | C4b, C5b, F3's A4 dominance, the entire BUY recommendation |
| ρ, common-mode fraction of δ between two pores | ASSUMED, swept 0–0.999 | all of B2b/B3/B4; unmeasured, and Hooge argues it is LOW |
| `nc_block_exp` (A1) | ASSUMED, 0/0.5/1 all carried | whether an open-pore n = 2 transfers to the blockade level |
| α_H = 1.1e-4 | EXTERNAL EVIDENCE (brief) | A2's whole extrapolation; A4 says it spans 6 decades |
| α ranges in A4 beyond Smeets | **EXTERNAL EVIDENCE (UNVERIFIED)** | A4's "6 decades"; recalled, not checked against a paper this session |
| C* = 0.37 M blockade crossover | ASSUMED | C2/C3's low-salt collapse |
| activity roll-off σ = 11.2C/(1+0.21(C−1)) | ASSUMED, calibrated to ~27 S/m at 4 M | C2's high-salt end |
| LiCl 10× brake, 0.52× conductivity | EXTERNAL EVIDENCE (UNVERIFIED) | C2's LiCl verdict |
| single-pole δ transfer function (E1) | ASSUMED, and the generous choice | E1's quantitative escape threshold, not its sign |
| mult_frac per pore class (D) | ASSUMED, informed by the brief's EXTERNAL EVIDENCE | D1/D2's CASE L ranking |
| A4's `f_c/4`, `s_b×1.5` benefit (F3) | ASSUMED, from Part C's model | **F3's EVI = 0 and the BUY recommendation** |
| the session-10 ledger ranges | ASSUMED | F5 is a statement about these ranges and nothing else |

### Revised falsification list, reordered by this session

1. **Does σ_δ fall as 1/√C between 1 M and 4 M?** $295, 3 h. Confirms or kills Part C, which is
   the entire BUY recommendation, and simultaneously tests Hooge's mechanism directly rather than
   through a corner frequency. **Promoted to #1 — it is both the cheapest confirmation and the
   cheapest kill.**
2. **Measure s_b, the fractional modulation of the residual current.** $295, 6 h. F1 ranks it
   second with the largest interaction share; B5c ranks it first in OAT. Kill criterion 1.
3. **Measure f_c after each step of the garage stack.** $295, 3 h. D1's ranking is conditional on
   it: SiN wins at 100 Hz, the protein pore wins by +0.24 at 5 kHz. **Promoted above the mult_frac
   measurement.**
4. **Measure the bias exponent n.** $310, 4 h. Report9 ranked this #1; F1 ranks mult_frac 8th of
   10 (S_T = 0.012). **Demoted.** Worth doing on the same afternoon because it is nearly free, not
   because it decides anything.
5. **Measure ρ between two pores.** $480, 8 h. Only matters if Stages 0–2 leave you short, and
   B2f says it buys what report9's differential subtraction already buys.
6. **Measure whether δ's amplitude is k-mer-correlated (κ).** No standard protocol; E2a2 says the
   prize is up to 2.6 bits/base if κ ≳ 0.25. The only positive Part E avenue.

---

## 10. WHERE I MIGHT BE FOOLING MYSELF

**1. The ×3 fractional-modulation enhancement for a tight pore is the load-bearing number of the
whole session.** `s0 = 0.033 × min(1, (2.2/d)²) × 3` asserts that a sub-2.2 nm solid-state pore
reaches ONT-class fractional modulation (0.10–0.15). The 0.10–0.15 figure is EXTERNAL EVIDENCE for
*protein* pores; applying it to solid state is an extrapolation I made and calibrated. **C5b's
0.9124, C6's $0.15 lever, and F3's BUY all collapse if it is nearer ×1.** *Falsified by:*
falsification item 2 — one template, one histogram, $295.

**2. F3's EVI = 0 is partly an artefact of how I modelled the thing it recommends.** A4's benefit
(`f_c/4`, `s_b×1.5`) is taken from Part C's own model rather than measured. A4 dominating every
stratum of every parameter is suspiciously clean. *Falsified by:* falsification item 1. I have
placed that measurement first for exactly this reason.

**3. The salt sweep is monotone and I pre-registered that it would not be.** The brief says a clean
monotone win with no countervailing term is a missing-physics bug. My defence is the C3 ablation
(the terms are wired up and halve the span), but the terms all act at the *low* end. Something that
bounds the high end other than KCl solubility may be missing — pore wetting at 4 M, membrane
stress, precipitation, DNA condensation at high ionic strength. *Falsified by:* running the pore at
4 M and seeing whether it survives and still captures.

**4. Three pre-registered predictions failed and I want them counted, not buried.** (a) C2's
interior optimum — did not appear. (b) C4b's optimum moving to the thinnest membrane — it did not.
(c) D1's protein pore overtaking SiN under CASE L — it did not. Each is reported at the point it
failed. A session where every prediction held would be more suspicious than this one.

**5. Two of my own results were withdrawn for implementation defects that I found only because a
number looked too good.** B4b (majority-vote consensus, accuracy falling with N) and E4 (unbounded
level spread at deep blockade, 0.9735). Both were caught by a sanity check on the *shape* of the
result, not by a test. There is no reason to think I caught all of them. The `level_headroom` /
`physical` flag now on every row is a guard against exactly one of the two failure modes, added
after the fact.

**6. The oracle dwell segmentation in E2a2 inflates the amplitude channel.** Both channels use it,
so the *ratio* is defensible, but 2.590 bits/base is an upper bound a real decoder cannot reach,
and I have quoted it in the summary as "up to".

**7. I did not model the reference channel's fabrication cost honestly.** Two pores on one membrane
is a yield-squared proposition; I priced $185 of electronics and no yield penalty. This makes route
(b) look cheaper than it is, in the direction that flatters Part B.

**8. `spread_ref="open"` is still the default in `MPore`,** so every Part B and Part E experiment
run before the E4 repair uses the sessions-6-to-9 convention. That is correct for those experiments
(all at blockade 0.10, headroom 30) but it means the codebase carries two conventions and a future
session could mix them.

**9. A2's agreement between Hooge and observation is order-of-magnitude, and I called it
"transfers".** 968–1 428 Hz predicted against a 1–10 kHz observed *band* is a loose test — 3 of 6
small-pore points fall inside it. It is evidence for transfer, not proof, and I chose the amplifier
floor (0.060 pA/√Hz) that puts it there.

**10. E1's negative rests on my assertion that a conductance change modulates any carrier up to the
ion transit time.** That is a physical argument, not a measurement, and it is the assertion doing
all the work in closing "the single most valuable unknown in the project". If it is wrong, E1
re-opens. *Falsified by:* the measurement nobody has made — a lock-in nanopore at 100 kHz and 1 MHz
on the same pore, comparing recovered flicker.

**11. I did not re-run session 9's headline lock-in result through the new multiplicative
channel.** Report9's 0.9469 at mult_frac = 0 is carried forward as reported. If the new channel
would give a different number there, the session-9-to-10 comparisons in §5 and §7 inherit that
error.

---

### Verdict

**BUY** — the $295 core rig plus $20 of salt and thin membranes. Then measure σ_δ at 1 M and 4 M
before anything else: three hours, same rig, and it is simultaneously the cheapest confirmation of
the session's main claim and the cheapest kill of it.

**Do not buy the AC lock-in front end.** Part A's audit ran adversarially in both directions and
came back for the literature: Hooge transfers into the 1–2 nm regime (A2), the one alternative
mechanism that fits the salt sweep is also a conductance fluctuation (A3), no reachable carrier
escapes δ (E1), and every front end worth using has mult_frac ≈ 0.98 (A6). Meanwhile F1 shows
mult_frac contributes 1.2% of outcome variance. The parameter that dominated session 9 turns out
not to matter much — not because the AC front end defeats it, but because with no reference it was
never the thing separating a working device from a broken one.

---

### Files

- `report10.md` (this file)
- `results/s10/prereg.jsonl` — every gate, written before its experiment ran
- `results/s10/findings10.jsonl` — 49 experiments, gate / metric / control / verdict
- `results/s10/raw/<id>.json` — full detail and per-point rows for every experiment
- `results/s10/part{A,B,B2,C,C2,D,E,E2,F}_summary.json`
- `plots10/` — `s10_b_routes`, `s10_b_rho`, `s10_b_immunity`, `s10_a_hooge_transfers`,
  `s10_c_salt`, `s10_c_geometry`, `s10_d_pore_ranking`, `s10_f_sobol`, `s10_f_pspec`,
  `s10_e_carrier_escape`
- new code: `src/s10/common10.py`, `mchannel.py`, `runner.py`, `partB.py`, `partB2.py`,
  `run_b4b2.py`, `partE.py`, `partE2.py`, `partA.py`, `partC.py`, `partC2.py`, `partD.py`,
  `partF.py`, `plots10.py`

**Withdrawn this session, with the rows left standing in the findings log:** B4b (defective
consensus), E2a (defective heteroscedastic decoder), E4 headline (unbounded level spread),
C4/C5 (missing length→k-mer-window coupling).
