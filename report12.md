# Session 12 — G0 explained, the headline withdrawn, and what survives

*Code in `src/s12/`, numbers in `results/s12/`, figures in `plots12/`. Seed 1337. Every gate
in `results/s12/prereg.jsonl` before the experiment it judges ran. The determinism harness
(`tests/determinism.py`, five assertions, four subprocesses) re-ran and PASSED before every
stage of this session, and `common12.record` refuses to score a gate without it. Nothing in
`report.md`–`report11.md`, `data/`, `metrics1-8`, `plots6-11`, `results/auto/`, `results/s10/`
or `results/s11/` was modified.*

**Parts 1–2 of this session (the determinism harness and the variance audit) are unchanged and
are reported in §3 of the previous revision of this file; the sections below supersede
everything after them.**

---

## 1. G0 EXPLAINED — the bisection, the per-cause deltas, and the classification

### 1.1 The complete input inventory, written before any rung ran

`results/s12/q12a_input_inventory.json`, written at register time: **14 candidate inputs**
enumerated — level-map draw, position weighting, blockade convention, s0/boost, molecule pool,
channel seed, read length, read count, decoder window, level-table call site, normalisation,
the twelve remaining pore fields, route, and n_consensus. The two endpoint configurations were
then diffed **in code, field by field**, not by reading the two files.

**Exactly three inputs differ.** Everything else — i_open, i_white, f_c, spread_frac, v_bases,
f_sample, dwell_cv, motion, nc_block_exp, spread_ref, mult_frac, alpha, the pool set, the seed,
the read count, the decoder and its window — is bit-identical between the two paths.

### 1.2 B1, the ladder (8 pools × 96 reads, s10 map draw 0 on every rung)

| rung | input set to its session-10 value | accuracy | step delta | cumulative |
|---|---|---|---|---|
| — | **session-12 endpoint** | **0.84523** | — | — |
| 1 | `pore.blockade` 0.50 → 0.95 | 0.90283 | **+0.0576** | +0.0576 |
| 2 | `map.spread_bases` w/4 → 0.9 | 0.90967 | +0.0068 | +0.0644 |
| 3 | `map.kind` span → s10 | 0.90967 | +0.0000 | +0.0644 |

**The ladder closes.** Final rung 0.90967 against the historical headline 0.9097 —
|error| = **3.2 × 10⁻⁵**, gate ≤ 0.005: **PASS**. The session-12 endpoint reproduces G0's
spanning arm (0.8449) to +0.0003, so the ladder's endpoints are G0's endpoints and not a
different pair of numbers.

One-at-a-time deltas, each paired over the same 8 pools:

| input | s12 value | s10 value | delta | sem | share of the 0.06444 gap |
|---|---|---|---|---|---|
| **`pore.blockade`** | 0.50 | 0.95 | **+0.0576** | 0.0021 | **89.4 %** |
| `map.spread_bases` | w/4 (= 1.0 at w=4) | 0.9 fixed | +0.0046 | 0.0020 | 7.2 % |
| `map.kind` | span | s10 | +0.0000 | 0.0016 | 0.0 % |
| — | | | **+0.0022** | | 3.4 % (interaction residual, reported not absorbed) |

`plots12/s12d_b1_g0_ladder.png`.

**X5's diagnosis is withdrawn on measured grounds.** X5 pre-registered the level-map draw as
the cause of G0's 0.0647. With the map held fixed, the two paths still differ by 0.0612 (W5),
and the map identity contributes **exactly zero**: at draw 0 the "s10" and "span" maps share
the same idiosyncratic draw and differ only in the position weighting, which is the 7.2 % rung.

### 1.3 What the one field is

```
src/s11/part1.blk_of    clip( (2.2/d)**2 * 0.5, 0.02, 0.95 )        -> 0.95   (session 10)
src/s12/coherent        clip( min(1,(2.2/d)**2) * 0.5, 0.02, 0.95 ) -> 0.50   (session 12)
```

Whether the DNA-cross-section-over-pore-area ratio is capped at 1 **before** or **after** it is
halved. At d = 1.5 nm the ratio is 2.15, so the two forms disagree by a factor of two in the
blockade, a factor of ten in the blocked DC current (188 pA against 1884 pA), and — because the
1/f term scales with I² and `spread_ref` is `"blocked"` — completely different noise floors.

**W5b, paired over 8 level-map draws:** session-10 convention 0.8915, session-12 convention
0.8418, **delta +0.0497 ± 0.0083** (sd over maps). That is **15.2 ×** the quadrature sum of the
level-map, pool and seed components combined. *The largest unreported term in this project is
not a variance. It is a fork in a formula.*

**W6, the sensitivity curve** (6 draws × 8 pools × 48 reads, `plots12/s12d_w6_blockade.png`):

| blockade | 0.30 | 0.50 | 0.70 | 0.85 | 0.95 |
|---|---|---|---|---|---|
| accuracy | 0.8378 | 0.8482 | 0.8737 | **0.9246** | 0.8933 |
| ± sd over draws | 0.0033 | 0.0035 | 0.0029 | 0.0045 | 0.0123 |
| blocked DC current (pA) | 2679 | 1914 | 1148 | 574 | 191 |

Draw-averaged accuracy crosses 0.90 at a blockade of **0.778** and **turns over above 0.85** —
the curve is not monotone, so this is a real trade (more contrast against less current) and not
the free-win signature of a bug.

### 1.4 Classification (B2 — criteria fixed in the pre-registration, before the deltas)

| cause | delta | class | why |
|---|---|---|---|
| `pore.blockade` | +0.0576 (89.4 %) | **DIFFERENT-PORE** | Neither form is derived and neither is cited. At d = 1.5 nm the analyte does not fit the pore, so both are guesses about a regime where the heuristic is undefined. |
| `map.spread_bases` | +0.0046 (7.2 %) | **ARTEFACT** | The profile width is a geometric consequence of the sensing length; a constant 0.9 bases does not move when the pore does. H4 measured the accuracy span across L as 1.94 × larger with the spanning profile — the fixed width **suppressed** the length dependence the geometry conclusion rests on. |
| `map.kind` | 0.0000 | DIFFERENT-PORE (unresolved) | Contributes nothing at draw 0. |

**Dominant class: DIFFERENT-PORE, 89.4 % of the gap.** Not ARTEFACT-dominated and not
LEGITIMATE-dominated. The pre-registered consequence of that outcome, quoted from the gate:
*the two numbers describe two different objects, neither is a measurement of the other, and the
headline must be quoted with the assumption that produced it attached.*

---

## 2. VERDICT — the headline, and whether the BUY is alive

### 2.1 0.9097 is withdrawn as a headline. Loudly.

**0.9097 is not a favourable draw of the spec. It is the spec measured at the more favourable
of two undetermined blockade conventions, on the most favourable of twelve level maps.**

- The convention is worth **+0.058** (B1, W5b).
- Given that convention, B3 ran 12 independent level-map draws: mean **0.8893 ± 0.0089**, and
  **1 of 12 draws clears 0.90** (Wilson 95 % 0.015–0.354). The draw that clears **is draw 0** —
  the map every session from 6 to 12 has used. 0.9097 sits at the **100th percentile**.
- At the conservative convention the same 12 draws give **0.8408 ± 0.0032**, **0 of 12** clearing.
- M1 extended this to **24 draws**: **0.8419 ± 0.0034**, **0 of 24** clearing 0.90.

`plots12/s12d_b3_lottery.png`. Against the combined sd of §3, the single-read draw-averaged
number **fails the 0.90 gate by 7.9 sd**. There is no reading of the evidence in which the
single-read spec clears 0.90.

### 2.2 But the project does still have a number above 0.90 — a different one

C3 re-ran the row the BUY had quietly come to rest on, with the read budget **held at 96 reads
at every N** (R1 let reads fall 96 → 12 as N rose, which confounds the re-read gain with the
read budget), over **8 level-map draws × 8 pools**, at the **conservative** blockade convention:

| arm | N | accuracy | sem over draws | draws clearing 0.90 | margin / combined sd | verdict |
|---|---|---|---|---|---|---|
| cheap (salt + geometry), $20 | 1 | 0.8418 | 0.0012 | 0/8 | −8.0 | **FAILS** |
| cheap (salt + geometry), $20 | **3** | **0.9078** | **0.0014** | **8/8** | +1.1 | **CLEARS** |
| cheap (salt + geometry), $20 | 5 | 0.9318 | 0.0010 | 8/8 | +4.4 | CLEARS |
| lock-in + ratio, $280 | 1 | 0.8552 | 0.0046 | 0/8 | −6.2 | FAILS |
| lock-in + ratio, $280 | 3 | 0.8962 | 0.0043 | 2/8 | −0.5 | **UNRESOLVED** |
| lock-in + ratio, $280 | 5 | 0.9154 | 0.0039 | 8/8 | +2.1 | CLEARS |

`plots12/s12d_c3_rereads.png`. **The cheap arm at three re-reads clears 0.90 on every one of
eight level-map draws, at the pessimistic blockade, with the read budget held fixed.** That is
the strongest surviving claim in the project, and it is worth stating exactly what it is not: it
is not 0.9097, it is not a single-read number, and its mean sits 1.1 combined sd above the gate
— it is the **8/8 draw fraction**, not the mean, that makes it a result.

### 2.3 The BUY, restated

**The BUY is alive but it is no longer the same purchase.**

- What is bought is **not** the $280 lock-in + reference channel. At every N it is at or below
  the $20 cheap arm (C3, N1/N3/N5; N3 as an architecture comparison is UNRESOLVED, N1 and N5 are
  not).
- The first thing to buy is the **$335 blocked-level histogram measurement**. It resolves the
  blockade convention (89 % of the G0 gap), the s_b boost (the dominant ablation factor, §6) and
  the pore grading question (§7) — three of this project's four load-bearing assumptions, from
  one histogram on a known template, in one afternoon (Z4: 19 blocked-level samples needed,
  0.1 reads' worth; the front end's own noise is 0.12 % of open-pore current against an s_b of
  7.1 %).
- The kill criterion is the **joint yield**, §4 — and F1/F2 have now located where the
  remaining risk lives. At N = 3 the *map* half of the yield is won outright
  (P(map clears | inside the window) = **1.000**, 6/6 draws at each of three lengths), and a
  length window **≥ 0.68 nm wide** clears 0.90 at its strict lower 2-sem bound. What is
  unmeasured is the *geometric* half: how often chemically-drilled pores land in that window.
  **That is a bench measurement, not a simulation**, and it is the only thing between this spec
  and a decision.

---

## 3. The full variance budget, and what twelve sessions' error bars should have been

### 3.1 The budget (C1, `plots12/s12d_c1_variance_budget.png`)

| component | sd | source | handling |
|---|---|---|---|
| molecule pool | 0.0034 | V1 | AVERAGED (8 pools) and REPORTED |
| channel seed | 0.0014 | V1 | FIXED and declared |
| **level-map draw** | **0.0031** | X5a / W2 | **NOT AVERAGEABLE — a property of the pore** |
| **template corpus** | **0.0054** | A2 (new this session) | REPORTED for the first time |
| **combined (quadrature)** | **0.00723** | | **3 sd = 0.0217** |

Twelve sessions quoted a within-pool sem of roughly 0.003 — the smallest component, and the only
one that shrinks with more reads. **The error bar that should have been quoted is at least
2.4 × the one that was.** Two further inputs are named and deliberately kept *out* of the
budget because they are assumptions rather than variances: the decoder (A3, +0.0040 ± 0.0010 for
`hmm_tuned` over the baseline) and the blockade convention (+0.0497 — an order of magnitude
larger than the entire budget).

### 3.2 Every surviving headline gate restated

| claim | margin over 0.90 | in combined sd | verdict |
|---|---|---|---|
| V6 garage-stack pore 0.9668 | +0.0668 | +9.2 | CLEARS |
| R1 cheap arm at N=10, 0.9592 | +0.0592 | +8.2 | CLEARS |
| C3 cheap arm at N=5, 0.9318 | +0.0318 | +4.4 | CLEARS |
| **report10 C5b winner 0.9124** | +0.0124 | **+1.7** | **UNRESOLVED** |
| **report11 P1f headline 0.9097** | +0.0097 | **+1.3** | **UNRESOLVED** |
| **C3 cheap arm at N=3, 0.9078** | +0.0078 | **+1.1** | **UNRESOLVED on the mean; 8/8 draws clear** |
| Y1 best length 2.38 nm, 0.8941 | −0.0059 | −0.8 | UNRESOLVED |
| K3 joint optimum 0.8901 | −0.0099 | −1.4 | UNRESOLVED |
| R-B4 combined arm N=1, 0.8809 | −0.0191 | −2.6 | UNRESOLVED |
| Z2 boost 4.0, 0.8608 | −0.0392 | −5.4 | FAILS |
| **session-12 draw-averaged single read, 0.8419** | **−0.0581** | **−8.0** | **FAILS** |

### 3.3 The at-risk sweep of sessions 9–12 (C2b)
   
205 machine-readable rows scanned across `results/auto/findings.jsonl`,
`results/s10/findings10.jsonl`, `results/s11/findings11.jsonl` and `findings12.jsonl`.
**29 accuracy-scale rows sit inside 3 × the combined sd.** (C2's first pass said 46; 17 of those
were structural self-checks whose control *is* their metric — code audits, the determinism
harness, inventories. C2b excludes that class, as V2b did, and **supersedes C2**. Both rows are
in the findings file; the first is left there rather than deleted.)

**Three at-risk rows are ones the BUY depends on**, and all three are re-run in this session:

| row | margin | in combined sd | re-run by |
|---|---|---|---|
| session 11 `P1f` (the 0.9097 headline) | +0.0097 | 1.34 | B1, B3 — **withdrawn as a headline** |
| session 10 `C5b` (0.9124) | +0.0124 | 1.71 | B3 (same configuration, 12 draws: 1/12 clear) |
| session 11 `P1c` (fresh-seed re-verification) | +0.0151 | 2.09 | B3, M1 (24 draws) |

---

## 4. The tolerance, and the joint fabrication + map yield

**The effective-sensing-length tolerance is not measurable without first measuring the
blockade.** The two conventions do not merely shift the curve — they reverse its slope:

| L_eff (nm) | 1.02 | 1.36 | 1.70 | 2.04 | 2.38 |
|---|---|---|---|---|---|
| N=1, blockade 0.50 (Y1) | 0.8371 | 0.8418 | 0.8686 | 0.8837 | **0.8941** |
| N=1, blockade 0.95 (E1) | 0.8795 | **0.8929** | 0.8900 | 0.8465 | 0.7905 |
| draws clearing 0.90 (E1, of 6) | 0/6 | 2/6 | 1/6 | 0/6 | 0/6 |

`plots12/s12d_tolerance_both_conventions.png`. **At N = 1, no length clears 0.90 draw-averaged
under either convention.** That is the answer to Q14c: there is no maximum effective sensing
length clearing 0.90 at a single read, and the number the buyer needs is therefore not a
tolerance at all until either the blockade is measured or re-reads are assumed.

Every E1 row beats its shuffled control by > 0.45, so no row is logged ARTEFACT on that ground.
Only the two longest rows are *resolved* against the gate — 2.04 nm at −7.4 combined sd and
2.38 nm at −15 sd both FAIL decisively. The three shorter rows (1.02, 1.36, 1.70 nm, at −2.8,
−1.0 and −1.4 sd) are **UNRESOLVED**: they sit inside the noise of the gate they miss, which is
the correct reading and not a near-pass.

**Joint yield (Q14d).** CBD's reported **1.3 ± 0.6 nm** is a *diameter* precision; no
effective-sensing-length precision exists in this tree, so the diameter → L_eff map is ASSUMED
and the yield is quoted as a range over three assumed maps, 20 000 simulated pores each:

| operating point | joint yield (inside tolerance **and** map clears) | pores per usable pore |
|---|---|---|
| N = 1, session-12 blockade (Y2) | **0.000** | ∞ |
| N = 1, session-10 blockade (E2) | **0.0000 – 0.1031**, median 0.0039 | 10 – ∞ |
| **N = 3, session-12 blockade (F2)** | **0.0000 – 0.5048**, median **0.0379** | **2 – 26**, or never |

### 4.1 The tolerance at the operating point that actually clears (F1)

Every tolerance above was measured at N = 1, where nothing clears 0.90 and the yield is
therefore zero by construction. F1 re-measured the sweep at **N = 3**, the point C3 showed
clears, at the **conservative** blockade, 6 draws × 8 pools × 96 reads:

| L_eff (nm) | 1.02 | 1.36 | 1.70 | 2.04 |
|---|---|---|---|---|
| accuracy | 0.8899 | **0.9090** | **0.9241** | **0.9406** |
| ± sd over draws | 0.0058 | 0.0038 | 0.0022 | 0.0011 |
| lower 2-sem bound | 0.8851 | 0.9059 | 0.9223 | 0.9397 |
| draws clearing 0.90 | 0/6 | **6/6** | **6/6** | **6/6** |

**A length window of at least 0.68 nm clears 0.90 — on the mean, at the strict lower 2-sem
bound, and on every draw.** The window is **OPEN at the top**: w = 7 was dropped from this sweep
for cost (2.97 s/read agdainst 1.35 at w = 6, MEASURED), so the upper edge is not located, only
bounded below. Every row beats its shuffled control by ≈ 0.55.

**This is the answer to Q14c that Q14c could not have at N = 1**: the maximum effective sensing
length clearing 0.90, draw- and pool-averaged, is **≥ 2.04 nm**, and the minimum is between 1.02
and 1.36 nm. Its width, not its centre, is what fabrication has to hit.

The joint yield then depends almost entirely on the ASSUMED diameter → sensing-length map, and
this is where the honest range is wide: P(map clears | inside the window) is **1.000** in all
three models — the lottery is *won* at N = 3 — but P(inside the window) is 0.512 under
`L_eff = d`, 0.077 under the lognormal, and 0.056 under the double cone, whose median L_eff
(7.4 nm) sits far outside anything measured.

**Bench proxy for the sensing length without an electron microscope (Y3):** open-pore
conductance at d = 1.5 nm falls **55.7 %** between L_eff = 2 nm and 6 nm; separating them at
3 σ needs 18.6 % conductance precision, and the pore's own 1/f floor is **0.56 %**. The
measurement is available on the staged rig — but it identifies the *geometric* length, and §7
shows nothing identifies the level map.

---

## 5. Does geometry still dominate, draw-averaged? — **No.**

W3 re-ran the coherent ablation across **8 level-map draws**:

- The dominant factor is the **s_b boost 1 → 3**, at **+0.2043 ± 0.0006** (sd over maps 0.0017),
  **17.2 sem** clear of the salt lever (1 → 4 M, $0.15).
- **Geometry ranks first on 0 % of the 8 maps.** Report10's Q1c ranking, and this session's own
  G1/G2 reading of it, were one map's opinion of a factor that is not the biggest one.
- The dominant factor is marked **ASSUMED**.

That matters more than a re-ordering, because of §6.

---

## 6. The s_b boost: provenance, threshold, independence

**Provenance (Z1) — the ×3 is CHOSEN.** Traced to origin: **68 code sites write it, 29 report
lines defend it, no equation in the tree derives it, and no solid-state measurement is cited for
it.** It is the factor that maps SiN's 0.033 onto the protein-pore range of 0.10–0.15. In those
words: *chosen*.

**Threshold (Z2), draw-averaged over the full range:**

| boost | 1.0 | 1.5 | 2.0 | 2.5 | 3.0 | 3.5 | 4.0 |
|---|---|---|---|---|---|---|---|
| accuracy | 0.7080 | 0.7736 | 0.8068 | 0.8273 | 0.8418 | 0.8528 | 0.8608 |
| ± sem | 0.0074 | 0.0049 | 0.0033 | 0.0028 | 0.0034 | 0.0030 | 0.0037 |

**The sweep never crosses 0.90 anywhere in 1.0–4.0.** At a single read there is no boost in the
plausible range that rescues the spec; the assumption is not a threshold the spec sits above,
it is a slope the spec sits on.

**Independence (Z3) — they are the same effect.** On a decoder-exact 2-D grid over 4 maps: length
main effect −0.0115, boost main effect +0.1707, interaction −0.0224 (1.9 × the smaller main
effect). A **one-scalar collapse fits R² = 0.945 against R² = 0.847 for the two-factor model** —
i.e. the data prefer the single parameter. **Boost and effective sensing length act through one
scalar, so the Q1c ranking counted one effect twice.** Any plan that treats "get the boost" and
"get the length" as two independent levers is buying the same thing twice.

---

## 7. Re-reads, EVI at the right N, and what re-reads cannot average over

**Re-reads across all architectures (R1, draw-averaged, N = 1…50):** cheap arm gains
**+0.1144 ± 0.0013** from N=1 to N=10; the combined arm gains **+0.0666**. The cheap arm gains
*more*, not less — so the +0.059 that report12 §2e credited to the expensive arm is available,
and larger, to the $20 one. At each architecture's own best N the ranking is
ratio-only > cheap > lock-in+ratio > session-8 spec > lock-in-only (N3).

**EVI at the N each architecture wants: 0.0000.** Knowing which level map the pore has, before
choosing the architecture, is worth **zero accuracy** — the same architecture wins on every map.

**What re-reads cannot average over — stated explicitly, because it is the crux.** Re-reads
average over the molecule pool and over the channel seed. **They do not average over the
level-map draw**, because the map is a property of the fabricated pore: a device gets one map at
fabrication and keeps it for its lifetime. This is why every buy-relevant number in this report
is quoted as *a fraction of draws clearing*, not as a mean.

**And nothing grades the map in advance (M1).** 24 draws at the spec's own generative setting,
against every map property computable without the simulator, scored **leave-one-out** against a
200-permutation floor:

| property | Spearman | LOO R² | permutation p95 | usable? |
|---|---|---|---|---|
| min_gap | 0.323 | **−0.027** | −0.026 | **no** |
| pair_frac_sep (½σ) | −0.141 | −0.135 | 0.004 | no |
| mean_gap | −0.065 | −0.142 | 0.010 | no |

**No property beats its own permutation floor out of sample.** W1's min_gap (in-sample
R² = 0.024) does not survive. A fabricated pore **cannot** be graded from its level histogram —
it has to be sequenced. That closes 17a in the negative and it is the least convenient result in
this report.

---

## 8. LiCl

**LiCl loses, and the win was never monotone.** K1: best LiCl 0.5804 at 1.0 M against best KCl
0.8505 at 4.6 M. R2 pushed LiCl to its real solubility limit (**19.9 M**, 84.5 g/100 mL at 25 °C
over M_r 42.39): the session-12 model **peaks at 1.0 M and falls thereafter**, with or without
the dwell-CV term — `monotone: False` both ways. K2 decomposes the fall: from 0.5 → 20 M the
carrier count rises ×40 but conductivity only ×1.39, σ_delta collapses ×0.19 and translocation
speed ×0.05, and accuracy goes 0.4153 → 0.2879.

The "clean monotone win with no countervailing term" that the standing rules flag as a bug is
**not present** in the repaired model — the countervailing term is the viscosity-driven collapse
of both σ_delta and speed. The earlier monotone reading was the bug, and it is gone.

---

## 9. P(spec works) from the draw distribution

**R3, Latin hypercube over the full ledger with the level-map draw entered as an explicit
factor** (16 maps, L_eff capped at 2.04 nm so every point is decoder-exact):

| | P(accuracy ≥ 0.90) |
|---|---|
| boost ×3 (the assumed value) | **0.070** |
| boost ×1.5 | **0.007** |

Sobol with pool, map draw and a sampled-never-used dummy as explicit factors: the dummy floor is
**0.0000**; `map_draw` ranks 11th at S_T = 0.0073 (above the floor), `pool` 12th; the top factor
is v_bases. S2's earlier 0.017 / 0.004 is **not** interchangeable with this — S2 ran L_eff to
4.0 nm with the map fixed at draw 0, and its high-L rows are decoder-mismatched.

**Read together with §2.2 this is the honest summary of the buy case:** at a single read the
spec works with probability ≈ 0.07 under an assumption that is itself unmeasured; at three
re-reads, at the pessimistic blockade, it worked on 8 of 8 maps drawn.

---

## 10. The staged plan and the kill criterion

Rebuilt around what the measurements actually rank (R4, revised here by §1 and §5):

1. **$335 — the blocked-level histogram on a known template.** One afternoon, one pore. It
   returns the **blockade** (89 % of the G0 gap, §1), the **s_b boost** (the dominant ablation
   factor, §5–6, needing only 19 blocked-level samples per Z4) and the level-map histogram.
   Nothing else should be bought first.
   **Kill #1:** if the measured blockade lands below ≈ 0.78, the draw-averaged single-read spec
   cannot reach 0.90 at any length in the sweep (W6), and the plan reverts to re-reads-only.
   **Kill #2:** if the implied boost is below ≈ 1.5, P(spec works) is 0.007 (§9) — stop.
2. **$20 — salt and geometry**, the cheap arm, at N = 3 re-reads. This is the only configuration
   that has cleared 0.90 draw-averaged on every map drawn (§2.2).
   **Kill #3 (the real gate):** the **joint fabrication + map yield** (§4). Measured at N = 3 it
   is **0.000–0.505** — between 2 and 26 fabricated pores per usable one, or never, depending
   entirely on the assumed diameter → sensing-length map. The map-lottery half of the gate is
   **won** (P(map clears | inside the window) = 1.000 at N = 3); the geometric half is
   unmeasured. **So kill #3 is not a simulation question at all: measure the effective sensing
   length of ten fabricated pores against their diameters, and the yield follows.** If fewer
   than one in five lands in a 0.68 nm window around 1.4–2.0 nm, stop.
3. **$0 — re-reads**, available to every architecture and worth more to the cheap arm than to
   the expensive one (§7).
4. **$280 — the lock-in + reference channel: do not buy.** It is at or below the cheap arm at
   every N measured, and its own ceiling at N = 1 is 0.889 (R-B4c) regardless of ρ.

**Minimum viable BOM (M2).** Cheapest configuration reaching 0.85 *and* cheapest reaching 0.90
are the same one: **cheap (salt + geometry) at $20, with re-reads**. Every measured $0 row (the
session-8 spec at every N from 1 to 50) tops out at 0.672. There is no cheaper route and no
hardware route.

---

## 11. What ran, and what the run-forever architecture did

**15 stage-4 items, all landed**: W5, W5b, W6 (the blockade), B1, B2, B3 (the bisection and the
lottery), C1, C2, C2b, C3 (the variance budget and the re-run), E1, E2 (the tolerance under the
other convention), F1, F2 (the tolerance at N = 3), M1, M2 (grading and the BOM). One item
(`C3`) failed twice and was re-run to completion by the driver; two (`M1`/`M2`) were blocked by
the gate registry for an id collision and re-registered. Nothing was left half-scored: the
driver treats an item found in state `running` at startup as CONTENTION-DAMAGED and re-runs it
rather than trusting it.

**The architecture, and its two failures.** `run_forever.sh` supervises `src.s12.driver4`:
relaunch only on an unclean exit with work remaining, 60 s backoff, cap 200, every relaunch
logged. `src/s12/lock.py` holds a PID lockfile whose holder is checked by **process handle**
(`OpenProcess`/`GetExitCodeProcess`) — never `os.kill(pid, 0)`, which on Windows terminates the
process it is asked about — with a command-line check against PID reuse. Pre-flight assertions
refuse any item whose read count exceeds the 128-molecule pool (BT-K3's exact failure), whose
wall-clock estimate is insane, or whose gate is not already in `prereg.jsonl`.

Both of the night's own failures are in §12.7. The one that matters: the supervisor's first
launch waited three hours for a process that was itself, then exited because it read a missing
manifest as "nothing to do". No experiment ran between 23:42 and 02:42 that night. The fix is in
`lock._LEGACY_RE` (word-boundary matching plus own-pid exclusion) and in `work_remains`
(a missing manifest now means work remains).

---

## 12. WHERE I MIGHT BE FOOLING MYSELF

1. **The seventh fault is the blockade clip, and it fits the pattern exactly.** Six previous
   faults all inflated a result; this one inflated the headline by +0.058, and it survived
   twelve sessions because both forms live in the same tree and neither is derived. I found it
   only because a control (G0) failed and the failure was chased mechanically instead of
   narrated. **The lesson I should not over-learn:** finding it does not make the remaining
   assumptions safe. `s0`, `alpha_H`, `C_star`, the d → L_eff map and the decoder are all still
   ASSUMED or EXTERNAL, and any of them could be the eighth.

2. **I classified the blockade as DIFFERENT-PORE, not ARTEFACT, and that choice flatters the
   project.** ARTEFACT would have meant session 10 was simply wrong and the headline was fiction.
   DIFFERENT-PORE means both are defensible guesses. I fixed the criterion before seeing the
   deltas and applied it as written — but a reader who thinks a blockade of 0.95 at a pore
   narrower than its analyte is physically indefensible would relabel it ARTEFACT, and then the
   gap is 96 % artefact and the headline is not merely withdrawn, it is retracted. **I cannot
   settle that from inside the simulator, and the $335 measurement settles it in an afternoon.**

3. **C3's 8/8 is eight draws, not eighty.** The Wilson interval on 8/8 runs from 0.68 to 1.00.
   "Clears on every map drawn" is true and is the strongest form the claim can take at n = 8; it
   is not "clears on 100 % of maps". F1's 6/6 rows are weaker still (Wilson 0.61–1.00), and
   F2's "P(map clears | inside the window) = 1.000" inherits that — it is 18 draws across three
   lengths, not a proof that the lottery is over.

4. **C3's mean sits 1.1 combined sd above the gate.** By this session's own UNRESOLVED rule the
   *mean* is unresolved against 0.90. I am leaning on the draw fraction instead, which is the
   right statistic for the buy question — but I should name that I switched statistic at the
   point where the mean stopped being decisive.

5. **The corpus component (0.0054) is the largest single term in the variance budget and it is
   measured once**, across 8 virus families on one map (A2). If it is really larger than the pool
   term, several session-9/10 comparisons across different template sets are weaker than even
   C2b says.

6. **E2 and F2 rest on an ASSUMED diameter → sensing-length map**, and my three models give
   median L_eff of 1.3, 4.2 and 7.4 nm. The joint yield spans 0.000–0.103 *because of that
   assumption*, not because of measurement noise. Quoting a range is honest; quoting its median
   as if it were a yield would not be, and §10's kill criterion should be read as conditional.

7. **Two bugs of my own cost this run real time and one of them cost it a night.** The supervisor
   matched `src.s12.driver` as a substring of its own `driver4` command line and waited three
   hours for itself, then retired because a missing manifest was read as "no work remaining";
   and C3's first launch died 17 minutes in with `TypeError: 'bool' object is not a mapping`
   because I retyped an architecture definition instead of importing it. The first is fixed with
   word-boundary matching and an inverted default; the second by importing `queue_impl.ARCH`.
   Both are in the log. Neither changed a number, but a driver that silently waits on itself is
   exactly the failure mode this architecture existed to prevent.

8. **`prereg` caught an id collision I did not** — Q17's items were written as D1/D2, which are
   already this session's determinism-harness findings, and the gate registry refused to
   redefine them. They are M1/M2. That the guard fired is good; that I wrote the collision is
   the sixth reminder this session that the guards are load-bearing.

---

### Files

- `run_forever.sh` — supervisor: relaunch on unclean exit only, 60 s backoff, cap 200, every
  relaunch logged with its reason (`logs/run_forever.log`)
- `src/s12/lock.py` — PID lockfile, handle-based liveness (never `os.kill`, which terminates on
  Windows), PID-reuse guard, direct legacy-chain check
- `src/s12/driver4.py` — reloadable queue, state after every item, per-item try/except,
  pre-flight assertions (reads ≤ pool size, sane budget, gate registered)
- `src/s12/q4items.py`, `part_q12.py`, `part_q13.py`, `part_q14.py`, `part_q16.py`,
  `part_q17.py`, `plots12d.py`
- `results/s12/`: `findings12.jsonl`, `prereg.jsonl`, `raw/<id>.json`, `state4.json`,
  `queue4.json`, `q12a_input_inventory.json`, `c2b_at_risk_8_to_12.json`, `errors12.jsonl`,
  `blocked4.jsonl`, `determinism.json`
- `plots12/`: `s12d_b1_g0_ladder.png`, `s12d_w6_blockade.png`, `s12d_b3_lottery.png`,
  `s12d_c1_variance_budget.png`, `s12d_c3_rereads.png`,
  `s12d_tolerance_both_conventions.png` (Y1 / E1 / F1 on one axis),
  `s12d_d1_predictor.png`
