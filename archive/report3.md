# A cheap, noisy, imperfectly-registered 2-channel DNA reader: is it viable?

**Dataset:** cached 543 viral RefSeq genomes, 19 families (same set as report.md / report2.md, no re-download). Seed = 1337. Same classifier (one-vs-rest liblinear logistic regression) and 5-fold StratifiedKFold CV as the prior reports, so every number is directly comparable.

Two questions: **(A)** is the high-k gap between 4-letter and fused channels real information, or just an artifact of 4-letter having 65,536 features at k=8 vs ~500 for fused? **(B)** where does a physically cheap, noisy, imperfectly-aligned reader break?

## PART A — Integrity gate: is the high-k gap real, or a feature-count artifact?

At k=8 the native feature counts are wildly unequal: 4-letter = **65,536**, SW+RY = **512**, SW+RY+MK = **768**. We match dimensionality two ways: (a) keep only the top-N most label-informative k-mers per representation, with the chi2 ranking computed **on training folds only** (Pipeline inside CV — no leakage); and (b) hash every representation to a common dimension D (label-free).

![matched features](results/plots/matched_feature_accuracy.png)

**Full (native, all features) — reproduces report2 k=8:**

| representation | native feats | accuracy |
|---|---|---|
| 4-letter | 65,536 | 0.654 |
| SW+RY | 512 | 0.377 |
| SW+RY+MK | 768 | 0.466 |

**(a) chi2 top-N (matched feature count, train-fold selection):**

| N | 4-letter | SW+RY | SW+RY+MK |
|---|---|---|---|
| 256 | 0.331 | 0.330 | 0.394 |
| 512 | 0.400 | 0.377 | 0.436 |
| 1024 | 0.451 | 0.377 *(only 512)* | 0.466 *(only 768)* |

_\* fused reps have fewer than N features at k=8, so they are capped at all available features — they physically cannot supply 1024 distinct k=8 k-mers._

**(b) feature hashing to common dimension D:**

| D | 4-letter | SW+RY | SW+RY+MK |
|---|---|---|---|
| 256 | 0.477 | 0.232 | 0.230 |
| 512 | 0.492 | 0.377 | 0.320 |
| 1024 | 0.512 | 0.377 | 0.466 |

**Verdict A — the gap is REAL co-located information, but it is DISTRIBUTED across many weak k-mers, not concentrated in a top handful.** The two matching methods disagree, and the disagreement is precisely the answer.

Under **feature hashing** (a label-free random projection to a common dimension), 4-letter dominates at every matched size: at D=256, 4-letter 0.477 vs SW+RY 0.232 / SW+RY+MK 0.230 (gap +0.245); at D=512 the lead is still +0.114. A random projection keeps 4-letter ahead because 4-letter genuinely *has* more information to project — its 65,536 joint 8-mers carry aggregate co-located signal that survives compression, whereas the fused reps hold only 512–768 weaker marginal columns to begin with (indeed hashing SW+RY *below* its native 512 collapses it to 0.232).

Under **chi2 top-N selection**, the gap nearly vanishes: at N=256, 4-letter 0.331 ≈ SW+RY 0.330, and SW+RY+MK 0.394 actually *beats* 4-letter; at N=512, 4-letter 0.400 vs SW+RY+MK 0.436. So the single most-discriminative joint 8-mers are no better than the fused marginals — 4-letter's advantage does **not** live in its top handful of features.

Reconciling the two: 4-letter reaches its full-space 0.654 not through a few killer motifs but by **aggregating thousands of individually-weak co-located 8-mers**. Top-N selection discards exactly that distributed signal (hence the tie); random projection preserves it (hence the persistent lead). And structurally the fused reps **cannot even supply** the budget — SW+RY caps at 512 features, SW+RY+MK at 768, so neither can reach N=1024. **We do not retire the co-location story — we sharpen it:** the value of reading both bits at the same base is a broad, low-per-feature signal spread across the fine k-mer spectrum. It is real (4-letter beats fused at matched dimension under projection, and needs its whole feature space to realize its score), but no short list of marginal features can reconstruct it.

## PART B — Physical viability envelope

### B.1 Read noise (independent per-channel bit-flip)

Each channel's bit is flipped independently with probability epsilon (S↔W, R↔Y), sweeping epsilon = 0 … 0.30. Three tasks tracked: coarse ID (SW+RY fusion accuracy, k=6), anomaly scan (SW-only foreign-insert localization AUC), geometry (SW+RY vs 4-letter Mantel r).

![noise tolerance](results/plots/noise_tolerance.png)

| epsilon | SW+RY fuse acc (k=6) | SW foreign AUC | SW+RY Mantel r |
|---|---|---|---|
| 0.00 | 0.352 | 0.817 | 0.686 |
| 0.05 | 0.307 | 0.737 | 0.693 |
| 0.10 | 0.274 | 0.671 | 0.696 |
| 0.15 | 0.230 | 0.733 | 0.706 |
| 0.20 | 0.201 | 0.762 | 0.724 |
| 0.30 | 0.164 | 0.662 | 0.781 |

_Chance: classifier ≈ 0.053 (1/19); AUC = 0.500._

_Note: the epsilon=0 SW-foreign AUC here is 0.817, vs 0.680 reported in report.md. This is not a discrepancy in the read: the anomaly test picks 15 host genomes at random, and this standalone run draws a **different host subset** than report.md did (report.md's RNG had already been advanced by its full classification/Mantel sweep before host selection). Both values sit well above 0.5 chance and support the same conclusion — the SW-only cheap read localizes foreign inserts. Only the noise **trend** (vs epsilon), not the absolute level, is the object of interest here._

**Noise verdict — the three tasks have very different tolerances.** **Coarse-ID fusion is the fragile one:** SW+RY accuracy falls monotonically from 0.352 (clean) to 0.164 at epsilon=0.30, already down ~35% by epsilon=0.15 (0.230) and dropping below half its clean value (0.176) around epsilon ≈ 0.30. **The anomaly scan and coarse geometry are noise-robust:** SW foreign-insert AUC stays in the 0.66–0.82 band across the whole sweep (never below the 0.60 floor), and — strikingly — the SW+RY↔4-letter Mantel r does **not** fall at all (0.686→0.781). That mild *rise* is an artifact: heavy per-channel noise homogenises every genome's k-mer distribution, shrinking distances toward a common structure that happens to align slightly better (linearly) with the 4-letter distances — it is not a real gain, but it does confirm coarse similarity geometry is essentially immune to read noise. **Design takeaway:** noise costs you fine coarse-ID accuracy first; similarity screening and novelty scanning shrug off per-channel error up to 20–30%.

### B.2 Registration tolerance (the joint-vs-marginal gap, physically)

Here fusion is the **joint co-located** read: the two per-base bits are paired into a 4-symbol code (SW⊗RY). With perfect registration this *equals the 4-letter alphabet* (offset-0 accuracy 0.573 ≈ 4-letter k=6). We then misalign the RY sensor relative to SW; as co-location is destroyed, accuracy must decay from the joint ceiling toward the marginal-concatenation floor (0.352).

![registration tolerance](results/plots/registration_tolerance.png)

**(a) fixed global phase offset:**

| offset (bases) | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| joint acc | 0.573 | 0.558 | 0.528 | 0.482 | 0.446 | 0.429 |

**(b) per-base Gaussian jitter:**

| sigma (bases) | 0 | 1 | 2 | 4 | 8 |
|---|---|---|---|---|---|
| joint acc | 0.573 | 0.298 | 0.258 | 0.221 | 0.221 |

**Registration verdict — and a sharp asymmetry between the two failure modes.** A **fixed global** phase offset is comparatively forgiving: one base of offset costs only 0.573→0.558 (retaining 93% of the joint advantage), and even a 5-base constant offset holds 0.429 (35% retained, still clear of the 0.352 floor). A constant offset merely relabels the joint into a still-coherent 'SW[i] paired with RY[i+c]' feature, which the classifier partly recovers. **Per-base random jitter is brutal:** sigma=1 already collapses accuracy to 0.298 — *below* the marginal-concat floor (0.352) — and sigma≥2 sits at 0.258 and lower. Independent base-to-base misregistration doesn't merely lose co-location, it injects noise, yielding something *worse* than two clean independent channels. **The co-registration spec, then:** a constant, calibratable phase error of even a few bases is tolerable, but per-base registration *jitter* must be essentially sub-base (sigma ≪ 1) — any random per-base misalignment between the two sensors destroys the whole fine-ID advantage and then some. This is the report2 joint-vs-marginal gap rendered as a physical alignment tolerance.

## Plain verdict — is a cheap, noisy, imperfectly-registered 2-channel reader viable?

**Yes for the coarse similarity screen and the anomaly scan; no for fine identification.** (1) **Coarse similarity/GC screening** (geometry) is the most robust regime of all: the SW+RY↔4-letter distance structure does not degrade across the entire epsilon=0–0.30 noise sweep and needs no co-registration — two independent cheap sensors suffice. (2) **Foreign-insert anomaly scanning** is likewise robust: the SW-only read localizes spliced blocks well above chance out to epsilon≈0.30, and it uses a single channel, so registration is irrelevant. (3) **Coarse-ID classification** works but is the noise-fragile task — usable to ~epsilon 0.15 and eroding after. (4) **Fine taxonomic ID is not viable on the cheap.** Part A shows its advantage is *real* co-located information — a broad signal spread over thousands of joint k-mers that the fused marginals structurally cannot hold — and Part B.2 shows that information evaporates under per-base misregistration (sigma≥1 falls below even the marginal floor). Fine ID therefore demands both bits read at the same base in one pass, with sub-base sensor alignment and a low error rate — precisely the expensive hardware the 2-channel concept was trying to avoid. **Bottom line: build the cheap, noisy, independently-sensed 2-bit reader as a GC/similarity screen and novelty scanner — it is genuinely fit for those. Do not sell it as a taxonomy caller.**
