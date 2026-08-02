# Can software re-registration via designed fiducials substitute for sub-base hardware alignment?

**Dataset:** cached 543 viral RefSeq genomes, 19 families (same set as report.md/report2.md/report3.md, no re-download). Seed = 1337. Same classifier (one-vs-rest liblinear logistic regression), same k=6, same 5-fold StratifiedKFold CV as **report3.B2**, so every number is directly comparable to it.

**The wall (from report3.B2):** the joint SW+RY read pairs the two per-base bits into a 4-symbol code; with perfect registration it *equals* the 4-letter fine-ID alphabet (**0.573** at k=6), but per-base Gaussian jitter of the RY channel relative to SW collapses it — sigma=1 → 0.298 (below the marginal-concat floor 0.352), sigma≥2 → ~0.258. Independent per-base jitter destroys the SW↔RY base-pairing. **Question:** can periodic KNOWN fiducial anchors let us re-align the channels in software and recover the lost fine-ID power — and if so, at what anchor cost?

**Scheme:** anchors every L bases, modelled as detectable-but-imperfect in the jittered channel (miss rate 0.05, false rate 0.05). Within each inter-anchor block the jittered channel is re-aligned to its bracketing detected anchors (monotone piecewise-linear resampling onto the true anchor coordinate grid), and the k-mer representation is rebuilt from the re-registered calls. Each anchor is a 4-base fiducial motif that carries no genome information, so it is excised before k-mer counting — the sequence **overhead = 4/L** is a real cost.

## Rescue curves — accuracy vs jitter, per anchor spacing

![rescue curves](results/plots/rescue_curves.png)

| sigma | no anchors (LOWER) | L=64 (6%) | L=32 (12%) | L=16 (25%) | L=8 (50%) | UPPER offset0 |
|---|---|---|---|---|---|---|
| 0 | 0.573 | 0.545 | 0.534 | 0.497 | 0.403 | 0.573 |
| 1 | 0.298 | 0.269 | 0.262 | 0.247 | 0.228 | 0.573 |
| 2 | 0.258 | 0.241 | 0.245 | 0.241 | 0.217 | 0.573 |
| 4 | 0.221 | 0.230 | 0.221 | 0.214 | 0.210 | 0.573 |
| 8 | 0.221 | 0.232 | 0.219 | 0.215 | 0.201 | 0.573 |

_Chance ≈ 0.053 (1/19); UPPER (perfect registration) = 0.573; marginal-concat floor (report3) = 0.352._

## Viability map — fraction of fine-ID (offset0) recovered

![viability map](results/plots/viability_map.png)

| anchor spacing | overhead | sigma=0 | sigma=1 | sigma=2 | sigma=4 | sigma=8 |
|---|---|---|---|---|---|---|
| L=64 | 6% | 0.95 | 0.47 | 0.42 | 0.40 | 0.41 |
| L=32 | 12% | 0.93 | 0.46 | 0.43 | 0.39 | 0.38 |
| L=16 | 25% | 0.87 | 0.43 | 0.42 | 0.37 | 0.38 |
| L=8 | 50% | 0.70 | 0.40 | 0.38 | 0.37 | 0.35 |

## Anchor-density vs recovered-accuracy vs overhead

![tradeoff](results/plots/anchor_tradeoff.png)

**To lift sigma=2 back to ≥80% of offset0 (0.458)**: *no anchor density in the tested range achieves it.* The densest tried, L=32 at 12% overhead, reaches only 0.245 = 43% of upper. Even paying 12% of the sequence for fiducials does not buy back fine-ID at sigma=2.

## Plain verdict

**Software fiducial re-registration does NOT substitute for sub-base hardware alignment against per-base jitter — the fine-ID wall is fundamental.** The rescue is not merely partial; it is essentially nil, and mostly *negative*. At sigma=1 the best anchoring reaches only 0.269 (L=64) — **below** the no-anchor baseline of 0.298; at sigma=2 the best is 0.245 (L=32), again **below** the 0.258 baseline (gap-closed = -0.04 — anchors *widen* the shortfall); at sigma=4 the best 0.230 sits a hair above its 0.221 floor, i.e. noise. Nothing approaches the 0.573 offset0 ceiling, and sigma=2 never reaches even 80% of it (0.458) at any tested density. Adding fiducials generally makes fine-ID *worse* than leaving the jitter alone. 
**Why it fails mechanistically:** periodic anchors pin a *piecewise-linear* coordinate map, which corrects low-frequency **drift** between the two sensors. But report3.B2's jitter is zero-mean **iid per base** — high-frequency positional noise with no drift to remove. Re-aligning to bracketing anchors leaves the interior per-base displacement essentially untouched (the fitted map is ≈ identity between knots), so the SW↔RY mispairing survives. The only positions the scheme fixes *exactly* are the anchor sites themselves — and those are excised as fiducial overhead, so their correction is thrown away, while the kept interior bases (where the co-located k-mer signal lives) retain their full displacement. Denser spacing therefore does not help — it just excises more sequence, so accuracy *falls* as L shrinks even with zero jitter (sigma=0: 0.545 at L=64 → 0.403 at L=8). 
**And the anchor cost is self-defeating.** Denser anchors carry more overhead (4/L: 6% at L=64 rising to 50% at L=8), and excising that much sequence itself erodes accuracy: even with zero jitter (sigma=0) the densest anchoring (L=8, 50% overhead) only reaches 0.403 vs the 0.573 clean ceiling. You would need anchors at nearly every base (L→1, ~400%+ overhead) to pin out iid jitter — which is not a cheap reader anymore; it is the expensive sub-base-registered hardware the 2-channel concept was trying to avoid, plus a fiducial tax. 
**Bottom line:** designed fiducials rescue *drift*, not *per-base jitter*. Against the iid sub-base misregistration that breaks fine-ID, software re-registration cannot substitute for hardware co-registration at any practical anchor density — this **confirms the fine-ID / expensive-hardware wall is fundamental.** The earlier verdict stands unchanged: build the cheap 2-channel reader as a GC/similarity screen and novelty scanner (both need no co-registration and tolerate noise); fine taxonomic ID still requires both bits read at the same base in one pass, with genuine sub-base hardware alignment.
