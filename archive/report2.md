# Fusing cheap 2-letter channels: does it recover 4-letter power?

**Dataset:** cached 543 viral RefSeq genomes, 19 families (same set as report.md). Seed = 1337. Same classifier (one-vs-rest logistic regression) and 5-fold CV as report.md, so numbers are directly comparable.

**Fusion = concatenation of marginal k-mer frequency vectors.** SW+RY carries each channel's marginal k-mer distribution but not which SW-pattern co-occurs with which RY-pattern in the same window; that co-location is the 4-letter joint. So `4-letter - (SW+RY)` isolates the value of reading both bits at the *same* base.

## (i) Classification accuracy vs k

![fusion accuracy](results/plots/fusion_accuracy_vs_k.png)

| k | 4-letter | SW | RY | MK | SW+RY | SW+MK | RY+MK | SW+RY+MK | SW\GC |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.234 | 0.123 | 0.112 | 0.099 | 0.212 | 0.213 | 0.149 | 0.269 | 0.055 |
| 2 | 0.368 | 0.158 | 0.188 | 0.169 | 0.298 | 0.289 | 0.317 | 0.374 | 0.098 |
| 3 | 0.418 | 0.180 | 0.212 | 0.204 | 0.339 | 0.324 | 0.389 | 0.412 | 0.127 |
| 4 | 0.477 | 0.190 | 0.217 | 0.210 | 0.350 | 0.333 | 0.409 | 0.422 | 0.149 |
| 5 | 0.510 | 0.191 | 0.227 | 0.226 | 0.346 | 0.339 | 0.420 | 0.433 | 0.188 |
| 6 | 0.573 | 0.201 | 0.236 | 0.228 | 0.352 | 0.352 | 0.433 | 0.444 | 0.197 |
| 7 | 0.611 | 0.206 | 0.241 | 0.245 | 0.359 | 0.370 | 0.444 | 0.451 | 0.210 |
| 8 | 0.654 | 0.219 | 0.258 | 0.260 | 0.377 | 0.385 | 0.451 | 0.466 | 0.203 |

_GC%-alone (1 feature, k-independent) accuracy = **0.123**; chance ≈ 0.053._

## (ii) How much of the SW→4-letter gap does SW+RY close?

| k | SW | SW+RY | 4-letter | gap closed by adding RY |
|---|---|---|---|---|
| 1 | 0.123 | 0.212 | 0.234 | 80% |
| 2 | 0.158 | 0.298 | 0.368 | 67% |
| 3 | 0.180 | 0.339 | 0.418 | 67% |
| 4 | 0.190 | 0.350 | 0.477 | 56% |
| 5 | 0.191 | 0.346 | 0.510 | 49% |
| 6 | 0.201 | 0.352 | 0.573 | 41% |
| 7 | 0.206 | 0.359 | 0.611 | 38% |
| 8 | 0.219 | 0.377 | 0.654 | 36% |

## (iii) Joint-vs-marginal gap (value of co-located reads)

![fusion gap](results/plots/fusion_gap_vs_k.png)

| k | 4-letter - (SW+RY) |
|---|---|
| 1 | +0.022 |
| 2 | +0.070 |
| 3 | +0.079 |
| 4 | +0.127 |
| 5 | +0.164 |
| 6 | +0.221 |
| 7 | +0.252 |
| 8 | +0.276 |

## (iv) Geometry retention — Mantel r vs 4-letter

![fusion mantel](results/plots/fusion_mantel_vs_k.png)

| k | SW | RY | MK | SW+RY | SW+MK | RY+MK | SW+RY+MK | SW\|GC (partial) |
|---|---|---|---|---|---|---|---|---|
| 1 | 0.978 | 0.126 | 0.080 | 0.990 | 0.991 | 0.132 | 0.999 | 0.857 |
| 2 | 0.971 | 0.184 | 0.234 | 0.983 | 0.984 | 0.270 | 0.993 | 0.798 |
| 3 | 0.960 | 0.217 | 0.294 | 0.974 | 0.974 | 0.330 | 0.984 | 0.723 |
| 4 | 0.938 | 0.248 | 0.337 | 0.953 | 0.954 | 0.377 | 0.964 | 0.623 |
| 5 | 0.860 | 0.279 | 0.373 | 0.879 | 0.881 | 0.417 | 0.892 | 0.465 |
| 6 | 0.662 | 0.310 | 0.391 | 0.686 | 0.689 | 0.440 | 0.704 | 0.341 |
| 7 | 0.435 | 0.363 | 0.401 | 0.465 | 0.466 | 0.469 | 0.487 | 0.323 |
| 8 | 0.268 | 0.424 | 0.412 | 0.302 | 0.296 | 0.493 | 0.325 | 0.353 |

## (v) GC-content honesty control

| k | SW acc | SW\GC acc | SW Mantel | SW\|GC partial Mantel (p) |
|---|---|---|---|---|
| 1 | 0.123 | 0.055 | 0.978 | 0.857 (p=0.002) |
| 2 | 0.158 | 0.098 | 0.971 | 0.798 (p=0.002) |
| 3 | 0.180 | 0.127 | 0.960 | 0.723 (p=0.002) |
| 4 | 0.190 | 0.149 | 0.938 | 0.623 (p=0.002) |
| 5 | 0.191 | 0.188 | 0.860 | 0.465 (p=0.002) |
| 6 | 0.201 | 0.197 | 0.662 | 0.341 (p=0.002) |
| 7 | 0.206 | 0.210 | 0.435 | 0.323 (p=0.002) |
| 8 | 0.219 | 0.203 | 0.268 | 0.353 (p=0.002) |

## Verdict

**(i) Fusing cheap binary channels recovers 4-letter power for COARSE composition, but a joint-only gap opens up and GROWS at fine scale.** At k=1 the SW+RY concatenation reaches 21% vs 4-letter 23% — gap only +0.02, closing 80% of the SW→4-letter shortfall; by k=8 the gap widens to +0.28 and SW+RY closes just 36%, with even SW+RY+MK stalling at 47% against 4-letter's 65%. Concatenated marginals reproduce bulk composition but miss increasingly much of the fine, co-located k-mer structure — so fusion does NOT fully recover 4-letter power for fine discrimination. 
**(ii) Single-channel SW is essentially GC content at low k and only marginally more at high k.** GC%-alone scores 12%; SW at k=1 is that same 12%, and regressing GC% out drops it to chance (6%, chance 5%) — SW k=1 IS GC. Only at high k does SW hold any GC-independent signal (k=8: 22% → 20% after GC removed, just above the 12% GC floor). (Caveat: the partial-Mantel column stays high at low k only because it removes the *linear* GC-L1-distance component while SW cosine geometry is a nonlinear function of GC; the classification residual, not the partial Mantel, is the clean control, and it confirms SW≈GC.) 
**(iii) It depends on resolution: separate reads suffice for similarity/coarse work, co-location is needed for fine classification.** For geometry, two/three independent binary reads reconstruct the 4-letter distance structure almost exactly at low k (SW+RY+MK Mantel r=1.00 at k=1, 0.96 at k=4) — you can read the strand twice, once per channel, with separate cheap sensors. But the classification joint-only residual grows to +0.28 at k=8, so fine k-mer taxonomic resolution genuinely needs both bits read at the SAME base in one pass. Practical answer: build two independent cheap sensors for GC/similarity screening; a single co-located dual-bit reader is only worth it if you need fine-grained identification.
