# DNA in a 2-letter alphabet: how much identifying information survives?

**Dataset:** 543 viral RefSeq genomes across 19 families (Adenoviridae, Bunyaviricetes, Caliciviridae, Circoviridae, Coronaviridae, Filoviridae, Flaviviridae, Geminiviridae, Herpesviridae, Papillomaviridae, Paramyxoviridae, Parvoviridae, Picornaviridae, Polyomaviridae, Poxviridae, Reoviridae, Retroviridae, Rhabdoviridae, Togaviridae). Fixed seed = 1337.

**Projections tested:** SW (G/C=S, A/T=W), RY (A/G=R, C/T=Y), MK (A/C=M, G/T=K), each vs the 4-letter original. Features = normalized k-mer frequencies, k=1..8. Classifier = logistic regression (one-vs-rest), 5-fold CV. Geometry = cosine-distance matrices compared by Mantel correlation (permutation p). Discovery test = splice a 1500bp block into one genome, slide a 2000bp window, and score how well an IsolationForest localizes the block (AUC over 15 host genomes).

## (i) Retention-vs-k

![classification retention](results/plots/classification_retention_vs_k.png)

![mantel](results/plots/mantel_vs_k.png)

![accuracy](results/plots/accuracy_vs_k.png)

## (ii) Classification accuracy (5-fold CV)

| k | 4-letter | SW | RY | MK | ret SW | ret RY | ret MK |
|---|---|---|---|---|---|---|---|
| 1 | 0.234 | 0.123 | 0.112 | 0.099 | 0.53 | 0.48 | 0.43 |
| 2 | 0.368 | 0.158 | 0.188 | 0.169 | 0.43 | 0.51 | 0.46 |
| 3 | 0.418 | 0.180 | 0.212 | 0.204 | 0.43 | 0.51 | 0.49 |
| 4 | 0.477 | 0.190 | 0.217 | 0.210 | 0.40 | 0.46 | 0.44 |
| 5 | 0.510 | 0.191 | 0.227 | 0.226 | 0.38 | 0.44 | 0.44 |
| 6 | 0.573 | 0.201 | 0.236 | 0.228 | 0.35 | 0.41 | 0.40 |
| 7 | 0.611 | 0.206 | 0.241 | 0.245 | 0.34 | 0.39 | 0.40 |
| 8 | 0.654 | 0.219 | 0.258 | 0.260 | 0.34 | 0.39 | 0.40 |

## (iii) Geometry retention — Mantel correlation vs 4-letter

| k | SW | RY | MK |
|---|---|---|---|
| 1 | 0.978 (p=0.002) | 0.126 (p=0.002) | 0.080 (p=0.018) |
| 2 | 0.971 (p=0.002) | 0.184 (p=0.002) | 0.234 (p=0.002) |
| 3 | 0.960 (p=0.002) | 0.217 (p=0.002) | 0.294 (p=0.002) |
| 4 | 0.938 (p=0.002) | 0.248 (p=0.002) | 0.337 (p=0.002) |
| 5 | 0.860 (p=0.002) | 0.279 (p=0.002) | 0.373 (p=0.002) |
| 6 | 0.662 (p=0.002) | 0.310 (p=0.002) | 0.391 (p=0.002) |
| 7 | 0.435 (p=0.002) | 0.363 (p=0.002) | 0.401 (p=0.002) |
| 8 | 0.268 (p=0.002) | 0.424 (p=0.002) | 0.412 (p=0.002) |

## (iv) Anomaly-detection survival (outlier AUC)

![anomaly](results/plots/anomaly_auc.png)

| condition | 4-letter | SW | RY | MK |
|---|---|---|---|---|
| k4_foreign | 0.741 | 0.659 | 0.653 | 0.570 |
| k4_shuffled | 0.635 | 0.545 | 0.461 | 0.528 |
| k6_foreign | 0.689 | 0.680 | 0.609 | 0.536 |
| k6_shuffled | 0.674 | 0.557 | 0.476 | 0.476 |

## (v) Verdict

A 2-letter read keeps a real but partial slice of DNA identity: 4-letter k-mers classify family at 65% (k=8, chance 5%), and the best 2-letter axis for classification, **MK**, reaches 26% — 40% of the 4-letter accuracy but still 5x above chance — so a cheap sequencer is worth building for coarse triage and novelty-scanning, not for fine taxonomy or base-level readout. 
The three axes are not equivalent and they win on different questions: **SW** preserves who-is-similar-to-whom best (peak Mantel r=0.98 at k=1, because Strong/Weak content is the dominant compositional axis and is captured even at k=1), while MK edges ahead on *labeling* genomes at high k; anomaly localization survives the projection too — spliced foreign blocks are still found within a genome (best 2-letter: SW), though order-only (shuffled) inserts are much harder for every alphabet. 
**Bottom line: yes, build it — but as a similarity/GC-screening and anomaly-scanning instrument, not a taxonomy caller. If you can pick only one contrast, SW (Strong vs Weak) retains the most identifying geometry; if the goal is classification specifically, MK is marginally better at large k.**
