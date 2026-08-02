# DNA in a 2-letter alphabet

How much of DNA's identifying information survives if you can only read it in a
**2-letter** alphabet (e.g. a cheap sequencer that only tells Strong G/C from
Weak A/T) instead of the full 4-letter alphabet?

## What it does
1. Downloads ~500 labeled viral RefSeq genomes from NCBI (one viral family = one label).
2. Projects each genome into three 2-letter alphabets, keeping the 4-letter original:
   - **SW**: G,C -> S | A,T -> W (Strong/Weak)
   - **RY**: A,G -> R | C,T -> Y (purine/pyrimidine)
   - **MK**: A,C -> M | G,T -> K (amino/keto)
3. Vectorizes each genome as a normalized k-mer frequency vector, k = 1..8, per alphabet.
4. Measures, per alphabet and k:
   - **Classification retention** — 5-fold CV accuracy predicting family; retention = acc(2-letter)/acc(4-letter).
   - **Geometry retention** — Mantel correlation between the 2-letter and 4-letter cosine-distance matrices.
5. **Discovery test** — splices a synthetic block (foreign or shuffled) into one genome
   and checks whether a sliding-window IsolationForest still localizes it.
6. Writes `report.md` (tables + verdict) and PNG plots in `results/plots/`.

## Data source
Viral RefSeq genomes fetched live from NCBI Entrez (`nucleotide` db) via Biopython,
one esearch per family with
`"<Family>[Organism] AND srcdb_refseq[PROP] AND biomol_genomic[PROP] AND \"complete genome\"[Title]"`,
capped at 30 per family, filtered to 1kb–300kb and >=95% ACGT. This run pulled
**543 genomes across 19 families** (Orthomyxoviridae returned no single-record
"complete genome" hits — it is segmented — and was dropped). The exact set is in
`data/labels.csv`; sequences in `data/genomes.fasta`.

## Reproduce
```bash
py -3.12 -m venv venv
./venv/Scripts/python -m pip install -r requirements.txt   # add --trusted-host pypi.org --trusted-host files.pythonhosted.org if your machine has a corporate SSL bundle
./venv/Scripts/python src/download.py    # step 2 (idempotent; skips if data/ present)
./venv/Scripts/python src/analyze.py     # steps 4-7
```
Fixed random seed = 1337 throughout (`src/config.py`).

## Files
- `src/config.py` — seed, families, k range, alphabet maps
- `src/download.py` — NCBI download (stops non-zero if it can't fetch enough data)
- `src/kmers.py` — alphabet projection + k-mer frequency vectorization
- `src/analyze.py` — classification, Mantel geometry, discovery test, plots, report
- `report.md` — findings and 3-sentence verdict
- `results/metrics.json` — all raw numbers
- `results/plots/*.png` — the four figures
