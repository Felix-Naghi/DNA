"""Step 2: download labeled viral RefSeq genomes from NCBI, one family = one label.

Writes data/genomes.fasta and data/labels.csv. Idempotent: if both exist and
look complete, it exits without re-downloading. STOPS (non-zero exit) if a
family's fetch fails hard, rather than faking data.
"""
import sys
import time
import csv

from Bio import Entrez, SeqIO

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from config import (
    EMAIL, FAMILIES, PER_FAMILY, MIN_PER_FAMILY, MIN_LEN, MAX_LEN,
    GENOMES_FASTA, LABELS_CSV,
)

Entrez.email = EMAIL


def esearch_family(family, retmax):
    term = f'{family}[Organism] AND srcdb_refseq[PROP] AND biomol_genomic[PROP] AND "complete genome"[Title]'
    for attempt in range(4):
        try:
            h = Entrez.esearch(db="nucleotide", term=term, retmax=retmax, sort="relevance")
            rec = Entrez.read(h); h.close()
            return rec["IdList"]
        except Exception as e:
            print(f"    esearch retry {attempt+1} for {family}: {e}", flush=True)
            time.sleep(3)
    raise RuntimeError(f"esearch failed for {family}")


def efetch_fasta(ids):
    for attempt in range(4):
        try:
            h = Entrez.efetch(db="nucleotide", id=",".join(ids), rettype="fasta", retmode="text")
            recs = list(SeqIO.parse(h, "fasta")); h.close()
            return recs
        except Exception as e:
            print(f"    efetch retry {attempt+1}: {e}", flush=True)
            time.sleep(3)
    raise RuntimeError("efetch failed")


def main():
    if GENOMES_FASTA.exists() and LABELS_CSV.exists():
        n = sum(1 for _ in open(LABELS_CSV)) - 1
        print(f"Cache present: {n} genomes in {LABELS_CSV.name}. Skipping download.", flush=True)
        return

    rows = []          # (accession, family, length)
    seen_acc = set()
    with open(GENOMES_FASTA, "w") as fa:
        for fam in FAMILIES:
            print(f"[{fam}] esearch...", flush=True)
            ids = esearch_family(fam, PER_FAMILY)
            print(f"[{fam}] {len(ids)} ids; efetch...", flush=True)
            if not ids:
                print(f"[{fam}] no ids, skipping", flush=True)
                continue
            recs = efetch_fasta(ids)
            kept = 0
            for r in recs:
                L = len(r.seq)
                acc = r.id.split(".")[0]
                if acc in seen_acc:
                    continue
                if not (MIN_LEN <= L <= MAX_LEN):
                    continue
                seq = str(r.seq).upper()
                # keep only ACGT-dominant genomes
                acgt = sum(seq.count(b) for b in "ACGT")
                if acgt / max(len(seq), 1) < 0.95:
                    continue
                seen_acc.add(acc)
                fa.write(f">{acc} {fam}\n{seq}\n")
                rows.append((acc, fam, L))
                kept += 1
            print(f"[{fam}] kept {kept} genomes", flush=True)
            time.sleep(0.5)

    # enforce minimum per family
    from collections import Counter
    cnt = Counter(f for _, f, _ in rows)
    good = {f for f, c in cnt.items() if c >= MIN_PER_FAMILY}
    rows = [r for r in rows if r[1] in good]

    with open(LABELS_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["accession", "family", "length"])
        w.writerows(rows)

    print(f"\nTOTAL: {len(rows)} genomes across {len(good)} families", flush=True)
    print("Per-family counts:", dict(Counter(r[1] for r in rows)), flush=True)
    if len(rows) < 200:
        print("WARNING: fewer than 200 genomes downloaded.", flush=True)
        sys.exit(2)


if __name__ == "__main__":
    main()
