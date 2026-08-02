"""Shared config: seed, paths, alphabet projections."""
from pathlib import Path

SEED = 1337

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
PLOTS = RESULTS / "plots"
for _d in (DATA, RESULTS, PLOTS):
    _d.mkdir(parents=True, exist_ok=True)

GENOMES_FASTA = DATA / "genomes.fasta"
LABELS_CSV = DATA / "labels.csv"

EMAIL = "elonblob@gmail.com"  # required by NCBI Entrez

# Viral families to sample (spread across Baltimore classes / genome sizes).
FAMILIES = [
    "Coronaviridae", "Flaviviridae", "Picornaviridae", "Retroviridae",
    "Herpesviridae", "Papillomaviridae", "Polyomaviridae", "Adenoviridae",
    "Parvoviridae", "Circoviridae", "Geminiviridae", "Rhabdoviridae",
    "Filoviridae", "Paramyxoviridae", "Orthomyxoviridae", "Reoviridae",
    "Caliciviridae", "Togaviridae", "Poxviridae", "Bunyaviricetes",
]
PER_FAMILY = 30          # target genomes per family (esearch retmax)
MIN_PER_FAMILY = 8       # drop families with fewer usable genomes
MIN_LEN = 1000           # bp
MAX_LEN = 300000         # bp (skip giant genomes to keep download fast)

# k-mer sweep
KS = list(range(1, 9))   # k = 1..8

# Alphabet projections: map each nucleotide to a 2-letter symbol.
ALPHABETS = {
    "4-letter": {"A": "A", "C": "C", "G": "G", "T": "T"},
    "SW": {"G": "S", "C": "S", "A": "W", "T": "W"},        # Strong/Weak
    "RY": {"A": "R", "G": "R", "C": "Y", "T": "Y"},        # puRine/pYrimidine
    "MK": {"A": "M", "C": "M", "G": "K", "T": "K"},        # aMino/Keto
}
ALPHABET_LETTERS = {
    "4-letter": ["A", "C", "G", "T"],
    "SW": ["S", "W"],
    "RY": ["R", "Y"],
    "MK": ["M", "K"],
}
