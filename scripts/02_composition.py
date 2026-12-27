"""
Turn every set of coding sequences into one composition vector.

The vector a virus is judged by is its synonymous codon usage: within each
family of codons that encode the same amino acid, the proportion of each codon.
Written this way the vector says nothing about which proteins the genome
encodes - only how it spells them - which is what a virus borrows from the cell
it replicates in.

Input   data/raw/viruses_cds/*.fna, data/raw/cellular_cds/*.fna
Output  data/features_viral.tsv, data/features_cellular.tsv
"""
import sys
from collections import Counter
from itertools import product
from pathlib import Path

import pandas as pd

RAW = Path("data/raw")
OUT = Path("data")
MIN_CODONS = 300          # a genome with fewer coding codons is dropped

BASES = "TCAG"
CODONS = ["".join(c) for c in product(BASES, repeat=3)]
AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
CODON2AA = dict(zip(CODONS, AA))
# synonymous families with more than one codon, stops and the single-codon
# amino acids Met and Trp left out
FAMILIES = {}
for codon, aa in CODON2AA.items():
    if aa == "*":
        continue
    FAMILIES.setdefault(aa, []).append(codon)
FAMILIES = {aa: cs for aa, cs in FAMILIES.items() if len(cs) > 1}
SYN_CODONS = [c for aa in sorted(FAMILIES) for c in sorted(FAMILIES[aa])]


def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].strip(), []
            else:
                chunks.append(line.strip().upper())
    if name is not None:
        yield name, "".join(chunks)


def codon_counts(path):
    counts = Counter()
    n_cds = 0
    gc = at = gc3 = at3 = 0
    for _, seq in read_fasta(path):
        seq = "".join(ch for ch in seq if ch in "ACGT")
        if len(seq) < 150 or len(seq) % 3:
            continue
        n_cds += 1
        for i in range(0, len(seq) - 2, 3):
            codon = seq[i:i + 3]
            aa = CODON2AA.get(codon)
            if aa is None or aa == "*":
                continue
            counts[codon] += 1
            third = codon[2]
            gc3 += third in "GC"
            at3 += third in "AT"
        gc += seq.count("G") + seq.count("C")
        at += seq.count("A") + seq.count("T")
    total = gc + at
    return counts, n_cds, (gc / total if total else float("nan")), \
        (gc3 / (gc3 + at3) if gc3 + at3 else float("nan"))


def feature_row(path, label):
    counts, n_cds, gc, gc3 = codon_counts(path)
    total = sum(counts.values())
    if total < MIN_CODONS:
        return None
    row = {"id": label, "n_cds": n_cds, "n_codons": total, "gc": gc, "gc3": gc3}
    for aa in sorted(FAMILIES):
        fam = sorted(FAMILIES[aa])
        fam_total = sum(counts[c] for c in fam)
        for codon in fam:
            # an amino acid that never occurs gets the flat expectation
            row[codon] = counts[codon] / fam_total if fam_total else 1 / len(fam)
    return row


def build(folder, out_path):
    rows = []
    for path in sorted(Path(folder).glob("*.fna")):
        row = feature_row(path, path.stem)
        if row is None:
            print(f"  dropped {path.stem}: too few codons", file=sys.stderr)
            continue
        rows.append(row)
    frame = pd.DataFrame(rows)
    frame.to_csv(out_path, sep="\t", index=False)
    print(f"  {len(frame)} genomes -> {out_path}", file=sys.stderr)
    return frame


if __name__ == "__main__":
    print("viral genomes", file=sys.stderr)
    build(RAW / "viruses_cds", OUT / "features_viral.tsv")
    print("cellular genomes", file=sys.stderr)
    build(RAW / "cellular_cds", OUT / "features_cellular.tsv")
    print(f"{len(SYN_CODONS)} synonymous codons in the vector", file=sys.stderr)
