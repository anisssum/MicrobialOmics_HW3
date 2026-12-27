"""
Homology groups of the viral proteins.

Two things come out of this, and the second is the important one:

1.  The homology groups the brief asked for: every protein of every viral genome
    clustered by sequence similarity, so that one can see which genomes share
    which genes.

2.  A unit of independence for the statistics. Two viruses that share a protein
    family are not independent observations about whether composition follows a
    host, any more than two strains of the same virus would be. Treating 554
    genomes as 554 observations overstates the evidence. Here the genomes are
    joined into clusters by shared homology, and the tests in 03_tests.py use
    those clusters, not the individual genomes.

Needs MMseqs2. Set MMSEQS to its binary if it is not on PATH.

Input   data/raw/viruses_cds/*.fna
Output  data/homology_groups.tsv     gene -> group, with its genome
        data/virus_clusters.tsv      genome -> cluster of genomes joined by shared groups
"""
import os
import shutil
import subprocess
import sys
from collections import defaultdict
from itertools import product
from pathlib import Path

RAW = Path("data/raw/viruses_cds")
OUT = Path("data")
WORK = Path("work/homology")
WORK.mkdir(parents=True, exist_ok=True)

MIN_AA = 50
MIN_SEQ_ID = 0.30      # viral proteins diverge; 30% identity over half the length
MIN_COVERAGE = 0.50

BASES = "TCAG"
CODONS = ["".join(c) for c in product(BASES, repeat=3)]
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = dict(zip(CODONS, AA))


def mmseqs_binary():
    for candidate in (os.environ.get("MMSEQS"), shutil.which("mmseqs"),
                      str(Path.home() / "tools3/mmseqs/bin/mmseqs"),
                      "/home/claude/tools3/mmseqs/bin/mmseqs"):
        if candidate and Path(candidate).exists():
            return candidate
    sys.exit("MMseqs2 not found: install it or set MMSEQS to its binary")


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


def translate(seq):
    seq = "".join(ch for ch in seq if ch in "ACGT")
    out = []
    for i in range(0, len(seq) - 2, 3):
        aa = CODE.get(seq[i:i + 3], "X")
        if aa == "*":
            break
        out.append(aa)
    return "".join(out)


def write_proteins(path):
    n = 0
    with open(path, "w") as fh:
        for fna in sorted(RAW.glob("*.fna")):
            genome = fna.stem
            for i, (_, seq) in enumerate(read_fasta(fna)):
                protein = translate(seq)
                if len(protein) < MIN_AA:
                    continue
                fh.write(f">{genome}|p{i:03d}\n{protein}\n")
                n += 1
    return n


def cluster(proteins):
    mmseqs = mmseqs_binary()
    prefix = WORK / "clu"
    subprocess.run([mmseqs, "easy-cluster", str(proteins), str(prefix),
                    str(WORK / "tmp"), "--min-seq-id", str(MIN_SEQ_ID),
                    "-c", str(MIN_COVERAGE), "--cov-mode", "0", "-s", "7.5",
                    "--threads", "2"],
                   check=True, stdout=open(WORK / "mmseqs.log", "w"),
                   stderr=subprocess.STDOUT)
    groups = defaultdict(list)
    for line in open(f"{prefix}_cluster.tsv"):
        representative, member = line.split()
        groups[representative].append(member)
    return groups


def connected_components(edges, nodes):
    """Genomes joined when they share a homology group."""
    parent = {n: n for n in nodes}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    out = defaultdict(list)
    for n in nodes:
        out[find(n)].append(n)
    return out


if __name__ == "__main__":
    proteins = WORK / "viral_proteins.faa"
    n = write_proteins(proteins)
    print(f"{n} proteins from {len(list(RAW.glob('*.fna')))} viral genomes",
          file=sys.stderr)

    groups = cluster(proteins)
    print(f"{len(groups)} homology groups", file=sys.stderr)

    with open(OUT / "homology_groups.tsv", "w") as fh:
        fh.write("group\tgene\tgenome\n")
        for i, (_, members) in enumerate(
                sorted(groups.items(), key=lambda kv: -len(kv[1]))):
            for member in members:
                fh.write(f"HG{i:05d}\t{member}\t{member.split('|')[0]}\n")

    # genomes that share a group are joined into one cluster
    genomes = {g.stem for g in RAW.glob("*.fna")}
    edges = []
    sizes = []
    for members in groups.values():
        in_group = sorted({m.split("|")[0] for m in members})
        sizes.append(len(in_group))
        for other in in_group[1:]:
            edges.append((in_group[0], other))
    clusters = connected_components(edges, genomes)

    with open(OUT / "virus_clusters.tsv", "w") as fh:
        fh.write("genome\tcluster\tcluster_size\n")
        for i, (_, members) in enumerate(
                sorted(clusters.items(), key=lambda kv: -len(kv[1]))):
            for genome in sorted(members):
                fh.write(f"{genome}\tVC{i:04d}\t{len(members)}\n")

    multi = [s for s in sizes if s > 1]
    print(f"{len(multi)} groups are shared by more than one genome", file=sys.stderr)
    print(f"{len(clusters)} clusters of genomes; largest holds "
          f"{max(len(m) for m in clusters.values())} genomes", file=sys.stderr)
    singletons = sum(1 for m in clusters.values() if len(m) == 1)
    print(f"{singletons} genomes share no protein family with any other",
          file=sys.stderr)
