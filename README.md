# Can a hyperparasite be recognised by its codon usage?

**Microbial Omics, project 3 — Anna Chesnokova**

A virus that replicates inside a parasite builds its proteins on the parasite's
ribosomes, from the parasite's pool of tRNAs and nucleotides. If that leaves a
mark on the virus's own sequence, then a hyperparasite should be recognisable
without ever culturing it: its codon usage should resemble the parasite's rather
than the animal's. This project tests that idea on the parasite–virus pairs that
are already known, and then applies it to microsporidia.

**Answer: the mark is real but far too weak to use.** Viral composition does
follow the host, strongly enough to be seen across 148 viruses, but a virus is
dragged only about a fifth of the way toward its host. For the specific question
the project set out to answer — parasite or animal? — the rule is no better than
a coin toss: 8 of 18 among viruses of parasitic protists, and 0 of 2 on the only
two viruses of microsporidia that have ever been described.

---

## Why the question had to be reframed

The project was proposed as data mining for viral, microsporidian and host genes
in samples with microsporidian infections. That turned out to be impossible as
stated:

**Almost no virus of a microsporidium has been described.** Asking NCBI
nucleotide about every one of the 53 microsporidian genera — searching the word
"Microsporidia" alone is not enough, because a viral record carries the host's
genus and not the name of the phylum — returns 172 viral records, of which
exactly **two** name a microsporidium as their host:

| virus | accession | host | its animal |
|---|---|---|---|
| *Antonospora locustae* virus 1 | NC_035189.1 | *Antonospora locustae* | locust |
| Parvovirus ordospora4990 | BK066764.1 | *Ordospora colligata* | *Daphnia* |

Two viruses for a phylum of more than 1,700 described species. The other 170
records are viruses of the animals the microsporidia infect — Deformed wing
virus, Black queen cell virus, Lake Sinai virus and the rest — reported from
co-infection studies. The full search is in
`data/microsporidia_virus_search.tsv`, so the claim can be checked rather than
taken on trust.

Viruses of other unicellular eukaryotic parasites, by contrast, are well
described: *Trichomonas vaginalis* virus, *Giardia lamblia* virus, *Leishmania*
RNA virus 1 and 2, *Cryptosporidium parvum* virus 1, and a growing set of narna-,
mito- and leishbuviruses in trypanosomatids
([Gómez-Arreaza et al. 2017](https://doi.org/10.1016/j.actatropica.2016.11.028);
[Zhao et al. 2023](https://doi.org/10.1128/mbio.02642-22);
[Lafleur & Olivier 2022](https://doi.org/10.1371/journal.ppat.1010910)). Their
sequences can be opened directly: NC_003824, NC_003555, NC_002063, NC_002064,
NC_038843.

Two viruses are too few to calibrate a rule on, and enough to test one with. So
the rule is calibrated where there is data — on the viruses of other parasites —
and then checked against both viruses of microsporidia that exist.

## Hypotheses

**H0.** A virus's codon usage says nothing about which cell it replicates in. A
virus of a parasite is no closer to the parasite than to the animal around it.

**H1.** A virus borrows its host's translation machinery, so its synonymous codon
usage follows that cell. A hyperparasite can then be told from a virus of the
animal by composition alone.

## Data

| | |
|---|---|
| Viral genomes | **556** with coding sequences |
| Cellular genomes | **111** |
| Feature | 59 numbers: the share of each codon within its synonymous family |

The eight viral families — Totiviridae, Pseudototiviridae, Narnaviridae,
Mitoviridae, Partitiviridae, Botourmiaviridae, Leishbuviridae and Picobirnaviridae
— were chosen because each of them contains viruses of several kingdoms. The
comparison between host types is therefore controlled for the phylogeny of the
viruses themselves: the same viral lineages appear in fungi, plants, animals and
protists.

The cellular panel: 47 microsporidia (every species with a genome assembly and
enough annotated coding sequence), 12 parasitic protists, 12 fungi, 12 animals,
7 plants, 1 oomycete, 4 free-living protists, and **16 mitochondrial genomes**.
The mitochondria are there because mitoviruses replicate inside the organelle,
not the cytosol, and comparing them with nuclear genes asks the wrong question.

Everything is fetched through NCBI E-utilities. The Datasets API and
ftp.ncbi.nlm.nih.gov are not reachable from the analysis container, so `efetch`
with `rettype=fasta_cds_na` does all the work.

Host labels are read from each record's own `/host` qualifier and resolved
against NCBI Taxonomy. The only curated list is which protist genera are
parasites of animals, because taxonomy does not record a lifestyle.

## What the four blocks test

**A — does composition point at the host at all?**
For the 148 viruses whose annotated host is in the panel, rank that host among
all 95 nuclear genomes by distance.

| | |
|---|---|
| mean percentile of the true host | **0.712** vs 0.500 by chance, *p* = 0.0001 |
| true host is the single closest genome | 0.014 (chance 0.011) |
| GC3 of virus against GC3 of host | *r* = 0.21, *p* = 0.009, **slope 0.227** |

The signal exists and is highly significant, but a slope of 0.22 means a virus
moves only a fifth of the way toward its host's composition. That is why the
exact host is almost never the closest genome.

By family:

| family | n | mean percentile |
|---|---|---|
| Botourmiaviridae | 31 | 0.883 |
| Partitiviridae | 34 | 0.830 |
| Orthototiviridae | 8 | 0.799 |
| Pseudototiviridae | 17 | 0.680 |
| Narnaviridae | 7 | 0.628 |
| **Mitoviridae** | **43** | **0.532** |

Mitoviruses sit at chance — and they are exactly the family that does not
replicate in the cytosol.

**B — the project's actual question: parasite or animal?**
Each virus of a parasitic protist is compared with that parasite's genome and
with the genome of the animal the parasite lives in.

**8 of 18 are closer to the parasite, binomial *p* = 0.76.** Median
log2(d_animal / d_parasite) = −0.13, Wilcoxon *p* = 0.85. H0 is not rejected.

The breakdown says why, and it is not random:

| parasite | closer to parasite | GC3 parasite | GC3 virus | GC3 animal |
|---|---|---|---|---|
| *Trichomonas vaginalis* | 4 / 5 | 0.33 | 0.47 | 0.57 |
| *Cryptosporidium parvum* | 2 / 2 | 0.24 | 0.35 | 0.61 |
| *Eimeria* spp. | 1 / 3 | 0.59 | 0.60–0.70 | 0.59 |
| *Phytomonas serpens* | 1 / 1 | 0.56 | 0.53 | 0.63 |
| *Leishmania* spp. | 0 / 3 | 0.69 | 0.40–0.45 | 0.57 |
| *Leptomonas* spp. | 0 / 4 | 0.69 | 0.35–0.45 | 0.63 |

The rule works where the parasite is AT-rich and the animal is not. It fails
completely for the GC-rich trypanosomatids: *Leishmania* sits at GC3 0.69 while
its own virus sits at 0.40–0.45, closer to the human it infects. A virus does
not reach its host's composition; it only leans that way.

**C — compartment, not organism.**
Mitoviruses were compared with the nucleus and with the mitochondrion of the same
host: 12 of 20 are closer to the mitochondrion (*p* = 0.25), median distance 1.049
against 1.125 (Wilcoxon *p* = 0.29). The direction is right but the test is not
significant on this sample; the sharper evidence is block A, where mitoviruses
fall to chance against nuclear genomes while every cytoplasmic family stays well
above it. Note also that fungal and plant mitochondria use variant genetic codes,
so internal TGA codons are discarded here, which costs power.

**D — is any of this more than base composition?**

| feature | mean percentile of the true host |
|---|---|
| GC only | 0.632 |
| GC3 only | 0.597 |
| synonymous codon usage (59 numbers) | **0.712** |

Distance against |ΔGC3| over 52,820 virus–genome pairs gives *r*² = **0.751**.
Three quarters of the metric is base composition. Codon usage adds something,
but not much.

**E — the two viruses of microsporidia that do exist.**
This is the sharpest available test, because here the hyperparasite is real.

| virus | d to its microsporidium | d to the animal | closer to |
|---|---|---|---|
| Parvovirus ordospora4990 | 0.958 (*Ordospora colligata*) | 0.771 (*Daphnia magna*) | **the animal** |
| *Antonospora locustae* virus 1 | 1.104 (stand-in) | 0.835 (*Locusta migratoria*) | **the animal** |

**0 of 2**, but only the first row is decisive. *Antonospora locustae* has no
annotated coding sequence in NCBI, so a relative has to stand in for it, and
**which relative is chosen decides the answer**: its own family, Nosematidae,
puts the virus with the locust (1.104 against 0.835), while the single closest of
all 47 microsporidian genomes — *Vavraia culicis*, from another family entirely —
puts it with the microsporidia (0.690). The second choice is the one that looks
better and the one that is wrong: picking the best of 47 candidates to race
against a single animal is not a test. The taxonomic stand-in is used.

The first row needs no such choice: both genomes are real, and the virus sits
closer to the water flea than to the microsporidium living inside it. The nearest
genome of all is *Botrytis cinerea* for the parvovirus and *Vitis vinifera* for
the *Antonospora* virus — the method is not merely imprecise, it is pointing
somewhere else entirely.

With n = 2 this block carries no statistics and is reported as what it is: the
only direct check that can be made today.

One detail cuts against the simplest explanation: by GC3 alone the parvovirus
*is* nearest its own host (0.385 against 0.414 for *Ordospora* and 0.475 for
*Daphnia*); it is the full codon vector that pushes it to the animal. Both viral
genomes are also tiny, 2 and 5 coding sequences, 1,351 and 1,814 codons, so their
composition is estimated from very little — which is itself part of why a
composition rule cannot work on objects like these.

**Application to the unlabelled viruses — negative.**
Of the 80 viruses whose record names no host, 19 land on a microsporidium. They
are not candidates: their median GC3 is 0.31 against 0.52 for the rest, and **12
of the 19 are mitoviruses**, that is, the wrong compartment matched to the one
group of nuclear genomes that happens to be as AT-rich as a fungal mitochondrion.
The top hits are *Ophiostoma* mitoviruses sitting next to *Hepatospora eriocheir*
and *Nosema bombycis*. No credible hyperparasite of a microsporidium was found.

## Abstract

`abstract.md` is the standalone write-up of the work: question, data,
method, the five results with their numbers, and the limitations.

## Figures

`results/figures/Fig1_composition_space.png` — GC3 of every genome group, how far
viruses follow their hosts, and where the true host ranks.

`results/figures/Fig2_hypothesis_test.png` — the parasite-or-animal comparison by
genus, the host percentile by viral family, and the three feature sets.

`results/figures/Fig3_microsporidia_screen.png` — what the host-less viruses sit
closest to, and why the microsporidian hits are artefacts.

## What this means

The instructor's idea is sound in direction and wrong in magnitude. Coevolution
does leave a compositional trace: a virus's codon usage really does lean toward
the cell it replicates in, significantly so across 148 viruses. But the lean is
about 20 % of the way, while the gap between a parasite and the animal it lives
in is usually smaller than the virus's own deviation from both. Composition alone
therefore cannot be used to call a sequence a hyperparasite.

Two things would have to change for the approach to work. First, use the right
compartment: the mitovirus result shows that where the virus translates matters
more than whose genome it sits in. Second, do not use composition on its own —
pair it with phylogenetic signal, or with coverage and assembly-graph evidence
from the samples themselves, which is what the original proposal asked for and
what public assemblies cannot give.

For microsporidia the practical conclusion is that the search has to be done in
raw sequencing data from infected hosts, not in finished assemblies. The
assemblies have already had their non-microsporidian contigs removed.

## Limitations

- Microsporidia span GC3 0.18 to 0.76, wider than any other group here. That
  makes them a magnet for any AT-rich sequence, which is precisely the artefact
  seen in the screen.
- 18 virus–parasite pairs is a small sample; the binomial test has little power
  to detect a weak effect.
- Variant genetic codes (fungal and plant mitochondria, some ciliates) are not
  modelled; such codons are dropped rather than reassigned.
- Only one assembly per species, and for large genomes only a sample of coding
  sequences, is used. Codon usage converges quickly, but strand- and
  expression-related variation within a genome is averaged away.
- Host labels come from free-text `/host` fields, which are inconsistent; 77
  viruses have no host at all and 87 resolve to oomycetes rather than true fungi.

## Reproducing

```bash
conda env create -f environment.yml
conda activate microsporidia-viruses
bash run_all.sh
```

About 45 minutes, nearly all of it waiting on NCBI. The scripts cache every
download, so a second run is quick.

| script | does |
|---|---|
| `00_download.py` | fetches viral and cellular coding sequences and the mitochondrial panel |
| `01_label_viruses.py` | reads `/host` from each record and resolves it against NCBI Taxonomy |
| `02_composition.py` | turns each genome into its 59-number codon vector |
| `03_tests.py` | blocks A–E, writes `results/stats.txt` |
| `04_screen_microsporidia.py` | the screen of host-less viruses |
| `05_figures.py` | figures 1–3 |

Permutation tests use 9,999 shuffles and seed 42 throughout; *p* is
(1 + #{null ≥ observed}) / (N + 1).
