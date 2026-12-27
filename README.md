# Can a hyperparasite be recognised by its codon usage?

**Microbial Omics, project 3 — Anna Chesnokova**

A virus that replicates inside a parasite builds its proteins on the parasite's
ribosomes, from the parasite's pool of tRNAs and nucleotides. If that leaves a
mark on the virus's own sequence, a hyperparasite should be recognisable without
ever culturing it. This project tests that idea on the parasite–virus pairs that
are already known, and then on the only two viruses of microsporidia that exist.

**Answer: the mark is real, far smaller than it first looks, and not usable.**
Against a baseline matched to the panel the true host gains 0.04 of a percentile
point, and once the 148 viruses are collapsed to the 23 distinct host genomes
behind them the gain is no longer significant. For the specific question — the
parasite or the animal? — the test is underpowered and its answer moves with the
choice of metric. `abstract.md` is the standalone write-up; this file is the
guide to the repository.

---

## Why the question had to be reframed

The project was proposed as data mining for viral, microsporidian and host genes
in samples with microsporidian infections. Querying NCBI nucleotide for each of
the 53 microsporidian genera — searching the word "Microsporidia" is not enough,
because a viral record carries the host's genus and not the name of the phylum —
returns 174 viral records, of which **two** name a microsporidium as their host:

| virus | accession | host | its animal |
|---|---|---|---|
| *Antonospora locustae* virus 1 | NC_035189.1 | *Antonospora locustae* | locust |
| Parvovirus ordospora4990 | BK066764.1 | *Ordospora colligata* | *Daphnia* |

The other 172 records are viruses of the animals the microsporidia infect —
Deformed wing virus, Black queen cell virus, Lake Sinai virus — from
co-infection studies. The full search is in
`data/microsporidia_virus_search.tsv`.

This is a statement about what a genus-wide nucleotide search finds, not a proof
that no others exist: a virus described only in a paper, deposited with no
`/host` field, or found in a genus outside the list would be missed.

Viruses of other unicellular eukaryotic parasites, by contrast, are well
described: *Trichomonas vaginalis* virus (NC_003824), *Giardia lamblia* virus
(NC_003555), *Leishmania* RNA virus 1 and 2 (NC_002063, NC_002064),
*Cryptosporidium parvum* virus 1 (NC_038843), and narna-, mito- and
leishbuviruses in trypanosomatids
([Gómez-Arreaza et al. 2017](https://doi.org/10.1016/j.actatropica.2016.11.028);
[Zhao et al. 2023](https://doi.org/10.1128/mbio.02642-22);
[Lafleur & Olivier 2022](https://doi.org/10.1371/journal.ppat.1010910)).

Two viruses cannot calibrate a rule and can test one. So the rule is calibrated
where there is data and then checked against both viruses of microsporidia.

**What this reframing does not do.** The brief asked for an *evolutionary*
similarity — shared ancestry. Codon usage is not that; it is physiological and
mutational, and a virus can share a host's codon bias with no shared ancestry at
all. This project therefore tests a weaker, cheaper proxy for the instructor's
hypothesis, not the hypothesis itself. The homology groups the brief asked for
are computed (`scripts/02b_homology.py`) and used — but as the unit of
statistical independence, not as a phylogenetic test.

## Hypotheses

**H0.** A virus's codon usage says nothing about which cell it replicates in. A
virus of a parasite is no closer to the parasite than to the animal around it.

**H1.** A virus borrows its host's translation machinery, so its synonymous
codon usage follows that cell, and a hyperparasite can be told from a virus of
the animal by composition alone.

## Data

| | |
|---|---|
| Viral genomes | **556** with coding sequences, from 8 RefSeq families |
| Homology groups / clusters | **152** groups joining them into **133** clusters |
| Cellular genomes | **111** |
| Feature | 59 numbers: the share of each codon within its synonymous family |

The eight families — Orthototiviridae, Pseudototiviridae, Narnaviridae,
Mitoviridae, Partitiviridae, Botourmiaviridae, Leishbuviridae, Picobirnaviridae
— each contain viruses of several kingdoms, so the comparison between host types
is controlled for the phylogeny of the viruses themselves.

The cellular panel: 47 microsporidia (every species with an assembly and enough
annotated coding sequence — 58 of 105 were dropped for having too little, which
biases the panel toward well-studied genera), 12 parasitic protists, 12 fungi,
12 animals, 7 plants, 1 oomycete, 4 free-living protists, and **16 mitochondrial
genomes**. Mitochondria are there because mitoviruses replicate inside the
organelle.

Everything is fetched through NCBI E-utilities; the Datasets API and
ftp.ncbi.nlm.nih.gov are not reachable from the analysis container. Host labels
are read from each record's `/host` qualifier and resolved against NCBI
Taxonomy; where that field is absent, 37 of 556 fall back to parsing the virus's
own name. The only curated list is which protist genera are parasites of
animals, because taxonomy records no lifestyle.

## Two things that decide whether any number here means anything

**The baseline.** A genome's percentile is not a property of the virus. A genome
sitting in the middle of the panel scores a high percentile against every virus,
whatever its host — and this panel is 47 microsporidia out of 95 nuclear
genomes, compositional outliers that push the central genomes up. The null must
therefore be *the same host genomes dealt out to the wrong viruses*, not a
uniform distribution. Using 0.5 would inflate the effect roughly fivefold.

**The unit.** 148 viruses with a host in the panel come from only 23 distinct
host genomes, and viruses sharing a protein family are not independent either.
Every test below is reported twice: per virus, which overstates the evidence,
and per host genome or homology cluster, which is what can be defended.

About 25 comparisons are reported in total and none is corrected for the others.

## Results

**A — does composition point at the host?**

| | |
|---|---|
| mean percentile of the true host | **0.712** |
| same genomes dealt to the wrong viruses | 0.671 ± 0.016, *p* = 0.005 |
| per host genome (*n* = 23) | **0.622 vs 0.576, Wilcoxon *p* = 0.205** |
| GC3 of virus on GC3 of host | slope 0.227, 95 % CI 0.056–0.397, *r*² = 0.045 |
| the same per host genome | slope 0.146, *p* = 0.17 |

The signal exists at virus level and vanishes at host level. The 148 viruses are
not 148 observations: *Fusarium graminearum* ×24, *Rhizoctonia solani* ×23,
*Botrytis cinerea* ×19, *Sclerotinia sclerotiorum* ×18, *Penicillium
chrysogenum* ×11.

By family, each against the typicality of its own hosts:

| family | viruses / hosts | observed | its hosts' baseline |
|---|---|---|---|
| Botourmiaviridae | 31 / 6 | 0.883 | 0.697 |
| Partitiviridae | 34 / 7 | 0.830 | 0.750 |
| Orthototiviridae | 8 / 5 | 0.799 | 0.566 |
| Pseudototiviridae | 17 / 10 | 0.680 | 0.602 |
| Narnaviridae | 7 / 5 | 0.628 | 0.640 |
| **Mitoviridae** | 43 / 7 | **0.532** | **0.687** |

**B — the project's question: parasite or animal?**

**8 of 18 are closer to the parasite** (binomial *p* = 0.76) under Euclidean
distance, and **11 of 18** under an Aitchison geometry on the same vectors. The
count moves with the metric, so it is not a finding either way.

The test rejects only at 13 of 18. Its power against a rule that holds 70 % of
the time is 0.53, and 0.21 against 60 %. **This is an underpowered test, not
evidence for H0.** The 18 pairs rest on 6 parasite genomes, 4 animal genomes and
10 homology clusters, and 7 of 18 use a congener's genome because the named host
has none (*E. brunetti* and *E. stiedai* → *E. tenella*; *L. aethiopica* and
*L. major* → *L. braziliensis*; *L. moramango* → *L. seymouri*).

What pattern there is follows GC: the rule works where the parasite is AT-rich
and the animal is not (*Trichomonas* 4/5 at GC3 0.33, *Cryptosporidium* 2/2 at
0.24) and fails for the GC-rich trypanosomatids (*Leishmania* 0/3 at GC3 0.69,
its viruses at 0.40–0.45, closer to the human).

**C — compartment.**
Mitoviruses were compared with the nucleus and the mitochondrion of the same
host: 12 of 20 closer to the mitochondrion. That test carries no weight — those
20 mitoviruses come from **two** host organisms (*Rhizoctonia solani* ×12,
*Sclerotinia sclerotiorum* ×8), so it is two contrasts, not twenty. The evidence
for the compartment is block A's family table instead, where mitoviruses sit
0.15 *below* their own hosts' baseline while every cytoplasmic family sits above
it.

**D — is it more than base composition?** Per host genome, each against its own
baseline:

| feature | observed | baseline | gain |
|---|---|---|---|
| GC only | 0.602 | 0.558 | +0.04 |
| GC3 only | 0.545 | 0.523 | +0.02 |
| synonymous codon usage | 0.622 | 0.576 | +0.05 |

Codon usage carries a little more than base composition, and all of it is small.
Across all virus–genome pairs, distance against |ΔGC3| gives *r*² = 0.751 — a
description of the metric, not a statistic, since every virus and genome appears
in it hundreds of times.

**E — the two viruses of microsporidia.**

| virus | d to its microsporidium | d to the animal | closer to |
|---|---|---|---|
| Parvovirus ordospora4990 | 0.958 (*Ordospora colligata*) | 0.771 (*Daphnia magna*) | the animal |
| *Antonospora locustae* virus 1 | 1.104 (stand-in) | 0.835 (*Locusta migratoria*) | the animal |

Only the first is decisive: both its genomes are real. *Antonospora locustae* has
no annotated coding sequence, and which relative stands in decides the answer —
its own family, Nosematidae, puts the virus with the locust, while the single
closest of all 47 microsporidia puts it with the microsporidia. The taxonomic
stand-in is used, because picking the best of 47 candidates to race against one
animal is not a test. With *n* = 2 this is an illustration, not a result.

**The screen of unlabelled viruses — negative.** Of the 80 viruses whose record
names no host, 19 land on a microsporidium. Their median GC3 is 0.31 against
0.52 for the rest and 12 of the 19 are mitoviruses: AT-rich sequences matched to
the one group of nuclear genomes as AT-rich as a fungal mitochondrion. The top
hits are *Ophiostoma* mitovirus 6 next to *Hepatospora eriocheir*, Black
raspberry virus F next to *Encephalitozoon hellem*, and *Leishmania* RNA virus 1
next to *Trachipleistophora hominis*. The remaining 7 non-mitoviruses were not
individually assessed.

## Figures

`results/figures/Fig1_composition_space.png` — the panel, the host coupling at
both levels, and the true host against a matched baseline.

`results/figures/Fig2_hypothesis_test.png` — the parasite-or-animal comparison
under two geometries, each family against its own hosts' baseline, and the
feature sets.

`results/figures/Fig3_microsporidia_screen.png` — what the host-less viruses sit
closest to, and why the microsporidian hits are artefacts.

## What this means

Coevolution does leave a compositional trace, but of the order of hundredths of
a percentile point, and it is not separable from which hosts happen to have been
sequenced most often. Composition alone cannot call a sequence a hyperparasite.
The one pattern that survives every correction is about compartment rather than
organism: a virus's composition tracks where it translates, not whose genome it
was found in.

For microsporidia the practical conclusion is that the search has to be done in
raw sequencing data from infected hosts; finished assemblies have already had
their non-microsporidian contigs removed.

The single most useful extension would be to replace composition with homology:
the groups are already computed, and asking whether a virus's protein tree
follows the parasite or the animal would test the instructor's actual
hypothesis.

## Limitations

- 23 independent host genomes, 18 virus–parasite pairs, 2 microsporidian
  viruses. Most *p*-values here show how little the data constrain.
- About 25 comparisons, no correction applied.
- Viral genomes are tiny — a median of one coding sequence, ~700 codons over 59
  cells — so much of every distance is counting noise, and no uncertainty is
  propagated into the distances.
- Microsporidia span GC3 0.18–0.76 and are nearly half the panel, which makes
  them a magnet for any AT-rich sequence.
- Variant genetic codes (fungal and plant mitochondria, some ciliates) are not
  modelled; such codons are dropped rather than reassigned.
- 58 of 105 microsporidian assemblies were dropped for too little annotated CDS.
- A clean rerun will not reproduce these counts exactly: NCBI returns records in
  an order that is not stable, searches are capped at a fixed `retmax`, and the
  `assembly` E-utility is being retired. The committed snapshot
  (`data/features_*.tsv`, `data/viruses_labelled.tsv`,
  `data/virus_clusters.tsv`) reproduces every number in `results/stats.txt`
  from `03_tests.py` onward.

## Reproducing

```bash
conda env create -f environment.yml
conda activate microsporidia-viruses
bash run_all.sh
```

About 45 minutes, nearly all of it waiting on NCBI. Downloads are cached.

| script | does |
|---|---|
| `00_download.py` | viral and cellular coding sequences, the mitochondrial panel, and the genus-wide search for viruses of microsporidia |
| `01_label_viruses.py` | reads `/host` from each record and resolves it against NCBI Taxonomy |
| `02_composition.py` | turns each genome into its 59-number codon vector |
| `02b_homology.py` | clusters the viral proteins into homology groups and joins genomes into clusters of shared homology |
| `03_tests.py` | blocks A–E against panel-matched baselines, at virus and host level; writes `results/stats.txt` |
| `04_screen_microsporidia.py` | the screen of host-less viruses |
| `05_figures.py` | figures 1–3 |
| `06_slides.py` | the three-slide deck |

Permutation tests use 9,999 shuffles and seed 42; *p* is
(1 + #{null ≥ observed}) / (N + 1). MMseqs2 is needed by `02b_homology.py`; set
`MMSEQS` if it is not on `PATH`.
