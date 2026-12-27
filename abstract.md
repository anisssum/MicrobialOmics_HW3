# Can a hyperparasite be recognised by its codon usage?

**Anna Chesnokova** · Microbial Omics, project 3
Repository: scripts, data snapshot, figures and slides in this directory.

## Question

Parasites coevolve with their hosts, so a virus replicating inside a parasite
should carry the parasite's signature rather than that of the animal around it:
it builds its proteins on the parasite's ribosomes, from the parasite's pool of
tRNAs and nucleotides. If that signature is strong enough, a hyperparasite could
be predicted from sequence alone, with no culture and no experiment. This work
tests that rule quantitatively.

**H0.** A virus's codon usage says nothing about the cell it replicates in; a
virus of a parasite is no closer to the parasite than to the animal around it.

**H1.** The virus follows the cell it replicates in, and a hyperparasite can be
told from a virus of the animal by composition alone.

## Why the question had to be reframed

The project was proposed as mining samples with microsporidian infections for
host, microsporidian and viral genes. That is not possible on public data, and
the reason is itself a finding.

Querying NCBI nucleotide for each of the 53 microsporidian genera — searching
the word "Microsporidia" is not enough, because a viral record carries the
host's genus and not the name of the phylum — returns 172 viral records, of
which exactly **two** name a microsporidium as their host:

| virus | accession | host | the animal its host lives in |
|---|---|---|---|
| *Antonospora locustae* virus 1 | NC_035189.1 | *Antonospora locustae* | locust |
| Parvovirus ordospora4990 | BK066764.1 | *Ordospora colligata* | *Daphnia* |

Two viruses for a phylum of more than 1,700 described species. The other 170
records are viruses of the animals the microsporidia infect, reported from
co-infection studies. The full search is kept in
`data/microsporidia_virus_search.tsv`.

Two viruses are too few to calibrate a rule on and enough to test one with. The
rule is therefore calibrated where data exist — on the viruses of other
unicellular eukaryotic parasites, which are well described — and then checked
against both viruses of microsporidia that exist.

## Data and method

**556 viral genomes** from eight RefSeq families — Totiviridae,
Pseudototiviridae, Narnaviridae, Mitoviridae, Partitiviridae, Botourmiaviridae,
Leishbuviridae, Picobirnaviridae — chosen because each of them contains viruses
of several kingdoms. The comparison between host types is therefore controlled
for the phylogeny of the viruses themselves.

**111 cellular genomes**: 47 microsporidia (every species with a genome assembly
and enough annotated coding sequence), 12 parasitic protists, 12 fungi, 12
animals, 7 plants, 1 oomycete, 4 free-living protists, and 16 mitochondrial
genomes. The mitochondria are included because mitoviruses replicate inside the
organelle, and comparing them with nuclear genes asks the wrong question.

**Feature.** Each genome is reduced to 59 numbers: the share of every codon
within its synonymous family. Written this way the vector describes how a genome
spells its proteins, not which proteins it encodes.

**Labels.** Host classes are read from each record's own `/host` qualifier and
resolved against NCBI Taxonomy. The only curated list is which protist genera
are parasites of animals, because taxonomy records no lifestyle.

All sequences are fetched through NCBI E-utilities. Permutation tests use 9,999
shuffles and seed 42; *p* = (1 + #{null ≥ observed}) / (N + 1).

## Results

**1. The signal exists.** For the 148 viruses whose annotated host is in the
panel, that host ranks at mean percentile **0.712** among 95 nuclear genomes,
against 0.500 expected by chance (*p* = 0.0001).

**2. The signal is weak.** Regressing the virus's GC3 on its host's gives a
slope of **0.227** (*r* = 0.21, *p* = 0.009): a virus moves only about a fifth
of the way toward its host's composition. The true host is the single closest
genome for only 1.4 % of them.

**3. The project's question gets a negative answer.** Of 18 viruses of parasitic
protists, only **8 are closer to their parasite** than to the animal the
parasite lives in (binomial *p* = 0.76). The pattern is not random: the rule
works where the parasite is AT-rich and the animal is not (*Trichomonas
vaginalis* 4/5, *Cryptosporidium parvum* 2/2) and fails completely for the
GC-rich trypanosomatids — *Leishmania* sits at GC3 0.69 while its own virus sits
at 0.40–0.45, closer to the human it infects.

**4. Compartment matters more than organism.** Mitoviruses, which translate
inside mitochondria, fall to chance against nuclear genomes (percentile 0.532,
*n* = 43), while every cytoplasmic family stays between 0.63 and 0.88. Where a
virus translates matters more than whose genome it was found in.

**5. On the real hyperparasites: 0 of 2.** Parvovirus ordospora4990 sits closer
to *Daphnia magna* (0.771) than to its own host *Ordospora colligata* (0.958);
*Antonospora locustae* virus 1 sits closer to the locust (0.835) than to the
nearest member of its host's family (1.104). The nearest genome of all is
*Botrytis cinerea* for the first and *Vitis vinifera* for the second — the
method is not imprecise, it points elsewhere. Only the first pair is decisive,
since *Antonospora locustae* has no annotated coding sequence and, with *n* = 2,
the choice of stand-in decides the answer; the stand-in is chosen by taxonomy
rather than by distance, because picking the closest of 47 microsporidia to race
against a single animal would not be a test.

## Why it fails

Three quarters of the distance between a virus and a genome is explained by the
gap in GC3 alone (*r*² = 0.751 over 52,820 virus–genome pairs). The full codon
vector reaches 0.712 against 0.632 for GC alone, so there is information beyond
base composition, but not much of it. Meanwhile the compositional gap between a
parasite and the animal it lives in is usually smaller than the virus's own
deviation from both.

## Conclusion

The idea is right in direction and wrong in magnitude. Coevolution does leave a
compositional trace, strongly enough to be seen across 148 viruses, but it is
far too weak to call a sequence a hyperparasite. Two things would have to change
for the approach to work: use the replication compartment rather than the
organism, and do not use composition alone — pair it with phylogenetic signal,
or with coverage and assembly-graph evidence from the samples themselves.

For microsporidia the practical conclusion is that the search has to be done in
raw sequencing data from infected hosts. Finished assemblies have already had
their non-microsporidian contigs removed, which is also why the screen of
unlabelled viruses returns only artefacts: 19 of the 80 host-less viruses land
on a microsporidium, but their median GC3 is 0.31 against 0.52 for the rest, and
12 of the 19 are mitoviruses — AT-rich sequences matched to the one group of
nuclear genomes as AT-rich as a fungal mitochondrion.

## Limitations

- Microsporidia span GC3 0.18 to 0.76, wider than any other group here, which
  makes them a magnet for any AT-rich sequence.
- 18 virus–parasite pairs, and 2 microsporidian viruses, are small samples.
- Variant genetic codes are not modelled; such codons are dropped rather than
  reassigned, which costs power in the compartment test.
- Host labels come from free-text `/host` fields: 77 viruses have none, and 87
  resolve to oomycetes rather than fungi.
