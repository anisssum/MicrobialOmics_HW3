# Can a hyperparasite be recognised by its codon usage?

**Anna Chesnokova** · Microbial Omics, project 3

## Question

Parasites coevolve with their hosts, so a virus replicating inside a parasite
should carry the parasite's signature rather than that of the animal around it:
it builds its proteins on the parasite's ribosomes, from the parasite's pool of
tRNAs and nucleotides. If that signature is strong enough, a hyperparasite could
be predicted from sequence alone. This work tests that rule quantitatively, and
the answer is that the signature is real, much smaller than it first appears,
and not usable.

**H0.** A virus's codon usage says nothing about the cell it replicates in.
**H1.** The virus follows that cell, and a hyperparasite can be told from a
virus of the animal by composition alone.

## Why the question had to be reframed

The brief asked for mining samples with microsporidian infections. Querying NCBI
nucleotide for each of the 53 microsporidian genera — searching the word
"Microsporidia" is not enough, because a viral record carries the host's genus
and not the name of the phylum — returns 174 viral records, of which **two** name
a microsporidium as their host: *Antonospora locustae* virus 1 (NC_035189.1) and
Parvovirus ordospora4990 (BK066764.1). Two, for a phylum of more than 1,700
described species; the rest are viruses of the animals, from co-infection
studies. The search is kept in `data/microsporidia_virus_search.tsv`.

This is a negative result about the literature, not a proof: the search covers
nucleotide records whose host field names one of 53 genera, so a virus described
only in a paper, deposited without a `/host`, or found in a genus not on the
list would be missed. What can be said is that a genus-wide nucleotide search
finds two.

Two viruses cannot calibrate a rule and can test one. The rule is therefore
calibrated on the viruses of other unicellular eukaryotic parasites, which are
well described, and then checked against both viruses of microsporidia.

## Data and method

**556 viral genomes** from eight RefSeq families — Orthototiviridae,
Pseudototiviridae, Narnaviridae, Mitoviridae, Partitiviridae, Botourmiaviridae,
Leishbuviridae, Picobirnaviridae — chosen because each
contains viruses of several kingdoms, so comparing host types does not mean
comparing viral lineages.

**111 cellular genomes**: 47 microsporidia, 12 parasitic protists, 12 fungi, 12
animals, 7 plants, 1 oomycete, 4 free-living protists, and 16 mitochondrial
genomes. Mitochondria are included because mitoviruses replicate inside the
organelle.

**Homology groups.** All 678 viral proteins were clustered with MMseqs2 into
**152 homology groups**, which join the 556 genomes into **133 clusters**. These
are the units of independence: two viruses sharing a protein family are not two
observations about whether composition follows a host.

**Feature.** Each genome is reduced to 59 numbers, the share of every codon
within its synonymous family — how a genome spells its proteins, not which
proteins it encodes. Distances are Euclidean, and every conclusion was also
checked under a centred-log-ratio (Aitchison) geometry appropriate to
proportions.

**Baseline.** A percentile is not a property of a virus. A genome in the middle
of the panel scores high against every virus, and this panel is 47 microsporidia
out of 95 nuclear genomes, so the central genomes — the fungi and plants that
are the true hosts — are flattered. The null is therefore the same host genomes
dealt out to the wrong viruses, not a uniform distribution. About 25 comparisons
are reported and none is corrected for the others.

## Results

**1. The signal is real but small.** For 148 viruses whose annotated host is in
the panel, the true host reaches mean percentile **0.712** against a
panel-matched baseline of **0.671** (9,999 permutations, *p* = 0.005). Against a
uniform 0.5 the gain would look like 0.21; against the right baseline it is
**0.04**.

**2. It does not survive the correct unit of analysis.** Those 148 viruses come
from only **23 distinct host genomes** — *Fusarium graminearum* ×24,
*Rhizoctonia solani* ×23, *Botrytis cinerea* ×19, *Sclerotinia sclerotiorum*
×18 — and 61 homology clusters. Aggregated to one observation per host genome:
**0.622 against 0.576, Wilcoxon *p* = 0.205.** The virus-level significance is
largely a statement about which moulds have been sequenced often.

**3. The host coupling is weak and imprecisely known.** Virus GC3 on host GC3
gives slope **0.227 (95 % CI 0.056–0.397), *r*² = 0.045**. Per host genome the
slope falls to 0.146 (*p* = 0.17). "A virus moves a fifth of the way toward its
host" is a point estimate consistent with anything from a twentieth to two
fifths.

**4. The project's question: no usable answer.** Of 18 viruses of parasitic
protists, **8 are closer to their parasite** than to the animal (binomial
*p* = 0.76) under Euclidean distance and **11 of 18** under Aitchison geometry.
The count moves with the metric, so it is not a finding either way. The test
rejects only at 13 of 18; its power against a rule holding 70 % of the time is
0.53. This is an underpowered test, **not evidence for H0**. The 18 pairs also
rest on 6 parasite genomes, and 7 of them use a congener's genome because the
named host has none.

**5. Compartment matters more than organism.** Each viral family was compared
with its own hosts' typicality. Mitoviruses, which translate inside
mitochondria, reach **0.532 against a baseline of 0.687** — they fall *below*
what their own hosts reach against random viruses — while every cytoplasmic
family rises above its baseline (Botourmiaviridae 0.883 vs 0.697,
Partitiviridae 0.830 vs 0.750, Orthototiviridae 0.799 vs 0.566). The direct
nucleus-versus-mitochondrion test (12 of 20) carries no weight: those 20
mitoviruses come from two host organisms.

**6. On the two real hyperparasites.** Parvovirus ordospora4990 sits closer to
*Daphnia magna* (0.771) than to its own host *Ordospora colligata* (0.958);
*Antonospora locustae* virus 1 sits closer to the locust (0.835) than to the
nearest member of its host's family (1.104). With *n* = 2, one of which needs a
stand-in whose choice changes the answer, this is an illustration, not a result.

## Why it is so weak

Three quarters of the distance between a virus and a genome is the gap in GC3
(*r*² = 0.751 across all virus–genome pairs; a description of the metric, not a
statistic). Against its own baseline the full codon vector gains **+0.05** per
host genome, GC alone +0.04 and GC3 alone +0.02 — so codon usage carries a
little more than base composition, and all of it is small. Meanwhile the viral
genomes are tiny: a median of one coding sequence and about 700 codons spread
over 59 cells, so a large part of every distance is counting noise.

## Conclusion

The idea is right in direction and wrong in magnitude. A compositional trace of
the host exists, but it is of the order of hundredths of a percentile point, it
is not separable from which hosts happen to have been sequenced most, and it
cannot call a sequence a hyperparasite. The one robust pattern is about
compartment rather than organism: a virus's composition tracks where it
translates.

For microsporidia the practical conclusion is that the search must be done in
raw sequencing data from infected hosts. Finished assemblies have had their
foreign contigs removed, which is also why the screen of unlabelled viruses
returns only artefacts: 19 of 80 host-less viruses land on a microsporidium, but
their median GC3 is 0.31 against 0.52 for the rest and 12 of the 19 are
mitoviruses — AT-rich sequences matched to the one group of nuclear genomes as
AT-rich as a fungal mitochondrion.

## Limitations

- 23 independent host genomes, 18 virus–parasite pairs and 2 microsporidian
  viruses are small samples; most *p*-values here are reported to show how
  little they constrain.
- About 25 comparisons, no correction applied.
- Viral codon vectors are estimated from very few codons; no uncertainty is
  propagated into the distances.
- Variant genetic codes are not modelled; such codons are dropped.
- Host labels come from free-text `/host` fields; 37 of 556 viruses had the host
  parsed from the virus's own name instead, and 77 have no host at all.
- The panel is what NCBI annotates: 58 of 105 microsporidian assemblies were
  dropped for having too little annotated coding sequence, which biases the
  panel toward well-studied genera.
