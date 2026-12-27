"""
Test the hypothesis.

H0  a virus's codon usage says nothing about the cell it replicates in, so a
    virus of a parasite is no closer to the parasite than to the animal around it.
H1  a virus borrows its host's translation machinery, so its synonymous codon
    usage follows the cell it replicates in, and a hyperparasite can be told
    from a virus of the animal by composition alone.

Two things decide whether a number here means anything.

The baseline. A genome's percentile is not a property of the virus alone: a
genome that sits in the middle of the panel scores a high percentile against
every virus, whatever its host. The panel is nearly half microsporidia, which
are compositional outliers, so the central genomes - the very fungi and plants
that are the true hosts - are flattered. The null must therefore be the same
genomes assigned to the wrong viruses, not a uniform distribution.

The unit. 148 viruses with a host in the panel come from only 23 distinct host
genomes, and viruses that share a protein family are not independent either.
Every test is therefore reported twice: once per virus, which overstates the
evidence, and once per cluster, which is what can be defended.

Blocks:
    A  does composition point at the host at all, against the right baseline?
    B  viruses of parasitic protists: the parasite, or the animal around it?
    C  mitoviruses: the host nucleus, or the host mitochondrion?
    D  how much of it is base composition alone?
    E  the two viruses of microsporidia that exist

Input   data/features_viral.tsv, data/features_cellular.tsv,
        data/viruses_labelled.tsv, data/raw/cellular_index.tsv,
        data/virus_clusters.tsv
Output  results/tables/*.tsv, results/stats.txt
"""
import sys
from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).parent))
SYN_CODONS = import_module("02_composition").SYN_CODONS

TAB = Path("results/tables")
TAB.mkdir(parents=True, exist_ok=True)
STATS = Path("results/stats.txt")
NPERM, SEED = 9999, 42
rng = np.random.default_rng(SEED)
_log = []

# How many comparisons this script reports, stated so that a reader can judge
# them together rather than one at a time.
N_REPORTED_TESTS = 25


def say(text=""):
    print(text)
    _log.append(text)


def slugify(series):
    return series.str.replace(r"[^A-Za-z0-9]+", "_", regex=True).str.strip("_")


def load():
    vir = pd.read_csv("data/features_viral.tsv", sep="\t")
    cel = pd.read_csv("data/features_cellular.tsv", sep="\t")
    lab = pd.read_csv("data/viruses_labelled.tsv", sep="\t", low_memory=False)
    idx = pd.read_csv("data/raw/cellular_index.tsv", sep="\t")
    idx["slug"] = np.where(idx.role.eq("mitochondrion"),
                           slugify(idx.organism.str.replace(r"\s*\(mitochondrion\)", "",
                                                            regex=True)) + "__mito",
                           slugify(idx.organism))
    idx["species"] = idx.organism.str.replace(r"\s*\(mitochondrion\)", "", regex=True)
    cel = cel.merge(idx[["slug", "species", "role", "animal_host"]].drop_duplicates("slug"),
                    left_on="id", right_on="slug", how="left")
    vir = vir.merge(lab, left_on="id", right_on="acc", how="left")
    vir["family"] = vir.lineage.str.extract(r"(\w+viridae)")
    clusters = Path("data/virus_clusters.tsv")
    if clusters.exists():
        vc = pd.read_csv(clusters, sep="\t")
        vir = vir.merge(vc[["genome", "cluster"]], left_on="id", right_on="genome",
                        how="left").drop(columns="genome")
    else:
        vir["cluster"] = vir.id
    vir["cluster"] = vir.cluster.fillna(vir.id)
    return vir, cel


def distances(vir, cel, cols):
    V = vir[cols].to_numpy(float)
    C = cel[cols].to_numpy(float)
    d = np.sqrt(((V[:, None, :] - C[None, :, :]) ** 2).sum(axis=2))
    return pd.DataFrame(d, index=vir.id.values, columns=cel.id.values)


def clr_within_families(frame, pseudocount=1e-3):
    """Aitchison geometry: these vectors are proportions, so take the centred
    log ratio inside every synonymous family before measuring distance."""
    from itertools import groupby
    comp = import_module("02_composition")
    out = []
    for aa in sorted(comp.FAMILIES):
        fam = sorted(comp.FAMILIES[aa])
        block = frame[fam].to_numpy(float) + pseudocount
        block = block / block.sum(axis=1, keepdims=True)
        logs = np.log(block)
        out.append(logs - logs.mean(axis=1, keepdims=True))
    return np.hstack(out)


def clr_distances(vir, cel):
    V, C = clr_within_families(vir), clr_within_families(cel)
    d = np.sqrt(((V[:, None, :] - C[None, :, :]) ** 2).sum(axis=2))
    return pd.DataFrame(d, index=vir.id.values, columns=cel.id.values)


def host_in_panel(vir, cel, roles=("parasite", "animal", "fungus", "free_protist",
                                   "oomycete", "plant", "microsporidium")):
    nuc = cel[cel.role.isin(roles)].dropna(subset=["species"])
    by_species = dict(zip(nuc.species, nuc.id))
    by_genus = {}
    for sp, cid in zip(nuc.species, nuc.id):
        by_genus.setdefault(sp.split()[0], cid)
    out = {}
    for vid, host in zip(vir.id, vir.host_name):
        if not isinstance(host, str) or not host:
            continue
        if host in by_species:
            out[vid] = (by_species[host], "species")
        elif host.split()[0] in by_genus:
            out[vid] = (by_genus[host.split()[0]], "genus")
    return out


def percentiles(D, nuc_ids):
    """Percentile of every genome for every virus: 1.0 = closest of all."""
    sub = D[nuc_ids]
    ranks = sub.rank(axis=1, method="average")
    return 1 - (ranks - 1) / (len(nuc_ids) - 1)


# ------------------------------------------------------------------ block A
def block_a(vir, cel, D, matched):
    nuc = cel[cel.role != "mitochondrion"]
    P = percentiles(D, list(nuc.id))

    rows = []
    for vid, (cid, level) in matched.items():
        rows.append(dict(acc=vid, host=cid, level=level,
                         d_true=float(D.loc[vid, cid]),
                         percentile=float(P.loc[vid, cid])))
    A = pd.DataFrame(rows)
    A = A.merge(vir[["id", "organism", "family", "host_class", "gc3", "cluster"]],
                left_on="acc", right_on="id").drop(columns="id")
    A = A.merge(cel[["id", "gc3"]].rename(columns={"gc3": "host_gc3"}),
                left_on="host", right_on="id").drop(columns="id")
    A["rank"] = (1 - A.percentile) * (len(nuc) - 1)
    A.to_csv(TAB / "host_rank.tsv", sep="\t", index=False)

    obs = A.percentile.mean()

    # a genome's typicality: the percentile it reaches against every virus,
    # whether or not it is the host. This is the baseline the observed value
    # has to beat.
    typicality = P.mean(axis=0)
    typ_of_hosts = float(typicality[A.host.values].mean())

    # null: the same host genomes dealt out to the wrong viruses
    hosts = A.host.to_numpy()
    null = np.empty(NPERM)
    Pv = P.loc[A.acc.values]
    for k in range(NPERM):
        shuffled = rng.permutation(hosts)
        null[k] = np.mean([Pv.iat[i, Pv.columns.get_loc(h)]
                           for i, h in enumerate(shuffled)])
    p_virus = (1 + (null >= obs).sum()) / (NPERM + 1)

    say("A. Does composition point at the host, against the right baseline?")
    say(f"   {len(A)} viruses whose annotated host is in the panel "
        f"({(A.level == 'species').sum()} matched to species, "
        f"{(A.level == 'genus').sum()} to genus), but only "
        f"{A.host.nunique()} distinct host genomes and "
        f"{A.cluster.nunique()} homology clusters behind them")
    say(f"   mean percentile of the true host {obs:.3f}")
    say(f"   same genomes dealt to the wrong viruses: {null.mean():.3f} "
        f"+/- {null.std():.3f}, p = {p_virus:.4g}")
    say(f"   (a uniform baseline would be 0.500; it is wrong here, because the "
        f"panel is {int((cel.role == 'microsporidium').sum())} microsporidia out of "
        f"{len(nuc)} nuclear genomes and the central genomes score high against "
        f"any virus)")

    # per host genome: the defensible unit
    per_host = A.groupby("host").percentile.mean()
    base = typicality[per_host.index]
    w = stats.wilcoxon(per_host.values, base.values, alternative="greater")
    say(f"   per host genome (n = {len(per_host)}): mean {per_host.mean():.3f} vs "
        f"its own typicality {base.mean():.3f}, Wilcoxon p = {w.pvalue:.3g}")
    top5 = A.host.value_counts().head(5)
    say("   the 148 viruses are not 148 observations: " +
        ", ".join(f"{h.replace('_', ' ')} x{n}" for h, n in top5.items()))

    # per homology cluster
    per_cluster = A.groupby("cluster").percentile.mean()
    say(f"   per homology cluster (n = {len(per_cluster)}): mean "
        f"{per_cluster.mean():.3f}")

    # GC3 coupling, at both levels
    gc_v = stats.pearsonr(A.host_gc3, A.gc3)
    fit_v = stats.linregress(A.host_gc3, A.gc3)
    half = stats.t.ppf(0.975, len(A) - 2) * fit_v.stderr
    say(f"   GC3 of virus on GC3 of host, per virus: slope {fit_v.slope:.3f} "
        f"(95% CI {fit_v.slope - half:.3f} to {fit_v.slope + half:.3f}), "
        f"r = {gc_v.statistic:.3f}, r2 = {gc_v.statistic ** 2:.3f}, "
        f"p = {gc_v.pvalue:.3g}")
    host_level = A.groupby("host").agg(host_gc3=("host_gc3", "first"),
                                       gc3=("gc3", "mean"))
    gc_h = stats.pearsonr(host_level.host_gc3, host_level.gc3)
    fit_h = stats.linregress(host_level.host_gc3, host_level.gc3)
    say(f"   the same per host genome (n = {len(host_level)}): slope "
        f"{fit_h.slope:.3f}, r = {gc_h.statistic:.3f}, p = {gc_h.pvalue:.3g}")

    for fam, grp in A.groupby("family"):
        if len(grp) >= 5:
            say(f"     {fam:20s} n = {len(grp):>3} viruses, "
                f"{grp.host.nunique():>2} hosts  mean percentile "
                f"{grp.percentile.mean():.3f}  (typicality of those hosts "
                f"{typicality[grp.host.unique()].mean():.3f})")

    pd.DataFrame(dict(genome=typicality.index, typicality=typicality.values)).to_csv(
        TAB / "genome_typicality.tsv", sep="\t", index=False)
    pd.DataFrame([dict(observed=obs, matched_baseline=float(null.mean()),
                       null_sd=float(null.std()), p=p_virus,
                       per_host_observed=float(per_host.mean()),
                       per_host_baseline=float(base.mean()),
                       per_host_p=float(w.pvalue), n_viruses=len(A),
                       n_hosts=int(A.host.nunique()),
                       n_clusters=int(A.cluster.nunique()))]).to_csv(
        TAB / "block_a_baseline.tsv", sep="\t", index=False)
    return A, typicality


# ------------------------------------------------------------------ block B
def block_b(vir, cel, D, D_clr):
    panel = (cel[cel.role != "mitochondrion"].dropna(subset=["species"])
             .drop_duplicates("species").set_index("species"))
    rows = []
    for _, v in vir[vir.host_class == "parasitic_protist"].iterrows():
        host = v.host_name
        if not isinstance(host, str) or not host:
            continue
        genus = host.split()[0]
        cand = panel[(panel.role == "parasite") & panel.index.str.startswith(genus)]
        if cand.empty:
            continue
        parasite = cand.index[0]
        animal = cand.iloc[0].animal_host
        if not isinstance(animal, str) or animal not in panel.index:
            continue
        pid, aid = panel.loc[parasite, "id"], panel.loc[animal, "id"]
        rows.append(dict(acc=v.id, virus=v.organism, family=v.family, host=host,
                         parasite_genome=parasite, substitute=parasite != host,
                         animal=animal, cluster=v.cluster,
                         d_parasite=float(D.loc[v.id, pid]),
                         d_animal=float(D.loc[v.id, aid]),
                         d_parasite_clr=float(D_clr.loc[v.id, pid]),
                         d_animal_clr=float(D_clr.loc[v.id, aid]),
                         virus_gc3=float(v.gc3),
                         parasite_gc3=float(panel.loc[parasite, "gc3"]),
                         animal_gc3=float(panel.loc[animal, "gc3"])))
    B = pd.DataFrame(rows)
    B["closer_to_parasite"] = B.d_parasite < B.d_animal
    B["closer_to_parasite_clr"] = B.d_parasite_clr < B.d_animal_clr
    B["log_ratio"] = np.log2(B.d_animal / B.d_parasite)
    B.to_csv(TAB / "hyperparasite_test.tsv", sep="\t", index=False)

    k, n = int(B.closer_to_parasite.sum()), len(B)
    binom = stats.binomtest(k, n, 0.5, alternative="greater")
    k_clr = int(B.closer_to_parasite_clr.sum())
    say("\nB. Viruses of parasitic protists: the parasite, or the animal around it?")
    say(f"   {k} of {n} are closer to the parasite, binomial p = {binom.pvalue:.4g}")
    say(f"   under an Aitchison geometry on the same data: {k_clr} of {n}. "
        f"The answer moves with the metric, so it is not a finding either way.")

    # what this test could have detected
    need = min(x for x in range(n + 1)
               if stats.binomtest(x, n, 0.5, alternative="greater").pvalue <= 0.05)
    say(f"   the test rejects only at {need} of {n}; its power against a rule that "
        f"holds 70% of the time is "
        f"{1 - stats.binom.cdf(need - 1, n, 0.70):.2f}, and against 60% it is "
        f"{1 - stats.binom.cdf(need - 1, n, 0.60):.2f}. A real but imperfect rule "
        f"would have been missed. This is an underpowered test, not evidence for H0.")

    say(f"   the {n} pairs rest on {B.parasite_genome.nunique()} parasite genomes, "
        f"{B.animal.nunique()} animal genomes and {B.cluster.nunique()} homology "
        f"clusters; {int(B.substitute.sum())} of {n} use a congener's genome because "
        f"the named host has none")
    for host, grp in B.groupby("host"):
        sub = " (substitute)" if grp.substitute.iloc[0] else ""
        say(f"     {host:26s} {int(grp.closer_to_parasite.sum())}/{len(grp)} -> "
            f"{grp.parasite_genome.iloc[0]}{sub}; GC3 host "
            f"{grp.parasite_gc3.iloc[0]:.2f}, virus {grp.virus_gc3.mean():.2f}, "
            f"animal {grp.animal_gc3.iloc[0]:.2f}")
    return B


# ------------------------------------------------------------------ block C
def block_c(vir, cel, D):
    mito = cel[cel.role == "mitochondrion"].drop_duplicates("species").set_index("species")
    nuc = (cel[cel.role != "mitochondrion"].dropna(subset=["species"])
           .drop_duplicates("species").set_index("species"))
    rows = []
    for _, v in vir.iterrows():
        host = v.host_name
        if not isinstance(host, str) or host not in mito.index or host not in nuc.index:
            continue
        rows.append(dict(acc=v.id, virus=v.organism, family=v.family, host=host,
                         cluster=v.cluster,
                         d_mito=float(D.loc[v.id, mito.loc[host, "id"]]),
                         d_nucleus=float(D.loc[v.id, nuc.loc[host, "id"]]),
                         mito_gc3=float(mito.loc[host, "gc3"]),
                         nuc_gc3=float(nuc.loc[host, "gc3"]),
                         virus_gc3=float(v.gc3)))
    C = pd.DataFrame(rows)
    if C.empty:
        say("\nC. no virus could be compared with both compartments of its host")
        return C
    C["closer_to_mito"] = C.d_mito < C.d_nucleus
    C.to_csv(TAB / "compartment_test.tsv", sep="\t", index=False)
    say("\nC. Host nucleus or host mitochondrion?")
    mitovir = C[C.family == "Mitoviridae"]
    if len(mitovir):
        k, n = int(mitovir.closer_to_mito.sum()), len(mitovir)
        say(f"   mitoviruses {k}/{n} closer to the mitochondrion, "
            f"binomial p = "
            f"{stats.binomtest(k, n, 0.5, alternative='greater').pvalue:.3g}")
        say(f"   but those {n} mitoviruses come from only "
            f"{mitovir.host.nunique()} host organisms "
            f"({', '.join(f'{h} x{c}' for h, c in mitovir.host.value_counts().items())}) "
            f"and {mitovir.cluster.nunique()} homology clusters. That is "
            f"{mitovir.host.nunique()} independent contrasts, not {n}: no test here "
            f"can carry weight.")
    say("   The evidence for the compartment is block A instead, where mitoviruses "
        "fall to the typicality of their hosts while cytoplasmic families rise "
        "above it.")
    return C


# ------------------------------------------------------------------ block D
def block_d(vir, cel, matched, A):
    nuc = cel[cel.role != "mitochondrion"]
    out = {}
    for name, cols in (("GC only", ["gc"]), ("GC3 only", ["gc3"]),
                       ("synonymous codon usage", SYN_CODONS)):
        d = distances(vir, nuc, cols)
        P = percentiles(d, list(nuc.id))
        per = {vid: float(P.loc[vid, cid]) for vid, (cid, _) in matched.items()
               if cid in P.columns}
        series = pd.Series(per)
        host_of = {vid: cid for vid, (cid, _) in matched.items()}
        per_host = series.groupby(pd.Series(host_of)).mean()
        typ = P.mean(axis=0)
        out[name] = (series.mean(), per_host.mean(), float(typ[per_host.index].mean()))
    say("\nD. Is the distance anything more than base composition?")
    say("   feature set            per virus   per host genome   baseline")
    for name, (v, h, t) in out.items():
        say(f"   {name:22s} {v:9.3f} {h:17.3f} {t:10.3f}")
    say("   Every figure here sits against its own baseline, not against 0.5, and "
        "the per-host column is the one to read.")
    pd.DataFrame(out, index=["per_virus", "per_host", "baseline"]).T.to_csv(
        TAB / "gc_control.tsv", sep="\t")

    return out


# ------------------------------------------------------------------ block E
MICROSPORIDIAN_VIRUSES = [
    ("BK066764.1", "Parvovirus ordospora4990", "Ordospora colligata",
     "Daphnia magna", []),
    ("NC_035189.1", "Antonospora locustae virus 1", "Antonospora locustae",
     "Locusta migratoria",
     ["Nosema granulosis", "Nosema bombycis", "Vairimorpha necatrix",
      "Vairimorpha bombi", "Vairimorpha ceranae"]),   # Nosematidae, as Antonospora is
]


def block_e(vir, cel, D):
    panel = (cel[cel.role != "mitochondrion"].dropna(subset=["species"])
             .drop_duplicates("species").set_index("species"))
    rows = []
    for acc, name, micro, animal, relatives in MICROSPORIDIAN_VIRUSES:
        if acc not in D.index or animal not in panel.index:
            continue
        d_animal = float(D.loc[acc, panel.loc[animal, "id"]])
        micro_ids = cel.loc[cel.role == "microsporidium", "id"].values
        d_any = float(D.loc[acc, micro_ids].min())
        nearest_any = D.loc[acc, micro_ids].idxmin()
        if micro in panel.index:
            d_micro, stand_in = float(D.loc[acc, panel.loc[micro, "id"]]), ""
        else:
            present = [panel.loc[r, "id"] for r in relatives if r in panel.index]
            if not present:
                continue
            d_micro = float(D.loc[acc, present].min())
            stand_in = str(D.loc[acc, present].idxmin())
        rows.append(dict(acc=acc, virus=name, microsporidium=micro, animal=animal,
                         stand_in=stand_in, d_microsporidium=d_micro,
                         d_animal=d_animal,
                         closer_to_microsporidium=d_micro < d_animal,
                         d_nearest_any_microsporidium=d_any,
                         nearest_any_microsporidium=nearest_any))
    E = pd.DataFrame(rows)
    E.to_csv(TAB / "microsporidian_viruses.tsv", sep="\t", index=False)
    say("\nE. The two viruses of microsporidia in NCBI")
    for r in rows:
        note = f", stand-in {r['stand_in']}" if r["stand_in"] else ""
        say(f"   {r['virus']}: d(host) {r['d_microsporidium']:.3f}{note} vs "
            f"d({r['animal']}) {r['d_animal']:.3f}  ->  "
            f"{'microsporidium' if r['closer_to_microsporidium'] else 'ANIMAL'}")
    say("   With two observations, one of which needs a stand-in whose choice "
        "changes the answer, this is an illustration and not a result. It is "
        "reported because it is the only direct look that can be had today.")
    return E


def separability(cel):
    def mean_dist(a, b):
        A = cel[cel.role == a][SYN_CODONS].to_numpy(float)
        B = cel[cel.role == b][SYN_CODONS].to_numpy(float)
        if not len(A) or not len(B):
            return float("nan")
        return float(np.sqrt(((A[:, None, :] - B[None, :, :]) ** 2).sum(axis=2)).mean())
    rows = [dict(group_a=a, group_b=b, mean_distance=mean_dist(a, b))
            for a, b in [("microsporidium", "animal"), ("microsporidium", "fungus"),
                         ("microsporidium", "mitochondrion"), ("parasite", "animal"),
                         ("fungus", "animal"), ("fungus", "mitochondrion")]]
    pd.DataFrame(rows).to_csv(TAB / "separability.tsv", sep="\t", index=False)
    say("\nHow far apart are the candidate host groups (mean pairwise distance)")
    for r in rows:
        say(f"   {r['group_a']:16s} vs {r['group_b']:16s} {r['mean_distance']:.3f}")
    spread = cel.groupby("role").gc3.agg(["min", "max", "std", "count"])
    say("\nGC3 spread by group")
    say(spread.round(3).to_string())


def gc_explains(vir, cel, D):
    nuc = cel[cel.role != "mitochondrion"]
    gv = vir.set_index("id").gc3
    gc = nuc.set_index("id").gc3
    dgc = np.abs(gv.loc[D.index].to_numpy()[:, None] - gc.loc[nuc.id].to_numpy()[None, :])
    dd = D[list(nuc.id)].to_numpy()
    fit = stats.linregress(dgc.ravel(), dd.ravel())
    say(f"\nDistance against |delta GC3|: r2 = {fit.rvalue ** 2:.3f} over "
        f"{dgc.size:,} virus-genome pairs. Every virus appears {len(nuc)} times and "
        f"every genome {len(D):,} times in that cloud, so the figure describes the "
        f"metric and is not a statistic.")


if __name__ == "__main__":
    vir, cel = load()
    vir = vir[vir.n_codons >= 300].reset_index(drop=True)
    say(f"{len(vir)} viral genomes in {vir.cluster.nunique()} homology clusters, "
        f"{len(cel)} cellular genomes, {len(SYN_CODONS)} synonymous codons per vector")
    say("cellular panel: " + ", ".join(f"{r} {n}" for r, n in cel.role.value_counts().items()))
    say("viral host classes: " + ", ".join(f"{c} {n}" for c, n in
                                           vir.host_class.value_counts().items()))
    say(f"About {N_REPORTED_TESTS} comparisons are reported below and none is "
        f"corrected for the others; read them together.")
    say()

    D = distances(vir, cel, SYN_CODONS)
    D.to_csv(TAB / "distances.tsv.gz", sep="\t", compression="gzip")
    D_clr = clr_distances(vir, cel)
    matched = host_in_panel(vir, cel)

    A, typicality = block_a(vir, cel, D, matched)
    block_b(vir, cel, D, D_clr)
    block_c(vir, cel, D)
    block_d(vir, cel, matched, A)
    block_e(vir, cel, D)
    separability(cel)
    gc_explains(vir, cel, D)
    STATS.write_text("\n".join(_log) + "\n")
