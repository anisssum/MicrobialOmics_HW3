"""
Test the hypothesis.

H0  a virus's codon usage says nothing about the cell it replicates in, so a
    virus of a parasite is no closer to the parasite than to the animal around it.
H1  a virus borrows its host's translation machinery, so its synonymous codon
    usage follows the cell it replicates in, and a hyperparasite can be told
    from a virus of the animal by composition alone.

Blocks:
    A  how high does the true host rank among every genome in the panel?
    B  viruses of parasitic protists: the parasite, or the animal around it?
    C  mitoviruses: the host nucleus, or the host mitochondrion?
    D  how much of the distance is base composition alone?

Input   data/features_viral.tsv, data/features_cellular.tsv,
        data/viruses_labelled.tsv, data/raw/cellular_index.tsv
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
    return vir, cel


def distances(vir, cel, cols):
    V = vir[cols].to_numpy(float)
    C = cel[cols].to_numpy(float)
    d = np.sqrt(((V[:, None, :] - C[None, :, :]) ** 2).sum(axis=2))
    return pd.DataFrame(d, index=vir.id.values, columns=cel.id.values)


def host_in_panel(vir, cel, roles=("parasite", "animal", "fungus", "free_protist",
                                   "oomycete", "plant", "microsporidium")):
    """Map each virus to the panel genome of its annotated host, species then genus."""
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


# ------------------------------------------------------------------ block A
def block_a(vir, cel, D, matched):
    nuc = cel[cel.role != "mitochondrion"]
    rows = []
    for vid, (cid, level) in matched.items():
        d = D.loc[vid, nuc.id.values]
        rank = (d < d[cid]).sum()                      # how many genomes beat the true host
        rows.append(dict(acc=vid, host=cid, level=level,
                         d_true=d[cid], rank=int(rank), n=len(d),
                         percentile=1 - rank / (len(d) - 1)))
    A = pd.DataFrame(rows)
    A = A.merge(vir[["id", "organism", "family", "host_class", "gc3"]],
                left_on="acc", right_on="id").drop(columns="id")
    A = A.merge(cel[["id", "gc3"]].rename(columns={"gc3": "host_gc3"}),
                left_on="host", right_on="id").drop(columns="id")
    A.to_csv(TAB / "host_rank.tsv", sep="\t", index=False)

    obs = A.percentile.mean()
    null = np.array([rng.random(len(A)).mean() for _ in range(NPERM)])
    p = (1 + (null >= obs).sum()) / (NPERM + 1)
    top1 = (A["rank"] == 0).mean()

    gc = stats.pearsonr(A.host_gc3, A.gc3)
    fit = stats.linregress(A.host_gc3, A.gc3)

    say("A. Where does the true host rank among all cellular genomes?")
    say(f"   {len(A)} viruses whose annotated host is in the panel "
        f"({(A.level == 'species').sum()} matched to species, "
        f"{(A.level == 'genus').sum()} to genus)")
    say(f"   mean percentile of the true host {obs:.3f} vs {null.mean():.3f} "
        f"expected by chance, p = {p:.4g}")
    say(f"   the true host is the single closest genome for {top1:.3f} of them "
        f"(chance {1 / (len(nuc) - 1):.3f})")
    say(f"   GC3 of the virus against GC3 of its host: r = {gc.statistic:.3f}, "
        f"p = {gc.pvalue:.3g}, slope = {fit.slope:.3f} (a virus that fully followed "
        f"its host would give slope 1)")
    for fam, grp in A.groupby("family"):
        if len(grp) >= 5:
            say(f"     {fam:20s} n = {len(grp):>3}  mean percentile {grp.percentile.mean():.3f}")
    return A


# ------------------------------------------------------------------ block B
def block_b(vir, cel, D):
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
        d_par = D.loc[v.id, panel.loc[parasite, "id"]]
        d_ani = D.loc[v.id, panel.loc[animal, "id"]]
        rows.append(dict(acc=v.id, virus=v.organism, family=v.family, host=host,
                         parasite=parasite, animal=animal,
                         d_parasite=float(d_par), d_animal=float(d_ani),
                         closer_to_parasite=bool(d_par < d_ani),
                         log_ratio=float(np.log2(d_ani / d_par)),
                         virus_gc3=float(v.gc3),
                         parasite_gc3=float(panel.loc[parasite, "gc3"]),
                         animal_gc3=float(panel.loc[animal, "gc3"])))
    B = pd.DataFrame(rows)
    B.to_csv(TAB / "hyperparasite_test.tsv", sep="\t", index=False)
    k, n = int(B.closer_to_parasite.sum()), len(B)
    binom = stats.binomtest(k, n, 0.5, alternative="greater")
    wil = stats.wilcoxon(B.d_animal, B.d_parasite, alternative="greater")
    say("\nB. Viruses of parasitic protists: the parasite, or the animal around it?")
    say(f"   {k} of {n} are closer to the parasite, binomial p = {binom.pvalue:.4g}")
    say(f"   median log2(d_animal / d_parasite) = {B.log_ratio.median():.3f}, "
        f"Wilcoxon p = {wil.pvalue:.4g}")
    for host, grp in B.groupby("host"):
        say(f"     {host:26s} {int(grp.closer_to_parasite.sum())}/{len(grp)} "
            f"host GC3 {grp.parasite_gc3.iloc[0]:.2f}, virus GC3 "
            f"{grp.virus_gc3.mean():.2f}, animal GC3 {grp.animal_gc3.iloc[0]:.2f}")
    return B


# ------------------------------------------------------------------ block C
def block_c(vir, cel, D):
    """A mitovirus lives in the mitochondrion. Does composition see that?"""
    mito = cel[cel.role == "mitochondrion"].drop_duplicates("species").set_index("species")
    nuc = (cel[cel.role != "mitochondrion"].dropna(subset=["species"])
           .drop_duplicates("species").set_index("species"))
    rows = []
    for _, v in vir.iterrows():
        host = v.host_name
        if not isinstance(host, str) or host not in mito.index or host not in nuc.index:
            continue
        rows.append(dict(acc=v.id, virus=v.organism, family=v.family, host=host,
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
    for fam, grp in C.groupby("family"):
        k, n = int(grp.closer_to_mito.sum()), len(grp)
        if n < 3:
            continue
        b = stats.binomtest(k, n, 0.5, alternative="greater")
        say(f"   {fam:20s} {k}/{n} closer to the mitochondrion, p = {b.pvalue:.3g}")
    mitovir = C[C.family == "Mitoviridae"]
    if len(mitovir) >= 3:
        w = stats.wilcoxon(mitovir.d_nucleus, mitovir.d_mito, alternative="greater")
        say(f"   mitoviruses: median d_nucleus {mitovir.d_nucleus.median():.3f} vs "
            f"d_mitochondrion {mitovir.d_mito.median():.3f}, Wilcoxon p = {w.pvalue:.3g}")
    return C


# ------------------------------------------------------------------ block D
def block_d(vir, cel, D, matched):
    """How much of a distance is just the gap in GC3?"""
    nuc = cel[cel.role != "mitochondrion"]
    pairs = []
    for vid in D.index:
        gv = float(vir.loc[vir.id == vid, "gc3"].iloc[0])
        for cid, gc in zip(nuc.id, nuc.gc3):
            pairs.append((abs(gv - gc), D.loc[vid, cid]))
    P = np.array(pairs)
    fit = stats.linregress(P[:, 0], P[:, 1])
    say("\nD. Is the distance anything more than base composition?")
    say(f"   distance against |delta GC3| over {len(P):,} virus-genome pairs: "
        f"r^2 = {fit.rvalue ** 2:.3f}")

    out = {}
    for name, cols in (("GC3 only", ["gc3"]), ("GC only", ["gc"]),
                       ("synonymous codon usage", SYN_CODONS)):
        d = distances(vir, nuc, cols)
        per = []
        for vid, (cid, _) in matched.items():
            if cid not in d.columns:
                continue
            row = d.loc[vid]
            per.append(1 - (row < row[cid]).sum() / (len(row) - 1))
        out[name] = float(np.mean(per))
        say(f"   {name:24s} mean percentile of the true host {out[name]:.3f}")
    pd.Series(out, name="mean_percentile").to_frame().to_csv(TAB / "gc_control.tsv", sep="\t")
    return out


# ------------------------------------------------------------------ block E
# The two viruses in NCBI whose record names a microsporidium as its host, with
# the animal that microsporidium lives in. Found by 00_download.py's genus-wide
# search, which writes data/microsporidia_virus_search.tsv.
MICROSPORIDIAN_VIRUSES = [
    # accession, virus, its microsporidian host, the animal that host lives in,
    # and, where the host itself has no annotated genome, members of the same
    # family that can stand in for it. The stand-ins are chosen by taxonomy, not
    # by distance: picking the closest of all 47 microsporidia would be choosing
    # the best of 47 candidates to race against a single animal.
    ("BK066764.1", "Parvovirus ordospora4990", "Ordospora colligata",
     "Daphnia magna", []),
    ("NC_035189.1", "Antonospora locustae virus 1", "Antonospora locustae",
     "Locusta migratoria",
     ["Nosema granulosis", "Nosema bombycis", "Vairimorpha necatrix",
      "Vairimorpha bombi", "Vairimorpha ceranae"]),   # Nosematidae, as Antonospora is
]


def block_e(vir, cel, D):
    """The same test, on the only two viruses of microsporidia that exist."""
    panel = (cel[cel.role != "mitochondrion"].dropna(subset=["species"])
             .drop_duplicates("species").set_index("species"))
    rows = []
    for acc, name, micro, animal, relatives in MICROSPORIDIAN_VIRUSES:
        if acc not in D.index or animal not in panel.index:
            say(f"   {name}: not enough data")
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
                say(f"   {name}: no genome for {micro} and none of its family")
                continue
            d_micro = float(D.loc[acc, present].min())
            stand_in = str(D.loc[acc, present].idxmin())
        rows.append(dict(acc=acc, virus=name, microsporidium=micro, animal=animal,
                         stand_in=stand_in, d_microsporidium=d_micro,
                         d_animal=d_animal,
                         closer_to_microsporidium=d_micro < d_animal,
                         log_ratio=float(np.log2(d_animal / d_micro)),
                         d_nearest_any_microsporidium=d_any,
                         nearest_any_microsporidium=nearest_any))
    E = pd.DataFrame(rows)
    E.to_csv(TAB / "microsporidian_viruses.tsv", sep="\t", index=False)
    say("\nE. The only two viruses of microsporidia in NCBI")
    for r in rows:
        note = (f", stand-in {r['stand_in']}" if r["stand_in"] else "")
        say(f"   {r['virus']}")
        say(f"     d(host microsporidium) {r['d_microsporidium']:.3f}{note} "
            f"vs d({r['animal']}) {r['d_animal']:.3f}  ->  "
            f"{'microsporidium' if r['closer_to_microsporidium'] else 'ANIMAL'}")
        say(f"     nearest microsporidium of all 47: "
            f"{r['nearest_any_microsporidium']} at {r['d_nearest_any_microsporidium']:.3f}")
    if rows:
        k = sum(r["closer_to_microsporidium"] for r in rows)
        say(f"   {k} of {len(rows)} are closer to their microsporidian host")
        say("   Only the first pair is decisive: both of its genomes are real. For the "
            "second, Antonospora locustae has no annotated coding sequence, and which "
            "stand-in is chosen decides the answer - its own family puts the virus "
            "with the locust, the single closest of all 47 microsporidia puts it with "
            "the microsporidia. With n = 2 the block carries no statistics.")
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


if __name__ == "__main__":
    vir, cel = load()
    vir = vir[vir.n_codons >= 300].reset_index(drop=True)
    say(f"{len(vir)} viral genomes, {len(cel)} cellular genomes, "
        f"{len(SYN_CODONS)} synonymous codons per vector")
    say("cellular panel: " + ", ".join(f"{r} {n}" for r, n in cel.role.value_counts().items()))
    say("viral host classes: " + ", ".join(f"{c} {n}" for c, n in
                                           vir.host_class.value_counts().items()))
    say()

    D = distances(vir, cel, SYN_CODONS)
    D.to_csv(TAB / "distances.tsv.gz", sep="\t", compression="gzip")
    matched = host_in_panel(vir, cel)

    block_a(vir, cel, D, matched)
    block_b(vir, cel, D)
    block_c(vir, cel, D)
    block_d(vir, cel, D, matched)
    block_e(vir, cel, D)
    separability(cel)
    STATS.write_text("\n".join(_log) + "\n")
