"""
Download every sequence the project needs from NCBI through E-utilities.

Output
    data/raw/viruses.gb              GenBank flatfiles of the candidate viral genomes
    data/raw/viruses_cds/<acc>.fna   coding sequences of each viral genome
    data/raw/cellular_cds/<slug>.fna coding sequences of each cellular genome
    data/raw/cellular_index.tsv      what was fetched for every cellular organism
    data/raw/microsporidia.tsv       the microsporidian assemblies that were found

Only E-utilities are used: ftp.ncbi.nlm.nih.gov and the Datasets API are not
reachable from the analysis container.
"""
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EMAIL = os.environ.get("NCBI_EMAIL", "anonymous@example.org")
RAW = Path("data/raw")
VCDS = RAW / "viruses_cds"
CCDS = RAW / "cellular_cds"
for d in (RAW, VCDS, CCDS):
    d.mkdir(parents=True, exist_ok=True)

MAX_GENOMIC_RECORDS = 12      # records per cellular organism
MAX_CDS = 4000                # coding sequences kept per cellular organism
MIN_CDS = 150                 # below this an organism is dropped

# --- viral families that contain viruses of protists, fungi, plants and animals.
# Keeping the families fixed makes the host comparison phylogenetically controlled:
# the same lineages of RNA viruses are found in all four kinds of host.
VIRAL_TAXA = ["Totiviridae", "Pseudototiviridae", "Narnaviridae", "Mitoviridae",
              "Partitiviridae", "Botourmiaviridae", "Leishbuviridae", "Picobirnaviridae"]

# Every virus in NCBI whose record names a microsporidium as its host. The list
# is not assumed: search_microsporidian_viruses() below queries all microsporidian
# genera and writes what it finds, and these are the accessions it returns.
MICROSPORIDIAN_VIRUSES = ["NC_035189.1", "BK066764.1"]

# --- cellular panel: organism -> (role, the animal it lives in or on)
CELLULAR = {
    # unicellular eukaryotic parasites of animals
    "Leishmania major":            ("parasite", "Homo sapiens"),
    "Leishmania braziliensis":     ("parasite", "Homo sapiens"),
    "Trypanosoma brucei":          ("parasite", "Homo sapiens"),
    "Leptomonas seymouri":         ("parasite", "Drosophila melanogaster"),
    "Crithidia fasciculata":       ("parasite", "Drosophila melanogaster"),
    "Blechomonas ayalai":          ("parasite", "Drosophila melanogaster"),
    "Phytomonas sp. isolate EM1":  ("parasite", "Drosophila melanogaster"),
    "Trichomonas vaginalis":       ("parasite", "Homo sapiens"),
    "Giardia lamblia":             ("parasite", "Homo sapiens"),
    "Entamoeba histolytica":       ("parasite", "Homo sapiens"),
    "Cryptosporidium parvum":      ("parasite", "Bos taurus"),
    "Eimeria tenella":             ("parasite", "Gallus gallus"),
    "Eimeria brunetti":            ("parasite", "Gallus gallus"),
    "Plasmodium falciparum":       ("parasite", "Homo sapiens"),
    "Toxoplasma gondii":           ("parasite", "Homo sapiens"),
    # animals: the hosts the parasites live in, and hosts of the control viruses
    "Homo sapiens":                ("animal", None),
    "Bos taurus":                  ("animal", None),
    "Gallus gallus":               ("animal", None),
    "Oryctolagus cuniculus":       ("animal", None),
    "Drosophila melanogaster":     ("animal", None),
    "Apis mellifera":              ("animal", None),
    "Bombyx mori":                 ("animal", None),
    "Caenorhabditis elegans":      ("animal", None),
    "Daphnia pulex":               ("animal", None),
    "Penaeus vannamei":            ("animal", None),
    # the animals the two microsporidia with a known virus live in
    "Daphnia magna":               ("animal", None),
    "Locusta migratoria":          ("animal", None),
    # fungi: the closest free-living relatives of microsporidia, and mycovirus hosts
    "Saccharomyces cerevisiae":    ("fungus", None),
    "Cryptococcus neoformans":     ("fungus", None),
    "Fusarium graminearum":        ("fungus", None),
    "Aspergillus fumigatus":       ("fungus", None),
    "Rhizophagus irregularis":     ("fungus", None),
    "Ustilago maydis":             ("fungus", None),
    # free-living protists, as a contrast to the parasitic ones
    "Acanthamoeba castellanii":    ("free_protist", None),
    "Chlorella variabilis":        ("free_protist", None),
    "Dictyostelium discoideum":    ("free_protist", None),
    "Tetrahymena thermophila":     ("free_protist", None),
}

# The hosts actually named in the viral records above. Without them almost no
# virus can be compared with the genome it replicates in, and the test has
# nothing to measure.
NAMED_HOSTS = {
    # fungi that carry mitoviruses, partitiviruses and totiviruses
    "Botrytis cinerea":            ("fungus", None),
    "Sclerotinia sclerotiorum":    ("fungus", None),
    "Ophiostoma novo-ulmi":        ("fungus", None),
    "Rhizoctonia solani":          ("fungus", None),
    "Pyricularia oryzae":          ("fungus", None),
    "Cronartium ribicola":         ("fungus", None),
    "Rhizoctonia cerealis":        ("fungus", None),
    "Heterobasidion annosum":      ("fungus", None),
    "Penicillium chrysogenum":     ("fungus", None),
    "Alternaria alternata":        ("fungus", None),
    # oomycetes: plant pathogens, not fungi, and the host of many of these viruses
    "Plasmopara viticola":         ("oomycete", None),
    "Phytophthora infestans":      ("oomycete", None),
    "Globisporangium nunn":        ("oomycete", None),
    # plants named as hosts
    "Arabidopsis thaliana":        ("plant", None),
    "Oryza sativa":                ("plant", None),
    "Vitis vinifera":              ("plant", None),
    "Beta vulgaris":               ("plant", None),
    "Solanum lycopersicum":        ("plant", None),
    "Carica papaya":               ("plant", None),
    "Rubus occidentalis":          ("plant", None),
}

# Mitoviruses replicate inside mitochondria, translate with the mitochondrial
# machinery and copy the organelle's own base composition. Comparing them with
# nuclear genes asks the wrong question, so the mitochondrial coding sequences
# of the same organisms are fetched as a separate panel.
MITO_FOR = ["Botrytis cinerea", "Sclerotinia sclerotiorum", "Ophiostoma novo-ulmi",
            "Cronartium ribicola", "Rhizoctonia solani", "Pyricularia oryzae",
            "Fusarium graminearum", "Saccharomyces cerevisiae", "Cryptococcus neoformans",
            "Beta vulgaris", "Arabidopsis thaliana", "Vitis vinifera",
            "Oryza sativa", "Solanum lycopersicum", "Carica papaya",
            "Homo sapiens", "Drosophila melanogaster", "Plasmopara viticola",
            "Phytophthora infestans"]


def fetch(url, tries=4):
    last = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as fh:
                return fh.read().decode("utf-8", "replace")
        except Exception as exc:          # NCBI throttles and times out often
            last = exc
            time.sleep(2 + 3 * i)
    raise last


def esearch(db, term, retmax=200):
    url = (f"{E}/esearch.fcgi?db={db}&term={urllib.parse.quote(term)}"
           f"&retmax={retmax}&retmode=json&email={EMAIL}")
    return json.loads(fetch(url))["esearchresult"]


def efetch(db, ids, rettype, chunk=20):
    out = []
    for i in range(0, len(ids), chunk):
        url = (f"{E}/efetch.fcgi?db={db}&id={','.join(ids[i:i + chunk])}"
               f"&rettype={rettype}&retmode=text&email={EMAIL}")
        out.append(fetch(url))
        time.sleep(0.4)
    return "".join(out)


def taxid(name):
    for term in (f'"{name}"[Scientific Name]', f'{name}[All Names]', name):
        res = esearch("taxonomy", term, 5)
        if res["idlist"]:
            return res["idlist"][0]
    return None


def trim_fasta(text, max_records):
    """Keep at most max_records entries of a multi-fasta."""
    parts = text.split("\n>")
    if len(parts) <= max_records:
        return text
    kept = parts[:max_records]
    return kept[0] + "".join("\n>" + p for p in kept[1:])


# ---------------------------------------------------------------- viral side
def download_viruses():
    ids = []
    for taxon in VIRAL_TAXA:
        res = esearch("nuccore", f'"{taxon}"[Organism] AND srcdb_refseq[prop]', 600)
        ids += res["idlist"]
        print(f"  {taxon:20s} {res['count']:>5} RefSeq records", file=sys.stderr)
    ids = sorted(set(ids))
    print(f"  {len(ids)} unique viral records", file=sys.stderr)

    gb_path = RAW / "viruses.gb"
    if not gb_path.exists():
        gb_path.write_text(efetch("nuccore", ids, "gb", chunk=40))
    gb = gb_path.read_text()
    # the viruses of microsporidia sit in none of those families, so add them here
    missing = [a for a in MICROSPORIDIAN_VIRUSES if a not in gb]
    if missing:
        gb += "\n" + efetch("nuccore", missing, "gb", chunk=10)
        gb_path.write_text(gb)

    accs = re.findall(r"VERSION\s+(\S+)", gb)
    todo = [a for a in accs if not (VCDS / f"{a}.fna").exists()]
    print(f"  {len(accs)} genomes, {len(todo)} still need coding sequences", file=sys.stderr)
    for i in range(0, len(todo), 20):
        batch = todo[i:i + 20]
        text = efetch("nuccore", batch, "fasta_cds_na", chunk=20)
        # split the multi-fasta back into one file per accession
        per = {}
        for block in text.split("\n>"):
            if not block.strip():
                continue
            if not block.startswith(">"):
                block = ">" + block
            hit = re.match(r">lcl\|(\S+?)_cds", block)
            if hit:
                per.setdefault(hit.group(1), []).append(block)
        for acc in batch:
            (VCDS / f"{acc}.fna").write_text("\n".join(per.get(acc, [])))
        print(f"    coding sequences {i + len(batch)}/{len(todo)}", file=sys.stderr)


# ------------------------------------------------------------- cellular side
def cds_for_taxon(tid, max_records=MAX_GENOMIC_RECORDS):
    """Coding sequences of one organism, RefSeq mRNA first, then RefSeq genomic."""
    terms = [
        f'txid{tid}[Organism:exp] AND srcdb_refseq[prop] AND biomol_mrna[prop]',
        f'txid{tid}[Organism:exp] AND srcdb_refseq[prop] AND biomol_genomic[prop]',
        f'txid{tid}[Organism:exp] AND biomol_genomic[prop] AND 20000:100000000[SLEN]',
    ]
    for term in terms:
        res = esearch("nuccore", term, max_records * 40)
        if int(res["count"]) == 0:
            continue
        ids = res["idlist"]
        keep = ids[:max_records * 40] if "biomol_mrna" in term else ids[:max_records]
        text = efetch("nuccore", keep, "fasta_cds_na", chunk=20)
        if text.count(">") >= MIN_CDS:
            return trim_fasta(text, MAX_CDS), term
    return "", None


def slug(name):
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


def download_cellular(panel):
    index = []
    for name, (role, animal) in panel.items():
        path = CCDS / f"{slug(name)}.fna"
        if path.exists() and path.stat().st_size > 0:
            n = path.read_text().count(">")
            index.append((name, role, animal or "", "cached", n))
            print(f"  {name:30s} cached {n} CDS", file=sys.stderr)
            continue
        tid = taxid(name)
        if tid is None:
            print(f"  {name:30s} NO TAXID", file=sys.stderr)
            index.append((name, role, animal or "", "no_taxid", 0))
            continue
        text, term = cds_for_taxon(tid)
        n = text.count(">")
        if n < MIN_CDS:
            print(f"  {name:30s} only {n} CDS - dropped", file=sys.stderr)
            index.append((name, role, animal or "", f"too_few:{tid}", n))
            continue
        path.write_text(text)
        index.append((name, role, animal or "", term, n))
        print(f"  {name:30s} {n} CDS", file=sys.stderr)
    return index


def download_microsporidia():
    """Every microsporidian species with a genome assembly in RefSeq or GenBank."""
    res = esearch("assembly", "txid6029[Organism:exp]", 500)
    out = []
    ids = res["idlist"]
    for i in range(0, len(ids), 100):
        url = (f"{E}/esummary.fcgi?db=assembly&id={','.join(ids[i:i + 100])}"
               f"&retmode=json&email={EMAIL}")
        data = json.loads(fetch(url))["result"]
        for uid in data["uids"]:
            rec = data[uid]
            out.append((rec.get("speciesname", ""), rec.get("organism", ""),
                        rec.get("assemblyaccession", ""), rec.get("taxid", "")))
        time.sleep(0.4)
    seen, species = set(), []
    for sp, org, acc, tid in out:
        if sp and sp not in seen:
            seen.add(sp)
            species.append((sp, acc, tid))
    with open(RAW / "microsporidia.tsv", "w") as fh:
        fh.write("species\tassembly\ttaxid\n")
        for sp, acc, tid in species:
            fh.write(f"{sp}\t{acc}\t{tid}\n")
    print(f"  {len(species)} microsporidian species with an assembly", file=sys.stderr)
    return species


def search_microsporidian_viruses():
    """Ask NCBI, genus by genus, whether any virus names a microsporidium as host.

    Searching the word "Microsporidia" alone is not enough: a viral record almost
    never carries the name of the phylum, but it does carry the host's genus.
    """
    species = [line.split("\t")[0] for line in
               (RAW / "microsporidia.tsv").read_text().splitlines()[1:]]
    genera = sorted({s.split()[0] for s in species if s and s[0].isupper()} | {
        "Nosema", "Vairimorpha", "Encephalitozoon", "Enterocytozoon", "Anncaliia",
        "Trachipleistophora", "Vittaforma", "Pleistophora", "Thelohania", "Amblyospora",
        "Edhazardia", "Nematocida", "Ordospora", "Hamiltosporidium", "Glugea", "Loma",
        "Spraguea", "Tubulinosema", "Paranosema", "Antonospora", "Brachiola",
        "Microsporidium", "Metchnikovella", "Amphiamblys", "Mitosporidium",
        "Chytridiopsis", "Heterosporis", "Kabatana", "Dictyocoela"})
    pattern = re.compile("|".join(rf"\b{g}\b" for g in genera), re.I)

    rows, seen = [], set()
    for genus in genera:
        ids = [i for i in esearch("nuccore", f'Viruses[Organism] AND {genus}[All Fields]',
                                  300)["idlist"] if i not in seen]
        seen.update(ids)
        for i in range(0, len(ids), 50):
            gb = efetch("nuccore", ids[i:i + 50], "gb", chunk=50)
            for rec in gb.split("\n//\n"):
                if "LOCUS" not in rec:
                    continue
                acc = re.search(r"VERSION\s+(\S+)", rec)
                org = re.search(r"\s{2}ORGANISM\s+(.+)", rec)
                host = re.findall(r'/host="([^"]+)"', rec)
                lab = re.findall(r'/lab_host="([^"]+)"', rec)
                rows.append((acc.group(1) if acc else "",
                             org.group(1).strip() if org else "",
                             host[0] if host else "", lab[0] if lab else ""))
    out = RAW.parent / "microsporidia_virus_search.tsv"
    hits = []
    with open(out, "w") as fh:
        fh.write("accession\torganism\thost\tlab_host\tmicrosporidian_host\n")
        for acc, org, host, lab in sorted(set(rows)):
            is_micro = bool(pattern.search(host) or pattern.search(lab)
                            or pattern.search(org))
            fh.write(f"{acc}\t{org}\t{host}\t{lab}\t{is_micro}\n")
            if is_micro:
                hits.append((acc, org, host))
    print(f"  {len(genera)} genera, {len(set(r[0] for r in rows))} viral records, "
          f"{len(hits)} name a microsporidium", file=sys.stderr)
    for acc, org, host in hits:
        print(f"    {acc}  {org}  (host {host})", file=sys.stderr)
    return hits


def download_mitochondria(names):
    """Mitochondrial coding sequences, the right comparison for a mitovirus."""
    index = []
    for name in names:
        label = f"{slug(name)}__mito"
        path = CCDS / f"{label}.fna"
        if path.exists() and path.stat().st_size > 0:
            index.append((f"{name} (mitochondrion)", "mitochondrion", "", "cached",
                          path.read_text().count(">")))
            continue
        tid = taxid(name)
        if tid is None:
            continue
        res = esearch("nuccore", f'txid{tid}[Organism:exp] AND srcdb_refseq[prop] AND '
                                 f'mitochondrion[filter] AND biomol_genomic[prop]', 5)
        if not res["idlist"]:
            print(f"  {name:30s} no mitochondrial RefSeq", file=sys.stderr)
            continue
        text = efetch("nuccore", res["idlist"][:1], "fasta_cds_na", chunk=1)
        n = text.count(">")
        if n < 5:
            print(f"  {name:30s} only {n} mitochondrial CDS", file=sys.stderr)
            continue
        path.write_text(text)
        index.append((f"{name} (mitochondrion)", "mitochondrion", "", "mitochondrion", n))
        print(f"  {name:30s} {n} mitochondrial CDS", file=sys.stderr)
    return index


if __name__ == "__main__":
    print("viruses", file=sys.stderr)
    download_viruses()

    print("cellular panel", file=sys.stderr)
    index = download_cellular(CELLULAR)

    print("hosts named in the viral records", file=sys.stderr)
    index += download_cellular(NAMED_HOSTS)

    print("mitochondrial genomes", file=sys.stderr)
    index += download_mitochondria(MITO_FOR)

    print("microsporidia", file=sys.stderr)
    species = download_microsporidia()

    print("viruses that name a microsporidium as their host", file=sys.stderr)
    search_microsporidian_viruses()
    panel = {sp: ("microsporidium", "") for sp, _, _ in species}
    index += download_cellular(panel)

    with open(RAW / "cellular_index.tsv", "w") as fh:
        fh.write("organism\trole\tanimal_host\tquery\tn_cds\n")
        for row in index:
            fh.write("\t".join(str(x) for x in row) + "\n")
    print("done", file=sys.stderr)
