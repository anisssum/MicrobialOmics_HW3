"""
Turn the downloaded GenBank records into a labelled table of viruses.

The label is the kind of cell the virus replicates in. It is read from the
record's own /host qualifier and resolved against NCBI Taxonomy, so the class
comes from the database rather than from a hand-written list. Only the split of
protists into parasitic and free-living is curated, because NCBI Taxonomy does
not record a lifestyle.

Input   data/raw/viruses.gb
Output  data/viruses_labelled.tsv
"""
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
RAW = Path("data/raw")
OUT = Path("data")

# protist genera that live inside or on an animal; everything else stays free-living
PARASITIC_PROTISTS = {
    "leishmania", "trypanosoma", "leptomonas", "crithidia", "blechomonas",
    "angomonas", "strigomonas", "phytomonas", "herpetomonas", "wallacemonas",
    "paratrypanosoma", "trichomonas", "tritrichomonas", "giardia", "entamoeba",
    "cryptosporidium", "eimeria", "plasmodium", "toxoplasma", "babesia",
    "theileria", "besnoitia", "neospora", "sarcocystis", "blastocystis",
    "histomonas", "dientamoeba", "perkinsus", "leucocytozoon", "haemoproteus",
}

LINEAGE_RULES = [
    ("Microsporidia", "microsporidium"),
    ("Metazoa", "animal"),
    ("Viridiplantae", "plant"),
    ("Fungi", "fungus"),
    ("Bacteria", "bacterium"),
    ("Archaea", "archaeon"),
    ("Viruses", "virus"),
]
PROTIST_GROUPS = ("Euglenozoa", "Metamonada", "Apicomplexa", "Amoebozoa", "Fornicata",
                  "Parabasalia", "Heterolobosea", "Alveolata", "Stramenopiles",
                  "Rhizaria", "Discoba", "Sar", "Haptista", "Cryptophyceae")


def fetch(url, tries=4):
    last = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=90) as fh:
                return fh.read().decode("utf-8", "replace")
        except Exception as exc:
            last = exc
            time.sleep(2 + 3 * i)
    raise last


def parse_records(gb_text):
    for chunk in gb_text.split("\n//\n"):
        if "LOCUS" not in chunk:
            continue
        acc = re.search(r"VERSION\s+(\S+)", chunk)
        org = re.search(r"\s{2}ORGANISM\s+(.+)", chunk)
        lin = re.search(r"\s{2}ORGANISM\s+.+\n((?:\s{12}.+\n)+)", chunk)
        mol = re.search(r'/mol_type="([^"]+)"', chunk)
        length = re.search(r"LOCUS\s+\S+\s+(\d+) bp", chunk)
        host = re.findall(r'/host="([^"]+)"', chunk)
        lab = re.findall(r'/lab_host="([^"]+)"', chunk)
        iso = re.findall(r'/isolation_source="([^"]+)"', chunk)
        defline = re.search(r"DEFINITION\s+((?:.|\n\s{12})+?)\n[A-Z]", chunk)
        yield dict(
            acc=acc.group(1) if acc else "",
            organism=org.group(1).strip() if org else "",
            lineage=" ".join(x.strip() for x in lin.group(1).splitlines()) if lin else "",
            mol_type=mol.group(1) if mol else "",
            length=int(length.group(1)) if length else 0,
            host_raw=host[0] if host else (lab[0] if lab else ""),
            isolation_source=iso[0] if iso else "",
            definition=" ".join(defline.group(1).split()) if defline else "",
        )


def clean_host(raw):
    """Reduce a free-text /host value to a binomial that Taxonomy can resolve."""
    if not raw:
        return ""
    text = raw.split(";")[0]
    text = re.sub(r"\((.*?)\)", " ", text)
    text = re.sub(r"\b(isolate|strain|voucher|clone|ATCC|NCTC|sp\.?|cf\.?)\b.*", " ", text,
                  flags=re.I)
    words = [w for w in re.split(r"[^A-Za-z]+", text) if w]
    if not words:
        return ""
    if len(words) >= 2 and words[0][0].isupper() and words[1].islower():
        return f"{words[0]} {words[1]}"
    return words[0]


def host_from_name(organism):
    """Many viral names begin with their host, e.g. 'Saccharomyces cerevisiae virus L-A'."""
    hit = re.match(r"([A-Z][a-z]+)\s+([a-z]+)\s+(virus|narnavirus|mitovirus|partitivirus|"
                   r"RNA virus|dsRNA virus|narna-like|toti|endornavirus)", organism)
    if hit:
        return f"{hit.group(1)} {hit.group(2)}"
    return ""


_lineage_cache = {}


def lineage_of(name):
    if name in _lineage_cache:
        return _lineage_cache[name]
    res = json.loads(fetch(f"{E}/esearch.fcgi?db=taxonomy&term="
                           f"{urllib.parse.quote(name)}&retmax=1&retmode=json"))
    ids = res["esearchresult"]["idlist"]
    lineage = ""
    if ids:
        xml = fetch(f"{E}/efetch.fcgi?db=taxonomy&id={ids[0]}&retmode=xml")
        hit = re.search(r"<Lineage>(.*?)</Lineage>", xml, re.S)
        lineage = hit.group(1) if hit else ""
        if lineage:
            lineage += "; " + name
    _lineage_cache[name] = lineage
    time.sleep(0.35)
    return lineage


def classify(host_name, lineage):
    if not lineage:
        return "unknown"
    for key, label in LINEAGE_RULES:
        if key in lineage:
            return label
    if any(g in lineage for g in PROTIST_GROUPS) or "Eukaryota" in lineage:
        genus = host_name.split()[0].lower() if host_name else ""
        return "parasitic_protist" if genus in PARASITIC_PROTISTS else "free_protist"
    return "unknown"


if __name__ == "__main__":
    records = list(parse_records((RAW / "viruses.gb").read_text()))
    print(f"{len(records)} GenBank records", file=sys.stderr)

    rows = []
    for rec in records:
        host = clean_host(rec["host_raw"]) or host_from_name(rec["organism"])
        lineage = lineage_of(host) if host else ""
        rec["host_name"] = host
        rec["host_lineage"] = lineage
        rec["host_class"] = classify(host, lineage)
        rec["host_source"] = ("host_qualifier" if rec["host_raw"] else
                              ("virus_name" if host else "none"))
        rows.append(rec)

    cols = ["acc", "organism", "mol_type", "length", "host_raw", "host_name",
            "host_class", "host_source", "host_lineage", "isolation_source",
            "lineage", "definition"]
    OUT.mkdir(exist_ok=True)
    with open(OUT / "viruses_labelled.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for rec in rows:
            fh.write("\t".join(str(rec.get(c, "")).replace("\t", " ") for c in cols) + "\n")

    from collections import Counter
    for cls, n in Counter(r["host_class"] for r in rows).most_common():
        print(f"  {cls:20s} {n}", file=sys.stderr)
