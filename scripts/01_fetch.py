"""Step 1: download every public input once into data/raw/ (one folder per source).

Each file is written once and then reused; data/raw/access_log.json keeps the URL, the access
date, the size and a SHA-256 of every file. Delete a file (or pass --refresh) to fetch it again.

    python -I scripts/01_fetch.py [--refresh]
"""
import csv
import json
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CUR, ENTRIES, RAW, fetch, forget, load_json  # noqa: E402

REFRESH = "--refresh" in sys.argv
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(url, rel, post=None):
    p = fetch(url, RAW / rel, post=post, refresh=REFRESH)
    print(("  ok  " if p else "  --  ") + rel)
    return p


print("RCSB PDB: coordinates (mmCIF) and entry metadata")
for pdb in ENTRIES:
    get(f"https://files.rcsb.org/download/{pdb}.cif", f"pdb/{pdb}.cif")
    get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}", f"pdb/{pdb}_entry.json")

print("UniProt: MeCP2 isoforms, orthologs and human MBD paralogs (data/curated/sequences.tsv)")
seqs = list(csv.DictReader(open(CUR / "sequences.tsv"), delimiter="\t"))
for s in seqs:
    get(f"https://rest.uniprot.org/uniprotkb/{s['accession']}.fasta", f"uniprot/{s['accession']}.fasta")
get("https://rest.uniprot.org/uniprotkb/P51608-2.fasta", "uniprot/P51608-2.fasta")
get("https://rest.uniprot.org/uniprotkb/P51608.json", "uniprot/P51608.json")

print("AlphaFold DB: e1 model (P51608-2), e2 model and AlphaMissense (P51608, canonical = e2)")
for acc in ("P51608-2", "P51608"):
    p = get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", f"afdb/api_{acc}.json")
    meta = load_json(p)[0] if p else {}
    for key in ("cifUrl", "paeDocUrl", "amAnnotationsUrl"):
        if meta.get(key):
            name = meta[key].rsplit("/", 1)[1]
            if not get(meta[key], f"afdb/{name}"):
                print(f"      AlphaFold DB refused {name}; save it from a browser into data/raw/afdb/")

print("ClinVar (NCBI E-utilities): every record for MECP2[gene]")
ids, start = [], 0
while True:
    p = get(EU + "esearch.fcgi?" + urllib.parse.urlencode(
        dict(db="clinvar", term="MECP2[gene]", retmode="json", retmax=10000, retstart=start)),
        f"clinvar/esearch_MECP2_{start:05d}.json")
    r = load_json(p)["esearchresult"]
    ids += r["idlist"]
    start += 10000
    if start >= int(r["count"]):
        break
ids = sorted(set(ids), key=int)
json.dump(ids, open(RAW / "clinvar/ids_MECP2.json", "w"))
print(f"  {len(ids)} ClinVar records for MECP2[gene]")


def esummary(chunk, name):
    """E-utilities refuses JSON above 10 MB (a few copy-number records are huge): split until it fits."""
    rel, mark = f"clinvar/esummary_{name}.json", RAW / f"clinvar/esummary_{name}.split"
    if not mark.exists():
        p = get(EU + "esummary.fcgi", rel,
                post=urllib.parse.urlencode(dict(db="clinvar", retmode="json", id=",".join(chunk))).encode())
        if "result" in load_json(p):
            return
        forget(p)
        mark.write_text("split: the JSON answer for these ids is above the 10 MB limit\n")
    half = len(chunk) // 2
    esummary(chunk[:half], name + "a")
    esummary(chunk[half:], name + "b")


for k in range(0, len(ids), 400):
    esummary(ids[k:k + 400], f"{k // 400:03d}")
print("done")
