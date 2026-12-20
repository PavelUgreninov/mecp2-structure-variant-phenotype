"""Step 7: ClinVar missense variants in the MBD and NID, and what their residue does in the structures.

Variant set (rule fixed before any severity was looked at):
  ClinVar records on the MANE Select transcript NM_001110792.2 (e1), single amino-acid substitutions,
  residue in the MBD (e1 90-174) or the NID (e1 297-321), germline classification Pathogenic, Likely
  pathogenic or Pathogenic/Likely pathogenic (P/LP), or Benign, Likely benign or Benign/Likely benign
  (B/LB), with at least two review stars. Records with the same protein change share one row. A P/LP change is kept
  only if one of its qualifying records lists "Rett syndrome" among its conditions (P/LP changes listed only for other
  MECP2 conditions are left out and printed); B/LB changes are kept whatever the condition, because they mark tolerated
  changes.

Structural class of the residue (first rule that applies):
  DNA interface    heavy-atom contact with DNA in at least half of the wild-type DNA entries that resolve it
                   (common.WT_METHYL)
  TBLR1 interface  heavy-atom contact with TBLR1 in 5NAF
  buried core      relative accessibility below common.BURIED in 6OGK with the DNA removed
  surface          resolved in an experimental entry, none of the above
  not resolved     no experimental coordinates

Full-length map of Rett-associated variants (Figure 1C), a separate and wider set:
  ClinVar records on NM_001110792.2 anywhere in the protein, germline classification P/LP, at least two review stars,
  and "Rett syndrome" among the conditions of the classification; missense, nonsense, frameshift, in-frame indels,
  start-loss (e1 Met1) and stop-loss.
  Records for other MECP2 conditions only (neonatal encephalopathy, PPM-X, duplication syndrome, "not provided"),
  copy-number changes and changes without a protein position (splice, UTR) are left out and counted. ClinVar records
  carry no sex, mosaicism or patient count, so these cannot be filtered.
Writes results/variants.csv, results/residue_sites.csv (the same metrics for every MBD/NID residue),
results/variants_rett_fulllength.csv and results/variants_rett_summary.json.

    python -I scripts/07_variants.py
"""
import csv
import glob
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (BURIED, MOTIFS_E2, RAW, REGIONS_E2, RES, SIGNALS_E2, WT_METHYL, e1_to_e2, e2_to_e1,  # noqa: E402
                    human_e1, save_json)
from clinvar_parse import (P_LP, classification, legacy_e2, one_letter, parse_title)  # noqa: E402

B_LB = {"Benign", "Likely benign", "Benign/Likely benign"}
# MBD and NID borders from data/curated/domains.tsv, in e1 (MBD 90-174, NID 297-321)
MBD_E1, NID_E1 = [next((e2_to_e1(a), e2_to_e1(b)) for k, _, a, b in REGIONS_E2 if k == key) for key in ("MBD", "NID")]
MIN_STARS = 2
RETT = "Rett syndrome"
VARIANT_ENTRIES = {"A152V": "5BT2", "S146C": "9RPP", "P164R": "9RPQ"}   # e1 names


def read(name):
    return list(csv.DictReader(open(RES / name)))


ires = read("interface_residues.csv")
acc = read("accessibility_free.csv")
exp = read("residues_experimental.csv")
cons = {int(r["e2"]): r for r in read("conservation.csv")}
af = {int(r["e1"]): r for r in read("residues_alphafold_e1.csv")}
flex = {int(r["e1"]): r for r in read("flexibility.csv") if r["e1"]}
am = {}
for r in csv.DictReader(open(RAW / "afdb" / "AF-P51608-F1-aa-substitutions.csv")):
    am[r["protein_variant"]] = (float(r["am_pathogenicity"]), r["am_class"])

resolved = defaultdict(set)              # e1 -> entries with coordinates for this residue (first copy)
for r in acc:
    if r["copy"] == "0":
        resolved[int(r["e1"])].add(r["pdb"])
contact = defaultdict(dict)               # e1 -> pdb -> interface row (first copy)
for r in ires:
    if r["copy"] == "0":
        contact[int(r["e1"])][r["pdb"]] = r
e1seq = human_e1()
for r in exp:                             # an entry whose residue is not the human one says nothing about the wild type
    if r["aa"] != e1seq[int(r["e1"]) - 1] and r["pdb"] not in ("5NAF", "1UB1"):
        resolved[int(r["e1"])].discard(r["pdb"])
rel6 = {int(r["e1"]): float(r["rel_acc"]) for r in acc if r["pdb"] == "6OGK" and r["copy"] == "0"}
ss6 = {int(r["e1"]): r["dssp"] for r in exp if r["pdb"] == "6OGK" and r["chain"] == "A"}
ss5 = {int(r["e1"]): r["dssp"] for r in exp if r["pdb"] == "5NAF" and r["chain"] == "E"}


def site(n1):
    """Structural metrics of e1 residue n1."""
    wt = [p for p in WT_METHYL if p in resolved[n1]]
    hit = [p for p in wt if contact[n1].get(p, {}).get("contact") == "True"]
    rows = [contact[n1][p] for p in wt if p in contact[n1]]
    tb = contact[n1].get("5NAF", {})
    on_tb = "5NAF" in resolved[n1]

    def na(x, known):                       # "" when no structure can answer the question
        return x if known else ""
    out = dict(
        e1=n1, e2=e1_to_e2(n1),
        dna_entries=f"{len(hit)}/{len(wt)}" if wt else "",
        dna_contact_fraction=round(len(hit) / len(wt), 2) if wt else "",
        base_contact=na(any(r["base"] == "True" for r in rows), wt),
        backbone_contact=na(any(r["backbone"] == "True" for r in rows), wt),
        methyl_contact=na(any(r["methyl"] == "True" for r in rows), wt),
        polar_6OGK=contact[n1].get("6OGK", {}).get("polar", 0) if "6OGK" in resolved[n1] else "",
        water_bridges_max=na(max([int(r["water_bridges"]) for r in rows if r["pdb"] != "6C1Y"] or [0]), wt),
        unmethylated_contact=na(contact[n1].get("6OGJ", {}).get("contact") == "True", "6OGJ" in resolved[n1]),
        tblr1_contact=na(tb.get("contact") == "True", on_tb),
        tblr1_salt_bridges=na(int(tb.get("salt_bridges", 0) or 0), on_tb),
        rel_acc_6OGK=rel6.get(n1, ""), dssp_6OGK=ss6.get(n1, ""), dssp_5NAF=ss5.get(n1, ""),
        ortholog_identity=cons.get(e1_to_e2(n1), {}).get("ortholog_identity", ""),
        paralog_identity=cons.get(e1_to_e2(n1), {}).get("paralog_identity", ""),
        plddt_af_e1=af[n1]["plddt"], nmr_rmsf_1QK9=flex.get(n1, {}).get("nmr_rmsf_1QK9", ""),
        bz_6OGK=flex.get(n1, {}).get("bz_6OGK", ""))
    if wt and len(hit) / len(wt) >= 0.5:
        cls = "DNA interface"
    elif out["tblr1_contact"] is True:
        cls = "TBLR1 interface"
    elif n1 in rel6 and rel6[n1] < BURIED:
        cls = "buried core"
    elif resolved[n1]:
        cls = "surface"
    else:
        cls = "not resolved"
    out["structural_class"] = cls
    return out


sites = [site(n) for n in list(range(MBD_E1[0], MBD_E1[1] + 1)) + list(range(NID_E1[0], NID_E1[1] + 1))]
by_site = {s["e1"]: s for s in sites}

# ---------------------------------------------------------------- ClinVar
var = {}
for f in sorted(glob.glob(str(RAW / "clinvar" / "esummary_*.json"))):
    res = json.load(open(f))["result"]
    for u in res["uids"]:
        rec = res[u]
        t = parse_title(rec.get("title", ""))
        if not t or not t["on_mane"] or t["type"] != "missense":
            continue
        n1 = t["pos"]
        region = "MBD" if MBD_E1[0] <= n1 <= MBD_E1[1] else "NID" if NID_E1[0] <= n1 <= NID_E1[1] else None
        desc, rs, stars = classification(rec)
        d0 = desc.split(";")[0].strip()
        group = "P/LP" if d0 in P_LP else "B/LB" if d0 in B_LB else None
        if not region or not group or stars < MIN_STARS:
            continue
        name = one_letter(t["p"])
        v = var.setdefault(name, dict(variant_e1=name, hgvs=f"{t['tx']}:{t['c']} ({t['p']})", legacy_e2=one_letter(legacy_e2(t["p"])),
                                      region=region, group=group, classification=d0, stars=stars, clinvar=[]))
        v["clinvar"].append(rec.get("accession", u))
        if group == "P/LP" and RETT in {c.get("trait_name") for c in rec["germline_classification"].get("trait_set", [])}:
            v["rett"] = True
        if stars > v["stars"]:
            v.update(stars=stars, classification=d0, group=group)
not_rett = sorted((n for n, v in var.items() if v["group"] == "P/LP" and not v.get("rett")), key=lambda n: int(n[1:-1]))
for n in not_rett:
    del var[n]

rows = []
for name, v in sorted(var.items(), key=lambda kv: (int(kv[0][1:-1]), kv[0])):
    n1 = int(name[1:-1])
    e2name = v["legacy_e2"]
    score = am.get(e2name, ("", ""))
    rows.append(dict(**{k: v[k] for k in ("variant_e1", "legacy_e2", "hgvs", "region", "group", "classification", "stars")},
                     clinvar=";".join(sorted(set(v["clinvar"]))), alphamissense=score[0], alphamissense_class=score[1],
                     variant_structure=VARIANT_ENTRIES.get(name, ""),
                     **{k: x for k, x in by_site[n1].items() if k not in ("e1", "e2")}))


# ---------------------------------------------------------------- full-length map of Rett-associated variants
SHOWN = ("missense", "nonsense", "frameshift", "in-frame indel", "start-loss", "stop-loss")
SPANS = [(k, 1 if a == 1 else e2_to_e1(a), e2_to_e1(b)) for k, _, a, b in REGIONS_E2 + MOTIFS_E2 + SIGNALS_E2]
full, left_out = {}, Counter()
for f in sorted(glob.glob(str(RAW / "clinvar" / "esummary_*.json"))):
    res = json.load(open(f))["result"]
    for u in res["uids"]:
        rec = res[u]
        t = parse_title(rec.get("title", ""))
        desc, rs, stars = classification(rec)
        if not t or not t["on_mane"] or desc.split(";")[0].strip() not in P_LP or stars < MIN_STARS:
            continue
        conditions = {c.get("trait_name") for c in rec["germline_classification"].get("trait_set", [])}
        if t["type"] == "missense" and t["ref"] in ("Met", "Ter") and t["pos"] in (1, len(human_e1()) + 1):
            t["type"] = "start-loss" if t["ref"] == "Met" else "stop-loss"     # e1 Met1 is the e1-only start codon
        if RETT not in conditions:
            left_out["P/LP, other conditions only"] += 1
        elif t["type"] not in SHOWN:
            left_out[f"Rett, {t['type'] or 'no protein position'}"] += 1
        else:
            v = full.setdefault(t["p"], dict(change_e1=t["p"], hgvs=f"{t['tx']}:{t['c']} ({t['p']})", type=t["type"],
                                             e1_start=t["pos"], e1_end=t["end"], stars=stars, clinvar=[],
                                             regions=";".join(k for k, a, b in SPANS if a <= t["pos"] <= b)))
            v["clinvar"].append(rec.get("accession", u))
            v["stars"] = max(v["stars"], stars)
full_rows = [dict(v, clinvar=";".join(sorted(set(v["clinvar"])))) for v in sorted(full.values(), key=lambda v: v["e1_start"])]
by_type = Counter(r["type"] for r in full_rows)
missense_regions = Counter("MBD" if "MBD" in r["regions"].split(";") else "NID" if "NID" in r["regions"].split(";")
                           else "elsewhere" for r in full_rows if r["type"] == "missense")
summary = dict(rule="ClinVar, NM_001110792.2, germline P/LP, >=2 stars, Rett syndrome among conditions",
               included=len(full_rows), by_type=dict(by_type), missense_by_region=dict(missense_regions),
               left_out=dict(left_out), mbd_nid_set_plp_left_out=not_rett)


def write(rs, name):
    with open(RES / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rs[0]))
        w.writeheader()
        w.writerows(rs)


write(rows, "variants.csv")
write(sites, "residue_sites.csv")
write(full_rows, "variants_rett_fulllength.csv")
save_json(summary, RES / "variants_rett_summary.json")
print("full-length Rett map:", summary)
print("P/LP changes in the MBD/NID left out (no record lists Rett syndrome):", ", ".join(not_rett))
print(f"{len(rows)} variants: " + ", ".join(f"{k} {n}" for k, n in Counter(r["group"] for r in rows).items()))
for g in ("P/LP", "B/LB"):
    print(g, dict(Counter(r["structural_class"] for r in rows if r["group"] == g)))
print("residues by class:", dict(Counter(s["structural_class"] for s in sites)))
