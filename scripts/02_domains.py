"""Step 2: the two isoforms and the borders of the MeCP2 domains, in e1 and e2 numbering.

Isoforms. MeCP2_e1 (UniProt P51608-2, 498 aa; MANE Select NM_001110792.2) and MeCP2_e2 (P51608-1, 486 aa) are
compared position by position: they must differ only at the N-terminus (e1 1-21, e2 1-9), so that e2 residue n is
e1 residue n + 12 for n >= 10 (common.SHIFT). The script stops if that is not so.

Domains and AT-hooks come from data/curated/domains.tsv, each with its source. For each one the script adds the
e1 numbering, the mean pLDDT of the AlphaFold DB model of e1 (AF-P51608-2-F1, v6) with the share of residues above
pLDDT 70, and the share of residues that UniProt marks as disordered (MobiDB-lite).

Writes results/isoforms.csv and results/domains.csv

    python -I scripts/02_domains.py
"""
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (CONFIDENT, DOMAINS, RAW, RES, SHIFT, e2_to_e1, human_e1, human_e2, load_json)  # noqa: E402
from Bio.PDB import MMCIFParser  # noqa: E402

e1, e2 = human_e1(), human_e2()
if e1[SHIFT + 9:] != e2[9:] or len(e1) - len(e2) != SHIFT:
    sys.exit("e1 and e2 differ outside the N-terminus: check the UniProt sequences")
RES.mkdir(exist_ok=True)
with open(RES / "isoforms.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["isoform", "uniprot", "length", "n_terminus", "first_shared_residue", "shared_identical"])
    w.writerow(["e1", "P51608-2", len(e1), e1[:SHIFT + 9], f"e1 {SHIFT + 10}", len(e2) - 9])
    w.writerow(["e2", "P51608-1", len(e2), e2[:9], "e2 10", len(e2) - 9])
print(f"e1 N-terminus {e1[:SHIFT + 9]} ({SHIFT + 9} aa), e2 N-terminus {e2[:9]} (9 aa); "
      f"the remaining {len(e2) - 9} residues are identical")

# per-residue pLDDT of the AlphaFold DB model of e1 (B-factor column of the Cα)
af = MMCIFParser(QUIET=True).get_structure("af", str(RAW / "afdb" / "AF-P51608-2-F1-model_v6.cif"))[0]["A"]
plddt = {r.id[1]: r["CA"].get_bfactor() for r in af}
# disordered regions annotated by UniProt (canonical e2 numbering)
disordered = set()
for ft in load_json(RAW / "uniprot" / "P51608.json").get("features", []):
    if ft["type"] == "Region" and ft.get("description") == "Disordered":
        disordered.update(range(ft["location"]["start"]["value"], ft["location"]["end"]["value"] + 1))

rows = []
for d in DOMAINS:
    a2, b2 = int(d["start_e2"]), int(d["end_e2"])
    a1, b1 = (1 if a2 == 1 else e2_to_e1(a2)), e2_to_e1(b2)
    pl = np.array([plddt[n] for n in range(a1, b1 + 1)])
    rows.append(dict(key=d["key"], name=d["name"], kind=d["kind"], e1_start=a1, e1_end=b1, e2_start=a2, e2_end=b2,
                     length=b1 - a1 + 1, af_mean_plddt=round(float(pl.mean()), 1),
                     af_confident_pct=round(100 * float((pl > CONFIDENT).mean()), 1),
                     uniprot_disordered_pct=round(100 * sum(n in disordered for n in range(a2, b2 + 1)) / (b2 - a2 + 1), 1),
                     source=d["source"], note=d["note"]))
    print(f"{d['key']:4} e1 {a1:>3}-{b1:<3} (e2 {a2:>3}-{b2:<3})  mean pLDDT {pl.mean():5.1f}  "
          f">{CONFIDENT}: {rows[-1]['af_confident_pct']:5.1f}%  disordered (UniProt) {rows[-1]['uniprot_disordered_pct']:5.1f}%")
with open(RES / "domains.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
