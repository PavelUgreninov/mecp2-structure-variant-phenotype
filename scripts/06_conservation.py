"""Step 6: conservation of MeCP2 across vertebrates and of the MBD across the human MBD family.

Orthologs (data/curated/sequences.tsv, set = ortholog) are aligned full length with MAFFT (--auto).
For the paralogs (MBD1-4) the segment that aligns locally to the human MeCP2 MBD (e2 78-162) is cut
out and aligned with the ortholog MBDs. For every human residue the scripts report the fraction of
the other sequences that carry the identical amino acid (a gap counts as not identical).

Writes results/conservation.csv and results/alignments/*.fasta

    python -I scripts/06_conservation.py
"""
import csv
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CUR, RAW, RES, e2_to_e1, read_fasta  # noqa: E402
from Bio import Align  # noqa: E402
from Bio.Align import substitution_matrices  # noqa: E402

MAFFT = shutil.which("mafft") or str(Path(sys.executable).parent / "mafft")
ALN = RES / "alignments"
ALN.mkdir(parents=True, exist_ok=True)
MBD_E2 = (78, 162)

meta = list(csv.DictReader(open(CUR / "sequences.tsv"), delimiter="\t"))
seq = {m["accession"]: next(iter(read_fasta(RAW / "uniprot" / f"{m['accession']}.fasta").values())) for m in meta}
label = {m["accession"]: f"{m['accession']}|{m['species'].replace(' ', '_')}|{m['set']}" for m in meta}
for m in meta:
    if m["set"] == "paralog":
        label[m["accession"]] = f"{m['accession']}|{m['note'].split(',')[0]}|paralog"


def mafft(records, name):
    src = ALN / f"{name}.input.fasta"
    src.write_text("".join(f">{k}\n{v}\n" for k, v in records.items()))
    out = subprocess.run([MAFFT, "--auto", "--quiet", str(src)], check=True, capture_output=True, text=True).stdout
    (ALN / f"{name}.aln.fasta").write_text(out)
    aln, cur = {}, None
    for line in out.splitlines():
        if line.startswith(">"):
            cur = line[1:].strip()
            aln[cur] = ""
        else:
            aln[cur] += line.strip()
    return aln


def per_human(aln, human_key, start):
    """{human residue number: [amino acids of the other sequences in that column]}."""
    h = aln[human_key]
    out, n = {}, start - 1
    for i, c in enumerate(h):
        if c == "-":
            continue
        n += 1
        out[n] = (c, [aln[k][i] for k in aln if k != human_key])
    return out


orth = [m["accession"] for m in meta if m["set"] == "ortholog"]
aln_o = mafft({label[a]: seq[a] for a in orth}, "orthologs")
col_o = per_human(aln_o, label["P51608"], 1)

# MBD segments
al = Align.PairwiseAligner(mode="local", open_gap_score=-10, extend_gap_score=-0.5,
                           substitution_matrix=substitution_matrices.load("BLOSUM62"))
human_mbd = seq["P51608"][MBD_E2[0] - 1:MBD_E2[1]]
segs = {}
for m in meta:
    a = m["accession"]
    hit = al.align(seq[a], human_mbd)[0]
    s0, s1 = hit.aligned[0][0][0], hit.aligned[0][-1][1]
    segs[label[a]] = seq[a][s0:s1]
    if a == "P51608":
        human_start = s0 + 1
aln_p = mafft(segs, "mbd_family")
col_p = per_human(aln_p, label["P51608"], human_start)
par_keys = [k for k in aln_p if k.endswith("paralog")]
par_idx = {k: i for i, k in enumerate(k for k in aln_p if k != label["P51608"])}

rows = []
for n, (aa, others) in sorted(col_o.items()):
    row = dict(e1=e2_to_e1(n), e2=n, aa=aa, ortholog_identity=round(sum(x == aa for x in others) / len(others), 3),
               orthologs=len(others) + 1)
    if n in col_p:
        _, oth = col_p[n]
        par = [oth[par_idx[k]] for k in par_keys]
        row["paralog_identity"] = round(sum(x == aa for x in par) / len(par), 3)
        row["paralog_residues"] = " ".join(f"{k.split('|')[1]}:{x}" for k, x in zip(par_keys, par))
    rows.append(row)
with open(RES / "conservation.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["e1", "e2", "aa", "ortholog_identity", "orthologs", "paralog_identity",
                                      "paralog_residues"])
    w.writeheader()
    w.writerows(rows)
mbd = [r for r in rows if MBD_E2[0] <= r["e2"] <= MBD_E2[1]]
print(f"{len(orth)} orthologs, {len(par_keys)} paralog MBDs; MBD residues identical in all orthologs: "
      f"{sum(r['ortholog_identity'] == 1 for r in mbd)} of {len(mbd)}; identical in all paralogs too: "
      f"{sum(r['ortholog_identity'] == 1 and r.get('paralog_identity') == 1 for r in mbd)}")
