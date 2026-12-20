"""Shared paths, constants and helpers.

Numbering. Every residue number written to results/ is a MeCP2_e1 number (UniProt
P51608-2, 498 aa, MANE Select NM_001110792.2), with the e2 number (UniProt P51608-1,
486 aa; PDB entries; legacy Rett names) next to it where useful. The isoforms differ only
at the N-terminus (e2 1-9 MVAGMLGLR, e1 1-21 MAAAAAAAPSGGGGGGEEERL), so e2 residue n is
e1 residue n + 12 for n >= 10. Structures are read in e2 and converted with e2_to_e1().
"""
import csv
import hashlib
import json
import time
import urllib.error
import urllib.request
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"            # downloads (scripts/01_fetch.py), one folder per source
CUR = ROOT / "data" / "curated"        # hand-entered tables, each value with its source
RES = ROOT / "results"                 # tables (CSV) and facts (JSON) written by the scripts
FIG = ROOT / "figures"                 # figures written by scripts/09_figures.py
LOG = RAW / "access_log.json"

SHIFT, E1_LEN, E2_LEN = 12, 498, 486
MANE = "NM_001110792.2"                # MeCP2_e1, MANE Select

# Domains and AT-hooks in e2, each with its source, from data/curated/domains.tsv (domains: Adams et al. 2007,
# limited proteolysis; NID: Lyst et al. 2013; AT-hooks 1-2: UniProt; AT-hook 3: Lyst et al. 2015, approximate).
DOMAINS = list(csv.DictReader((l for l in open(CUR / "domains.tsv") if not l.startswith("#")), delimiter="\t"))
REGIONS_E2 = [(r["key"], r["name"], int(r["start_e2"]), int(r["end_e2"])) for r in DOMAINS if r["kind"] == "domain"]
MOTIFS_E2 = [(r["key"], r["name"], int(r["start_e2"]), int(r["end_e2"])) for r in DOMAINS if r["kind"] == "motif"]
SIGNALS_E2 = [(r["key"], r["name"], int(r["start_e2"]), int(r["end_e2"])) for r in DOMAINS if r["kind"] == "signal"]

# Experimental entries (RCSB PDB, checked 19 December 2026) and what each one is used for.
ENTRIES = {
    "1QK9": dict(state="free", dna="none", note="NMR, MBD alone"),
    "1UB1": dict(state="free", dna="none", note="NMR, chicken MBD (O42403)"),
    "3C2I": dict(state="bound", dna="mCG", note="BDNF promoter DNA; selenomethionine at e2 140 (A140M)"),
    "5BT2": dict(state="bound", dna="mCG", note="A140V (e2), same DNA as 3C2I", variant="A140V"),
    "6C1Y": dict(state="bound", dna="mCG", note="no waters deposited"),
    "6OGJ": dict(state="bound", dna="CA", note="unmethylated, same DNA as 6OGK"),
    "6OGK": dict(state="bound", dna="mCA", note="highest resolution"),
    "6YWW": dict(state="bound", dna="hmCA", note="5hmC in a CA repeat"),
    "9RPP": dict(state="bound", dna="hmCA", note="S134C (e2), same DNA as 6YWW; unpublished", variant="S134C"),
    "9RPQ": dict(state="bound", dna="hmCA", note="P152R (e2), same DNA as 6YWW; unpublished", variant="P152R"),
    "5NAF": dict(state="bound", dna="none", note="mouse NID peptide on TBLR1 WD40", partner="TBLR1"),
}
WT_METHYL = ["3C2I", "6C1Y", "6OGK", "6YWW"]      # MBD on methylated or hydroxymethylated DNA, no Rett variant
# AlphaFold 3 models (AlphaFold Server, model_0 of each job) made in homework 5 and 6; job_request.json in each
# folder of data/raw/af3/ gives the exact input. The 20-bp DNA carries one CpG, methylated on both strands or not.
AF3 = {
    "AF3_e2_mCG": dict(folder="e2_mCG", isoform="e2", dna="mCG", note="HW5: full-length e2 + mCG DNA"),
    "AF3_e2_CG": dict(folder="e2_CG", isoform="e2", dna="CG", note="HW5: full-length e2 + unmethylated DNA"),
    "AF3_e1_alone": dict(folder="e1_alone", isoform="e1", dna="none", note="HW6: full-length e1 alone"),
    "AF3_e1_mCG": dict(folder="e1_mCG", isoform="e1", dna="mCG", note="HW6: full-length e1 + mCG DNA"),
    "AF3_e1_mCG_TBLR1": dict(folder="e1_mCG_TBLR1", isoform="e1", dna="mCG",
                             note="HW6: full-length e1 + mCG DNA + human TBLR1 (TBL1XR1)"),
}
CONFIDENT = 70         # pLDDT above which an AlphaFold residue counts as confidently placed
# A predicted contact is "supported" (homework 5 and 6 conventions) when the residue touches the partner in at least
# MIN_SAMPLES of the AF3_SAMPLES samples of the job, and in model_0 it has a partner token with contact probability
# >= CONTACT_PROB and PAE below PAE_MAX in both directions (S = max(PAE[i, j], PAE[j, i])).
AF3_SAMPLES, MIN_SAMPLES, CONTACT_PROB, PAE_MAX = 5, 3, 0.5, 5.0
PAIRS = [  # (reference, compared, what changes; e1 numbering: A152V, S146C, P164R = e2 A140V, S134C, P152R)
    ("6OGK", "6OGJ", "mCA → unmethylated CA"),
    ("6OGK", "1QK9", "DNA-bound → free (NMR)"),
    ("6OGK", "3C2I", "mCA → mCG"),
    ("6OGK", "6YWW", "mCA → 5hmC CA"),
    ("3C2I", "5BT2", "M152 (SeMet) → V152, same DNA"),
    ("6C1Y", "5BT2", "A152 → V152 (A152V), other mCG DNA"),
    ("6YWW", "9RPP", "wild type → S146C"),
    ("6YWW", "9RPQ", "wild type → P164R"),
]

# Distance criteria (Å), fixed before any result was looked at.
CONTACT = 4.0          # heavy-atom contact
POLAR = 3.5            # N/O to N/O: hydrogen bond or salt bridge by distance only
WATER = 3.5            # water oxygen to a polar atom, for a water bridge
METHYL = 4.5           # any atom to the methyl (or hydroxymethyl) carbon of 5mC / 5hmC
BURIED = 0.20          # relative side-chain + main-chain accessibility below which a residue is buried

NUCLEOTIDES = {"DA", "DC", "DG", "DT", "5CM", "5HC", "C", "G", "A", "U"}
PHOSPHATE = {"P", "OP1", "OP2", "OP3", "O5'", "O3'"}
SUGAR = {"C1'", "C2'", "C3'", "C4'", "C5'", "O4'", "O2'"}
THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
         "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
         "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M"}
# Hydrogen-bond donors and acceptors (heavy atoms; no hydrogens are modelled, so no angle criterion is applied).
PROT_DONOR = {("*", "N"), ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"), ("LYS", "NZ"), ("ASN", "ND2"), ("GLN", "NE2"),
              ("HIS", "ND1"), ("HIS", "NE2"), ("TRP", "NE1"), ("SER", "OG"), ("THR", "OG1"), ("TYR", "OH")}
PROT_ACCEPTOR = {("*", "O"), ("*", "OXT"), ("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2"), ("ASN", "OD1"),
                 ("GLN", "OE1"), ("HIS", "ND1"), ("HIS", "NE2"), ("SER", "OG"), ("THR", "OG1"), ("TYR", "OH")}
DNA_DONOR = {("DA", "N6"), ("DC", "N4"), ("5CM", "N4"), ("5HC", "N4"), ("5HC", "O5"), ("DG", "N1"), ("DG", "N2"),
             ("DT", "N3")}
DNA_ACCEPTOR = {("*", "OP1"), ("*", "OP2"), ("*", "O3'"), ("*", "O5'"), ("*", "O4'"), ("DA", "N1"), ("DA", "N3"),
                ("DA", "N7"), ("DG", "O6"), ("DG", "N3"), ("DG", "N7"), ("DC", "O2"), ("DC", "N3"), ("5CM", "O2"),
                ("5CM", "N3"), ("5HC", "O2"), ("5HC", "N3"), ("5HC", "O5"), ("DT", "O2"), ("DT", "O4")}
# Side-chain chemistry of a residue, for describing interfaces.
CHEM = {**{a: "hydrophobic" for a in "AVLIMFWPC"}, **{a: "positive" for a in "KR"}, **{a: "negative" for a in "DE"},
        **{a: "polar" for a in "STNQYHG"}}


def hbond_role(atom, nucleic=False):
    """'D', 'A', 'DA' (either) or '' for a heavy atom of a protein or DNA residue."""
    rn, name = atom.get_parent().get_resname().strip(), atom.get_id()
    don, acc = (DNA_DONOR, DNA_ACCEPTOR) if nucleic else (PROT_DONOR, PROT_ACCEPTOR)
    d = (rn, name) in don or ("*", name) in don
    a = (rn, name) in acc or ("*", name) in acc
    return ("D" if d else "") + ("A" if a else "")


def apolar(atom):
    """True for a carbon or sulfur with no N or O bonded to it (no N/O of its residue within 1.6 Å)."""
    if atom.element not in ("C", "S"):
        return False
    return not any(b.element in ("N", "O") and atom - b < 1.6 for b in atom.get_parent())


# Maximum accessible surface area per residue, theoretical values of Tien et al. 2013 (PLoS One 8:e80635).
MAX_ASA = {"A": 129, "R": 274, "N": 195, "D": 193, "C": 167, "Q": 225, "E": 223, "G": 104, "H": 224, "I": 197,
           "L": 201, "K": 236, "M": 224, "F": 240, "P": 159, "S": 155, "T": 172, "W": 285, "Y": 263, "V": 174}


def e2_to_e1(n):
    return int(n) + SHIFT if n >= 10 else None


def e1_to_e2(n):
    return int(n) - SHIFT if n >= 22 else None


def region_of_e1(n):
    """Names of the domains (NID listed with TRD or CTD) that contain e1 residue n."""
    m = e1_to_e2(n)
    if m is None:
        return ["NTD"]
    return [r[0] for r in REGIONS_E2 if r[2] <= m <= r[3]]


# ---------------------------------------------------------------- downloads with a log
def _log(url, dest, body, headers):
    log = json.load(open(LOG)) if LOG.exists() else {}
    keep = {k: v for k, v in headers.items() if k.lower().startswith(("x-uniprot", "x-release", "last-modified"))}
    log[str(Path(dest).relative_to(RAW))] = dict(url=url, accessed=date.today().isoformat(), bytes=len(body),
                                                 sha256=hashlib.sha256(body).hexdigest(), headers=keep)
    LOG.parent.mkdir(parents=True, exist_ok=True)
    json.dump(log, open(LOG, "w"), indent=1, sort_keys=True)


def fetch(url, dest, post=None, refresh=False, tries=5, pause=0.4):
    """Download url to dest once (cached). Returns the path, or None if the server refused."""
    dest = Path(dest)
    if dest.exists() and not refresh:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=post), timeout=180) as r:
                body, headers = r.read(), dict(r.headers)
            break
        except urllib.error.HTTPError as e:
            if e.code in (400, 403, 404):
                print(f"  refused ({e.code}): {url}")
                return None
            time.sleep(2 + 3 * k)
        except Exception:  # network hiccup: retry
            time.sleep(2 + 3 * k)
    else:
        raise RuntimeError(f"no answer from {url}")
    dest.write_bytes(body)
    _log(url, dest, body, headers)
    time.sleep(pause)
    return dest


def forget(dest):
    dest = Path(dest)
    dest.unlink(missing_ok=True)
    if LOG.exists():
        log = json.load(open(LOG))
        log.pop(str(dest.relative_to(RAW)), None)
        json.dump(log, open(LOG, "w"), indent=1, sort_keys=True)


def accessed(rel):
    log = json.load(open(LOG)) if LOG.exists() else {}
    return log.get(rel, {}).get("accessed")


def save_json(obj, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    json.dump(obj, open(path, "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))


def load_json(path):
    return json.load(open(path))


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            seqs[name] = ""
        elif name:
            seqs[name] += line
    return seqs


def human_e2():
    return next(iter(read_fasta(RAW / "uniprot" / "P51608.fasta").values()))


def human_e1():
    return next(iter(read_fasta(RAW / "uniprot" / "P51608-2.fasta").values()))


# ---------------------------------------------------------------- structures
def structure_path(name):
    """mmCIF of a PDB entry (data/raw/pdb) or of an AlphaFold 3 model named in AF3 (data/raw/af3)."""
    if name in AF3:
        return RAW / "af3" / AF3[name]["folder"] / "model_0.cif"
    return RAW / "pdb" / f"{name}.cif"


def load_structure(pdb):
    from Bio.PDB import MMCIFParser
    return MMCIFParser(QUIET=True).get_structure(pdb, str(structure_path(pdb)))


def is_nucleotide(res):
    return res.get_resname().strip() in NUCLEOTIDES or "C1'" in res


def is_water(res):
    return res.get_resname().strip() in ("HOH", "WAT", "DOD")


def is_amino(res):
    return res.get_resname().strip() in THREE and "CA" in res


def heavy(res):
    return [a for a in res if a.element not in ("H", "D")]


def chain_seq(chain):
    res = [r for r in chain if is_amino(r)]
    return res, "".join(THREE[r.get_resname().strip()] for r in res)


def map_to_e2(chain, ref=None, min_identity=0.7):
    """{residue id: e2 number} for a protein chain aligned to human MeCP2_e2, or {} if it is not MeCP2."""
    from Bio import Align
    from Bio.Align import substitution_matrices
    res, seq = chain_seq(chain)
    if len(seq) < 8:
        return {}
    ref = ref or human_e2()
    al = Align.PairwiseAligner(mode="local", open_gap_score=-10, extend_gap_score=-0.5,
                               substitution_matrix=substitution_matrices.load("BLOSUM62"))
    a = al.align(seq, ref)[0]
    pairs = []
    for (s0, s1), (r0, r1) in zip(*a.aligned):
        for k in range(s1 - s0):
            pairs.append((res[s0 + k].id, r0 + k + 1, seq[s0 + k] == ref[r0 + k]))
    # trim construct linkers that the local alignment runs into: an end residue is kept only
    # when it and its inward neighbour are both identical to the reference
    while len(pairs) > 1 and not (pairs[-1][2] and pairs[-2][2]):
        pairs.pop()
    while len(pairs) > 1 and not (pairs[0][2] and pairs[1][2]):
        pairs.pop(0)
    n, same = len(pairs), sum(p[2] for p in pairs)
    if n < 8 or same / n < min_identity:
        return {}
    return {rid: num for rid, num, _ in pairs}


def chains_by_kind(model):
    """{'MeCP2': [chain ids], 'DNA': [...], 'TBLR1': [...], 'other': [...]} for one model."""
    out = {"MeCP2": [], "DNA": [], "TBLR1": [], "other": []}
    for ch in model:
        polymer = [r for r in ch if not is_water(r) and r.id[0] in (" ",) or is_nucleotide(r) or is_amino(r)]
        if polymer and all(is_nucleotide(r) for r in polymer):
            out["DNA"].append(ch.id)
        elif map_to_e2(ch):
            out["MeCP2"].append(ch.id)
        elif sum(is_amino(r) for r in ch) > 250:
            out["TBLR1"].append(ch.id)
        elif polymer:
            out["other"].append(ch.id)
    return out
