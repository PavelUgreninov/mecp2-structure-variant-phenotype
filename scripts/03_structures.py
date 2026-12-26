"""Step 3: the experimental entries, secondary structure by region, backbone geometry and B-factors.

Writes
  results/table1_structures.csv           one row per PDB entry (method, resolution, partner, waters, ...)
  results/residues_experimental.csv       DSSP state and accessibility of every MeCP2 residue in every entry
  results/residues_alphafold_e1.csv       DSSP state and pLDDT of every residue of AF-P51608-2-F1 (e1)
  results/table2_secondary_structure.csv  % helix / strand / other by region and source
  results/structural_states.csv           % of full-length e1 (AlphaFold DB model) in four exclusive states, whole
                                          chain and per domain: disordered (pLDDT <= 50, read as predicted disorder),
                                          else helix (H, G, I), strand (E, B) or loop (any other DSSP state)
  results/backbone_geometry.csv           φ, ψ, ω, Ramachandran region and B-factors of every MeCP2 residue
                                          (first MeCP2 copy of each entry; NMR: model 1)
  results/backbone_summary.csv            per entry: Ramachandran statistics, outliers, cis peptides, prolines,
                                          residues with high B-factors

DSSP 4 (mkdssp) assigns the states; H, G, I count as helix, E, B as strand, the rest as other.
For NMR entries DSSP reads the first model only.

Ramachandran regions (as in homework 2): the hard-sphere map data/curated/rama_allowed.npz (Ala tripeptide on a
5° grid, contact distances of Ramachandran et al. 1963) gives the worst atom overlap at each (φ, ψ). A residue is
"allowed" at overlap ≤ 0.30 Å, "generous" at ≤ 0.50 Å and an "outlier" above 0.50 Å. Glycine and proline are
reported separately, because the map is built for a residue with a Cβ and without a ring. A peptide bond with
|ω| < 30° is cis. B-factors (X-ray only) are given for the Cα, as the mean of the side-chain atoms and as the
highest atom of the residue; bz is the Cα B-factor as a z-score within the chain, and "high B" means bz > 1.5.

    python -I scripts/03_structures.py
"""
import csv
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (CUR, ENTRIES, RAW, REGIONS_E2, RES, THREE, chains_by_kind, e2_to_e1, human_e1,  # noqa: E402
                    human_e2, is_nucleotide, is_water, load_json, load_structure, map_to_e2)

MKDSSP = shutil.which("mkdssp") or str(Path(sys.executable).parent / "mkdssp")
HELIX, STRAND = set("HGI"), set("EB")
DSSP_DIR = RES / "dssp"


def run_dssp(cif, out):
    out.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([MKDSSP, "--output-format", "dssp", str(cif), str(out)], check=True, capture_output=True)
    states, started = {}, False
    for line in open(out):
        if line.startswith("  #  RESIDUE"):
            started = True
            continue
        if not started or line[13] == "!":
            continue
        num, ins, chain = int(line[5:10]), line[10].strip(), line[11]
        states[(chain, num, ins)] = (line[16] if line[16] != " " else "-", int(line[34:38]))
    return states


def ss3(s):
    return "helix" if s in HELIX else "strand" if s in STRAND else "other"


def dna_strands(model, kinds):
    out = []
    for cid in kinds["DNA"]:
        seq = "".join({"5CM": "m", "5HC": "h"}.get(r.get_resname().strip(), r.get_resname().strip()[-1])
                      for r in model[cid] if is_nucleotide(r))
        out.append(f"{cid}:{seq}")
    return " / ".join(out)


# ---------------------------------------------------------------- experimental entries
ref = human_e2()
t1, rows = [], []
for pdb, meta in ENTRIES.items():
    s = load_structure(pdb)
    m = s[0]
    kinds = chains_by_kind(m)
    entry = load_json(RAW / "pdb" / f"{pdb}_entry.json")
    info = entry.get("rcsb_entry_info", {})
    cit = entry.get("rcsb_primary_citation", {})
    refine = (entry.get("refine") or [{}])[0]
    dssp = run_dssp(RAW / "pdb" / f"{pdb}.cif", DSSP_DIR / f"{pdb}.dssp")
    spans, diffs = [], set()
    for cid in kinds["MeCP2"]:
        mp = map_to_e2(m[cid])
        nums = sorted(mp.values())
        spans.append(f"{cid} {e2_to_e1(nums[0])}–{e2_to_e1(nums[-1])}")
        for r in m[cid]:
            if r.id not in mp:
                continue
            n2 = mp[r.id]
            aa = THREE.get(r.get_resname().strip(), "X")
            if aa != ref[n2 - 1]:   # engineered or pathogenic changes; in 1UB1 (chicken), species differences
                diffs.add(f"{ref[n2 - 1]}{n2}{aa}" + (" (SeMet)" if r.get_resname() == "MSE" else ""))
            st, acc = dssp.get((cid, r.id[1], r.id[2].strip()), ("-", None))
            rows.append(dict(pdb=pdb, chain=cid, e1=e2_to_e1(n2), e2=n2, aa=aa, dssp=st, ss3=ss3(st), acc=acc))
    waters = sum(is_water(r) for c in m for r in c)
    t1.append(dict(
        pdb=pdb, method=(entry.get("exptl") or [{}])[0].get("method", ""),
        resolution=(info.get("resolution_combined") or [""])[0], r_free=refine.get("ls_rfactor_rfree", ""),
        models=len(s), released=entry.get("rcsb_accession_info", {}).get("initial_release_date", "")[:10],
        mecp2_chains_e1=", ".join(spans), partner=("TBLR1 WD40 (mouse)" if kinds["TBLR1"] else
                                                     ("DNA " + meta["dna"]) if kinds["DNA"] else "none"),
        dna=dna_strands(m, kinds), waters=waters, differs_from_human_e2=("chicken: " if pdb == "1UB1" else "") + (", ".join(sorted(diffs, key=lambda d: int(d[1:4]))) or "none"),
        pmid=cit.get("pdbx_database_id_pub_med", ""), citation_title=cit.get("title", ""), note=meta["note"]))
    print(f"{pdb}: {', '.join(spans)}; waters {waters}; differences {', '.join(sorted(diffs)) or 'none'}")

RES.mkdir(exist_ok=True)
with open(RES / "table1_structures.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(t1[0]))
    w.writeheader()
    w.writerows(t1)
with open(RES / "residues_experimental.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

# ---------------------------------------------------------------- AlphaFold DB model of e1
af_cif = RAW / "afdb" / "AF-P51608-2-F1-model_v6.cif"
dssp = run_dssp(af_cif, DSSP_DIR / "AF-P51608-2-F1.dssp")
from Bio.PDB import MMCIFParser  # noqa: E402
af = MMCIFParser(QUIET=True).get_structure("af", str(af_cif))[0]["A"]
e1seq = human_e1()
af_rows = []
for r in af:
    n1 = r.id[1]
    st, acc = dssp.get(("A", n1, ""), ("-", None))
    af_rows.append(dict(e1=n1, aa=e1seq[n1 - 1], dssp=st, ss3=ss3(st), plddt=round(r["CA"].get_bfactor(), 2)))
with open(RES / "residues_alphafold_e1.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(af_rows[0]))
    w.writeheader()
    w.writerows(af_rows)


def state(r):
    return "disordered" if r["plddt"] <= 50 else {"other": "loop"}.get(r["ss3"], r["ss3"])


spans = [("whole chain", 1, len(af_rows))] + [(k, 1 if a == 1 else e2_to_e1(a), e2_to_e1(b)) for k, _, a, b in REGIONS_E2]
state_rows = []
for key, a, b in spans:
    sel = [state(r) for r in af_rows if a <= r["e1"] <= b]
    state_rows.append(dict(region=key, e1_start=a, e1_end=b, residues=len(sel),
                           **{k: round(100 * sel.count(k) / len(sel), 1) for k in ("helix", "strand", "loop", "disordered")}))
with open(RES / "structural_states.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(state_rows[0]))
    w.writeheader()
    w.writerows(state_rows)

# ---------------------------------------------------------------- Table 2
def fractions(states):
    n = len(states)
    if not n:
        return dict(n=0, helix="", strand="", other="")
    c = {k: sum(ss3(s) == k for s in states) for k in ("helix", "strand", "other")}
    return dict(n=n, **{k: round(100 * v / n, 1) for k, v in c.items()})


def bands(pl):
    pl = np.asarray(pl, float)
    if not len(pl):
        return dict(plddt_gt90="", plddt_70_90="", plddt_50_70="", plddt_le50="")
    return dict(plddt_gt90=round(100 * (pl > 90).mean(), 1), plddt_70_90=round(100 * ((pl > 70) & (pl <= 90)).mean(), 1),
                plddt_50_70=round(100 * ((pl > 50) & (pl <= 70)).mean(), 1), plddt_le50=round(100 * (pl <= 50).mean(), 1))


t2 = []
for key, name, a2, b2 in REGIONS_E2:
    a1, b1 = (1 if a2 == 1 else e2_to_e1(a2)), e2_to_e1(b2)
    span = f"{a1}–{b1} ({a2}–{b2})"
    length = b1 - a1 + 1
    # experimental: one row per group of entries
    groups = {"X-ray, DNA-bound, no Rett variant": ["3C2I", "6C1Y", "6OGJ", "6OGK", "6YWW"],
              "X-ray, DNA-bound, Rett variant": ["5BT2", "9RPP", "9RPQ"],
              "NMR, free (1QK9, model 1)": ["1QK9"], "NMR, free, chicken (1UB1, model 1)": ["1UB1"],
              "X-ray, NID peptide on TBLR1 (5NAF, mouse)": ["5NAF"]}
    for label, pdbs in groups.items():
        per = []
        for p in pdbs:
            chains = sorted({r["chain"] for r in rows if r["pdb"] == p})
            for ch in chains[:1]:      # first MeCP2 copy of each entry
                st = [r["dssp"] for r in rows if r["pdb"] == p and r["chain"] == ch and a2 <= r["e2"] <= b2]
                if st:
                    per.append(fractions(st))
        if not per:
            continue
        def rng(k):
            v = [x[k] for x in per]
            return f"{np.mean(v):.1f}" + (f" ({min(v):.1f}–{max(v):.1f})" if len(v) > 1 else "")
        t2.append(dict(region=key, name=name, span_e1_e2=span, source=label + (f", {len(per)} entries" if len(per) > 1 else ""),
                       kind="experimental", residues=f"{rng('n')} of {length}", helix=rng("helix"), strand=rng("strand"),
                       other=rng("other"), **bands([])))
    sel = [r for r in af_rows if a1 <= r["e1"] <= b1]
    for label, keep in (("AlphaFold DB AF-P51608-2-F1 v6, all residues", sel),
                        ("AlphaFold DB AF-P51608-2-F1 v6, pLDDT > 70 only", [r for r in sel if r["plddt"] > 70])):
        fr = fractions([r["dssp"] for r in keep])
        t2.append(dict(region=key, name=name, span_e1_e2=span, source=label, kind="predicted",
                       residues=f"{fr['n']} of {length}", helix=fr["helix"], strand=fr["strand"], other=fr["other"],
                       **bands([r["plddt"] for r in sel] if keep is sel else [])))
with open(RES / "table2_secondary_structure.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(t2[0]))
    w.writeheader()
    w.writerows(t2)
for r in t2:
    print(f"{r['region']:4} {r['source'][:52]:52} n={r['residues']:14} H {r['helix']!s:16} E {r['strand']!s:16} "
          f"pLDDT≤50 {r['plddt_le50']}")


# ---------------------------------------------------------------- backbone geometry and B-factors
RAMA = np.load(CUR / "rama_allowed.npz", allow_pickle=True)["viol"]
STEP = 360 // RAMA.shape[0]
ALLOWED, GENEROUS = 0.30, 0.50
HIGH_B = 1.5


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v, w = b0 - np.dot(b0, b1n) * b1n, b2 - np.dot(b2, b1n) * b1n
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1n, v), w), np.dot(v, w))))


def rama_overlap(phi, psi):
    return float(RAMA[int((psi + 180) // STEP) % RAMA.shape[0], int((phi + 180) // STEP) % RAMA.shape[1]])


dssp_of = {(r["pdb"], r["chain"], r["e2"]): r["dssp"] for r in rows}
geo, summ = [], []
for pdb, meta in ENTRIES.items():
    m = load_structure(pdb)[0]
    mc = chains_by_kind(m)["MeCP2"][0]
    mp = map_to_e2(m[mc])
    res = [r for r in m[mc] if r.id in mp and all(a in r for a in ("N", "CA", "C"))]
    xray = meta.get("state") == "bound" or pdb == "5NAF"
    bca = np.array([r["CA"].get_bfactor() for r in res])
    mu, sd = bca.mean(), bca.std()
    out = []
    for i, r in enumerate(res):
        prev = res[i - 1] if i and res[i - 1].id[1] == r.id[1] - 1 else None
        nxt = res[i + 1] if i + 1 < len(res) and res[i + 1].id[1] == r.id[1] + 1 else None
        phi = dihedral(prev["C"].coord, r["N"].coord, r["CA"].coord, r["C"].coord) if prev else None
        psi = dihedral(r["N"].coord, r["CA"].coord, r["C"].coord, nxt["N"].coord) if nxt else None
        omg = dihedral(prev["CA"].coord, prev["C"].coord, r["N"].coord, r["CA"].coord) if prev else None
        aa = THREE[r.get_resname().strip()]
        ov = rama_overlap(phi, psi) if phi is not None and psi is not None else None
        side = [a.get_bfactor() for a in r if a.get_id() not in ("N", "CA", "C", "O") and a.element != "H"]
        top = max((a for a in r if a.element != "H"), key=lambda a: a.get_bfactor())
        n2 = mp[r.id]
        out.append(dict(
            pdb=pdb, chain=mc, e1=e2_to_e1(n2), e2=n2, aa=aa, dssp=dssp_of.get((pdb, mc, n2), ""),
            phi=round(phi, 1) if phi is not None else "", psi=round(psi, 1) if psi is not None else "",
            omega=round(omg, 1) if omg is not None else "", cis=omg is not None and abs(omg) < 30,
            rama_overlap=round(ov, 2) if ov is not None else "",
            rama="" if ov is None else "allowed" if ov <= ALLOWED else "generous" if ov <= GENEROUS else "outlier",
            b_ca=round(float(r["CA"].get_bfactor()), 1) if xray else "",
            b_side=round(float(np.mean(side)), 1) if xray and side else "",
            b_max=round(float(top.get_bfactor()), 1) if xray else "", b_max_atom=top.get_id() if xray else "",
            bz_ca=round(float((r["CA"].get_bfactor() - mu) / sd), 2) if xray and sd > 0 else ""))
    geo += out
    has = [g for g in out if g["rama"]]
    general = [g for g in has if g["aa"] not in "GP"]
    summ.append(dict(
        pdb=pdb, chain=mc, residues_with_phi_psi=len(has),
        allowed_pct=round(100 * sum(g["rama"] == "allowed" for g in has) / len(has), 1),
        generous_pct=round(100 * sum(g["rama"] == "generous" for g in has) / len(has), 1),
        outliers_non_gly_pro=";".join(f"{g['aa']}{g['e1']}" for g in general if g["rama"] == "outlier"),
        glycines_outside_allowed=";".join(f"G{g['e1']}" for g in has if g["aa"] == "G" and g["rama"] != "allowed"),
        cis_peptides=";".join(f"{g['aa']}{g['e1']}" for g in out if g["cis"]),
        prolines=";".join(f"P{g['e1']}({g['phi']:.0f},{g['psi']:.0f})" if g["rama"] else f"P{g['e1']}"
                          for g in out if g["aa"] == "P"),
        high_b=";".join(f"{g['aa']}{g['e1']}" for g in out if g["bz_ca"] != "" and g["bz_ca"] > HIGH_B),
        b_ca_median=round(float(np.median(bca)), 1) if xray else ""))
    s = summ[-1]
    print(f"{pdb}: {s['residues_with_phi_psi']} residues, allowed {s['allowed_pct']}%, outliers (non-Gly/Pro) "
          f"{s['outliers_non_gly_pro'] or '-'}, cis {s['cis_peptides'] or '-'}, high B {s['high_b'] or '-'}")
for name, data in (("backbone_geometry.csv", geo), ("backbone_summary.csv", summ)):
    with open(RES / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)
