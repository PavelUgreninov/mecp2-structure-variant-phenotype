"""Step 5: matched comparisons between entries (common.PAIRS) and per-residue flexibility.

For each pair, the first MeCP2 copy of each entry is superposed on the Cα atoms of the MBD core
(e2 95-158 present in both); per-residue Cα deviation is then measured for every common residue.
For 1QK9 every one of the 28 NMR models is superposed and the deviation is averaged over models.
Secondary structure (helix / strand / other, DSSP from step 3) is compared residue by residue within each pair;
pair_rmsd.csv lists the residues whose state differs (e1 number: reference state > compared state; h, s, o).
Interface changes come from results/interface_residues.csv (step 4).

Writes results/pair_rmsd.csv, results/pair_residue_deviation.csv, results/pair_interface_changes.csv,
results/flexibility.csv (NMR spread in 1QK9 and normalised Cα B-factors of the X-ray entries).

    python -I scripts/05_compare.py
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ENTRIES, PAIRS, RES, chains_by_kind, e2_to_e1, load_structure, map_to_e2  # noqa: E402
from Bio.SVDSuperimposer import SVDSuperimposer  # noqa: E402

CORE = (95, 158)


def ca_by_e2(model):
    """{e2: Cα coordinate} of the first MeCP2 copy, and the per-residue Cα B-factor."""
    mc = chains_by_kind(model)["MeCP2"][0]
    mp = map_to_e2(model[mc])
    ca = {mp[r.id]: r["CA"].coord for r in model[mc] if r.id in mp and "CA" in r}
    b = {mp[r.id]: r["CA"].get_bfactor() for r in model[mc] if r.id in mp and "CA" in r}
    return ca, b


def superpose(fixed, moving):
    common = sorted(set(fixed) & set(moving))
    core = [n for n in common if CORE[0] <= n <= CORE[1]]
    sup = SVDSuperimposer()
    sup.set(np.array([fixed[n] for n in core]), np.array([moving[n] for n in core]))
    sup.run()
    rot, tran = sup.get_rotran()
    dev = {n: float(np.linalg.norm(fixed[n] - (moving[n] @ rot + tran))) for n in common}
    return sup.get_rms(), len(core), dev


structures = {p: load_structure(p) for p in ENTRIES}
first = {p: ca_by_e2(s[0]) for p, s in structures.items()}
# DSSP state of the first MeCP2 copy (step 3), to see where secondary structure differs within a pair
first_chain = {p: chains_by_kind(s[0])["MeCP2"][0] for p, s in structures.items()}
ss3 = defaultdict(dict)
for r in csv.DictReader(open(RES / "residues_experimental.csv")):
    if r["chain"] == first_chain[r["pdb"]]:
        ss3[r["pdb"]][int(r["e2"])] = r["ss3"]

rmsd_rows, dev_rows = [], []
for a, b, what in PAIRS:
    fa = first[a][0]
    models = list(structures[b]) if len(structures[b]) > 1 else [structures[b][0]]
    devs, rmss, ncore = defaultdict(list), [], 0
    for mdl in models:
        rms, ncore, dev = superpose(fa, ca_by_e2(mdl)[0])
        rmss.append(rms)
        for n, d in dev.items():
            devs[n].append(d)
    changed = [n for n in sorted(devs) if n in ss3[a] and n in ss3[b] and ss3[a][n] != ss3[b][n]]
    rmsd_rows.append(dict(reference=a, compared=b, change=what, core_atoms=ncore,
                          core_rmsd=round(float(np.mean(rmss)), 2),
                          core_rmsd_range=f"{min(rmss):.2f}–{max(rmss):.2f}" if len(rmss) > 1 else "",
                          models=len(models),
                          ss_changed=";".join(f"{e2_to_e1(n)}:{ss3[a][n][0]}>{ss3[b][n][0]}" for n in changed)))
    for n in sorted(devs):
        dev_rows.append(dict(reference=a, compared=b, change=what, e1=e2_to_e1(n), e2=n,
                             deviation=round(float(np.mean(devs[n])), 2),
                             ss_reference=ss3[a].get(n, ""), ss_compared=ss3[b].get(n, "")))
    print(f"{a} → {b} ({what}): core Cα RMSD {np.mean(rmss):.2f} Å over {ncore} atoms, {len(models)} model(s)")

# ---------------------------------------------------------------- interface changes per pair
ires = list(csv.DictReader(open(RES / "interface_residues.csv")))
isum = list(csv.DictReader(open(RES / "interface_summary.csv")))


def contacts(pdb):
    return {int(r["e1"]): r for r in ires if r["pdb"] == pdb and r["copy"] == "0" and r["contact"] == "True"}


def summary(pdb):
    return next((r for r in isum if r["pdb"] == pdb and r["copy"] == "0"), None)


chg_rows = []
for a, b, what in PAIRS:
    sa, sb = summary(a), summary(b)
    if not (sa and sb):
        continue
    ca_, cb_ = contacts(a), contacts(b)
    row = dict(reference=a, compared=b, change=what,
               lost=";".join(f"{ca_[n]['aa']}{n}" for n in sorted(set(ca_) - set(cb_))),
               gained=";".join(f"{cb_[n]['aa']}{n}" for n in sorted(set(cb_) - set(ca_))))
    for k in ("interface_residues", "polar_contacts", "hbonds", "salt_bridges", "hydrophobic_contacts", "bridging_waters",
              "bsa_total"):
        row[f"{k}_ref"], row[f"{k}_cmp"] = sa[k], sb[k]
    row["resolution_ref"], row["resolution_cmp"] = sa["resolution"], sb["resolution"]
    chg_rows.append(row)

# ---------------------------------------------------------------- flexibility
flex = defaultdict(dict)
nmr = structures["1QK9"]
ref_ca = ca_by_e2(nmr[0])[0]
for n in ref_ca:
    pts = []
    for mdl in nmr:
        ca = ca_by_e2(mdl)[0]
        common = sorted(set(ref_ca) & set(ca))
        core = [k for k in common if CORE[0] <= k <= CORE[1]]
        sup = SVDSuperimposer()
        sup.set(np.array([ref_ca[k] for k in core]), np.array([ca[k] for k in core]))
        sup.run()
        rot, tran = sup.get_rotran()
        if n in ca:
            pts.append(ca[n] @ rot + tran)
    pts = np.array(pts)
    flex[n]["nmr_rmsf_1QK9"] = round(float(np.sqrt(((pts - pts.mean(0)) ** 2).sum(1).mean())), 2)
for p, meta in ENTRIES.items():
    if len(structures[p]) > 1 or p == "5NAF":
        continue
    b = first[p][1]
    v = np.array(list(b.values()))
    for n, x in b.items():
        flex[n][f"bz_{p}"] = round(float((x - v.mean()) / v.std()), 2)
flex_rows = [dict(e1=e2_to_e1(n), e2=n, **flex[n]) for n in sorted(flex)]


def write(rows, name):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(RES / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


write(rmsd_rows, "pair_rmsd.csv")
write(dev_rows, "pair_residue_deviation.csv")
write(chg_rows, "pair_interface_changes.csv")
write(flex_rows, "flexibility.csv")
for r in chg_rows:
    print(f"  {r['reference']}→{r['compared']}: lost {r['lost'] or '-'}; gained {r['gained'] or '-'}; "
          f"waters {r['bridging_waters_ref']}→{r['bridging_waters_cmp']}; buried {r['bsa_total_ref']}→{r['bsa_total_cmp']}")
