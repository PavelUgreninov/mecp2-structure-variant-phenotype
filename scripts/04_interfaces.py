"""Step 4: how MeCP2 touches each partner, in each experimental entry and in the AlphaFold 3 models.

For every MeCP2 chain copy and each partner (DNA duplex, or TBLR1 in 5NAF and in the AlphaFold 3 model with TBLR1):
  contact        heavy atoms within CONTACT Å (common.py)
  base / backbone contact to a DNA base, or to the phosphate and sugar
  polar          N or O within POLAR Å of a partner N or O (by distance only)
  hydrogen bond  donor within POLAR Å of an acceptor, typed by atom (common.PROT_DONOR ... DNA_ACCEPTOR); there are no
                 hydrogens in the models, so no angle criterion is applied
  salt bridge    Lys NZ / Arg NE, NH1, NH2 within 4.0 Å of a DNA phosphate oxygen or Asp/Glu carboxylate oxygen
  hydrophobic    a carbon or sulfur with no bonded N or O (common.apolar) within CONTACT Å of such an atom of the partner
  methyl         any atom within METHYL Å of the methyl carbon of 5mC (C5A) or the hydroxymethyl carbon of 5hmC (C5M)
  water bridge   a water oxygen within WATER Å of a MeCP2 N or O and of a partner N or O (experimental entries only)
  ΔSASA          SASA(MeCP2 alone) - SASA(MeCP2 in the complex), Shrake-Rupley, probe 1.4 Å (Biopython)
  chem           side-chain chemistry of the residue (common.CHEM)
For the AlphaFold 3 models (common.AF3) the measures above are taken on model_0, the top-ranked sample. Every residue
also carries its pLDDT and three measures of support: in how many of the five samples it touches the partner, the
highest contact probability to a partner token, and the symmetric PAE S = max(PAE[i, j], PAE[j, i]) of its best
contact (full_data_0). A contact is "supported" when it holds in at least common.MIN_SAMPLES samples and has a
partner token with contact probability >= common.CONTACT_PROB and S < common.PAE_MAX Å (the conventions of homework 5
and 6). Modified nucleotides are split into atom tokens by AlphaFold 3; they are merged back to their residue. The
summary gives the chain-pair ipTM of model_0, its range over the samples, and the number of supported interface
residues. The predicted contacts are compared with the experimental ones in results/af3_vs_experimental.csv, per
domain and AT-hook in results/af3_contacts_by_domain.csv, and residue by residue in results/af3_support.csv.

Writes results/interface_residues.csv, results/interface_summary.csv, results/water_bridges.csv,
results/accessibility_free.csv (relative accessibility of each residue with the partner removed),
results/af3_vs_experimental.csv, results/af3_contacts_by_domain.csv, results/af3_support.csv and
results/af3_pae_summary.csv (per AlphaFold 3 job with a partner: ipTM of each sample, and the median and lowest
predicted aligned error, max(PAE[i, j], PAE[j, i]), between MBD residues and DNA and between NID residues and TBLR1;
chains are identified by length: MeCP2 498 or 486, TBLR1 514, DNA the rest).

    python -I scripts/04_interfaces.py
"""
import csv
import gzip
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (AF3, AF3_SAMPLES, CHEM, CONTACT, CONTACT_PROB, ENTRIES, MAX_ASA, METHYL, MIN_SAMPLES,  # noqa: E402
                    MOTIFS_E2, PAE_MAX, PHOSPHATE, POLAR, RAW, REGIONS_E2, RES, SHIFT, SUGAR, THREE, WATER, WT_METHYL, apolar,
                    chains_by_kind, e2_to_e1, hbond_role, heavy, is_amino, is_nucleotide, is_water, load_json,
                    load_structure, map_to_e2)
from Bio.PDB import MMCIFParser  # noqa: E402
from Bio.PDB import NeighborSearch  # noqa: E402
from Bio.PDB.Model import Model  # noqa: E402
from Bio.PDB.SASA import ShrakeRupley  # noqa: E402
from Bio.PDB.Structure import Structure  # noqa: E402

CATION = {("LYS", "NZ"), ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2")}
ANION = {"OP1", "OP2", "OD1", "OD2", "OE1", "OE2"}
METHYL_C = {"5CM": "C5A", "5HC": "C5M"}


def polymer_copy(chains):
    """A new structure with copies of the chains, waters and ions removed (modified nucleotides kept)."""
    s, m = Structure("x"), Model(0)
    s.add(m)
    for ch in chains:
        c = ch.copy()
        for r in list(c):
            if not (is_amino(r) or is_nucleotide(r)):
                c.detach_child(r.id)
        m.add(c)
    return s


def sasa_by_residue(chains):
    s = polymer_copy(chains)
    ShrakeRupley().compute(s[0], level="R")
    return {(c.id, r.id): r.sasa for c in s[0] for r in c}


def atom_kind(atom):
    name = atom.get_id()
    return "backbone" if name in PHOSPHATE or name in SUGAR else "base"


def polymer_atoms(chains):   # waters and ions can sit in a DNA or TBLR1 chain: leave them out
    return [a for c in chains for r in c if is_amino(r) or is_nucleotide(r) for a in heavy(r)]


def chain_pair_iptm(name, model, a, partners):
    """Highest ipTM between MeCP2 chain a and the partner chains in each sample (summary_confidences_N.json)."""
    order = [c.id for c in model]
    out = []
    for n in range(AF3_SAMPLES):
        conf = json.load(open(RAW / "af3" / AF3[name]["folder"] / f"summary_confidences_{n}.json"))
        out.append(max(conf["chain_pair_iptm"][order.index(a)][order.index(p)] for p in partners))
    return out


def af3_support(name, mc, partner_ids):
    """{residue number in the model: support measures} for MeCP2 chain mc against the partner chains."""
    folder = RAW / "af3" / AF3[name]["folder"]
    samples = {}                                    # residue -> number of samples with a heavy-atom contact
    for n in range(AF3_SAMPLES):
        m = MMCIFParser(QUIET=True).get_structure(name, str(folder / f"model_{n}.cif"))[0]
        ns = NeighborSearch(polymer_atoms([m[c] for c in partner_ids]))
        for r in m[mc]:
            if any(ns.search(a.coord, CONTACT) for a in heavy(r)):
                samples[r.id[1]] = samples.get(r.id[1], 0) + 1
    full = json.load(gzip.open(folder / "full_data_0.json.gz", "rt"))
    chains, resids = np.array(full["token_chain_ids"]), np.array(full["token_res_ids"])
    pae, cp = np.array(full["pae"], float), np.array(full["contact_probs"], float)
    sym = np.maximum(pae, pae.T)
    part = np.isin(chains, list(partner_ids))
    out = {}
    for i in np.where(chains == mc)[0]:             # one token per amino acid
        good = cp[i, part] >= CONTACT_PROB
        best = float(sym[i, part][good].min()) if good.any() else None
        out[int(resids[i])] = dict(samples=samples.get(int(resids[i]), 0), contact_prob=round(float(cp[i, part].max()), 2),
                                   pae=round(best, 1) if best is not None else "",
                                   supported=samples.get(int(resids[i]), 0) >= MIN_SAMPLES and best is not None
                                   and best < PAE_MAX)
    return out


res_rows, sum_rows, wat_rows, free_rows, sup_rows = [], [], [], [], []
for pdb in list(ENTRIES) + list(AF3):
    predicted = pdb in AF3
    meta = AF3[pdb] if predicted else ENTRIES[pdb]
    m = load_structure(pdb)[0]
    kinds = chains_by_kind(m)
    resolution = "" if predicted else (load_json(RAW / "pdb" / f"{pdb}_entry.json").get("rcsb_entry_info", {})
                                       .get("resolution_combined") or [""])[0]
    waters = [a for c in m for r in c if is_water(r) for a in r if a.element == "O"]
    for copy, mc in enumerate(kinds["MeCP2"]):
        chain = m[mc]
        mp = map_to_e2(chain)
        prot = [r for r in chain if r.id in mp]
        plddt = {r.id: r["CA"].get_bfactor() for r in prot} if predicted else {}
        # relative accessibility with every other chain removed
        free = sasa_by_residue([chain])
        if not predicted:
            for r in prot:
                aa = THREE[r.get_resname().strip()]
                free_rows.append(dict(pdb=pdb, chain=mc, copy=copy, e1=e2_to_e1(mp[r.id]), e2=mp[r.id], aa=aa,
                                      sasa=round(free[(mc, r.id)], 1), rel_acc=round(free[(mc, r.id)] / MAX_ASA[aa], 3)))
        for partner_kind in [k for k in ("DNA", "TBLR1") if kinds[k]]:
            nucleic = partner_kind == "DNA"
            ns_all = NeighborSearch(polymer_atoms([m[c] for c in kinds[partner_kind]]))
            near = {b.get_parent().get_parent().id for r in prot for a in heavy(r) for b in ns_all.search(a.coord, CONTACT)}
            pchains = [m[c] for c in kinds[partner_kind] if c in near]
            if not pchains:
                continue
            label = partner_kind if not nucleic else f"DNA {meta['dna']}"
            sup = af3_support(pdb, mc, kinds[partner_kind]) if predicted else {}
            for r in prot:
                x = sup.get(r.id[1])
                if x and (x["samples"] or x["contact_prob"] >= CONTACT_PROB):
                    sup_rows.append(dict(model=pdb, partner=partner_kind, e1=e2_to_e1(mp[r.id]), e2=mp[r.id],
                                         aa=THREE[r.get_resname().strip()], plddt=round(plddt[r.id], 1), **x))
            patoms = polymer_atoms(pchains)
            ns = NeighborSearch(patoms)
            polar_p = [a for a in patoms if a.element in ("N", "O")]
            ns_polar = NeighborSearch(polar_p)
            role_p = {a: hbond_role(a, nucleic) for a in polar_p}
            apolar_p = {a for a in patoms if apolar(a)}
            methyl_atoms = [r[METHYL_C[r.get_resname().strip()]] for c in pchains for r in c
                            if r.get_resname().strip() in METHYL_C and METHYL_C[r.get_resname().strip()] in r]
            ns_methyl = NeighborSearch(methyl_atoms) if methyl_atoms else None
            # waters that bridge MeCP2 and the partner
            prot_polar = [a for r in prot for a in heavy(r) if a.element in ("N", "O")]
            ns_pp = NeighborSearch(prot_polar)
            bridges = {}
            for w in waters:
                hp = ns_pp.search(w.coord, WATER)
                hq = ns_polar.search(w.coord, WATER)
                if hp and hq:
                    bridges[w] = (hp, hq)
                    wat_rows.append(dict(
                        pdb=pdb, chain=mc, water=f"{w.get_parent().get_parent().id}:{w.get_parent().id[1]}",
                        b_factor=round(w.get_bfactor(), 1),
                        mecp2_e1=";".join(sorted({f"{THREE[a.get_parent().get_resname().strip()]}{e2_to_e1(mp[a.get_parent().id])}"
                                                   for a in hp if a.get_parent().id in mp})),
                        partner=";".join(sorted({f"{a.get_parent().get_parent().id}:{a.get_parent().get_resname().strip()}"
                                                 f"{a.get_parent().id[1]}" for a in hq})),
                        near_methyl=bool(ns_methyl and ns_methyl.search(w.coord, METHYL))))
            # buried surface
            s_p = free
            s_q = sasa_by_residue(pchains)
            s_pq = sasa_by_residue([chain] + pchains)
            d_p = sum(s_p.values()) - sum(v for k, v in s_pq.items() if k[0] == mc)
            d_q = sum(s_q.values()) - sum(v for k, v in s_pq.items() if k[0] != mc)
            n_int = n_pol = n_hb = n_salt = n_hyd = n_sup = 0
            base_res, back_res, methyl_res, hyd_res = set(), set(), set(), set()
            for r in prot:
                n1, aa = e2_to_e1(mp[r.id]), THREE[r.get_resname().strip()]
                hits = [(a, b) for a in heavy(r) for b in ns.search(a.coord, CONTACT)]
                pol = [(a, b) for a in heavy(r) if a.element in ("N", "O") for b in ns_polar.search(a.coord, POLAR)]
                hb = [(a, b) for a, b in pol if ("D" in hbond_role(a) and "A" in role_p[b])
                      or ("A" in hbond_role(a) and "D" in role_p[b])]
                salt = [(a, b) for a, b in pol + [(a, b) for a in heavy(r) for b in ns.search(a.coord, 4.0)]
                        if (r.get_resname(), a.get_id()) in CATION and b.get_id() in ANION]
                salt = {(a.get_id(), b.get_full_id()) for a, b in salt}
                hyd = [(a, b) for a, b in hits if b in apolar_p and apolar(a)]
                meth = [a for a in heavy(r) if ns_methyl and ns_methyl.search(a.coord, METHYL)]
                wb = sum(1 for w, (hp, hq) in bridges.items() if any(a.get_parent() is r for a in hp))
                dsasa = s_p[(mc, r.id)] - s_pq[(mc, r.id)]
                if not (hits or wb or meth):
                    continue
                kinds_hit = {atom_kind(b) for _, b in hits} if nucleic else set()
                n_int += bool(hits)
                n_sup += bool(hits) and predicted and sup[r.id[1]]["supported"]
                n_pol += len(pol)
                n_hb += len(hb)
                n_salt += len(salt)
                n_hyd += len(hyd)
                if hyd:
                    hyd_res.add(n1)
                if "base" in kinds_hit:
                    base_res.add(n1)
                if "backbone" in kinds_hit:
                    back_res.add(n1)
                if meth:
                    methyl_res.add(n1)
                res_rows.append(dict(
                    pdb=pdb, chain=mc, copy=copy, partner=label, e1=n1, e2=mp[r.id], aa=aa, chem=CHEM[aa],
                    contact=bool(hits), atom_contacts=len(hits), base="base" in kinds_hit,
                    backbone="backbone" in kinds_hit, polar=len(pol), hbonds=len(hb), salt_bridges=len(salt),
                    hydrophobic=len(hyd), methyl=bool(meth), water_bridges=wb, dsasa=round(dsasa, 1),
                    plddt=round(plddt[r.id], 1) if predicted else "",
                    **({k: sup[r.id[1]][k] for k in ("samples", "contact_prob", "pae", "supported")} if predicted else
                       dict(samples="", contact_prob="", pae="", supported=""))))
            iptms = chain_pair_iptm(pdb, m, mc, kinds[partner_kind]) if predicted else []
            sum_rows.append(dict(
                pdb=pdb, chain=mc, copy=copy, partner=label, kind="predicted" if predicted else "experimental",
                resolution=resolution, interface_residues=n_int, polar_contacts=n_pol, hbonds=n_hb,
                salt_bridges=n_salt, hydrophobic_contacts=n_hyd, hydrophobic_residues=len(hyd_res),
                base_contact_residues=len(base_res), backbone_contact_residues=len(back_res),
                methyl_contact_residues=";".join(str(x) for x in sorted(methyl_res)), bridging_waters=len(bridges),
                waters_in_entry=len(waters), bsa_mecp2=round(d_p, 1), bsa_partner=round(d_q, 1),
                bsa_total=round(d_p + d_q, 1),
                supported_interface_residues=n_sup if predicted else "",
                iptm=iptms[0] if predicted else "",
                iptm_range=f"{min(iptms):.2f}–{max(iptms):.2f}" if predicted else ""))
            print(f"{pdb} {mc}–{label}: {n_int} residues, {n_hb} H-bonds, {n_salt} salt bridges, {n_hyd} hydrophobic, "
                  f"{len(bridges)} bridging waters, buried {d_p + d_q:.0f} Å², methyl contacts {sorted(methyl_res)}"
                  + (f", supported {n_sup}, ipTM {sum_rows[-1]['iptm']} ({sum_rows[-1]['iptm_range']})" if predicted else ""))


# ---------------------------------------------------------------- predicted against experimental contacts
def contact_set(pdb, partner_prefix, supported=False):
    return {int(r["e1"]) for r in res_rows if r["pdb"] == pdb and r["copy"] == 0 and r["contact"]
            and r["partner"].startswith(partner_prefix) and (not supported or r["supported"] is True)}


dna_votes = {}
for p in WT_METHYL:
    for n in contact_set(p, "DNA"):
        dna_votes[n] = dna_votes.get(n, 0) + 1
reference = {"DNA": {n for n, v in dna_votes.items() if v >= 2}, "TBLR1": contact_set("5NAF", "TBLR1")}
cmp_rows = []
for name in AF3:
    for partner in ("DNA", "TBLR1"):
        ref = reference[partner]
        if not any(r["pdb"] == name and r["partner"].startswith(partner) for r in res_rows):
            continue                      # this model has no such partner
        for supported in (False, True):
            pred = contact_set(name, partner, supported)
            both = pred & ref
            cmp_rows.append(dict(
                model=name, partner=partner, residues="supported only" if supported else "all (model 0)",
                predicted=len(pred), experimental=len(ref), shared=len(both),
                recall=round(len(both) / len(ref), 2) if ref else "", precision=round(len(both) / len(pred), 2) if pred else "",
                only_predicted=";".join(str(n) for n in sorted(pred - ref)),
                only_experimental=";".join(str(n) for n in sorted(ref - pred))))
for r in cmp_rows:
    print(f"  {r['model']:17} {r['partner']:5} {r['residues']:16} predicted {r['predicted']:3}, shared {r['shared']:2} of "
          f"{r['experimental']} experimental (recall {r['recall']}, precision {r['precision']})")

# which domains and AT-hooks of the full-length predicted chain touch each partner
dom_rows = []
for name in AF3:
    for partner in ("DNA", "TBLR1"):
        rows_ = [r for r in res_rows if r["pdb"] == name and r["copy"] == 0 and r["contact"] and r["partner"].startswith(partner)]
        if not rows_:
            continue
        for key, dname, a2, b2 in REGIONS_E2 + MOTIFS_E2:
            a1, b1 = (1 if a2 == 1 else e2_to_e1(a2)), e2_to_e1(b2)
            hit = [r for r in rows_ if a1 <= r["e1"] <= b1]
            dom_rows.append(dict(model=name, partner=partner, region=key, e1_span=f"{a1}-{b1}", contact_residues=len(hit),
                                 supported=sum(r["supported"] is True for r in hit),
                                 best_pae=min((r["pae"] for r in hit if r["pae"] != ""), default=""),
                                 hbonds=sum(r["hbonds"] for r in hit), salt_bridges=sum(r["salt_bridges"] for r in hit),
                                 hydrophobic=sum(r["hydrophobic"] for r in hit),
                                 mean_plddt=round(sum(r["plddt"] for r in hit) / len(hit), 1) if hit else "",
                                 residues=";".join(f"{r['aa']}{r['e1']}" for r in hit)))


def write(rows, name):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(RES / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


write(res_rows, "interface_residues.csv")
write(sum_rows, "interface_summary.csv")
write(wat_rows, "water_bridges.csv")
write(free_rows, "accessibility_free.csv")
write(cmp_rows, "af3_vs_experimental.csv")
write(dom_rows, "af3_contacts_by_domain.csv")
write(sup_rows, "af3_support.csv")


# ---------------------------------------------------------------- PAE between MeCP2 modules and their partners
def pae_blocks(name):
    meta = AF3[name]
    folder = RAW / "af3" / meta["folder"]
    full = json.load(gzip.open(folder / "full_data_0.json.gz", "rt"))
    chains, resids = np.array(full["token_chain_ids"]), np.array(full["token_res_ids"])
    pae = np.array(full["pae"], float)
    sym = np.maximum(pae, pae.T)
    size = {c: int((chains == c).sum()) for c in dict.fromkeys(chains)}
    mecp2 = next(c for c, n in size.items() if n in (498, 486))
    tblr1 = [c for c, n in size.items() if n == 514]
    dna = [c for c in size if c != mecp2 and c not in tblr1]
    shift = 0 if meta["isoform"] == "e1" else SHIFT          # residue numbers of e2 jobs are e2
    def block(lo, hi, partner):
        rows_ = (chains == mecp2) & (resids + shift >= lo) & (resids + shift <= hi)
        b = sym[np.ix_(rows_, np.isin(chains, partner))]
        return (round(float(np.median(b)), 1), round(float(b.min()), 1)) if b.size else ("", "")
    order = list(size)
    iptm, pair_dna, pair_tblr1 = [], [], []
    for n in range(AF3_SAMPLES):
        conf = json.load(open(folder / f"summary_confidences_{n}.json"))
        iptm.append(conf["iptm"])
        cp = conf["chain_pair_iptm"]
        if dna:
            pair_dna.append(cp[order.index(mecp2)][order.index(dna[0])])
        if tblr1:
            pair_tblr1.append(cp[order.index(mecp2)][order.index(tblr1[0])])
    mbd_dna = block(*E1_SPAN["MBD"], dna) if dna else ("", "")
    nid_tblr1 = block(*E1_SPAN["NID"], tblr1) if tblr1 else ("", "")
    rng = lambda v: f"{min(v):.2f}-{max(v):.2f}" if v else ""
    return dict(job=name, isoform=meta["isoform"], iptm_model0=iptm[0], iptm_range=rng(iptm), chain_pair_iptm_mecp2_dna=rng(pair_dna),
                chain_pair_iptm_mecp2_tblr1=rng(pair_tblr1), pae_mbd_dna_median=mbd_dna[0], pae_mbd_dna_min=mbd_dna[1],
                pae_nid_tblr1_median=nid_tblr1[0], pae_nid_tblr1_min=nid_tblr1[1])


E1_SPAN = {k: (e2_to_e1(a), e2_to_e1(b)) for k, _, a, b in REGIONS_E2 if k in ("MBD", "NID")}
write([pae_blocks(n) for n in AF3 if AF3[n]["dna"] != "none"], "af3_pae_summary.csv")
