"""Step 8: clinical severity of the common MECP2 variant groups, and the structural class of each group.

Effect size. For every variant group of a cohort, Hedges' g compares its clinical severity score (CSS)
with all other participants of the same cohort who carry an MECP2 variant (the "no mutation" group is
left out of the reference). A positive g means more severe than the rest of the cohort.
  Cuddapah 2014: typical Rett syndrome, mean ± SD per group (primary analysis);
  Neul 2008: SD recovered from the 95% CI (t distribution, n - 1 df); about a quarter of its participants
             are also in Cuddapah 2014, so it is a check, not a second independent sample;
  Frullanti 2019: tiers only (European registry, independent), compared by rank.
Pooling. Groups that share a structural class are pooled with a DerSimonian-Laird random-effects model
(Cuddapah 2014 effects); I² is reported.

Structural class of a group (rule written before the severity values were read):
  missense    the structural_class of its residue in results/residue_sites.csv
  nonsense    "stop before the TBLR1 interface" when the stop precedes every residue that contacts TBLR1
              in 5NAF, otherwise "stop after the TBLR1 interface"
  C-terminal truncations: "stop after the TBLR1 interface"; large deletions: "no protein"
NMD: a stop codon after e1 codon 121 (c.363, 50 nucleotides before the last exon-exon junction c.413 of
NM_001110792.2; data/curated/transcript.tsv) is not expected to trigger nonsense-mediated decay.
Domains kept and lost (data/curated/domains.tsv): a truncated protein keeps a domain, AT-hook or the NLS that ends before
the stop codon, loses one that starts at or after it, and is cut inside the rest; a missense variant lies in the
domains that contain its residue. C-terminal truncations are placed at e1 392 (e2 380), the start of the region
where most of them fall (e2 380-410), so this column is approximate for that group.

ClinVar: each single-variant group is matched to the ClinVar record of the same e1 protein change (a single
nucleotide substitution on NM_001110792.2), which gives its c. name, VCV accession and dbSNP identifier.

Variant counts. The size of each group in the two independent cohorts: Cuddapah 2014 (US, typical and atypical RTT;
denominators are the participants with an MECP2 variant, 815 - 29 typical and 148 - 35 atypical, because the group sizes
count the few participants in two groups twice) and Frullanti 2019 (Europe, classic and atypical; 949 MECP2-positive
patients, data/curated/frullanti2019_table1.tsv). Neul 2008 is left out here because it overlaps Cuddapah 2014. Neither
cohort reports counts by sex: both are of girls and women, and Cuddapah 2014 lists one male among 148 atypical cases.

Atypical RTT. For each group with at least four atypical participants in Cuddapah 2014, Hedges' g compares the CSS of
atypical with typical participants who carry the same variant (negative: the atypical cases are milder than classic
RTT with that variant, positive: more severe; |g| < 0.005: as classic). Individual diagnoses of the named atypical forms (preserved speech,
congenital, early seizure) are not reported by variant, so the split into milder and more severe atypical RTT is made
by this direction, per group.

Writes results/severity_effects.csv, results/severity_by_class.csv, results/phenotype_features.csv,
results/severity_concordance.json, results/variant_counts.csv, results/severity_atypical.csv

    python -I scripts/08_severity.py
"""
import csv
import glob
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CUR, MOTIFS_E2, RAW, REGIONS_E2, RES, SIGNALS_E2, e2_to_e1, save_json  # noqa: E402
from clinvar_parse import dbsnp, parse_title  # noqa: E402


def tsv(name):
    return list(csv.DictReader((l for l in open(CUR / name) if not l.startswith("#")), delimiter="\t"))


transcript = {r["key"]: r["value"] for r in tsv("transcript.tsv")}
NMD_LAST_CODON = int(transcript["nmd_boundary_codon_e1"])
groups = {r["group"]: r for r in tsv("variant_groups.tsv")}
sites = {int(r["e1"]): r for r in csv.DictReader(open(RES / "residue_sites.csv"))}
tblr1 = sorted(int(r["e1"]) for r in csv.DictReader(open(RES / "interface_residues.csv"))
               if r["pdb"] == "5NAF" and r["copy"] == "0" and r["contact"] == "True")

# ClinVar record of each single-variant group: the substitution on the MANE transcript that gives its e1 change
clinvar = {}
for f in sorted(glob.glob(str(RAW / "clinvar" / "esummary_*.json"))):
    res = json.load(open(f))["result"]
    for u in res["uids"]:
        t = parse_title(res[u].get("title", ""))
        if t and t["on_mane"] and t["p"] and re.fullmatch(r"c\.\d+[ACGT]>[ACGT]", t["c"]):
            clinvar.setdefault(t["p"], []).append(dict(hgvs_c=t["c"], clinvar=res[u].get("accession", u),
                                                       dbsnp=dbsnp(res[u])))
for g in groups.values():
    if g["type"] in ("missense", "nonsense"):
        assert len(clinvar.get(g["change_e1"], [])) == 1, (g["group"], clinvar.get(g["change_e1"]))


def structural_class(g):
    t = groups[g]["type"]
    if t == "missense":
        return sites[int(groups[g]["position_e1"])]["structural_class"]
    if t in ("nonsense", "C-terminal truncation"):
        return "stop before the TBLR1 interface" if int(groups[g]["position_e1"]) <= tblr1[0] else \
            "stop after the TBLR1 interface"
    return "no protein"


def nmd(g):
    t = groups[g]["type"]
    if t in ("nonsense", "C-terminal truncation"):
        return "escapes" if int(groups[g]["position_e1"]) > NMD_LAST_CODON else "expected"
    return ""


PARTS = [(k, 1 if a == 1 else e2_to_e1(a), e2_to_e1(b)) for k, _, a, b in REGIONS_E2 + MOTIFS_E2 + SIGNALS_E2]


def parts(g):
    """(kept, cut inside, lost) domains and AT-hooks for a truncation; ('', affected, '') for a missense change."""
    t = groups[g]["type"]
    if t == "large deletion":
        return "", "", ";".join(k for k, _, _ in PARTS)
    p = int(groups[g]["position_e1"])
    if t == "missense":
        return "", ";".join(k for k, a, b in PARTS if a <= p <= b), ""
    return (";".join(k for k, a, b in PARTS if b < p), ";".join(k for k, a, b in PARTS if a < p <= b),
            ";".join(k for k, a, b in PARTS if a >= p))


def hedges(m1, s1, n1, m2, s2, n2):
    sp = math.sqrt(((n1 - 1) * s1 ** 2 + (n2 - 1) * s2 ** 2) / (n1 + n2 - 2))
    j = 1 - 3 / (4 * (n1 + n2) - 9)
    g = j * (m1 - m2) / sp
    v = (n1 + n2) / (n1 * n2) + g ** 2 / (2 * (n1 + n2))
    return g, v


def rest(stats_by_group, g):
    """Mean, SD and n of all other groups combined (from group means, SDs and sizes)."""
    others = [(m, s, n) for k, (m, s, n) in stats_by_group.items() if k != g and n > 1]
    N = sum(n for _, _, n in others)
    M = sum(m * n for m, _, n in others) / N
    ss = sum((n - 1) * s ** 2 + n * (m - M) ** 2 for m, s, n in others)
    return M, math.sqrt(ss / (N - 1)), N


def effects(stats_by_group):
    out = {}
    for g, (m, s, n) in stats_by_group.items():
        if n < 10:
            continue
        M, S, N = rest(stats_by_group, g)
        gg, v = hedges(m, s, n, M, S, N)
        out[g] = dict(g=gg, var=v, n=n, mean=m, sd=s, rest_mean=M, rest_n=N)
    return out


cud = {r["group"]: (float(r["typical_mean"]), float(r["typical_sd"]), int(r["typical_n"]))
       for r in tsv("severity_cuddapah2014.tsv") if r["group"] != "NOMUT"}
neul = {}
for r in tsv("severity_neul2008.tsv"):
    if r["group"] == "NOMUT":
        continue
    n = int(r["n"])
    sd = (float(r["ci_high"]) - float(r["ci_low"])) / 2 / stats.t.ppf(0.975, n - 1) * math.sqrt(n)
    neul[r["group"]] = (float(r["mean"]), sd, n)
e_cud, e_neul = effects(cud), effects(neul)
tier = {r["group"]: int(r["tier"]) for r in tsv("severity_frullanti2019.tsv")}

rows = []
for g in groups:
    if g not in e_cud:
        continue
    c = e_cud[g]
    se = math.sqrt(c["var"])
    kept, cut, lost = parts(g)
    row = dict(group=g, type=groups[g]["type"], change_e1=groups[g]["change_e1"], change_e2=groups[g]["change_e2"],
               **(clinvar[groups[g]["change_e1"]][0] if groups[g]["change_e1"] in clinvar else {}),
               structural_class=structural_class(g), nmd=nmd(g), domains_kept=kept, domains_cut_or_hit=cut,
               domains_lost=lost,
               cuddapah_n=c["n"], cuddapah_mean=c["mean"], cuddapah_sd=c["sd"], cuddapah_rest_mean=round(c["rest_mean"], 2),
               g_cuddapah=round(c["g"], 3), ci_low=round(c["g"] - 1.96 * se, 3), ci_high=round(c["g"] + 1.96 * se, 3))
    if g in e_neul:
        nse = math.sqrt(e_neul[g]["var"])
        row.update(neul_n=e_neul[g]["n"], g_neul=round(e_neul[g]["g"], 3),
                   neul_ci_low=round(e_neul[g]["g"] - 1.96 * nse, 3), neul_ci_high=round(e_neul[g]["g"] + 1.96 * nse, 3))
    row["frullanti_tier"] = tier.get(g, "")
    rows.append(row)


def dersimonian_laird(gs, vs):
    gs, vs = np.asarray(gs, float), np.asarray(vs, float)
    w = 1 / vs
    fixed = (w * gs).sum() / w.sum()
    q = (w * (gs - fixed) ** 2).sum()
    df = len(gs) - 1
    c = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (q - df) / c) if df > 0 else 0.0
    wr = 1 / (vs + tau2)
    pooled = (wr * gs).sum() / wr.sum()
    se = math.sqrt(1 / wr.sum())
    i2 = max(0.0, (q - df) / q) * 100 if q > 0 and df > 0 else 0.0
    return pooled, se, tau2, i2, q, df


cls_rows = []
for cls in dict.fromkeys(r["structural_class"] for r in rows):
    sel = [r for r in rows if r["structural_class"] == cls]
    gs = [e_cud[r["group"]]["g"] for r in sel]
    vs = [e_cud[r["group"]]["var"] for r in sel]
    pooled, se, tau2, i2, q, df = dersimonian_laird(gs, vs)
    cls_rows.append(dict(structural_class=cls, groups=";".join(r["group"] for r in sel), k=len(sel),
                         participants=sum(r["cuddapah_n"] for r in sel), pooled_g=round(pooled, 3),
                         ci_low=round(pooled - 1.96 * se, 3), ci_high=round(pooled + 1.96 * se, 3),
                         tau2=round(tau2, 4), i2=round(i2, 1), q=round(q, 2), df=df))

# concordance between cohorts
shared = [r for r in rows if "g_neul" in r]
rho_n = stats.spearmanr([r["g_cuddapah"] for r in shared], [r["g_neul"] for r in shared])
tiered = [r for r in rows if r["frullanti_tier"] != ""]
rho_f = stats.spearmanr([r["g_cuddapah"] for r in tiered], [r["frullanti_tier"] for r in tiered])
conc = dict(spearman_cuddapah_neul=dict(rho=round(rho_n.statistic, 3), p=round(rho_n.pvalue, 4), k=len(shared),
                                         note="cohorts overlap (about a quarter of Cuddapah 2014 was in Neul 2008)"),
            spearman_cuddapah_frullanti_tier=dict(rho=round(rho_f.statistic, 3), p=round(rho_f.pvalue, 4), k=len(tiered),
                                                  note="independent European registry; tiers 1-3"))

# phenotype features (Neul 2008, Table 3) as % lacking each ability, with HPO terms
hpo = tsv("hpo_features.tsv")
ph_rows = []
for r in tsv("severity_neul2008.tsv"):
    if r["group"] not in groups:
        continue
    for h in hpo:
        ph_rows.append(dict(group=r["group"], change_e1=groups[r["group"]]["change_e1"], n=r["n"],
                            structural_class=structural_class(r["group"]), feature=h["feature"], hpo_id=h["hpo_id"],
                            hpo_label=h["hpo_label"], percent_with_feature=100 - int(r[h["neul2008_column"]])))


def write(rs, name):
    keys = list(dict.fromkeys(k for r in rs for k in r))
    with open(RES / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rs)


# ---------------------------------------------------------------- variant counts in the two independent cohorts
CUD_POSITIVE = dict(typical=815 - 29, atypical=148 - 35)      # Cuddapah 2014, Results: totals minus "no mutation"
cud_all = {r["group"]: r for r in tsv("severity_cuddapah2014.tsv")}
fru = {r["group"]: r for r in tsv("frullanti2019_table1.tsv")}
FRU_POSITIVE = dict(classic=sum(int(r["classic_n"]) for r in fru.values()),
                    atypical=sum(int(r["atypical_n"]) for r in fru.values()))
count_rows = []
for g in groups:
    c, f = cud_all[g], fru[g]
    ct, ca, fc, fa = int(c["typical_n"]), int(c["atypical_n"] or 0), int(f["classic_n"]), int(f["atypical_n"])
    n_all = sum(CUD_POSITIVE.values()) + sum(FRU_POSITIVE.values())
    count_rows.append(dict(group=g, change_e1=groups[g]["change_e1"], type=groups[g]["type"],
                           cuddapah_typical_n=ct, cuddapah_atypical_n=ca, frullanti_classic_n=fc, frullanti_atypical_n=fa,
                           cuddapah_pct=round(100 * (ct + ca) / sum(CUD_POSITIVE.values()), 1),
                           frullanti_pct=round(100 * (fc + fa) / sum(FRU_POSITIVE.values()), 1),
                           pooled_pct=round(100 * (ct + ca + fc + fa) / n_all, 1),
                           atypical_share_cuddapah=round(100 * ca / (ct + ca), 1),
                           atypical_share_frullanti=round(100 * fa / (fc + fa), 1),
                           frullanti_p_classic_vs_atypical=f["p_value"],
                           cuddapah_denominator=sum(CUD_POSITIVE.values()), frullanti_denominator=sum(FRU_POSITIVE.values())))
count_rows.sort(key=lambda r: -r["pooled_pct"])

# ---------------------------------------------------------------- atypical against typical RTT within each group
aty_rows = []
for g in groups:
    c = cud_all[g]
    if not c["atypical_n"] or int(c["atypical_n"]) < 4:
        continue
    gg, v = hedges(float(c["atypical_mean"]), float(c["atypical_sd"]), int(c["atypical_n"]),
                   float(c["typical_mean"]), float(c["typical_sd"]), int(c["typical_n"]))
    se = math.sqrt(v)
    aty_rows.append(dict(group=g, change_e1=groups[g]["change_e1"], structural_class=structural_class(g),
                         typical_n=int(c["typical_n"]), typical_mean=float(c["typical_mean"]),
                         atypical_n=int(c["atypical_n"]), atypical_mean=float(c["atypical_mean"]),
                         g_atypical_vs_typical=round(gg, 3), ci_low=round(gg - 1.96 * se, 3), ci_high=round(gg + 1.96 * se, 3),
                         direction="as classic" if round(gg, 2) == 0 else
                         "milder than classic" if gg < 0 else "more severe than classic",
                         ci_excludes_zero=gg - 1.96 * se > 0 or gg + 1.96 * se < 0,
                         g_typical=next(r["g_cuddapah"] for r in rows if r["group"] == g)))
rho_a = stats.spearmanr([r["g_typical"] for r in aty_rows], [r["g_atypical_vs_typical"] for r in aty_rows])
conc["spearman_typical_g_vs_atypical_shift"] = dict(rho=round(rho_a.statistic, 3), p=round(rho_a.pvalue, 4), k=len(aty_rows),
                                                    note="do groups that are severe in typical RTT get worse in atypical RTT?")

write(rows, "severity_effects.csv")
write(count_rows, "variant_counts.csv")
write(aty_rows, "severity_atypical.csv")
write(cls_rows, "severity_by_class.csv")
write(ph_rows, "phenotype_features.csv")
save_json(conc, RES / "severity_concordance.json")
for r in rows:
    print(f"{r['group']:8} {r['structural_class']:32} g={r['g_cuddapah']:+.2f} [{r['ci_low']:+.2f}, {r['ci_high']:+.2f}]"
          f"  neul {r.get('g_neul', ''):>6}  tier {r['frullanti_tier']}")
for r in cls_rows:
    print(f"{r['structural_class']:32} k={r['k']} pooled g={r['pooled_g']:+.2f} [{r['ci_low']:+.2f}, {r['ci_high']:+.2f}] I²={r['i2']}")
for r in count_rows:
    print(f"{r['group']:8} pooled {r['pooled_pct']:5.1f}%  atypical share: US {r['atypical_share_cuddapah']:5.1f}%"
          f"  EU {r['atypical_share_frullanti']:5.1f}%")
for r in aty_rows:
    print(f"{r['group']:8} atypical vs typical g={r['g_atypical_vs_typical']:+.2f} [{r['ci_low']:+.2f}, {r['ci_high']:+.2f}]"
          f"  {r['direction']}")
print(conc)
