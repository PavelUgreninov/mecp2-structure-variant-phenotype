"""Step 10: the article's tables as LaTeX (tabular bodies only; captions are written in the manuscript).

Writes results/latex/table1_domains.tex, table2_structures.tex,
table4_interfaces.tex, table5_severity.tex, table_states.tex and, for the supporting information,
tableS3_variants_rows.tex (rows only; the longtable header and caption are in si.tex),
tableS5_secondary_structure_all.tex and tableS6_expert_panel.tex; table_states.tex is Supplementary Table S4.

    python -I scripts/10_latex_tables.py
"""
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CUR, RES  # noqa: E402

OUT = RES / "latex"
OUT.mkdir(parents=True, exist_ok=True)
for old in ("table1_structures.tex", "table2_secondary_structure.tex", "table3_severity.tex",
            "table3_secondary_structure.tex", "tableS4_secondary_structure_all.tex"):
    (OUT / old).unlink(missing_ok=True)      # names used before the tables were renumbered


def read(name):
    return list(csv.DictReader(open(RES / name)))


def esc(s):
    s = re.sub(r"(?<![\w-])-(?=\d)", "$-$", str(s))   # minus sign, not a hyphen
    return str(s).replace("&", r"\&").replace("%", r"\%").replace("_", r"\_").replace("–", "--").replace("→", r"$\to$")


def write(name, colspec, header, rows):
    lines = [rf"\begin{{tabular}}{{{colspec}}}", r"\toprule", " & ".join(header) + r" \\", r"\midrule"]
    lines += [" & ".join(esc(c) for c in r) + r" \\" for r in rows]
    lines += [r"\bottomrule", r"\end{tabular}", ""]
    (OUT / name).write_text("\n".join(lines))


# Table 1: domains and AT-hooks
rows = []
for r in read("domains.csv"):
    rows.append([r["name"] + (f" ({r['key']})" if r["kind"] == "domain" else ""), f"{r['e1_start']}–{r['e1_end']}",
                 f"{r['e2_start']}–{r['e2_end']}", r["af_mean_plddt"], r["af_confident_pct"], r["uniprot_disordered_pct"],
                 r["source"]])
write("table1_domains.tex", "lllrrrl",
      ["Region", "e1", "e2", "Mean pLDDT", r"pLDDT$>$70 \%", r"Disordered \%", "Source of borders"], rows)

# Structural states of full-length e1 (AlphaFold DB model), whole chain and per domain
names = {"whole chain": "Whole chain"}
rows = [[names.get(r["region"], r["region"]), f"{r['e1_start']}–{r['e1_end']}", r["residues"], r["helix"], r["strand"],
         r["loop"], r["disordered"]] for r in read("structural_states.csv")]
write("table_states.tex", "llrrrrr",
      ["Region", "e1", "n", r"Helix \%", r"Strand \%", r"Loop \%", r"Disordered \%"], rows)

# Table 2: experimental entries
method = {"X-RAY DIFFRACTION": "X-ray", "SOLUTION NMR": "NMR"}
rows = []
for r in read("table1_structures.csv"):
    res = f"{float(r['resolution']):.2f}" if r["resolution"] else "--"
    rows.append([r["pdb"], method.get(r["method"], r["method"]), res, r["mecp2_chains_e1"], r["partner"],
                 r["waters"], r["differs_from_human_e2"]])
write("table2_structures.tex", "llrllrl",
      ["PDB", "Method", r"Res. (\AA)", "MeCP2 chain, e1 residues", "Partner", "Waters", "Differs from human (e2)"], rows)

# Table S5: secondary structure by region
rows = []
for r in read("table2_secondary_structure.csv"):
    src = r["source"].replace("AlphaFold DB AF-P51608-2-F1 v6, ", "AF model, ")
    rows.append([r["region"], r["span_e1_e2"], src, r["residues"].split(" of ")[0], r["helix"], r["strand"], r["other"],
                 r["plddt_le50"] or "--"])
header = ["Region", "e1 (e2)", "Source", "n", r"Helix \%", r"Strand \%", r"Other \%", r"pLDDT$\leq$50 \%"]
write("tableS5_secondary_structure_all.tex", "llp{5.2cm}rlllr", header, rows)

# Table 4: interfaces, first MeCP2 copy of each entry and the AlphaFold 3 models
rows = []
for r in read("interface_summary.csv"):
    if r["copy"] != "0":
        continue
    name = r["pdb"].replace("AF3_", "AF3 ").replace("_", " + ")
    rows.append([name, r["partner"], r["resolution"] and f"{float(r['resolution']):.2f}" or "--",
                 r["interface_residues"], r["hbonds"], r["salt_bridges"], r["hydrophobic_contacts"],
                 r["bridging_waters"] if r["kind"] == "experimental" else "--", f"{float(r['bsa_total']):.0f}",
                 f"{float(r['iptm']):.2f} ({r['iptm_range']})" if r["iptm"] else "--",
                 r["supported_interface_residues"] if r["kind"] == "predicted" else "--"])
write("table4_interfaces.tex", "llrrrrrrrlr",
      ["Entry or model", "Partner", r"Res. (\AA)", "Residues", "H-bonds", "Salt br.", "Hydroph.", "Waters",
       r"BSA (\AA$^2$)", "ipTM (range)", "Supported"], rows)

# Table 5: severity by variant group, with the published protein level in mouse models
protein = {r["group"]: r["protein_mice"] for r in
           csv.DictReader((l for l in open(CUR / "protein_levels.tsv") if not l.startswith("#")), delimiter="\t")}
names = {"CTERM": "C-terminal truncations", "LARGEDEL": "large deletions"}
short = {"AT1": "H1", "AT2": "H2", "AT3": "H3"}
shown = ("AT1", "NLS", "AT2", "NID", "AT3")
rows = []
for r in sorted(read("severity_effects.csv"), key=lambda r: float(r["g_cuddapah"])):
    single = r["type"] in ("missense", "nonsense")
    lab = rf"{r['change_e1'].replace('p.', 'p.(')}) ({r['group']})\newline {r['hgvs_c']}" if single else names[r["group"]]
    ids = rf"{r['clinvar']}\newline {r['dbsnp']}" if single else "--"
    g = f"{float(r['g_cuddapah']):+.2f} [{float(r['ci_low']):+.2f}, {float(r['ci_high']):+.2f}]"
    gn = f"{float(r['g_neul']):+.2f}" if r.get("g_neul") else "--"
    lost = ", ".join(short.get(k, k) for k in r["domains_lost"].split(";") if k in shown)
    cut = ", ".join(short.get(k, k) for k in r["domains_cut_or_hit"].split(";") if k in shown)
    rows.append([lab, ids, r["structural_class"], r["nmd"] or "--",
                 (lost or "--") + (f"; cut: {cut}" if cut and r["type"] != "missense" else ""),
                 protein.get(r["group"], "--"),
                 r["cuddapah_n"], f"{float(r['cuddapah_mean']):.1f} $\\pm$ {float(r['cuddapah_sd']):.1f}",
                 g, gn, r["frullanti_tier"] or "--"])
rag = r">{\raggedright\arraybackslash}p"
write("table5_severity.tex", f"{rag}{{3.8cm}}{rag}{{2.3cm}}{rag}{{2.6cm}}{rag}{{1.8cm}}{rag}{{2.4cm}}{rag}{{1.9cm}}rlllc",
      ["Variant group, c.", "ClinVar, dbSNP", "Structural class", "NMD", "Lost (H = AT-hook)", "Protein (mice)",
       "n", "CSS", "Hedges' g [95\\% CI]", "g, Neul", "Tier"], rows)

# Table S3: every variant of the structural set, with DNA- and protein-level HGVS names
regions = {"MBD": 0, "NID": 1}
rows = []
for v in sorted(read("variants.csv"), key=lambda v: (regions[v["region"]], int(v["variant_e1"][1:-1]), v["variant_e1"])):
    cdna, prot = re.match(r"NM_001110792\.2:(c\.\S+) \((p\.[^)]+)\)", v["hgvs"]).groups()
    am = f"{float(v['alphamissense']):.2f}" if v["alphamissense"] else "--"
    rows.append([prot.replace("p.", "p.(") + ")", v["legacy_e2"], cdna, v["region"], v["group"], v["stars"],
                 v["clinvar"], v["structural_class"], am])
(OUT / "tableS3_variants_rows.tex").write_text("\n".join(" & ".join(esc(c) for c in r) + r" \\" for r in rows) + "\n")

# Table S6: structural class of the variants, for the whole set and without the records reviewed by an expert panel
# (3 stars), whose rules count the location of a variant as evidence
variants = read("variants.csv")
panel = 3
classes = ("DNA interface", "TBLR1 interface", "buried core", "surface", "not resolved")
rows = []
for region in regions:
    for group in ("P/LP", "B/LB"):
        for label, keep in (("all", variants), ("without expert panel", [v for v in variants if int(v["stars"]) < panel])):
            sel = [v["structural_class"] for v in keep if v["region"] == region and v["group"] == group]
            rows.append([region, group, label, len(sel)] + [sel.count(c) for c in classes])
write("tableS6_expert_panel.tex", "lllrrrrrr",
      ["Region", "Class", "Variants", "n", "DNA interface", "TBLR1 interface", "Buried core", "Surface", "Not resolved"], rows)
print("written", ", ".join(p.name for p in sorted(OUT.glob("*.tex"))))
