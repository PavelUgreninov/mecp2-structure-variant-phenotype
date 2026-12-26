# MeCP2: structure, variants and Rett syndrome severity

Analysis code for the ISBR Research Article by Pavel Ugreninov (ITMO Structural Bioinformatics, 2026), which asks
how the structural change that a variant causes in MeCP2 relates to the severity of Rett syndrome. One command
rebuilds every table and figure of the article from the inputs in `data/`.

The version submitted to the journal on 20 December 2026 is kept under the tag `v1-submitted`; `main` holds the revised
version.

## Quick start

```bash
conda env create -f environment.yml
conda activate mecp2-svp
bash run_all.sh            # uses the copies in data/raw/, as used for the article (about 2 minutes)
bash run_all.sh --refresh  # downloads every input again; ClinVar and the PDB change over time
```

The pipeline was tested on Linux with the versions pinned in `environment.yml`: Python 3.11.16, NumPy 2.4.6,
SciPy 1.17.1, Matplotlib 3.11.2, Biopython 1.88, DSSP 4.6.1 (mkdssp), MAFFT 7.526 and PyMOL open source 3.1.0.
Each script runs with `python -I` (isolated mode), reads only from `data/` and `results/`, and writes only to
`results/` and `figures/`. A rerun reproduces every table byte for byte. Only the structure panels that PyMOL
ray-traces (Figures 2A and 4A–C) can differ, by at most one intensity level in a few anti-aliased pixels.

## Numbering

Residue numbers in `results/` and `figures/` are MeCP2_e1 numbers: UniProt P51608-2, 498 aa, encoded by the MANE
Select transcript NM_001110792.2, which ClinVar also uses. The PDB entries, UniProt P51608-1 and the legacy Rett
names use e2 (486 aa). The isoforms differ only at the N-terminus, so e2 residue n ≥ 10 is e1 residue n + 12, and
the tables give the e2 number next to the e1 number. Examples:

| e2 (legacy) | e1 |
|---|---|
| R106W | R118W |
| R133C | R145C |
| T158M | T170M |
| R306C | R318C |
| A140V | A152V |
| S134C | S146C |
| P152R | P164R |

## Steps

The scripts follow the Methods of the article: isoforms and domains, the structures as a whole and domain by domain,
the contacts with each partner, the variants, and finally severity.

| Script | What it does | Main outputs |
|---|---|---|
| `01_fetch.py` | Downloads the inputs once into `data/raw/` and logs the URL, access date, size and SHA-256 of each in `data/raw/access_log.json` | `data/raw/` |
| `02_domains.py` | Checks that e1 and e2 differ only at the N-terminus; writes the borders of every domain and AT-hook in e1 and e2 with its source, the mean pLDDT of the AlphaFold DB model and the share of residues UniProt marks as disordered | `isoforms.csv`, `domains.csv` |
| `03_structures.py` | Lists the 11 PDB entries, maps every MeCP2 chain to e2 and e1 by sequence alignment, runs DSSP on each entry and on the AlphaFold model, and measures backbone geometry (φ, ψ, ω, Ramachandran region, cis peptides, prolines) and B-factors (homework 2, extended to all entries) | `table1_structures.csv`, `table2_secondary_structure.csv`, `residues_*.csv`, `backbone_geometry.csv`, `backbone_summary.csv`, `structural_states.csv` (helix, strand, loop and disordered share of full-length e1, whole chain and per domain) |
| `04_interfaces.py` | Measures contacts, hydrogen bonds, salt bridges, hydrophobic contacts, contacts to the methyl group, water bridges and buried surface between MeCP2 and its partner in each entry and in the five AlphaFold 3 jobs; adds the support of each predicted contact (samples, contact probability, PAE) and compares predicted with experimental contacts, per domain and AT-hook | `interface_residues.csv`, `interface_summary.csv`, `water_bridges.csv`, `accessibility_free.csv`, `af3_support.csv`, `af3_vs_experimental.csv`, `af3_contacts_by_domain.csv`, `af3_pae_summary.csv` (ipTM and median/lowest PAE between MBD and DNA and between NID and TBLR1, per job) |
| `05_compare.py` | Superposes the matched pairs (`common.PAIRS`), computes per-residue Cα deviation, secondary-structure changes and interface changes, and measures flexibility (NMR spread in 1QK9, normalised B-factors) | `pair_*.csv`, `flexibility.csv` |
| `06_conservation.py` | Aligns 9 vertebrate MeCP2 orthologs and the MBDs of human MBD1–MBD4 with MAFFT, and reports per-residue identity | `conservation.csv`, `alignments/` |
| `07_variants.py` | Selects the ClinVar variant set, computes the structural measures of each residue and assigns a structural class; also lists every Rett-associated P/LP ClinVar variant along the whole protein for Figure 1C | `variants.csv`, `residue_sites.csv`, `variants_rett_fulllength.csv`, `variants_rett_summary.json` |
| `08_severity.py` | Computes effect sizes of clinical severity per variant group, checks agreement between cohorts, lists the domains and AT-hooks each group keeps or loses, adds the ClinVar c. name, VCV accession and dbSNP identifier of each single-variant group, builds the phenotype matrix, counts each group in the two independent cohorts, and compares atypical with typical RTT within each group | `severity_*.csv`, `phenotype_features.csv`, `variant_counts.csv` |
| `09_figures.py` | Draws Figures 1–9 and also saves each panel of a multi-panel figure as its own file (`figN_A.png`, …). PyMOL ray-traces the structure panels: Figure 2A from a generated script (`results/render_6OGK.pml`), Figure 4A–C through `pymol_closeups.py`, which also writes the label positions and distances (`results/render_*_closeup.json`) | `figures/` |
| `10_latex_tables.py` | Writes the data tables of the manuscript as LaTeX tabulars (domains, structures, interfaces and severity, the last with the published protein level of each group from `data/curated/protein_levels.tsv`), the rows of Supplementary Table S3 (every variant of the structural set with its NM_001110792.2 c. and p. names), the structural states (S4) and secondary structure (S5) of every region, and the variant classes with and without the expert-panel records (S6) | `results/latex/` |

## Definitions, fixed before results were examined

### Experimental entries
- The set: 1QK9, 1UB1, 3C2I, 5BT2, 6C1Y, 6OGJ, 6OGK, 6YWW, 9RPP, 9RPQ and 5NAF (RCSB PDB, 19 December 2026).
- Matched pairs, each differing in one thing:
  - 6OGK against 6OGJ: methylated against unmethylated DNA, same sequence.
  - 6OGK against 1QK9: DNA-bound against free.
  - 6OGK against 3C2I and 6YWW: the cytosine mark.
  - 3C2I and 6C1Y against 5BT2 (A152V); 6YWW against 9RPP (S146C) and 9RPQ (P164R).
- First copy only: where an entry has two copies (6C1Y, 6OGJ, 5NAF), the first MeCP2 chain is used; `interface_summary.csv` reports both.

### Distances
All distances are set in `common.py`.
- Contact: a heavy atom within 4.0 Å.
- Polar contact: N or O within 3.5 Å of N or O, by distance only.
- Salt bridge: Lys NZ or Arg NE/NH1/NH2 within 4.0 Å of a phosphate or carboxylate oxygen.
- Methyl contact: within 4.5 Å of the methyl carbon of 5mC (C5A) or of the hydroxymethyl carbon of 5hmC (C5M).
- Water bridge: a water oxygen within 3.5 Å of a MeCP2 N/O and of a partner N/O.
- Buried residue: relative accessibility below 0.20, computed with Shrake–Rupley (Biopython, probe 1.4 Å) against the maximum values of Tien et al. 2013.

### Domains
The borders are in `data/curated/domains.tsv`, each with its source: the domains from the limited proteolysis of
Adams et al. 2007, the NID from Lyst et al. 2013, and AT-hooks 1 and 2 from UniProt P51608 (release 2026_04). The
text of Lyst et al. 2015 gives no residue numbers for AT-hook 3, so its span (e2 341–364) is read off their Figure 1
and is approximate. The nuclear localisation signal (e2 255–271) is from Cuddapah et al. 2014. It is drawn, and
truncations are scored as keeping or losing it, but it is not treated as a DNA-binding module.

### Backbone geometry and B-factors
- Ramachandran regions: the hard-sphere map of homework 2 (`data/curated/rama_allowed.npz`: Ala tripeptide on a 5° grid, contact distances of Ramachandran et al. 1963). Overlap ≤ 0.30 Å is allowed, ≤ 0.50 Å generous, and above 0.50 Å an outlier. Glycine and proline are reported separately.
- Cis peptide: |ω| < 30°.
- B-factors (X-ray): Cα, the mean of the side chain and the highest atom of each residue. `bz` is the Cα B-factor as a z-score within the chain, and "high B" means bz > 1.5.

### Interactions
- Hydrogen bond: a donor within 3.5 Å of an acceptor, typed by atom (`common.PROT_DONOR` … `DNA_ACCEPTOR`). The models carry no hydrogens, so no angle criterion is applied.
- Hydrophobic contact: a carbon or sulfur with no bonded N or O within 4.0 Å of such an atom of the partner.
- Residue chemistry: hydrophobic (A V L I M F W P C), positive (K R), negative (D E), polar (S T N Q Y H G).
- AlphaFold 3 models: all five samples of each job are read, and the interface measures are taken on model_0 (top-ranked). A predicted contact is *supported* when the residue touches the partner in at least 3 of 5 samples and, in model_0, has a partner token with contact probability ≥ 0.5 and PAE below 5 Å in both directions (S = max(PAE[i,j], PAE[j,i])), as in homeworks 5 and 6. AlphaFold 3 splits modified nucleotides into atom tokens, which are merged back to their residue. Every interface carries the chain-pair ipTM of model_0 and its range over the samples.

### Secondary structure
DSSP 4.6.1. H, G and I count as helix, E and B as strand, and everything else as other. For NMR entries DSSP reads
model 1 only. The AlphaFold rows are predicted, and are also reported for residues with pLDDT > 70 only.

### Variant set
- Source: ClinVar records on NM_001110792.2 that are single amino-acid substitutions, with the residue in the MBD (e1 90–174) or the NID (e1 297–321; Lyst 2013, Fig. 2c).
- Classification: germline P, LP or P/LP, or B, LB or B/LB.
- Review status: at least 2 stars.
- Merging: records with the same protein change share a row.
- Condition: a P/LP change is kept only if one of its qualifying records lists Rett syndrome, which leaves out six P/LP changes listed only for other MECP2 conditions (R123K, Q140K, R145S, E149G, E149K, R318P). B/LB changes are kept whatever the condition, because they mark tolerated changes.
- Full-length map (Figure 1C): the same P/LP rule at every position and for every variant type with a protein position (`variants_rett_fulllength.csv`; counts of what was left out in `variants_rett_summary.json`).

### Male mosaicism
The full ClinVar records (VCV XML) of the 61 variants are archived in `data/raw/clinvar_vcv/` with the access log
and were searched for mosaicism and somatic origin. `data/curated/mosaic_check.tsv` gives the outcome for each
variant; none was excluded.

### Structural class of a residue
Each residue gets the first rule that applies:
1. DNA interface: a DNA contact in at least half of the wild-type DNA entries that resolve the residue (3C2I, 6C1Y, 6OGK, 6YWW). An entry whose residue differs from the human sequence is not counted for that residue.
2. TBLR1 interface: a TBLR1 contact in 5NAF.
3. Buried core: relative accessibility below 0.20 in 6OGK with the DNA removed.
4. Surface: resolved in an experimental entry, but none of the above.
5. Not resolved: no experimental coordinates.

Nonsense variants after codon 121 are listed as predicted to escape nonsense-mediated decay; for C-terminal truncations, a
mix of frameshifts, the outcome depends on the reading frame.

Truncating groups are classed by whether the stop comes before the first TBLR1-contact residue of 5NAF, and large
deletions are classed "no protein".

### Severity
- Effect size: Hedges' g of each variant group against all other participants of the same cohort who carry an MECP2 variant, excluding the "no mutation" group. Positive g means more severe.
- Primary data: Cuddapah et al. 2014, Table 1 (typical Rett syndrome).
- Check data: Neul et al. 2008, Table 1, with the SD recovered from the 95% CI through the t distribution. About a quarter of the Cuddapah participants were first analysed in Neul 2008, so the two cohorts are not independent.
- Independent check: Frullanti et al. 2019, which gives only three severity tiers.
- Reference group: rebuilt from the means, SDs and sizes of the other groups. In Cuddapah 2014 the 15 groups sum to 793 entries for 786 participants, so the groups overlap and g is approximate.
- No pooling: the effects share reference participants and are not independent, so they are not combined by structural class. The version submitted on 20 December 2026 (tag `v1-submitted`) pooled them with a DerSimonian–Laird model.
- Minimum size: groups with fewer than 10 participants get no effect size.

## Hand-curated inputs (`data/curated/`)

Each table states its source (paper, table and page) in its header lines.

| File | Contents |
|---|---|
| `severity_cuddapah2014.tsv` | Cuddapah VA et al. J Med Genet 2014;51:152-158, Table 1 |
| `severity_neul2008.tsv` | Neul JL et al. Neurology 2008;70:1313-1321, Tables 1 and 3 (PMC author manuscript) |
| `severity_frullanti2019.tsv` | Frullanti E et al. Int J Genomics 2019:6956934, Results text on Figure 1(a) |
| `frullanti2019_table1.tsv` | Frullanti E et al. Int J Genomics 2019:6956934, Table 1: classic and atypical RTT by mutation type (949 patients) |
| `hpo_features.tsv` | HPO terms for the three Neul 2008 features (HPO release 2026-09-01; HP:6001482 checked in the HPO browser on 19 December 2026) |
| `variant_groups.tsv` | Variant groups of the cohort papers in e2 and e1 |
| `transcript.tsv` | NMD boundary of NM_001110792.2 (c.363, codon 121), from Ensembl |
| `sequences.tsv` | UniProt accessions of the orthologs and paralogs |
| `domains.tsv` | Borders of the domains, AT-hooks and NLS (e2), each with its source |
| `rama_allowed.npz` | Hard-sphere Ramachandran map from homework 2 (Lecture 2 of the course) |
| `protein_levels.tsv` | MeCP2 level in mouse models (p.Arg282Ter: transgenic mice) for each severity group, as reported by Brown et al. 2016, Lyst et al. 2013 and Tillotson and Bird 2020 |

The numbers were typed in from the papers and cross-checked against the PDF text. Check them again before citing.

## Data sources and versions

Everything was accessed on 19 December 2026; `data/raw/access_log.json` gives the URL and SHA-256 of every file.

- RCSB PDB: mmCIF files and entry metadata.
- UniProt: release 2026_04.
- AlphaFold DB: models AF-P51608-2-F1 (e1) and AF-P51608-F1 (e2), version 6, both monomer predictions, with their predicted aligned error files; AlphaMissense substitutions for P51608 (canonical, e2).
- ClinVar: all 2,608 records for MECP2[gene], through NCBI E-utilities.
- AlphaFold 3 (AlphaFold Server): five jobs run for homework 5 (19 October 2026) and homework 6, each run once with one seed. They are stored in `data/raw/af3/` with their `job_request.json` (sequences, DNA, modifications, seed) and, for each of the five samples, `model_N.cif`, `summary_confidences_N.json` and `full_data_N.json.gz` (PAE and contact probabilities, gzipped). The jobs are full-length MeCP2_e2 with a 20-bp DNA carrying one CpG, methylated (`e2_mCG`) or not (`e2_CG`), and full-length MeCP2_e1 alone (`e1_alone`), with methylated DNA (`e1_mCG`), and with methylated DNA and human TBLR1 (`e1_mCG_TBLR1`). The server keeps no public copy, so they cannot be downloaded again.

## Known limits of the inputs

- 3C2I carries selenomethionine at e1 152 (e2 140), so it is not wild type at that residue.
- 9RPP and 9RPQ are deposited, but no paper had been published by 19 December 2026.
- 5NAF is a mouse NID peptide. Mouse and human numbering coincide here, and only e1 310–319 is ordered.
- 6C1Y has no deposited waters.
- The number of modelled waters depends on resolution (1.65–2.5 Å), so waters are compared only within a matched pair.
- Outside the MBD and the NID peptide there are no experimental coordinates. Secondary structure there comes from a predicted model, mostly at pLDDT ≤ 70.

## Figures

The file numbers differ from the article numbers: in the article, `fig9_af3_pae` is Figure 5, `fig5` to `fig7` are
Figures 6 to 8, and `fig8` is Figure S1 of the supporting information.

| Figure | What it shows |
|---|---|
| Fig. 1 | A, isoforms e1 and e2 with domains, AT-hooks and NLS. B, pLDDT of the AlphaFold DB model along e1, predicted secondary structure, domains and experimental coverage. C, Rett-associated P/LP ClinVar variants along e1 (missense above, truncating and other below). |
| Fig. 2 | A, 6OGK (MBD on mCA DNA) ray-traced in PyMOL. B, Ramachandran plot of the eight X-ray MBD entries. C, Cα B-factors along the MBD and the spread of the free NMR ensemble (1QK9). |
| Fig. 3 | Alignment of the human MBD with 8 vertebrate orthologs and human MBD1–MBD4, with ClinVar variants and structural class. |
| Fig. 4 | A–C, close-ups of 3C2I (arginine fingers on mCG, R123–D133 salt bridge), 6OGK (R145 on GTG; 5mC methyl against the R145 main-chain O) and 5NAF (NID on TBLR1; K317–D369, V312 O–Y446). D, contacts of each MBD, AT-hook 2 and NID residue with each partner, per entry and per AlphaFold 3 model, with ClinVar variants above and conservation strips below. |
| Fig. 5 | Cα deviation and interface measures for the matched pairs. |
| Fig. 6 | Structural measures of every ClinVar variant site, grouped by structural class. Numbers are printed only for non-zero graded values; the yes-or-no columns are shown by colour. |
| Fig. 7 | Severity effect sizes per variant group; domains, AT-hooks and NLS kept or lost; Neul 2008 features with their HPO terms. |
| Fig. 8 | A, share of each variant group among MECP2-positive participants of the US (Cuddapah 2014) and European (Frullanti 2019) cohorts, classic and atypical. B, severity of atypical against typical RTT within each group (Cuddapah 2014). |
| Fig. 9 | Predicted aligned error of the AlphaFold 3 models of MeCP2_e1 with A, methylated DNA, and B, methylated DNA and TBLR1. |

## AI use

The analysis code was written with help from Claude (Anthropic), which also edited the wording of this README. The
author chose the analyses, ran the code, checked the outputs and wrote the manuscript.
