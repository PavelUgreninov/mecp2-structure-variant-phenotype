"""Step 9: every figure, from the tables in results/ (no number is typed in here).

  figures/fig1_architecture.png   A isoforms e1 and e2 with domains, AT-hooks and NLS; B confidence and predicted secondary
                                  structure of the AlphaFold DB model, and experimental coverage, along MeCP2_e1;
                                  C Rett-associated P/LP ClinVar variants along MeCP2_e1 (results/variants_rett_fulllength.csv)
  figures/fig2_mbd_structure.png  A 6OGK rendered with PyMOL; B Ramachandran plot of the X-ray MBD entries;
                                  C Cα B-factors along the MBD and the spread of the free NMR ensemble
  figures/fig3_mbd_alignment.png  MBD of the human protein, 8 vertebrate orthologs and human MBD1-4, with variants
  figures/fig4_partner_map.png    A-C close-ups of 3C2I, 6OGK and 5NAF (scripts/pymol_closeups.py); D contacts of MBD,
                                  AT-hook 2 and NID residues with DNA and TBLR1, experimental and predicted (AlphaFold 3)
  figures/fig5_comparisons.png    Cα deviation and interface measures for the matched pairs
  figures/fig6_variant_sites.png  ClinVar variant sites: structural measures by structural class
  figures/fig7_severity.png       severity effect sizes by variant group and class; domains kept or lost;
                                  phenotype features
  figures/fig8_cohorts.png        A share of each variant group in the US and European cohorts, classic and atypical;
                                  B severity of atypical against typical RTT within each group
  figures/fig9_af3_pae.png        predicted aligned error of the AlphaFold 3 models of MeCP2_e1 with A methylated DNA and
                                  B methylated DNA and TBLR1 (results/af3_pae_summary.csv)
Every multi-panel figure is also saved one panel per file (figures/figN_A.png, ...), cropped to the panel's axes and
legends, so that the article can print each panel with its own legend text underneath.

Colours: Okabe-Ito palette (colour-blind safe). Residue numbers are e1 (NM_001110792.2).

    python -I scripts/09_figures.py
"""
import csv
import gzip
import json
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.transforms import Bbox  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (AF3, CHEM, CUR, ENTRIES, FIG, MOTIFS_E2, RAW, REGIONS_E2, RES, ROOT, SIGNALS_E2, e2_to_e1,  # noqa: E402
                    human_e1, human_e2, read_fasta)
from clinvar_parse import one_letter  # noqa: E402

OI = dict(black="#000000", orange="#E69F00", sky="#56B4E9", green="#009E73", yellow="#F0E442",
          blue="#0072B2", vermillion="#D55E00", purple="#CC79A7", grey="#8C8C8C", light="#D9D9D9", navy="#1F3A68")
CLASS_COL = {"DNA interface": OI["blue"], "TBLR1 interface": OI["purple"], "buried core": OI["orange"],
             "surface": OI["grey"], "not resolved": OI["light"], "stop before the TBLR1 interface": OI["vermillion"],
             "stop after the TBLR1 interface": OI["yellow"], "no protein": OI["black"]}
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 300, "font.family": "DejaVu Sans"})
FIG.mkdir(exist_ok=True)
MBD_WIN, AT2_WIN, NID_WIN = (100, 180), (272, 292), (305, 321)
XRAY_MBD = [p for p, m in ENTRIES.items() if m["state"] == "bound" and m["dna"] != "none"]
VTYPE_COL = {"nonsense": OI["vermillion"], "frameshift": OI["orange"], "in-frame indel": OI["grey"],
             "start-loss": OI["sky"], "stop-loss": OI["purple"]}


def read(name):
    return list(csv.DictReader(open(RES / name)))


def e1_span(a2, b2):
    return (1 if a2 == 1 else e2_to_e1(a2)), e2_to_e1(b2)


def panel(ax, letter, x=-0.08):
    ax.text(x, 1.04, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")


def save_panels(fig, name, groups, pad=0.06):
    """Save each panel also on its own, figures/<name>_<letter>.png, cropped to the union of its axes and legends."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for letter, artists in groups.items():
        box = Bbox.union([a.get_tightbbox(renderer) for a in artists])
        fig.savefig(FIG / f"{name}_{letter}.png", bbox_inches=box.transformed(fig.dpi_scale_trans.inverted()).padded(pad))


def domain_bar(ax, y=0, h=0.8, x0=1, x1=498, labels=True, shift=0, start=1):
    """Domains (NID on top), AT-hooks and the NLS (outlined) along e1; shift moves the bar (e2 drawn with shift so
    shared parts align)."""
    col = {"NTD": "#EFEFEF", "MBD": OI["sky"], "ID": "#EFEFEF", "TRD": "#E3E3E3", "CTD": "#EFEFEF"}
    for key, _, a2, b2 in REGIONS_E2:
        a, b = e1_span(a2, b2)
        a = max(a, start)
        if key == "NID":
            continue
        ax.add_patch(Rectangle((a - 0.5, y), b - a + 1, h, fc=col[key], ec="#606060", lw=0.5))
        if labels and b - a > 25:
            lx = {"ID": a + 10, "TRD": a + 28}.get(key, (a + b) / 2)
            ax.text(lx, y + h / 2, key, ha="center", va="center", fontsize=7)
    a, b = [e1_span(a2, b2) for k, _, a2, b2 in REGIONS_E2 if k == "NID"][0]
    ax.add_patch(Rectangle((a - 0.5, y), b - a + 1, h, fc=OI["purple"], ec="#606060", lw=0.5, alpha=0.8))
    if labels:
        ax.text((a + b) / 2, y + h + 0.12, "NID", ha="center", va="bottom", fontsize=6.5, color=OI["purple"])
    for k, (key, _, a2, b2) in enumerate(MOTIFS_E2):
        a, b = e1_span(a2, b2)
        ax.add_patch(Rectangle((a - 0.5, y + 0.1 * h), b - a + 1, 0.8 * h, fc=OI["navy"], ec="none",
                               hatch="////" if key == "AT3" else None, alpha=0.75 if key == "AT3" else 1))
        if labels:
            ax.text((a + b) / 2, y - 0.12, f"H{k + 1}", ha="center", va="top", fontsize=6.5, color=OI["navy"])
    for key, _, a2, b2 in SIGNALS_E2:
        a, b = e1_span(a2, b2)
        ax.add_patch(Rectangle((a - 0.5, y - 0.1 * h), b - a + 1, 1.2 * h, fc="none", ec=OI["vermillion"], lw=1.0))
        if labels:
            ax.text((a + b) / 2, y + h + 0.12, key, ha="center", va="bottom", fontsize=6.5, color=OI["vermillion"])
    ax.set_xlim(x0 - 0.5, x1 + 0.5)


# ---------------------------------------------------------------- Figure 1: architecture
def fig1():
    af = read("residues_alphafold_e1.csv")
    exp = read("residues_experimental.csv")
    dom = read("domains.csv")
    fig = plt.figure(figsize=(7.2, 8.8))
    outer = fig.add_gridspec(3, 1, height_ratios=[0.9, 1.8, 1.05], hspace=0.62)
    gs = [outer[0], *outer[1].subgridspec(2, 1, height_ratios=[0.85, 0.95], hspace=0.12), outer[2]]
    # A: the two isoforms
    axA = ax = fig.add_subplot(gs[0])
    panel(ax, "A", x=-0.2)
    e1, e2 = human_e1(), human_e2()
    for y, name, nterm, x_start in ((1.6, f"MeCP2_e1 ({len(e1)} aa)\nNM_001110792.2, MANE Select", 21, 1),
                                    (0.2, f"MeCP2_e2 ({len(e2)} aa)\nlegacy numbering", 9, 13)):
        domain_bar(ax, y=y, h=0.7, labels=y > 1, start=22)
        ax.add_patch(Rectangle((x_start - 0.5, y), 21 - x_start + 1, 0.7, fc=OI["yellow"], ec="#606060", lw=0.5))
        ax.text(-8, y + 0.35, name, ha="right", va="center", fontsize=6.5)
    ax.text(11, 2.75, "isoform-specific\nN-terminus", ha="center", va="bottom", fontsize=6, color="#7A6A00")
    for d in dom:
        if d["kind"] == "domain" and d["key"] != "NTD":
            ax.text(int(d["e1_start"]), 2.75, d["e1_start"], ha="center", va="bottom", fontsize=5, color="#404040")
            ax.text(int(d["e1_start"]), -0.05, str(int(d["e2_start"])), ha="center", va="top", fontsize=5, color="#404040")
    ax.text(505, 2.75, "e1", fontsize=5.5, va="bottom", color="#404040")
    ax.text(505, -0.05, "e2", fontsize=5.5, va="top", color="#404040")
    ax.set_ylim(-0.6, 3.4)
    ax.axis("off")
    ax.set_xlim(-0.5, 498.5)
    axA.legend(handles=[Patch(fc=OI["yellow"], ec="#606060", label="isoform-specific N-terminus"),
                        Patch(fc=OI["sky"], ec="#606060", label="MBD"), Patch(fc=OI["purple"], alpha=0.8, label="NID"),
                        Patch(fc=OI["navy"], label="AT-hook (H3: approximate span)"),
                        Patch(fc="none", ec=OI["vermillion"], lw=1.0, label="nuclear localisation signal (NLS)")],
               loc="upper center", bbox_to_anchor=(0.5, -0.04), ncol=3, frameon=False, fontsize=6.5)
    # B: confidence of the predicted model along the chain
    axB = ax = fig.add_subplot(gs[1])
    panel(ax, "B", x=-0.2)
    x = np.array([int(r["e1"]) for r in af])
    pl = np.array([float(r["plddt"]) for r in af])
    for lo, hi, c in ((90, 100, "#C6DBEF"), (70, 90, "#E5EEF7"), (50, 70, "#FFF3C4"), (0, 50, "#FBE3CF")):
        ax.axhspan(lo, hi, color=c, lw=0)
    ax.plot(x, pl, color=OI["black"], lw=0.8)
    ax.set_xlim(-0.5, 498.5)
    ax.set_ylim(0, 100)
    ax.set_yticks([0, 50, 70, 90, 100])
    ax.set_ylabel("pLDDT,\nAF-P51608-2-F1")
    ax.tick_params(axis="x", labelbottom=False)
    for lab, yy in ((">90", 95), ("70–90", 80), ("50–70", 60), ("≤50", 25)):
        ax.text(500, yy, lab, va="center", fontsize=6, color="#505050")
    # C: tracks
    axt = fig.add_subplot(gs[2], sharex=ax)
    ss = np.array([r["ss3"] for r in af])
    rows = [("helix / strand, DSSP on the predicted model", None), ("domains, AT-hooks (H1–H3), NLS", None)]
    cover = {"X-ray, MBD on DNA (8 entries)": XRAY_MBD, "NMR, free MBD (1QK9)": ["1QK9"],
             "NMR, chicken MBD (1UB1)": ["1UB1"], "X-ray, NID on TBLR1 (5NAF)": ["5NAF"]}
    labels = [r[0] for r in rows] + list(cover)
    n = len(labels)
    yy = {lab: n - 1 - k for k, lab in enumerate(labels)}
    for kind, col in (("helix", OI["blue"]), ("strand", OI["orange"])):
        for i in x[ss == kind]:
            axt.add_patch(Rectangle((i - 0.5, yy[labels[0]] - 0.3), 1, 0.6, fc=col, lw=0))
    domain_bar(axt, y=yy[labels[1]] - 0.35, h=0.7, labels=True)
    for lab, pdbs in cover.items():
        res = sorted({int(r["e1"]) for r in exp if r["pdb"] in pdbs})
        axt.add_patch(Rectangle((min(res) - 0.5, yy[lab] - 0.25), max(res) - min(res) + 1, 0.5, fc=OI["green"], lw=0))
    axt.set_ylim(-0.8, n - 0.4)
    axt.set_yticks([yy[l] for l in labels])
    axt.set_yticklabels(labels, fontsize=6.5)
    axt.tick_params(axis="y", length=0)
    axt.spines["left"].set_visible(False)
    axt.tick_params(axis="x", labelbottom=False)
    axt.legend(handles=[Patch(fc=OI["blue"], label="predicted helix"), Patch(fc=OI["orange"], label="predicted strand"),
                        Patch(fc=OI["green"], label="experimental coordinates")],
               loc="upper center", bbox_to_anchor=(0.5, -0.04), ncol=3, frameon=False, fontsize=6.5)
    # C: Rett-associated ClinVar variants along the chain
    axv = fig.add_subplot(gs[3], sharex=ax)
    panel(axv, "C", x=-0.2)
    fv = read("variants_rett_fulllength.csv")
    domain_bar(axv, y=-0.3, h=0.6, labels=False)
    up = Counter(int(r["e1_start"]) for r in fv if r["type"] == "missense")
    down = defaultdict(Counter)
    for r in fv:
        if r["type"] != "missense":
            down[int(r["e1_start"])][r["type"]] += 1
    for n, k in up.items():
        axv.vlines(n, 0.35, 0.35 + 0.45 * k, color="#303030", lw=0.6)
        axv.plot(n, 0.35 + 0.45 * k, "o", ms=2.6, color=OI["black"])
    for n, cnt in down.items():
        k = sum(cnt.values())
        axv.vlines(n, -0.35, -0.35 - 0.45 * k, color="#303030", lw=0.6)
        axv.plot(n, -0.35 - 0.45 * k, "o", ms=2.6, color=VTYPE_COL[cnt.most_common(1)[0][0]])
    for r in read("severity_effects.csv"):
        if r["type"] in ("missense", "nonsense"):
            n = int("".join(ch for ch in r["change_e1"] if ch.isdigit()))
            k = up[n] if r["type"] == "missense" else sum(down[n].values())
            yy_ = 0.35 + 0.45 * k + 0.25 if r["type"] == "missense" else -0.35 - 0.45 * k - 0.25
            axv.text(n, yy_, one_letter(r["change_e1"]).replace("*", "X"), ha="center", va="bottom" if yy_ > 0 else "top",
                     fontsize=5.2, rotation=90, color="#202020")
    top = max(list(up.values()) + [sum(c.values()) for c in down.values()])
    axv.set_ylim(-0.35 - 0.45 * top - 1.3, 0.35 + 0.45 * top + 1.3)
    axv.set_yticks([0.35 + 0.45 * top / 2, -0.35 - 0.45 * top / 2])
    axv.set_yticklabels(["missense", "truncating\nand other"], fontsize=6.5)
    axv.tick_params(axis="y", length=0)
    for sp in ("left", "top", "right"):
        axv.spines[sp].set_visible(False)
    axv.set_xlabel("MeCP2_e1 residue")
    axv.legend(handles=[Line2D([], [], marker="o", ls="", color=c, ms=3.5, label=t)
                        for t, c in [("missense", OI["black"])] + list(VTYPE_COL.items())],
               loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=6, frameon=False, fontsize=6.5)
    fig.savefig(FIG / "fig1_architecture.png", bbox_inches="tight")
    save_panels(fig, "fig1", {"A": [axA], "B": [axB, axt], "C": [axv]})
    plt.close(fig)


# ---------------------------------------------------------------- Figure 2: the MBD in its structures
def render_6ogk(png):
    pymol = shutil.which("pymol") or str(Path(sys.executable).parent / "pymol")
    waters = [r["water"].split(":") for r in read("water_bridges.csv") if r["pdb"] == "6OGK"]
    wsel = " or ".join(f"(chain {c} and resi {n} and resn HOH)" for c, n in waters) or "none"
    pml = RES / "render_6OGK.pml"
    # paths relative to the repository root, where PyMOL runs, so the script carries no local paths
    pml.write_text(f"""
load {(RAW / 'pdb' / '6OGK.cif').relative_to(ROOT)}, cplx
set_color oi_blue, [0, 114, 178]
set_color oi_orange, [230, 159, 0]
set_color oi_green, [0, 158, 115]
set_color oi_verm, [213, 94, 0]
set_color oi_purple, [204, 121, 167]
hide everything
dss cplx and polymer.protein
show cartoon, polymer
color grey70, polymer.protein
color oi_blue, polymer.protein and ss H
color oi_orange, polymer.protein and ss S
color grey50, polymer.nucleic
set cartoon_ring_mode, 3
show sticks, polymer.protein and resi 111+133 and not name N+C+O
color oi_purple, polymer.protein and resi 111+133 and elem C
show sticks, resn 5CM and not name P+OP1+OP2
show spheres, resn 5CM and name C5A
set sphere_scale, 0.6, resn 5CM
color oi_green, resn 5CM and name C5A
show spheres, {wsel}
set sphere_scale, 0.35, resn HOH
color oi_verm, resn HOH
bg_color white
set ray_opaque_background, 1
set antialias, 2
orient polymer.protein or resn 5CM
turn x, -60
zoom polymer.protein, 2
set ray_shadows, 0
ray 1500, 1300
png {png.relative_to(ROOT)}, dpi=300
""")
    subprocess.run([pymol, "-cq", str(pml.relative_to(ROOT))], check=True, capture_output=True, cwd=ROOT)


def crop_white(img, pad=10):
    rgb = img[..., :3]
    mask = (rgb < 0.97).any(-1)
    ys, xs = np.where(mask)
    return img[max(ys.min() - pad, 0):ys.max() + pad, max(xs.min() - pad, 0):xs.max() + pad]


def fig2():
    png = RES / "render_6OGK.png"
    render_6ogk(png)
    geo = read("backbone_geometry.csv")
    flex = {int(r["e1"]): r for r in read("flexibility.csv")}
    fig = plt.figure(figsize=(7.2, 7.4))
    gs0 = fig.add_gridspec(2, 2, height_ratios=[1.15, 0.85], width_ratios=[1.0, 1.0], hspace=0.62, wspace=0.42)
    axA = ax = fig.add_subplot(gs0[0, 0])
    ax.imshow(crop_white(plt.imread(png)))
    ax.axis("off")
    panel(ax, "A", x=-0.05)
    ax.legend(handles=[Patch(fc=OI["blue"], label="α-helix"), Patch(fc=OI["orange"], label="β-strand"),
                       Patch(fc="#B3B3B3", label="MBD, other"), Patch(fc="#808080", label="DNA (12 bp, mCA)"),
                       Line2D([], [], marker="o", ls="", mfc=OI["green"], mec="none", ms=6, label="5mC methyl carbon"),
                       Line2D([], [], marker="o", ls="", mfc=OI["vermillion"], mec="none", ms=4,
                              label="water bridging MeCP2 and DNA"),
                       Patch(fc=OI["purple"], label="Arg123, Arg145 (e1) side chains")],
              loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False, fontsize=6)
    # B: Ramachandran
    axB = ax = fig.add_subplot(gs0[0, 1])
    panel(ax, "B", x=-0.18)
    viol = np.load(CUR / "rama_allowed.npz", allow_pickle=True)["viol"]
    grid = np.arange(-180, 180, 360 // viol.shape[0])
    ax.contourf(grid, grid, viol, levels=[-99, 0.50], colors=["#F2F4F7"], zorder=0)
    ax.contourf(grid, grid, viol, levels=[-99, 0.30], colors=["#DCE3EC"], zorder=0)
    pts = [g for g in geo if g["pdb"] in XRAY_MBD and g["phi"] and g["psi"]]
    for sel, kw in ((lambda g: g["aa"] not in "GP", dict(s=4, c="#606060", label="other residues")),
                    (lambda g: g["aa"] == "G", dict(s=9, c=OI["orange"], marker="D", label="glycine")),
                    (lambda g: g["aa"] == "P", dict(s=12, c=OI["purple"], marker="s", label="proline"))):
        p = [g for g in pts if sel(g)]
        ax.scatter([float(g["phi"]) for g in p], [float(g["psi"]) for g in p], lw=0, alpha=0.8, zorder=2, **kw)
    ax.set_xlim(-180, 180)
    ax.set_ylim(-180, 180)
    ax.set_aspect("equal")
    ax.set_xticks([-180, -90, 0, 90, 180])
    ax.set_yticks([-180, -90, 0, 90, 180])
    ax.set_xlabel("φ (°)")
    ax.set_ylabel("ψ (°)")
    ax.set_title(f"{len(XRAY_MBD)} X-ray entries, {len(pts)} residues", fontsize=7)
    ax.legend(handles=[Patch(fc="#DCE3EC", label="allowed (overlap ≤0.30 Å)"), Patch(fc="#F2F4F7", ec="#C0C0C0", lw=0.4,
                                                                                    label="generous (≤0.50 Å)")]
              + ax.get_legend_handles_labels()[0], loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2,
              frameon=False, fontsize=6)
    # C: B-factors along the MBD
    axC = ax = fig.add_subplot(gs0[1, :])
    panel(ax, "C", x=-0.06)
    for p in XRAY_MBD:
        g = sorted((int(r["e1"]), float(r["bz_ca"])) for r in geo if r["pdb"] == p and r["bz_ca"])
        variant = ENTRIES[p].get("variant")
        ax.plot(*zip(*g), lw=1.0 if variant else 0.6, color={"A140V": OI["orange"], "S134C": OI["green"],
                                                             "P152R": OI["vermillion"]}.get(variant, "#A0A0A0"),
                label=f"{p} ({variant})" if variant else None, zorder=2 if variant else 1)
    ax.plot([], [], color="#A0A0A0", lw=0.6, label="wild-type entries")
    ax.axhline(1.5, color="#404040", lw=0.5, ls=":")
    ax.text(101, 1.6, "high B (z > 1.5)", fontsize=6, color="#404040")
    ax.set_ylabel("Cα B-factor, z-score")
    ax.set_xlabel("MeCP2_e1 residue")
    ax.set_xlim(MBD_WIN[0], MBD_WIN[1])
    ax2 = ax.twinx()
    ax2.spines["right"].set_visible(True)
    nmr = sorted((n, float(r["nmr_rmsf_1QK9"])) for n, r in flex.items() if r.get("nmr_rmsf_1QK9") and MBD_WIN[0] <= n <= MBD_WIN[1])
    ax2.plot(*zip(*nmr), color=OI["blue"], lw=0.9, ls="--", label="1QK9 NMR spread (Å, right axis)")
    ax2.set_ylabel("Cα spread in 1QK9 (Å)", color=OI["blue"])
    ax2.set_yscale("log")
    for g in {(int(r["e1"]), r["aa"]) for r in geo if r["pdb"] == "6OGK" and r["aa"] in "GP"}:
        ax.plot(g[0], 1.03, marker="v", ms=4, color=OI["purple"] if g[1] == "P" else OI["orange"],
                clip_on=False, transform=ax.get_xaxis_transform())
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2 + [Line2D([], [], marker="v", ls="", color=OI["purple"], label="proline"),
                         Line2D([], [], marker="v", ls="", color=OI["orange"], label="glycine")],
              l1 + l2 + ["proline (6OGK)", "glycine (6OGK)"], loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=4,
              frameon=False, fontsize=6)
    fig.savefig(FIG / "fig2_mbd_structure.png", bbox_inches="tight")
    save_panels(fig, "fig2", {"A": [axA], "B": [axB], "C": [axC, ax2]})
    plt.close(fig)


# ---------------------------------------------------------------- Figure 3: MBD alignment
def fig3():
    aln = read_fasta(RES / "alignments" / "mbd_family.aln.fasta")
    keys = list(aln)
    human_key = keys[0]
    hseq = aln[human_key].replace("-", "")
    start_e2 = human_e2().find(hseq) + 1
    cols, n = [], start_e2 - 1
    for i, c in enumerate(aln[human_key]):
        if c != "-":
            n += 1
            cols.append((e2_to_e1(n), i))
    cols = [(n, i) for n, i in cols if 90 <= n <= 174]
    var = read("variants.csv")
    sites = {int(r["e1"]): r for r in read("residue_sites.csv")}
    ss6 = {int(r["e1"]): r["ss3"] for r in read("residues_experimental.csv") if r["pdb"] == "6OGK" and r["chain"] == "A"}
    counts = defaultdict(lambda: [0, 0])
    for v in var:
        counts[int(v["variant_e1"][1:-1])][0 if v["group"] == "P/LP" else 1] += 1
    names = [k.split("|")[1].replace("_", " ") for k in keys]
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    nr = len(keys)
    for j, (n, i) in enumerate(cols):
        h = aln[human_key][i]
        for r, k in enumerate(keys):
            c = aln[k][i]
            para = k.endswith("paralog")
            if r == 0:
                fc = "#FFFFFF"
            elif c == "-":
                fc = "#F2F2F2"
            elif c == h:
                fc = OI["vermillion"] if para else "#4D4D4D"
            elif c in CHEM and CHEM.get(c) == CHEM.get(h):
                fc = "#F4B183" if para else "#B3B3B3"
            else:
                fc = "#FFFFFF"
            ax.add_patch(Rectangle((j, nr - 1 - r), 1, 1, fc=fc, ec="white", lw=0.3))
            ax.text(j + 0.5, nr - 0.5 - r, c, ha="center", va="center", fontsize=4.2,
                    color="white" if fc in ("#4D4D4D", OI["vermillion"]) else "#202020", family="DejaVu Sans Mono")
        cl = sites.get(n, {}).get("structural_class")
        if cl:
            ax.add_patch(Rectangle((j, -1.0), 1, 0.7, fc=CLASS_COL[cl], ec="white", lw=0.3))
        s = ss6.get(n)
        if s in ("helix", "strand"):
            ax.add_patch(Rectangle((j, nr + 0.25), 1, 0.45, fc=OI["blue"] if s == "helix" else OI["orange"], lw=0))
        p, b = counts.get(n, (0, 0))
        if p:
            ax.vlines(j + 0.5, nr + 0.9, nr + 0.9 + 0.45 * p, color=OI["black"], lw=0.7)
            ax.plot(j + 0.5, nr + 0.9 + 0.45 * p, "o", ms=2.5, color=OI["black"])
        if b:
            ax.plot(j + 0.5, nr + 0.9 + 0.45 * (p + 0.8), "o", ms=2.8, mfc="white", mec=OI["grey"], mew=0.7)
    ax.axhline(nr - 9 + 0.0, color="#202020", lw=0.6)
    ax.set_xlim(0, len(cols))
    ax.set_ylim(-1.1, nr + 3.6)
    ax.set_yticks([nr - 0.5 - r for r in range(nr)] + [-0.65, nr + 0.47])
    ax.set_yticklabels(names + ["structural class", "6OGK helix / strand"], fontsize=6)
    ax.tick_params(axis="y", length=0)
    ticks = [j for j, (n, _) in enumerate(cols) if n % 10 == 0]
    ax.set_xticks([j + 0.5 for j in ticks])
    ax.set_xticklabels([str(cols[j][0]) for j in ticks])
    ax.set_xlabel("MeCP2_e1 residue (human methyl-CpG-binding domain)")
    for s in ("left", "top", "right"):
        ax.spines[s].set_visible(False)
    ax.text(-0.5, nr + 1.6, "ClinVar\nvariants", ha="right", va="center", fontsize=6)
    fig.legend(handles=[Patch(fc="#4D4D4D", label="ortholog: identical to human"),
                        Patch(fc="#B3B3B3", label="ortholog: same chemistry class"),
                        Patch(fc=OI["vermillion"], label="MBD1–4: identical to human"),
                        Patch(fc="#F4B183", label="MBD1–4: same chemistry class"),
                        Patch(fc="#F2F2F2", label="gap"),
                        Line2D([], [], marker="o", ls="-", color=OI["black"], ms=3, label="P/LP (height: distinct changes)"),
                        Line2D([], [], marker="o", ls="", mfc="white", mec=OI["grey"], ms=3, label="B/LB")]
               + [Patch(fc=CLASS_COL[c], label=c) for c in ("DNA interface", "buried core", "surface")],
               loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.17), frameon=False, fontsize=6)
    fig.savefig(FIG / "fig3_mbd_alignment.png", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 4: partners
CLOSEUPS = [("3C2I", "MBD on mCG DNA"), ("6OGK", "MBD on mCAC/GTG DNA"), ("5NAF", "NID on TBLR1 (mouse peptide)")]
LABEL_SHIFT = {("3C2I", "R123"): (90, 60), ("3C2I", "R145"): (-110, -50), ("3C2I", "D133"): (90, -60),
               ("3C2I", "5mC"): (-60, 90), ("6OGK", "R123"): (90, 70), ("6OGK", "R145"): (110, -60),
               ("6OGK", "5mC"): (-90, -60), ("5NAF", "V312"): (-110, 0), ("5NAF", "P314"): (60, -70),
               ("5NAF", "I315"): (90, 60), ("5NAF", "K316"): (40, 90), ("5NAF", "K317"): (110, 10),
               ("5NAF", "R318"): (-110, 50), ("5NAF", "TBLR1 D369"): (-120, 10), ("5NAF", "TBLR1 Y446"): (-90, -80),
               ("5NAF", "TBLR1 E171"): (-120, 40)}       # label offsets in render pixels, set by eye to avoid overlaps


def render_closeups():
    pymol = shutil.which("pymol") or str(Path(sys.executable).parent / "pymol")
    script = Path(__file__).resolve().with_name("pymol_closeups.py")
    out = {}
    for pdb, _ in CLOSEUPS:
        png = RES / f"render_{pdb}_closeup.png"
        subprocess.run([pymol, "-cq", str(script), "--", str(RAW / "pdb" / f"{pdb}.cif"), str(png)], check=True,
                       capture_output=True)
        out[pdb] = (plt.imread(png), json.load(open(png.with_suffix(".json"))))
    return out


def closeup_panel(ax, pdb, title, img, meta, res):
    ys, xs = np.where((img[..., :3] < 0.97).any(-1))
    ax.imshow(img)
    ax.set_xlim(xs.min() - 10, xs.max() + 10)
    ax.set_ylim(ys.max() + 10, ys.min() - 10)
    ax.axis("off")
    ax.set_title(f"{pdb}, {title}\nX-ray, {res:.2f} Å", fontsize=6.5, loc="left")
    for name, (x, y) in meta["labels"].items():
        dx, dy = LABEL_SHIFT.get((pdb, name), (60, -60))
        partner = name.startswith("TBLR1")
        ax.annotate(name.replace("TBLR1 ", "") if partner else name, (x, y), (x + dx, y + dy), fontsize=5.5,
                    ha="center", va="center", color="#505050" if partner else "black",
                    fontstyle="italic" if partner else "normal", fontweight="normal" if partner else "bold",
                    bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85),
                    arrowprops=dict(arrowstyle="-", lw=0.4, color="#606060", shrinkA=0, shrinkB=1))
    dist = "; ".join(f"{k.replace('-', '–')} {v:.2f} Å" for k, v in meta["distances"].items())
    ax.text(0.0, -0.02, dist, transform=ax.transAxes, fontsize=5.5, va="top", color="#303030")


def fig4():
    ires = [r for r in read("interface_residues.csv") if r["copy"] == "0"]
    var = read("variants.csv")
    cons = {int(r["e1"]): r for r in read("conservation.csv") if r["e1"]}
    rows = [("6C1Y", "DNA", "mCG DNA, 6C1Y"), ("3C2I", "DNA", "mCG DNA, 3C2I"), ("6OGK", "DNA", "mCA DNA, 6OGK"),
            ("6OGJ", "DNA", "CA DNA (unmethylated), 6OGJ"), ("6YWW", "DNA", "5hmC CA DNA, 6YWW"),
            ("5NAF", "TBLR1", "TBLR1, 5NAF"),
            ("AF3_e1_mCG", "DNA", "mCG DNA, AF3 e1 (predicted)"), ("AF3_e2_mCG", "DNA", "mCG DNA, AF3 e2 (predicted)"),
            ("AF3_e2_CG", "DNA", "CG DNA, AF3 e2 (predicted)"),
            ("AF3_e1_mCG_TBLR1", "TBLR1", "TBLR1, AF3 e1 (predicted)")]
    res = {r["pdb"]: float(r["resolution"]) for r in read("table1_structures.csv") if r["resolution"]}
    fig = plt.figure(figsize=(7.2, 7.4))
    outer = fig.add_gridspec(2, 1, height_ratios=[2.2, 4.7], hspace=0.3)
    top = outer[0].subgridspec(1, 3, wspace=0.2)
    top_axes = []
    for k, ((pdb, title), (img, meta)) in enumerate(zip(CLOSEUPS, render_closeups().values())):
        ax = fig.add_subplot(top[0, k])
        closeup_panel(ax, pdb, title, img, meta, res[pdb])
        panel(ax, "ABC"[k], x=-0.1)
        top_axes.append(ax)
    bottom = outer[1].subgridspec(1, 3, width_ratios=[4, 1.05, 1.05], wspace=0.06)
    axes = [fig.add_subplot(bottom[0, k]) for k in range(3)]
    for ax, (lo, hi) in zip(axes, (MBD_WIN, AT2_WIN, NID_WIN)):
        counts = defaultdict(lambda: [0, 0])
        for v in var:
            n = int(v["variant_e1"][1:-1])
            if lo <= n <= hi:
                counts[n][0 if v["group"] == "P/LP" else 1] += 1
        top = len(rows) + 1.0
        for n, (p, b) in counts.items():
            if p:
                ax.vlines(n, top, top + 0.25 * p, color=OI["black"], lw=0.8)
                ax.plot(n, top + 0.25 * p, "o", ms=3, color=OI["black"])
            if b:
                ax.vlines(n, top - 0.02, top - 0.02 - 0.25 * b, color=OI["grey"], lw=0.8)
                ax.plot(n, top - 0.02 - 0.25 * b, "o", ms=3, mfc="white", mec=OI["grey"])
        ax.axhspan(0.5, 4.5, color="#F7F7F7", zorder=0, lw=0)
        for k, (pdb, partner, lab) in enumerate(rows):
            y = len(rows) - k
            ax.axhline(y, color="#EEEEEE", lw=0.5, zorder=0)
            for r in ires:
                if r["pdb"] != pdb or not r["partner"].startswith(partner):
                    continue
                n = int(r["e1"])
                if not lo <= n <= hi:
                    continue
                direct = r["contact"] == "True"
                low = r["supported"] == "False"          # predicted contact without sample or PAE support
                # markers narrower than one residue, so neighbouring residues do not overlap
                if partner == "TBLR1":
                    face = "white" if low or not direct else OI["purple"]
                    ax.plot(n, y, "o", ms=3.8, mfc=face, mec="#4D1F3A" if int(r["salt_bridges"]) else OI["purple"],
                            mew=1.2 if int(r["salt_bridges"]) else 0.6)
                    continue
                face = (OI["blue"] if r["base"] == "True" else OI["sky"]) if direct else "white"
                if low:
                    face = "white"
                ax.plot(n, y, "o", ms=3.4, mfc=face, mec=OI["blue"] if direct else OI["grey"], mew=0.5)
                if r["methyl"] == "True":
                    ax.plot(n, y, "o", ms=6.2, mfc="none", mec=OI["green"], mew=0.9)
        for n in range(lo, hi + 1):
            c = cons.get(n)
            if c:
                ax.add_patch(Rectangle((n - 0.5, -0.15), 1, 0.45, fc=plt.cm.Greys(0.15 + 0.8 * float(c["ortholog_identity"])), lw=0))
                if c["paralog_identity"]:
                    ax.add_patch(Rectangle((n - 0.5, -0.75), 1, 0.45,
                                           fc=plt.cm.Oranges(0.1 + 0.85 * float(c["paralog_identity"])), lw=0))
        ax.set_xlim(lo - 0.6, hi + 0.6)
        ax.set_ylim(-0.9, len(rows) + 2.4)
        ax.spines["left"].set_visible(False)
        ax.set_xlabel("MeCP2_e1 residue")
    axes[0].set_yticks([len(rows) - k for k in range(len(rows))] + [0.07, -0.52, len(rows) + 1.0])
    axes[0].set_yticklabels([lab for _, _, lab in rows] + ["orthologs", "MBD1–4", "ClinVar variants"])
    axes[0].tick_params(axis="y", length=0)
    for ax in axes[1:]:
        ax.set_yticks([])
    axes[1].text(np.mean(AT2_WIN), len(rows) - 2.5, "no experimental\nstructure", ha="center", va="center", fontsize=6,
                 color="#707070")
    panel(axes[0], "D", x=-0.32)
    axes[0].set_title("Methyl-CpG-binding domain", loc="left")
    axes[1].set_title("AT-hook 2", loc="left")
    axes[2].set_title("NID", loc="left")
    handles = [Line2D([], [], marker="o", ls="", mfc=OI["blue"], mec=OI["blue"], label="contacts a base"),
               Line2D([], [], marker="o", ls="", mfc=OI["sky"], mec=OI["blue"], label="contacts sugar-phosphate only"),
               Line2D([], [], marker="o", ls="", mfc="white", mec=OI["grey"], label="water bridge only"),
               Line2D([], [], marker="o", ls="", mfc="white", mec=OI["blue"], label="predicted contact, not supported"),
               Line2D([], [], marker="o", ls="", ms=6.2, mfc="none", mec=OI["green"], label="≤4.5 Å of the methyl carbon"),
               Line2D([], [], marker="o", ls="", mfc=OI["purple"], mec="#4D1F3A", mew=1.4, label="TBLR1 contact (dark edge: salt bridge)"),
               Line2D([], [], marker="o", ls="-", color=OI["black"], ms=3, label="P/LP variants (height: distinct changes)"),
               Line2D([], [], marker="o", ls="-", color=OI["grey"], mfc="white", ms=3, label="B/LB variants"),
               Patch(fc="#303030", label="ortholog strip: identical in all (black) … none (white)"),
               Patch(fc=plt.cm.Oranges(0.9), label="MBD1–4 strip: identical in all (dark) … none (light)"),
               Patch(fc="#F7F7F7", label="AlphaFold 3 models (predicted)")]
    leg = fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.05), ncol=3, frameon=False)
    fig.savefig(FIG / "fig4_partner_map.png", bbox_inches="tight")
    save_panels(fig, "fig4", {"A": [top_axes[0]], "B": [top_axes[1]], "C": [top_axes[2]], "D": axes + [leg]})
    plt.close(fig)


# ---------------------------------------------------------------- Figure 5: matched pairs
def fig5():
    dev = read("pair_residue_deviation.csv")
    chg = read("pair_interface_changes.csv")
    rms = {(r["reference"], r["compared"]): r for r in read("pair_rmsd.csv")}
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 0.9], hspace=1.25, wspace=0.6)
    top_axes, c_axes = [], []
    groups = [("A", [("6OGK", "6OGJ"), ("6OGK", "3C2I"), ("6OGK", "6YWW"), ("6OGK", "1QK9")], None),
              ("B", [("3C2I", "5BT2"), ("6C1Y", "5BT2"), ("6YWW", "9RPP"), ("6YWW", "9RPQ")], [146, 152, 164])]
    cols = [OI["blue"], OI["orange"], OI["green"], OI["vermillion"]]
    for k, (letter, pairs, marks) in enumerate(groups):
        ax = fig.add_subplot(gs[0, 2 * k:2 * k + 2])
        top_axes.append(ax)
        panel(ax, letter)
        for (a, b), c in zip(pairs, cols):
            d = [r for r in dev if r["reference"] == a and r["compared"] == b]
            x = [int(r["e1"]) for r in d]
            y = [float(r["deviation"]) for r in d]
            lab = f"{a}→{b}: {rms[(a, b)]['change']} ({float(rms[(a, b)]['core_rmsd']):.2f} Å)"
            ax.plot(x, y, color=c, lw=1.0, label=lab)
        for m in marks or []:
            ax.axvline(m, color=OI["grey"], lw=0.6, ls="--")
            ax.text(m, 1.0, {146: "S146C", 152: "A152V", 164: "P164R"}[m], rotation=90, fontsize=6,
                    transform=ax.get_xaxis_transform(), ha="right", va="top", color="#404040")
        ax.set_xlabel("MeCP2_e1 residue")
        ax.set_ylabel("Cα deviation (Å)")
        ax.set_yscale("symlog", linthresh=1, linscale=1.5)
        ax.set_ylim(0, 12)
        ax.set_yticks([0, 0.5, 1, 2, 5, 10])
        ax.set_yticklabels(["0", "0.5", "1", "2", "5", "10"])
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), frameon=False, fontsize=6)
    metrics = [("interface_residues", "interface residues"), ("hbonds", "hydrogen bonds (≤3.5 Å)"),
               ("bridging_waters", "bridging waters"), ("bsa_total", "buried surface (Å²)")]
    labels = [f"{r['reference']}→{r['compared']}" for r in chg]
    for k, (key, title) in enumerate(metrics):
        ax = fig.add_subplot(gs[1, k])
        c_axes.append(ax)
        if k == 0:
            panel(ax, "C")
        y = np.arange(len(chg))[::-1]
        a = [float(r[f"{key}_ref"]) for r in chg]
        b = [float(r[f"{key}_cmp"]) for r in chg]
        ax.hlines(y, a, b, color=OI["light"], lw=2)
        ax.plot(a, y, "o", ms=4, color=OI["grey"], label="reference")
        ax.plot(b, y, "o", ms=4, color=OI["blue"], label="compared")
        ax.set_yticks(y)
        ax.set_yticklabels(labels if k == 0 else [])
        ax.set_title(title, fontsize=7.5)
        ax.margins(x=0.15)
        if k == 3:
            ax.legend(loc="upper center", bbox_to_anchor=(0.2, -0.18), ncol=2, frameon=False)
    fig.savefig(FIG / "fig5_comparisons.png", bbox_inches="tight")
    save_panels(fig, "fig5", {"A": [top_axes[0]], "B": [top_axes[1]], "C": c_axes})
    plt.close(fig)


# ---------------------------------------------------------------- Figure 6: variant sites
def fig6():
    var = read("variants.csv")
    order = ["DNA interface", "TBLR1 interface", "buried core", "surface", "not resolved"]
    pos = {}
    for v in var:
        n = int(v["variant_e1"][1:-1])
        p = pos.setdefault(n, dict(v, plp=0, blb=0, am=[]))
        p["plp" if v["group"] == "P/LP" else "blb"] += 1
        if v["alphamissense"]:
            p["am"].append(float(v["alphamissense"]))
    sites = sorted(pos.values(), key=lambda p: (order.index(p["structural_class"]), int(p["variant_e1"][1:-1])))
    cols = [("dna_contact_fraction", "DNA contact (share of entries)", 1),
            ("base_contact", "base contact", 1), ("methyl_contact", "methyl ≤4.5 Å", 1),
            ("water_bridges_max", "water bridges (max.)", 3), ("tblr1_contact", "TBLR1 contact", 1),
            ("rel_acc_6OGK", "accessibility (6OGK)", 1),
            ("ortholog_identity", "ortholog identity", 1), ("paralog_identity", "MBD1–4 identity", 1),
            ("am", "AlphaMissense (mean)", 1)]
    binary = ("base_contact", "methyl_contact", "tblr1_contact")      # shown by colour only

    def val(p, key):
        x = p[key]
        if key == "am":
            return np.mean(x) if x else np.nan
        if x in ("True", "False"):
            return 1.0 if x == "True" else 0.0
        return float(x) if x not in ("", None) else np.nan

    M = np.array([[val(p, k) / mx for k, _, mx in cols] for p in sites], float)
    fig = plt.figure(figsize=(7.2, 8.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.25, 4.2, 1.4], wspace=0.05)
    axc = fig.add_subplot(gs[0, 0])
    for i, p in enumerate(sites):
        axc.add_patch(Rectangle((0, i), 1, 1, fc=CLASS_COL[p["structural_class"]], ec="white", lw=0.4))
    axc.set_ylim(len(sites), 0)
    axc.set_xlim(0, 1)
    axc.set_xticks([])
    axc.set_yticks(np.arange(len(sites)) + 0.5)
    axc.set_yticklabels([f"{p['variant_e1'][:-1]} ({p['legacy_e2'][:-1]})" for p in sites], fontsize=6.5)
    axc.tick_params(axis="y", length=0)
    for s in axc.spines.values():
        s.set_visible(False)
    ax = fig.add_subplot(gs[0, 1])
    cmap = plt.cm.Blues.copy()
    cmap.set_bad("#F2F2F2")
    ax.imshow(np.ma.masked_invalid(M), aspect="auto", cmap=cmap, vmin=0, vmax=1, extent=(0, len(cols), len(sites), 0))
    for i, p in enumerate(sites):
        for j, (k, _, mx) in enumerate(cols):
            v = val(p, k)
            if np.isnan(v) or k in binary or v == 0:     # zeros stay as empty light cells
                continue
            txt = f"{int(v)}" if k == "water_bridges_max" else f"{v:.2f}"
            ax.text(j + 0.5, i + 0.5, txt, ha="center", va="center", fontsize=5.5,
                    color="white" if v / mx > 0.6 else "#202020")
    ax.set_xticks(np.arange(len(cols)) + 0.5)
    ax.set_xticklabels([c[1] for c in cols], fontsize=6.5, rotation=40, ha="left", rotation_mode="anchor")
    ax.xaxis.tick_top()
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    axv = fig.add_subplot(gs[0, 2])
    y = np.arange(len(sites)) + 0.5
    axv.barh(y, [p["plp"] for p in sites], color=OI["black"], height=0.6, label="P/LP")
    axv.barh(y, [-p["blb"] for p in sites], color=OI["grey"], height=0.6, label="B/LB")
    axv.set_ylim(len(sites), 0)
    axv.set_yticks([])
    axv.axvline(0, color="#404040", lw=0.5)
    axv.set_xlabel("ClinVar missense changes, ≥2 stars\n(left: B/LB, right: P/LP)")
    axv.set_xticks(range(-2, 6, 2))
    axv.set_xticklabels([str(abs(t)) for t in range(-2, 6, 2)])
    fig.legend(handles=[Patch(fc=CLASS_COL[c], label=c) for c in order], loc="lower center", ncol=5,
               bbox_to_anchor=(0.5, -0.0), frameon=False)
    fig.subplots_adjust(bottom=0.1)
    fig.savefig(FIG / "fig6_variant_sites.png", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 7: severity
def fig7():
    eff = read("severity_effects.csv")
    cls = read("severity_by_class.csv")
    ph = read("phenotype_features.csv")
    eff = sorted(eff, key=lambda r: float(r["g_cuddapah"]))
    fig = plt.figure(figsize=(7.2, 5.0))
    gs = fig.add_gridspec(2, 3, width_ratios=[2.3, 0.7, 1.2], height_ratios=[len(eff), len(cls) + 0.5],
                          hspace=0.45, wspace=0.55)
    ax = fig.add_subplot(gs[0, 0])
    panel(ax, "A")
    y = np.arange(len(eff))
    for i, r in enumerate(eff):
        c = CLASS_COL[r["structural_class"]]
        ax.hlines(i, float(r["ci_low"]), float(r["ci_high"]), color=c, lw=1.4)
        ax.plot(float(r["g_cuddapah"]), i, "s", ms=5, color=c, mec="#202020", mew=0.4)
        if r.get("g_neul"):
            ax.plot(float(r["g_neul"]), i, "o", ms=4, mfc="white", mec="#404040", mew=0.8)
        ax.text(1.55, i, f"{r['frullanti_tier']}" if r["frullanti_tier"] else "–", ha="center", va="center", fontsize=7)
    ax.text(1.55, len(eff) - 0.4, "Frullanti\n2019 tier", ha="center", va="bottom", fontsize=6)
    ax.axvline(0, color="#404040", lw=0.6)
    ax.set_yticks(y)
    names = {"CTERM": "C-terminal truncations", "LARGEDEL": "large deletions"}
    ax.set_yticklabels([f"{r['change_e1'].replace('p.', '')} ({r['group']}, n={r['cuddapah_n']})"
                        if r["type"] in ("missense", "nonsense") else f"{names.get(r['group'], r['group'])} (n={r['cuddapah_n']})"
                        for r in eff])
    ax.set_xlim(-1.3, 1.75)
    ax.set_xlabel("Hedges' g against all other MECP2 variant carriers\n(positive = more severe)")
    ax.legend(handles=[Line2D([], [], marker="s", ls="-", color=OI["grey"], mec="#202020", label="Cuddapah 2014, 95% CI"),
                       Line2D([], [], marker="o", ls="", mfc="white", mec="#404040", label="Neul 2008 (overlapping cohort)")],
              loc="upper left", frameon=False, fontsize=6)
    axp = fig.add_subplot(gs[1, 0], sharex=ax)
    for i, r in enumerate(cls):
        c = CLASS_COL[r["structural_class"]]
        axp.hlines(i, float(r["ci_low"]), float(r["ci_high"]), color=c, lw=1.4)
        axp.plot(float(r["pooled_g"]), i, "D", ms=5, color=c, mec="#202020", mew=0.4)
    axp.axvline(0, color="#404040", lw=0.6)
    axp.set_yticks(np.arange(len(cls)))
    axp.set_yticklabels([f"{r['structural_class']} (k={r['k']}, I²={float(r['i2']):.0f}%)" for r in cls], fontsize=6.5)
    axp.set_xlabel("pooled Hedges' g, random effects (DerSimonian–Laird)")
    # B: domains kept, cut or lost
    axd = fig.add_subplot(gs[0, 1])
    panel(axd, "B", x=-0.12)
    parts = ["MBD", "AT1", "NLS", "AT2", "NID", "AT3", "CTD"]
    for i, r in enumerate(eff):
        kept, cut, lost = (set(r[k].split(";")) - {""} for k in ("domains_kept", "domains_cut_or_hit", "domains_lost"))
        for j, p in enumerate(parts):
            if p in kept:
                fc, ec = "#4D4D4D", "white"
            elif p in cut and r["type"] == "missense":
                fc, ec = CLASS_COL[r["structural_class"]], "white"
            elif p in cut:
                fc, ec = "#BDBDBD", "white"
            elif p in lost:
                fc, ec = "white", "#C8C8C8"
            else:
                fc, ec = "#4D4D4D", "white"     # missense: the rest of the chain is present
            axd.add_patch(Rectangle((j, i - 0.42), 1, 0.84, fc=fc, ec=ec, lw=0.6))
    axd.set_xlim(0, len(parts))
    axd.set_ylim(-0.5, len(eff) - 0.5)
    axd.set_yticks([])
    axd.set_xticks(np.arange(len(parts)) + 0.5)
    axd.set_xticklabels(["MBD", "H1", "NLS", "H2", "NID", "H3", "CTD"], fontsize=6, rotation=90)
    axd.set_title("domains kept", fontsize=7.5)
    for s in axd.spines.values():
        s.set_visible(False)
    # C: phenotype heat map
    axh = fig.add_subplot(gs[0, 2])
    panel(axh, "C", x=-0.12)
    feats = list(dict.fromkeys((r["feature"], r["hpo_id"]) for r in ph))
    M = np.full((len(eff), len(feats)), np.nan)
    for i, r in enumerate(eff):
        for j, (f, h) in enumerate(feats):
            m = [float(x["percent_with_feature"]) for x in ph if x["group"] == r["group"] and x["feature"] == f]
            if m:
                M[i, j] = m[0]
    cmap = plt.cm.Oranges.copy()
    cmap.set_bad("#F2F2F2")
    axh.imshow(np.ma.masked_invalid(M), aspect="auto", cmap=cmap, vmin=0, vmax=100, extent=(0, len(feats), len(eff) - 0.5, -0.5))
    for i in range(len(eff)):
        for j in range(len(feats)):
            if not np.isnan(M[i, j]):
                axh.text(j + 0.5, i, f"{M[i, j]:.0f}", ha="center", va="center", fontsize=6,
                         color="white" if M[i, j] > 60 else "#202020")
    axh.set_ylim(-0.5, len(eff) - 0.5)
    axh.set_yticks([])
    axh.set_xticks(np.arange(len(feats)) + 0.5)
    short = {"cannot walk alone": "cannot\nwalk alone", "no functional hand use": "no hand\nuse", "no words": "no\nwords"}
    axh.set_xticklabels([short.get(f, f) + "\n" + h.replace("HP:", "HP:\n") for f, h in feats], fontsize=5.2)
    axh.set_title("% with feature\n(Neul 2008)", fontsize=7)
    leg_a = axp.legend(handles=[Patch(fc=CLASS_COL[c], label=c) for c in dict.fromkeys(r["structural_class"] for r in eff)],
                       loc="upper center", ncol=2, bbox_to_anchor=(0.5, -0.35), frameon=False, fontsize=6,
                       columnspacing=0.8, handlelength=1.2)
    leg_b = axd.legend(handles=[Patch(fc="#4D4D4D", label="kept"), Patch(fc="#BDBDBD", label="cut inside"),
                                Patch(fc="white", ec="#C8C8C8", label="lost")],
                       loc="upper center", ncol=1, bbox_to_anchor=(0.5, -0.2), frameon=False, fontsize=6.5)
    fig.savefig(FIG / "fig7_severity.png", bbox_inches="tight")
    save_panels(fig, "fig7", {"A": [ax, axp, leg_a], "B": [axd, leg_b], "C": [axh]})
    plt.close(fig)


for old in ("fig1_structures.png", "fig2_partner_map.png", "fig3_comparisons.png", "fig4_variant_sites.png",
            "fig5_severity.png"):
    (FIG / old).unlink(missing_ok=True)      # names used before the figures were renumbered
# ---------------------------------------------------------------- Figure 8: cohorts, classic and atypical RTT
def group_label(r):
    names = {"CTERM": "C-terminal truncations", "LARGEDEL": "large deletions"}
    return (f"{r['change_e1'].replace('p.', '')} ({r['group']})" if r["change_e1"].startswith("p.")
            else names.get(r["group"], r["group"]))


def fig8():
    eff = sorted(read("severity_effects.csv"), key=lambda r: float(r["g_cuddapah"]))
    cnt = {r["group"]: r for r in read("variant_counts.csv")}
    aty = {r["group"]: r for r in read("severity_atypical.csv")}
    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.2, 3.5), sharey=True,
                                   gridspec_kw=dict(width_ratios=[1, 1.3], wspace=0.3))
    n_us, n_eu = (next(iter(cnt.values()))[k] for k in ("cuddapah_denominator", "frullanti_denominator"))
    for i, r in enumerate(eff):
        c = cnt[r["group"]]
        us = [float(c["cuddapah_pct"]) * int(c[k]) / (int(c["cuddapah_typical_n"]) + int(c["cuddapah_atypical_n"]))
              for k in ("cuddapah_typical_n", "cuddapah_atypical_n")]
        eu = [float(c["frullanti_pct"]) * int(c[k]) / (int(c["frullanti_classic_n"]) + int(c["frullanti_atypical_n"]))
              for k in ("frullanti_classic_n", "frullanti_atypical_n")]
        for dy, (cl, at), col in ((0.19, us, OI["blue"]), (-0.19, eu, OI["orange"])):
            axa.barh(i + dy, cl, height=0.36, color=col, lw=0)
            axa.barh(i + dy, at, left=cl, height=0.36, color=col, alpha=0.35, hatch="////", ec="white", lw=0)
        a = aty.get(r["group"])
        if a:
            x0, x1 = float(a["typical_mean"]), float(a["atypical_mean"])
            col = {"milder than classic": OI["blue"], "more severe than classic": OI["vermillion"]}.get(a["direction"], OI["grey"])
            axb.plot([x0, x1], [i, i], color=col, lw=1.2, zorder=1)
            axb.plot(x0, i, "o", ms=5, color=OI["black"], zorder=2)
            axb.plot(x1, i, "o", ms=5, mfc="white", mec=col, mew=1.4, zorder=3)
            star = "*" if a["ci_excludes_zero"] == "True" else ""
            axb.text(1.01, i, f"{float(a['g_atypical_vs_typical']):+.2f} [{float(a['ci_low']):+.2f}, "
                     f"{float(a['ci_high']):+.2f}]{star}  n={a['atypical_n']}", transform=axb.get_yaxis_transform(),
                     va="center", fontsize=5.5)
    axa.set_yticks(np.arange(len(eff)))
    axa.set_yticklabels([group_label(r) for r in eff])
    axa.set_xlabel("% of MECP2-positive participants")
    axa.invert_xaxis()
    panel(axa, "A", x=-0.05)
    axa.legend(handles=[Patch(fc=OI["blue"], label=f"US, Cuddapah 2014 (n={n_us})"),
                        Patch(fc=OI["orange"], label=f"Europe, Frullanti 2019 (n={n_eu})"),
                        Patch(fc="#C0C0C0", hatch="////", ec="white", label="atypical RTT (hatched)")],
               loc="upper center", bbox_to_anchor=(0.5, -0.16), frameon=False, fontsize=6)
    axb.set_xlabel("clinical severity score, Cuddapah 2014")
    axb.tick_params(axis="y", length=0)
    panel(axb, "B", x=-0.02)
    axb.text(1.01, len(eff) - 0.35, "atypical vs typical:\nHedges' g [95% CI]", transform=axb.get_yaxis_transform(),
             va="bottom", fontsize=5.5)
    axb.legend(handles=[Line2D([], [], marker="o", ls="", color=OI["black"], ms=5, label="typical RTT"),
                        Line2D([], [], marker="o", ls="-", mfc="white", mec=OI["blue"], color=OI["blue"], ms=5,
                               label="atypical, milder"),
                        Line2D([], [], marker="o", ls="-", mfc="white", mec=OI["vermillion"], color=OI["vermillion"], ms=5,
                               label="atypical, more severe"),
                        Line2D([], [], marker="o", ls="-", mfc="white", mec=OI["grey"], color=OI["grey"], ms=5,
                               label="atypical, as typical")],
               loc="lower right", frameon=False, fontsize=6)
    for ax_ in (axa, axb):
        ax_.set_ylim(-0.6, len(eff) - 0.4)
    fig.savefig(FIG / "fig8_cohorts.png", bbox_inches="tight")
    save_panels(fig, "fig8", {"A": [axa], "B": [axb]})
    plt.close(fig)


# ---------------------------------------------------------------- Figure 9: AlphaFold 3, PAE of MeCP2 with its partners
AF3_PANELS = [("AF3_e1_mCG", "MeCP2_e1\n+ methylated DNA"), ("AF3_e1_mCG_TBLR1", "MeCP2_e1\n+ methylated DNA + TBLR1")]


def fig9():
    summary = {r["job"]: r for r in read("af3_pae_summary.csv")}
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.6), gridspec_kw=dict(wspace=0.9))
    im = None
    for k, (ax, (job, title)) in enumerate(zip(axes, AF3_PANELS)):
        panel(ax, "AB"[k], x=-0.18)
        ax.set_title(title, fontsize=7, loc="left")
        full = json.load(gzip.open(RAW / "af3" / AF3[job]["folder"] / "full_data_0.json.gz", "rt"))
        chains = np.array(full["token_chain_ids"])
        im = ax.imshow(np.array(full["pae"], float), cmap="Greens_r", vmin=0, vmax=30, interpolation="nearest")
        size = {c: int((chains == c).sum()) for c in dict.fromkeys(chains)}
        name = {498: "MeCP2", 486: "MeCP2", 514: "TBLR1"}
        edges = np.cumsum([0] + list(size.values()))
        for e in edges[1:-1]:
            ax.axhline(e - 0.5, color="white", lw=0.6)
            ax.axvline(e - 0.5, color="white", lw=0.6)
        centres = [(a + b) / 2 for a, b in zip(edges[:-1], edges[1:])]
        labels = [name.get(n, "DNA") for n in size.values()]
        ax.set_xticks(centres)
        ax.set_xticklabels(labels, fontsize=5.5, rotation=90)
        ax.set_yticks(centres)
        ax.set_yticklabels(labels, fontsize=5.5)
        r = summary[job]
        lines = [f"{AF3[job]['folder']}, model_0", f"ipTM {r['iptm_range']} over samples"]
        if r["pae_mbd_dna_median"] != "":
            lines.append(f"MBD-DNA PAE median {r['pae_mbd_dna_median']} Å (min {r['pae_mbd_dna_min']})")
        if r["pae_nid_tblr1_median"] != "":
            lines.append(f"NID-TBLR1 PAE median {r['pae_nid_tblr1_median']} Å (min {r['pae_nid_tblr1_min']})")
        ax.text(0.0, -0.32, "\n".join(lines), transform=ax.transAxes, fontsize=5.5, va="top")
    cbar = fig.colorbar(im, ax=list(axes), shrink=0.6, pad=0.03)
    cbar.set_label("predicted aligned error (Å)", fontsize=6.5)
    cbar.ax.tick_params(labelsize=6)
    fig.savefig(FIG / "fig9_af3_pae.png", bbox_inches="tight")
    save_panels(fig, "fig9", {"A": [axes[0]], "B": [axes[1], cbar.ax]})
    plt.close(fig)


for f in (fig1, fig2, fig3, fig4, fig5, fig6, fig7, fig8, fig9):
    f()
    print("written", f.__name__)
