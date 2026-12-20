"""Close-up renders of the two Rett interfaces, run inside PyMOL by scripts/09_figures.py:

    pymol -cq scripts/pymol_closeups.py -- data/raw/pdb/PDB.cif OUT.png

  3C2I  MBD on mCG DNA: the arginine fingers R123 and R145 (e2 R111, R133) and the salt bridge R123-D133
  6OGK  MBD on mCAC/GTG DNA: the same fingers, and the 5mC methyl group against the main-chain O of R145
  5NAF  mouse NID peptide on the TBLR1 WD40 domain (chains E and A): NID residues e1 312-318 and the TBLR1
        residues they bond to

View. The DNA complexes are seen from the side, with the DNA axis horizontal and the MBD above it, then turned about
the vertical axis by TURN_Y degrees so that the beta-sheet does not hide the fingers; the NID is seen with TBLR1
behind it. Dashed lines: N/O pairs within HB_CUT (MBD) or 3.5 Å (NID); green dash: 5mC methyl carbon to R145 O.
Writes OUT.png and OUT.json (image coordinates of the labelled atoms, in pixels, and the distances drawn in green
or used in the legend). PDB residue numbers are e2 (mouse = human e2 in the NID); labels are e1.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from pymol import cmd

W, H = 1400, 1100
HB_CUT = 3.35
TURN_Y = {"3C2I": 35, "6OGK": -35}


def style():
    for name, rgb in (("oi_orange", [230, 159, 0]), ("oi_green", [0, 158, 115]), ("oi_verm", [213, 94, 0]),
                      ("oi_purple", [204, 121, 167]), ("oi_sky", [86, 180, 233])):
        cmd.set_color(name, rgb)
    cmd.hide("everything")
    cmd.bg_color("white")
    for k, v in (("ray_opaque_background", 1), ("antialias", 2), ("ray_shadows", 0), ("cartoon_ring_mode", 0),
                 ("stick_radius", 0.2), ("dash_color", "black"), ("dash_radius", 0.06), ("dash_gap", 0.25),
                 ("orthoscopic", 1), ("sphere_scale", 0.45), ("cartoon_transparency", 0.45)):
        cmd.set(k, v)


def centroid(sel):
    return np.array(cmd.get_coords(sel)).mean(0)


def to_camera(p):
    v = cmd.get_view()
    return (np.asarray(p) - np.array(v[12:15])) @ np.array(v[0:9]).reshape(3, 3)


def place(axis_sel, toward_sel, want):
    """Orient on axis_sel, then spin about the screen x axis until toward_sel lies above it ('up') or behind it."""
    cmd.orient(axis_sel)
    best = None
    for step in range(72):
        if step:
            cmd.turn("x", 5)
        c = to_camera(centroid(toward_sel)) - to_camera(centroid(axis_sel))
        score = c[1] - abs(c[2]) if want == "up" else -c[2] - abs(c[1])
        if best is None or score > best[0]:
            best = (score, cmd.get_view())
    cmd.set_view(best[1])


def widen(depth=40):
    """Move the clipping planes apart, so that zooming on a few residues does not cut the rest away."""
    v = list(cmd.get_view())
    v[15], v[16] = v[15] - depth, v[16] + depth
    cmd.set_view(v)


def project(sel):
    """Pixel position of the centroid of sel in the ray-traced image (orthoscopic view)."""
    v = cmd.get_view()
    c = to_camera(centroid(sel))
    half_h = abs(v[11]) * math.tan(math.radians(cmd.get_setting_float("field_of_view")) / 2)
    return [round((c[0] / (half_h * W / H) + 1) / 2 * W, 1), round((1 - c[1] / half_h) / 2 * H, 1)]


def mbd(pdb):
    fingers = "chain A and resi 111+133"
    if pdb == "3C2I":
        bases = "(chain B and resi 8+9) or (chain C and resi 33+34)"
        labels = {"R123": "chain A and resi 111 and name CZ", "R145": "chain A and resi 133 and name CZ",
                  "D133": "chain A and resi 121 and name CG", "5mC": "chain B and resi 8 and name C5A"}
    else:
        bases = "(chain C and resi 5+6+7) or (chain D and resi 6)"
        labels = {"R123": "chain A and resi 111 and name CZ", "R145": "chain A and resi 133 and name CZ",
                  "5mC": "resn 5CM and name C5A"}
    cmd.dss("chain A")
    cmd.show("cartoon", "chain A or polymer.nucleic")
    cmd.color("grey80", "chain A")
    cmd.color("oi_sky", "chain A and ss H")
    cmd.color("oi_orange", "chain A and ss S")
    cmd.color("grey70", "polymer.nucleic")
    cmd.show("sticks", f"byres ({bases}) and not name P+OP1+OP2")
    cmd.color("grey45", "polymer.nucleic and elem C")
    cmd.show("sticks", f"{fingers} and not name N+C+O")
    cmd.color("oi_purple", f"{fingers} and elem C")
    dist = {}
    if pdb == "3C2I":
        cmd.show("sticks", "chain A and resi 121 and not name N+C+O")
        cmd.color("oi_verm", "chain A and resi 121 and elem C")
        cmd.distance("sb", "chain A and resi 111 and name NE+NH1+NH2", "chain A and resi 121 and name OD1+OD2", HB_CUT)
        dist["R123-D133"] = min(cmd.get_distance(f"chain A and resi 111 and name {a}", f"chain A and resi 121 and name {b}")
                                for a in ("NE", "NH1", "NH2") for b in ("OD1", "OD2"))
    else:
        cmd.show("sticks", "chain A and resi 133 and name C+O")
        cmd.distance("me", "resn 5CM and name C5A", "chain A and resi 133 and name O")
        cmd.set("dash_color", "oi_green", "me")
        dist["methyl-R145 O"] = cmd.get_distance("resn 5CM and name C5A", "chain A and resi 133 and name O")
    cmd.show("spheres", "resn 5CM and name C5A")
    cmd.color("oi_green", "resn 5CM and name C5A")
    cmd.distance("hb", f"{fingers} and name NE+NH1+NH2", "polymer.nucleic and name N7+O6+O4", HB_CUT)
    cmd.hide("labels")
    place("polymer.nucleic", "chain A", "up")
    cmd.turn("y", TURN_Y[pdb])
    cmd.zoom(f"({fingers}) or {bases}", 7)
    return labels, dist


def nid():
    cmd.remove("not (chain A or chain E) or resn HOH")
    cmd.dss("cplx")
    cmd.show("cartoon", "chain A or chain E")
    cmd.color("grey85", "chain A")
    cmd.set("cartoon_transparency", 0.3, "chain A")
    cmd.color("oi_purple", "chain E")
    cmd.show("sticks", "chain E and not name N+C+O")
    cmd.color("oi_purple", "chain E and elem C")
    tblr1 = "chain A and resi 171+351+353+369+446"
    cmd.show("sticks", f"{tblr1} and not name N+C+O")
    cmd.color("grey50", f"{tblr1} and elem C")
    cmd.distance("hb", "chain E and elem N+O", "chain A and elem N+O", 3.5)
    cmd.hide("labels")
    labels = {"V312": "chain E and resi 300 and name CB", "P314": "chain E and resi 302 and name CG",
              "I315": "chain E and resi 303 and name CB", "K316": "chain E and resi 304 and name NZ",
              "K317": "chain E and resi 305 and name NZ", "R318": "chain E and resi 306 and name CZ",
              "TBLR1 D369": "chain A and resi 369 and name CG", "TBLR1 Y446": "chain A and resi 446 and name OH",
              "TBLR1 E171": "chain A and resi 171 and name CD"}
    dist = {"K317-D369": cmd.get_distance("chain E and resi 305 and name NZ", "chain A and resi 369 and name OD2"),
            "V312 O-Y446": cmd.get_distance("chain E and resi 300 and name O", "chain A and resi 446 and name OH")}
    place("chain E", "chain A", "back")
    cmd.zoom("chain E", 3)
    return labels, dist


cif, png = Path(sys.argv[1]), Path(sys.argv[2])     # PyMOL changes __file__, so the path comes as an argument
pdb = cif.stem
cmd.load(str(cif), "cplx")
style()
labels, dist = nid() if pdb == "5NAF" else mbd(pdb)
widen()
pos = {k: project(s) for k, s in labels.items()}
cmd.ray(W, H)
cmd.png(str(png), dpi=300)
json.dump(dict(size=[W, H], labels=pos, distances={k: round(v, 2) for k, v in dist.items()}),
          open(png.with_suffix(".json"), "w"), indent=1)
