
load data/raw/pdb/6OGK.cif, cplx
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
show spheres, (chain A and resi 303 and resn HOH) or (chain A and resi 305 and resn HOH) or (chain A and resi 321 and resn HOH) or (chain D and resi 201 and resn HOH) or (chain D and resi 213 and resn HOH)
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
png results/render_6OGK.png, dpi=300
