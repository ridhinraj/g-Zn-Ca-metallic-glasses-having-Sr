#!/usr/bin/env python3
"""Render the paper's atomistic figures in OVITO.

Run on a machine with a working OVITO installation (OVITO Basic is enough):
    pip install ovito
    python3 render_ovito.py

It reads x{0,3,6}_R2_s1_peratom.dump, which carry these per-atom columns:
    type    1=Mg 2=Zn 3=Ca 4=Sr
    vol     Voronoi cell volume, A^3 (1% face-area threshold)
    cn      coordination number, same threshold
    ico     1 if the atom is the centre of a full <0,0,12,0> icosahedron
    family  1 if the atom centres an icosahedral-like polyhedron
    eta     Falk-Langer local von Mises shear strain at 20% tensile strain
    d2min   non-affine squared displacement at the same point
    szz     per-atom axial stress at 8% tensile strain, GPa,
            virial divided by that atom's OWN Voronoi volume
    nSr/nCa number of Sr / Ca neighbours within 4.0 A in the relaxed structure

Each panel is written at 190 mm wide and 1000 dpi, matching the Elsevier
artwork specification used for the rest of the figures.
"""
import os
from ovito.io import import_file
from ovito.vis import Viewport, TachyonRenderer
from ovito.modifiers import (ColorCodingModifier, ExpressionSelectionModifier,
                             DeleteSelectedModifier, SliceModifier,
                             AssignColorModifier)

HERE = os.path.dirname(os.path.abspath(__file__))
MM = 1 / 25.4
W_PX = int(190 * MM * 1000)          # 190 mm at 1000 dpi
H_PX = int(W_PX * 0.62)
SPECIES_COLOR = {"1": (0.75, 0.75, 0.75), "2": (0.0, 0.45, 0.70),
                 "3": (0.0, 0.62, 0.45), "4": (0.84, 0.37, 0.00)}
RADIUS = {"1": 1.6, "2": 1.35, "3": 2.0, "4": 2.3}


def base(name):
    pipe = import_file(os.path.join(HERE, f"{name}_peratom.dump"))
    data = pipe.compute()
    types = data.particles_.particle_types_
    for t in types.types:
        key = str(t.id)
        if key in SPECIES_COLOR:
            t.color = SPECIES_COLOR[key]
            t.radius = RADIUS[key]
    return pipe


def shoot(pipe, filename, vp_type=Viewport.Type.Perspective,
          camera_dir=(-2, 1, -1)):
    pipe.add_to_scene()
    vp = Viewport(type=vp_type, camera_dir=camera_dir)
    vp.zoom_all(size=(W_PX, H_PX))
    vp.render_image(size=(W_PX, H_PX), filename=os.path.join(HERE, filename),
                    renderer=TachyonRenderer(ambient_occlusion=True,
                                             direct_light_intensity=0.9),
                    background=(1, 1, 1), alpha=False)
    pipe.remove_from_scene()
    print("wrote", filename)


# 1. Species overview, 15 A slab, showing how Sr and Ca sit in the matrix
for name in ("x0_R2_s1", "x3_R2_s1"):
    p = base(name)
    p.modifiers.append(SliceModifier(distance=53.0, normal=(0, 1, 0), slab_width=15.0))
    shoot(p, f"ovito_species_{name}.png")

# 2. Icosahedral-like backbone: keep only those atoms, colour by species
for name in ("x0_R2_s1", "x3_R2_s1"):
    p = base(name)
    p.modifiers.append(ExpressionSelectionModifier(expression="family == 0"))
    p.modifiers.append(DeleteSelectedModifier())
    shoot(p, f"ovito_icosahedral_{name}.png")

# 3. Local shear strain at 20% strain, 15 A slab
for name in ("x0_R2_s1", "x3_R2_s1"):
    p = base(name)
    p.modifiers.append(SliceModifier(distance=53.0, normal=(0, 1, 0), slab_width=15.0))
    p.modifiers.append(ColorCodingModifier(property="eta", start_value=0.0,
                                           end_value=0.6,
                                           gradient=ColorCodingModifier.Magma()))
    shoot(p, f"ovito_strain_{name}.png")

# 4. Per-atom axial stress at 8% strain, 15 A slab
for name in ("x0_R2_s1", "x3_R2_s1"):
    p = base(name)
    p.modifiers.append(SliceModifier(distance=53.0, normal=(0, 1, 0), slab_width=15.0))
    p.modifiers.append(ColorCodingModifier(property="szz", start_value=-6.0,
                                           end_value=8.0,
                                           gradient=ColorCodingModifier.BlueWhiteRed()))
    shoot(p, f"ovito_stress_{name}.png")

# 5. Sr atoms and their first shell, to show the stiffened neighbourhood
p = base("x3_R2_s1")
p.modifiers.append(ExpressionSelectionModifier(expression="ParticleType != 4 && nSr == 0"))
p.modifiers.append(DeleteSelectedModifier())
shoot(p, "ovito_Sr_shell_x3_R2_s1.png")
print("done")
