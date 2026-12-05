"""Radical (Laguerre) Voronoi tessellation via OVITO, weighted by metallic radii.
Standard Voronoi bisects every bond at its midpoint, which distorts cells around
large solutes; the radical construction places the plane according to the radii."""
import sys, json, numpy as np
sys.path.insert(0, "/home/claude/work")
from ovito.pipeline import Pipeline, StaticSource
from ovito.data import DataCollection, Particles, SimulationCell, ParticleType
from ovito.modifiers import VoronoiAnalysisModifier

# Goldschmidt metallic radii, 12-fold coordination (A)
RADIUS = {1: 1.60, 2: 1.39, 3: 1.97, 4: 2.15}
NAME = {1: "Mg", 2: "Zn", 3: "Ca", 4: "Sr"}


def tessellate(pos, L, types, use_radii, face_threshold_rel=0.01):
    data = DataCollection()
    cell = SimulationCell(pbc=(True, True, True))
    cell[...] = [[L[0], 0, 0, 0], [0, L[1], 0, 0], [0, 0, L[2], 0]]
    data.objects.append(cell)
    p = Particles(count=len(pos))
    p.create_property("Position", data=np.asarray(pos, float))
    p.create_property("Particle Type", data=np.asarray(types, int))
    pt = p.particle_types_ if hasattr(p, "particle_types_") else p["Particle Type_"]
    for t, r in RADIUS.items():
        pt.types.append(ParticleType(id=t, name=NAME[t], radius=r))
    data.objects.append(p)
    pipe = Pipeline(source=StaticSource(data=data))
    pipe.modifiers.append(VoronoiAnalysisModifier(
        compute_indices=True, use_radii=use_radii,
        relative_face_threshold=face_threshold_rel))
    out = pipe.compute()
    vol = np.asarray(out.particles["Atomic Volume"])
    cn = np.asarray(out.particles["Coordination"])
    idx = np.asarray(out.particles["Voronoi Index"])
    return vol, cn, idx


def family_flags(idx):
    n3, n4, n5 = idx[:, 2], idx[:, 3], idx[:, 4]   # columns are n1..n6
    full = (n3 == 0) & (n4 == 0) & (n5 == 12)
    fam = full | ((n3 == 0) & (n4 == 1) & (n5 == 10)) | ((n3 == 0) & (n4 == 2) & (n5 == 8))
    return full, fam


def free_volume(vol, fam, types):
    """species-matched: weight the solid-like reference by overall species fractions"""
    w = {t: (types == t).mean() for t in RADIUS}
    num = sum(w[t] * vol[fam & (types == t)].mean()
              for t in RADIUS if (fam & (types == t)).sum() > 30)
    return (vol.mean() - num) / num, num
