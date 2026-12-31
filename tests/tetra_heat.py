"""Synthetic thermal checks against layered resistance and simplex integrals."""
import json
from itertools import combinations, permutations, product

import numpy as np
from numpy.testing import assert_allclose as close, assert_raises

from os_photonics.tetra_heat import solve


# 1 um + 1 um slab. Isotropic before a volume-preserving shear y += x.
points = list(product(range(3), range(2), range(2)))
cells, surface = [], set()
for i in range(2):
    for order in permutations(range(3)):
        p = [i, 0, 0]
        cell = [points.index(tuple(p))]
        for axis in order:
            p[axis] += 1
            cell.append(points.index(tuple(p)))
        cells.append(cell)
        surface.symmetric_difference_update(combinations(cell, 3))
groups = dict(hot=[], cold=[], wall=[])
for face in surface:
    xs = {points[j][0] for j in face}
    groups["hot" if xs == {0} else "cold" if xs == {2} else "wall"].append(face)
F = np.array([[1, 0, 0], [1, 1, 0], [0, 0, 1]])
mesh = dict(vertices_nm=(1000*np.array(points)@F.T).tolist(), tetrahedra=cells,
            regions=["A"]*6+["B"]*6, boundaries=groups)
bc = dict(hot=dict(temperature_K=304), cold=dict(ambient_K=300, h_W_m2K=4e6), wall={})
job = dict(mesh=mesh, conductivity_W_mK=[(v*F@F.T).tolist() for v in [2]*6+[4]*6],
           absorbed_W=[0]*12, boundaries=bc)
r = solve(**job)
json.dumps(r, allow_nan=False)
close(r["node_K"], [304]*4+[302]*4+[301]*4, atol=1e-12, rtol=0)
close(r["flux_W_m2"], [[4e6, 4e6, 0]]*12, rtol=1e-12, atol=1e-7)
close(r["convection_out_W"]["cold"], 4e-6, rtol=1e-12)
close(r["fixed_out_W"], -4e-6, rtol=1e-12)
assert abs(r["residual_W"]) < 1e-18 and r["max_free_residual_W"] < 1e-18

# Right tetrahedron. Only apex free, its thermal conductance is k A / (3 H).
tet = dict(vertices_nm=[[0,0,0],[1000,0,0],[0,1000,0],[0,0,1000]],
           tetrahedra=[[0,1,2,3]], regions=["A"],
           boundaries=dict(base=[[0,1,2]], wall=[[1,2,3],[0,2,3],[0,1,3]]))
bc = dict(base=dict(temperature_K=300), wall={})
args = dict(mesh=tet, conductivity_W_mK=[3], absorbed_W=[8e-6])
r = solve(**args, boundaries=bc)
close(r["node_K"], [300,300,300,304], atol=1e-12, rtol=0)
close(r["cell_K"], [301])
close(r["fixed_out_W"], 8e-6, rtol=1e-12)

# Pure Robin, exact P1 base rise by balancing total power over base area.
bc = dict(base=dict(ambient_K=300, h_W_m2K=4e6), wall={})
r = solve(**args, boundaries=bc)
# The apex transfers its load to the origin. With base rises (a,b,b)
# a+2b=12 and each side node loses (12+b)/6 + (b-a)/2 = 2 uW
# through convection and lateral conduction together.
close(r["node_K"], [304.8, 303.6, 303.6, 308.8], atol=1e-12, rtol=0)
close(r["convection_out_W"]["base"], 8e-6, rtol=1e-12)
for bad in (dict(boundaries=dict(base={},wall={})),
            dict(boundaries=dict(base=dict(temperature_K=300),wall=dict(temperature_K=310))),
            dict(boundaries=dict(base={})), dict(absorbed_W=[-1]),
            dict(conductivity_W_mK=[np.diag([1,1,-1]).tolist()]),
            dict(conductivity_W_mK=[F.tolist()])):
    with assert_raises(ValueError):
        solve(**{**args, "boundaries":bc, **bad})
print("tetra_heat layered shear, flux, reactions, consistent Robin and invalid inputs OK")
