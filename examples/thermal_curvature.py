"""Check a reflected probe against a stress-free thermal curvature solution."""
import cmath
import json
import math

from os_photonics import solve
from os_physics import solve as physics

L, H, alpha, gradient = 0.002, 0.001, 1e-5, 1e4
wavelength_nm = 532
mesh = physics(dict(kind="mesh", frame="bench", shape=[4, 4, 1], size_m=[L, L, H]))
nodes = mesh["nodes_m"]
cells = mesh["tetrahedra"]
ids = [i for i, p in enumerate(nodes) if p[2] == 0]
points = [nodes[i] for i in ids]
assert len(points) == 25
origin = nodes.index([0, 0, 0])
right = nodes.index([L, 0, 0])
top = nodes.index([0, L, 0])
fixed = [3*origin+j for j in range(3)] + [3*right+1, 3*right+2, 3*top+2]
weights = [(L/4)**2 * (0.5 if x in (0, L) else 1) * (0.5 if y in (0, L) else 1)
           for x, y, _ in points]
# Exact double-pass OPD after imposing the six rigid-body constraints.
expected = [alpha*gradient*(x*(L-x)+y*(L-y)) for x, y, _ in points]
phasors = [cmath.exp(2j*math.pi*path/(wavelength_nm*1e-9)) for path in expected]
intensity = abs(sum(a*v for a, v in zip(weights, phasors))/sum(weights))**2
for order in (1, 2):
    solid = physics(dict(kind="solid", order=order, frame="bench", nodes_m=nodes,
                         tetrahedra=cells, material_ids=[0]*len(cells), fixed=fixed,
                         materials=[dict(E_Pa=80e9, nu=0.22, alpha_per_K=alpha)],
                         delta_K=[gradient*z for x, y, z in nodes]))
    values = solve(dict(task="wavefront", source="synthetic linear temperature gradient",
                        wavelength_nm=wavelength_nm, frame="bench", points_m=points,
                        displacement_m=[solid["displacement_m"][i] for i in ids],
                        area_m2=weights))["result"]
    peak = max(abs(a-b) for a, b in zip(expected, values["opd_m"]))
    observed = values["piston_removed"]["relative_axial_intensity"]
    if order == 2:
        assert peak < 1e-15 and abs(observed-intensity) < 1e-9
    print(json.dumps(dict(order=order, max_opd_error_m=peak,
                          intensity=observed, reference=intensity)))
