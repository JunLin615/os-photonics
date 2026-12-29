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

# Reconstruct the quadratic field from the second-order displacement.
center = [L/2, L/2, 0]
radius = L * 0.71  # include all four corners
pupil = dict(frame="bench", source="synthetic quadratic displacement",
             center_m=center, points_m=points, area_m2=weights, opd_m=values["opd_m"])
fit = solve(dict(task="zernike", radius_m=radius,
                 modes=[[0, 0], [1, 1], [1, -1], [2, 0]], **pupil))["result"]
piston, tilt_x, tilt_y, defocus = fit["coefficients_m"]
assert abs(defocus + alpha*gradient*radius**2/(2*math.sqrt(3))) < 1e-15
assert max(abs(tilt_x), abs(tilt_y), fit["residual_rms_m"]) < 1e-15

# For a uniform square the axial field separates into two equal
# integrals of exp(-i*a*u^2), 0 <= u <= 1, up to a global phase.
a = 2*math.pi*alpha*gradient*(L/2)**2/(wavelength_nm*1e-9)
continuous = abs(sum((-1j*a)**j / ((2*j+1)*math.factorial(j))
                     for j in range(21)))**4
previous = None
for n in (4, 8, 16, 32):
    if n > 4:
        xy = [(i, j) for i in range(n+1) for j in range(n+1)]
        pts = [[i*L/n, j*L/n, 0] for i, j in xy]
        areas = [(L/n)**2 * (0.5 if i in (0, n) else 1)
                 * (0.5 if j in (0, n) else 1) for i, j in xy]
        paths = [piston + 2*(tilt_x*x + tilt_y*y)/radius +
                 math.sqrt(3)*defocus*(2*(x*x+y*y)/radius**2 - 1)
                 for x, y in ((p[0]-L/2, p[1]-L/2) for p in pts)]
        pupil.update(points_m=pts, area_m2=areas, opd_m=paths)
    axial = solve(dict(task="psf", wavelength_nm=wavelength_nm, focal_length_m=0.1,
                       x_m=[0], y_m=[0], **pupil))["result"]["axial_strehl"]
    error = abs(axial-continuous)
    if previous is None:
        assert abs(axial-observed) < 1e-10 and error > 0.1
    else:
        assert 3.5 < previous/error < 4.2
    previous = error
    print(json.dumps(dict(divisions=n, axial=axial, continuous=continuous,
                          quadrature_error=error, defocus_m=defocus)))
assert previous < 0.002
