"""Synthetic larger lattice. Compare fast angular sum against explicit edge phases."""
from itertools import product
import numpy as np
from os_photonics import open3d

case = dict(source="synthetic", wavelength_nm=532, pitch_nm=40, nodes=32, backend="fft")
cells = [dict(ijk=[i-10, j-6, k-4], n=[1.12,.025])
         for i, j, k in product(range(20), range(12), range(9))]
mu, weights = np.polynomial.legendre.leggauss(8)
az = np.arange(16)*np.pi/8
rays = [[float(np.sqrt(1-z*z)*np.cos(a)), float(np.sqrt(1-z*z)*np.sin(a)), float(z)]
        for z, a in product(mu, az)]
out = open3d.solve(**case, cells=cells, rays=rays, probes=[[10,0,0],[-11,0,0]])
fine = out["fine"]
assert len(out["edge_E"]) == 7577 and out["linear_converged"]
assert out["status"] == "within_tolerance" and not out["grid_refinement_verified"]
assert abs(fine["balance_nm2"]) < .001
for key in ("E","Z0H"):
    x, y = np.array(fine["receiver"]["total"][key])
    parity = [1,-1,-1] if key == "E" else [-1,1,1]
    np.testing.assert_allclose(x, y*np.array(parity)[:,None], atol=1e-8)
print(len(out["edge_E"]), fine["scattering_nm2"], fine["absorption_nm2"],
      fine["balance_nm2"], out["max_change"], fine["linear_solves"])

# Independently sum the same angular quadrature returned with the coarse
# field. Off-axis phases and asymmetrical locations exercise all offsets.
small = [dict(ijk=[i-10, (i*i)%5, -i%3], n=[1.15,.03]) for i in range(20)]
model = dict(case, nodes=16, cells=small, rays=rays, direction=[.8,0,.6],
             polarization=[.6,[0,1],-.8])
a = open3d.solve(**model)
b = open3d.solve(**dict(model, cells=[dict(c,ijk=[x+35 for x in c["ijk"]]) for c in small]))
for report in (a,b):
    g = report["coarse"]
    integral = 2*np.pi/16*(weights @ np.array(g["differential_nm2_sr"]).reshape(8,16).sum(axis=1))
    np.testing.assert_allclose(integral, g["scattering_nm2"], rtol=1e-12)
np.testing.assert_allclose(a["fine"]["differential_nm2_sr"], b["fine"]["differential_nm2_sr"],
                           rtol=1e-10, atol=1e-12)
try:
    open3d.solve(**case, cells=[small[0],dict(ijk=[10,0,0], n=1)])
except ValueError:
    pass
else:
    raise AssertionError("expected width limit")
