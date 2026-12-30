"""Independent interior solution and conservative trilinear heat checks."""
import numpy as np
from os_photonics.vector_shell import solve
from os_photonics.shell_heat import point_heat, deposit
from os_photonics.graded_interior import electric

R = 142.08
N = 1.5+.01j
out = solve(radius_nm=R, wavelength_nm=532, core=N, counter=1j, spin=1, samples=True,
            shell_index=lambda p: N+.001*(2*np.linalg.norm(p, axis=-1)-1),
            irradiance_W_m2=1000, order=10, radial=14, polar=22, azimuth=45)
s = out["samples"]
exact = electric(points_nm=s["points_nm"], wavelength_nm=532, radius_nm=R, core=N,
                 edge=N+.001, jones=np.array([1, 1j])/np.sqrt(2), counter=1j, order=10)
w = s["weights_nm3"]
np.testing.assert_allclose(w.sum(), 4*np.pi*R**3/3, rtol=1e-13)
error = np.sqrt((w@np.sum(abs(exact-s["electric"])**2, axis=1))/(w@np.sum(abs(exact)**2, axis=1)))
print("relative weighted electric field", error)
assert error <= 1e-8
heat = point_heat(out, source="synthetic")
assert abs(heat["total_W"]-out["heat_W"]) <= 1e-22
with np.testing.assert_raises(ValueError):
    point_heat(out, source="synthetic", axes_bench=-np.eye(3))
args = dict(origin_m=[0]*3, spacing_m=[1, 2, 3], shape=[2]*3, power_W=[2, 1])
grid = deposit(**args, points_m=[[1, 2, 3], [1.5, 1, 4.5]])
expected = np.full(8, .25)
expected[5] += 1
np.testing.assert_allclose(np.array(grid["generation_W_m3"])*6, expected)
with np.testing.assert_raises(ValueError):
    deposit(**args, points_m=[[0, 2, 3], [1, 2, 3]])
