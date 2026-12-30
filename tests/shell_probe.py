"""Axis limits and arbitrary interior probes against a separate radial ODE."""
import numpy as np
from os_photonics.vector_shell import solve
from os_photonics.graded_interior import electric

R = 142.08
N = 1.5+.01j
args = dict(radius_nm=R, wavelength_nm=532, core=N, counter=1j, order=10)
grid = dict(radial=14, polar=22, azimuth=45, irradiance_W_m2=1000,
            shell_index=lambda p: N+.001*(2*np.linalg.norm(p, axis=-1)-1))
rng = np.random.default_rng(843)
a = rng.normal(size=(650, 3))
a *= rng.uniform(0, 1, (650, 1))/np.linalg.norm(a, axis=1)[:, None]
p = R*np.vstack([a, [[0, 0, z] for z in (0, 1, -1, .5, -.5, .77, -.77)], [.5, 0, 0]])
for spin in (-1, 1):
    ref = electric(points_nm=p, edge=N+.001, jones=np.array([1, 1j*spin])/np.sqrt(2), **args)
    out = solve(**args, **grid, spin=spin, probes_nm=p)
    error = np.linalg.norm(out["electric"]-ref)/np.linalg.norm(ref)
    print(spin, "relative", error, "peak", abs(out["electric"]-ref).max())
    assert error <= 1e-8
    np.testing.assert_allclose(out["electric"], ref, atol=1e-8, rtol=0)
with np.testing.assert_raises(ValueError):
    solve(**args, **grid, spin=1, probes_nm=[[0, 0, R+.01]])
