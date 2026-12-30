"""Independent phase and weak/strong material checks for interior E."""
import numpy as np
from os_photonics import solve
from os_photonics.graded_interior import electric

R = 142.08
K = 2*np.pi/532
pol = np.array([.6, .8j])
counter = -.3+.4j
u, w = np.polynomial.legendre.leggauss(16)
r = R*np.concatenate([1+u, 3+u])/4
phi = np.arange(25)*2*np.pi/25
X, U, P = np.meshgrid(r, u, phi, indexing="ij")
rho = X*np.sqrt(1-U*U)
points = np.stack([rho*np.cos(P), rho*np.sin(P), X*U], axis=-1).reshape(-1, 3)
weights = (R/4)*(2*np.pi/25)*np.tile(w, 2)[:, None, None]*w[None, :, None]*X**2
args = dict(points_nm=points, radius_nm=R, wavelength_nm=532, counter=counter, jones=pol)
phase = np.exp(1j*K*points[:, 2])
vacuum = electric(**args, core=1, edge=1, order=16)
np.testing.assert_allclose(vacuum, (phase+counter*phase.conj())[:, None]*np.r_[pol, 0],
                           atol=1e-12, rtol=0)

# Integrate polarization current directly for forward and reverse far fields.
core, edge = 1.7+.02j, 1.3+.06j
E = electric(**args, core=core, edge=edge)
eps = (core+(edge-core)*np.maximum(0, 2*X/R-1))**2
current = ((eps-1)*weights).ravel()[:, None]*E[:, :2]
far = -1j*K**3/(4*np.pi)*np.stack([phase.conj(), phase])@current
result = solve(dict(task="radialsphere", wavelength_nm=532, source="synthetic",
                    layers=[dict(outer_nm=R/2, n=[1.7, .02]),
                            dict(outer_nm=R, n=[1.7, .02], outer_n=[1.3, .06])],
                    steps=256, max_order=12, force_irradiance_W_m2=1000,
                    counter=dict(amplitude=[counter.real, counter.imag])))["result"]
rows = result["standing"]["angular"]
target = np.array([complex(*rows[i]["S1"]) for i in (0, -1)])
np.testing.assert_allclose(far, target[:, None]*pol, atol=1e-8, rtol=0)
