"""Local coherent heat, a spherical section and a degenerate uniform kernel."""
import numpy as np
from os_photonics.equal_heat import extremes
from os_photonics.shell_pair import response

local = dict(points_nm=[[0, 0, 1], [0, 0, -1]],
             fraction=np.array([[[.2, .1j], [-.1j, .1]], [[.2, -.1j], [.1j, .1]]]))
out = extremes(local_heat=local, kernel=lambda p: p[:, 2])
np.testing.assert_allclose(out["interval"], [-.2, .2])
for v, endpoint in zip(out["states"].T, out["interval"]):
    np.testing.assert_allclose(v.conj()@out["absorption"]@v, .3)
    np.testing.assert_allclose(v.conj()@out["observable"]@v, endpoint)
flat = extremes(local_heat=local, kernel=lambda p: np.ones(len(p)))
np.testing.assert_allclose(flat["interval"], [.3, .3])
local["fraction"][:, 1, 1] = .2
unconstrained = extremes(local_heat=local, kernel=lambda p: p[:, 2])
np.testing.assert_allclose(unconstrained["interval"], [-.2, .2])
local["fraction"][0, 0, 0] = -.1
with np.testing.assert_raises(ValueError):
    extremes(local_heat=local, kernel=lambda p: p[:, 2])

beam = dict(wavelength_nm=532, power_W=.001, na=.8, basis="radial",
            charge=1, focus_nm=[15,-5,28], radial=9, azimuth=25)
particle = dict(radius_nm=109, core=1.5+.02j, shell_index=lambda p: 1.5+.02j+.003*p[..., 1],
                order=7, radial=9, polar=14, azimuth=29)
row = response(beam=beam, particle=particle, polar=13, azimuth=31, local_heat=True)
np.testing.assert_allclose(row["local_heat"]["fraction"].sum(axis=0), row["absorption"],
                           rtol=1e-12, atol=1e-15)
