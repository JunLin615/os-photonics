"""No-contrast coherent projection and finite-shell far-field recovery."""
import numpy as np
from os_photonics.shell_ports import collect, far_field

beam = dict(wavelength_nm=532, power_W=.001, na=.75, basis="azimuthal", charge=-2,
            focus_nm=[15, 8, -21], radial=10, azimuth=27)
particle = dict(radius_nm=90, core=1., shell_index=lambda p: np.ones(p.shape[:2]),
                order=8, radial=10, polar=16, azimuth=33)
args = dict(beam=beam, particle=particle, charges=range(-3, 4), polar=16, azimuth=35)
result = collect(**args)
for side in ("forward", "reverse"):
    for mode, amplitude in result[side]["amplitudes"].items():
        expected = float(side == "forward" and mode == ("azimuthal", -2))
        np.testing.assert_allclose(amplitude, expected, rtol=0, atol=1e-12)
assert abs(result["balance_W"]) < 1e-17
particle.update(core=1.46+.01j, shell_index=lambda p: 1.46+.01j+.004*p[..., 0])
out = collect(**args)["solution"]
theta = np.arccos(np.polynomial.legendre.leggauss(16)[0])[:, None]
a = 2*np.pi*np.arange(33)/33
np.testing.assert_allclose(far_field(out["radiation"], theta, a), out["far_nm"],
                           rtol=1e-11, atol=1e-12)
with np.testing.assert_raises(ValueError):
    collect(**dict(args, charges=[1, 1]))
