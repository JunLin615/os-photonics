"""Transmission phase, direct contrast limit and coherent cancellation."""
import numpy as np
from os_photonics.shell_pair import response, pair_waves
from os_photonics.shell_ports import collect

beam = dict(wavelength_nm=532, power_W=.001, na=.8, basis="azimuthal",
            charge=0, focus_nm=[15,-5,28], radial=10, azimuth=25)
particle = dict(radius_nm=80, core=1., shell_index=lambda p: np.ones(p.shape[:2]),
                order=8, radial=10, polar=16, azimuth=33)
params = dict(beam=beam, particle=particle, polar=14, azimuth=35)
empty = response(**params)
np.testing.assert_allclose(empty["S"], [[0, 1], [1, 0]], atol=1e-13, rtol=0)
np.testing.assert_array_equal(empty["absorption"], 0)
assert np.linalg.norm(empty["uncollected"]) < 1e-25
particle.update(core=1.6+.02j, shell_index=lambda p: 1.6+.02j+.003*p[..., 1])
row = response(**params)
ports = collect(**params, charges=[0])
for i, side in enumerate(("reverse", "forward")):
    np.testing.assert_allclose(row["S"][i, 0], ports[side]["amplitudes"]["azimuthal", 0], atol=1e-13)
assert row["balance"] < 1e-9 and row["reciprocity"] < 1e-9
with np.testing.assert_raises(ValueError):
    pair_waves(beam, [1, 1])
