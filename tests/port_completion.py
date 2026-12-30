"""Scalar exact interpolation and failure diagnostics."""
import numpy as np
from os_photonics.port_completion import check, radial

args = dict(incident=[[1, 1j]], outgoing=[[0, 2j]], input_radius=[0, .5], output_radius=[0, .5])
case = radial(**args, fraction=1)
spec = dict(frequency_Hz=[1., 3.], slope_per_Hz=.5, tolerance=1e-14)
assert check(**case, **spec)["status"] == "witness"
assert check(**case, **dict(spec, slope_per_Hz=.49))["status"] == "unresolved"
assert check(**radial(**args, fraction=0), **spec)["status"] == "unresolved"
with np.testing.assert_raises(ValueError):
    check(**case, **dict(spec, frequency_Hz=[1., 1.]))
with np.testing.assert_raises(ValueError):
    radial(**args, fraction=1.01)
