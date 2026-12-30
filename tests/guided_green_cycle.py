"""Trace limits, mean-power counterexample and subdivision checks."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_green_cycle import _shifted, green_cycle


def check():
    data = example()
    assert _shifted(100., 1e-6, 0.) == 100.
    np.testing.assert_allclose(_shifted(100., 1e-6, 1e4), 100*np.tanh(1.))
    spec = dict(pump=data["pump"], thermal=data["thermal"], interval_K=[300., 320.],
                segments=64, incident_W=.6, divisions=128)
    steady = green_cycle(**spec, peak_W=0.)
    coarse = green_cycle(**spec, peak_W=.36)
    fine = green_cycle(**dict(spec, divisions=2048), peak_W=.36)
    assert steady["maximum_per_s"] < -1. and coarse["average_per_s"] > 1.
    assert fine["average_per_s"] < -1. and fine["maximum_per_s"] > 1.
    np.testing.assert_allclose(coarse["upper_per_s"], fine["upper_per_s"].reshape(128, 16).max(axis=1))
    assert green_cycle(**dict(spec, incident_W=10.), peak_W=1.)["status"] == "unresolved_shift"


if __name__ == "__main__":
    check()
