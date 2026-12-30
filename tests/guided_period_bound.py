"""Frozen map and consistency of matrix norm enclosures."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_galerkin import galerkin
from os_photonics.guided_period_bound import period_bound


def check():
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                incident_W=.2, peak_W=.12, frequency_Hz=40000., film_degree=4, support_degree=12,
                degree=12, order=8, phases=32, steps=200, tolerance_K=1e-10)
    cold = period_bound(**spec, segments=16, margin_per_s=40000., multiplier=0.)
    assert cold["error"] == 0.
    np.testing.assert_allclose(cold["upper"], np.exp(-24589.45477775/40000.), rtol=1e-7)
    coarse, fine = [period_bound(**spec, segments=n, margin_per_s=40000.) for n in (32, 137)]
    ref = galerkin(**spec, time_steps=137)
    np.testing.assert_allclose(fine["monodromy"], ref["monodromy"], atol=1e-10)
    assert 0 < fine["error"] < coarse["error"]
    assert np.linalg.norm(coarse["monodromy"]-fine["monodromy"], 2) <= coarse["error"]+fine["error"]
    assert period_bound(**dict(spec, incident_W=.6, peak_W=.36), segments=4,
                        margin_per_s=1.)["status"] == "unresolved_range"


if __name__ == "__main__":
    check()
