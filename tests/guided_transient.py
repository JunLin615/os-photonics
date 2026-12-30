"""Passive decay and a growing singular direction on a decaying cycle."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_transient import transient
from os_photonics.guided_galerkin import galerkin


def check():
    data = example()
    hz = float(.5*np.sqrt(1000)/4e-4)
    settings = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                    incident_W=.2, peak_W=.12, frequency_Hz=hz, film_degree=4, support_degree=12,
                    degree=12, order=8, phases=32, steps=200, tolerance_K=1e-10, time_steps=64)
    cold = transient(**settings, divisions=4, multiplier=0.)
    rates = -24589.45477775
    np.testing.assert_allclose(cold["log_norm_per_s"], rates, rtol=1e-7)
    expected = np.exp(rates*np.arange(1, 5)/(4*hz))
    np.testing.assert_allclose(cold["gains"], np.tile(expected, (4, 1)), rtol=1e-7)
    hot = transient(**settings, divisions=4, multiplier=6.4356953045)
    assert hot["peak"] > 1.0001 and hot["radius"] < .9999
    row = galerkin(**settings, multiplier=6.4356953045)
    np.testing.assert_allclose(abs(row["leading"]), hot["radius"], rtol=1e-8)
    np.testing.assert_allclose(np.linalg.norm(row["monodromy"], 2), hot["gains"][0, -1], rtol=1e-8)


if __name__ == "__main__":
    check()
