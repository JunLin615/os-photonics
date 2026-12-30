"""Product enclosure checks on arbitrary matrices and frozen heat."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_period_bound import _compose, period_bound


def check():
    rng = np.random.default_rng(615)
    for dim in (1, 3):
        for length in (1, 4, 9):
            blocks = rng.normal(size=(length, dim, dim))
            radii = rng.uniform(.001, .1, length)
            center, bound = _compose(blocks, radii)
            for _ in range(20):
                exact = np.eye(dim)
                for a, radius in zip(blocks, radii):
                    perturbation = rng.normal(size=a.shape)
                    exact = (a+radius*perturbation/np.linalg.norm(perturbation, 2)) @ exact
                assert np.linalg.norm(exact-center, 2) <= bound*(1+1e-11)
    data = example()
    settings = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                    incident_W=.2, peak_W=.12, frequency_Hz=40000., film_degree=4, support_degree=12,
                    degree=12, order=8, phases=32, steps=200, tolerance_K=1e-10, segments=64,
                    margin_per_s=40000., multiplier=0.)
    one, four = [period_bound(**settings, blocks=k) for k in (1, 4)]
    assert one["error"] == four["error"] == 0.
    np.testing.assert_allclose(one["monodromy"], four["monodromy"], atol=1e-12)


if __name__ == "__main__":
    check()
