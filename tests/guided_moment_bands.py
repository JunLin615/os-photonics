"""Fixed-index deposition checked against two higher depth degrees."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_moment_bands import feedback_bands


def check():
    data = example()
    spec = dict(thermal=dict(data["thermal"], count=3), length_m=1e-4, modes=48, frequency_Hz=1e4,
                edges=[0., .25, 1.], pump=dict(data["pump"], dn_dK=0., dk_dK=0.),
                incident_W=[.03, .06], peak_W=[.005, -.01], radius_K=.1, bath_K=300.,
                steps=100, tolerance_K=1e-10, phases=32, order=6, midpoints=64,
                coating=data["coating"], mechanics=data["mechanics"], samples=64, orders=[1, -1, 2, -2])
    coarse = feedback_bands(**spec, degree=2)
    assert coarse["status"] == "bounded"
    for degree in (4, 8):
        fine = feedback_bands(**spec, degree=degree)
        for key in ("local", "common"):
            delta = abs(coarse[key]["field"]-fine[key]["field"])
            assert np.all(delta <= (coarse[key]["error"]+fine[key]["error"])[:, None, None]+1e-15)
            assert delta.max() > 1e-16
    with np.testing.assert_raises(ValueError):
        feedback_bands(**dict(spec, midpoints=48), degree=2)


if __name__ == "__main__":
    check()
