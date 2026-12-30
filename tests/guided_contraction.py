"""Direct local variation check and frozen pure heat control."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_cycle import _grid
from os_photonics.guided_depth_floquet import _loss
from os_photonics.guided_contraction import contraction, _variation


def check():
    data = example()
    pump = data["pump"]
    d = _grid(12)[0]
    t = np.full((4, 13), 303.)
    width = np.full_like(t, .05)
    power = np.linspace(.1, .2, 4)
    swing = power*.1
    delta = _variation(pump, d, t, width, power, swing)
    center = _loss(pump, t, d, power)[1]
    rng = np.random.default_rng(615)
    for _ in range(12):
        temp = t+width*rng.choice([-1, 1], t.shape)
        light = power+swing*rng.choice([-1, 1], power.shape)
        change = _loss(pump, temp, d, light)[1]-center
        assert (abs(change) <= delta+1e-14).all()
    spec = dict(pump=pump, thermal=data["thermal"], bath_K=data["bath_K"], incident_W=.2,
                peak_W=.12, frequency_Hz=40000., film_degree=4, support_degree=12, degree=12,
                order=8, phases=32, steps=200, tolerance_K=1e-10, segments=32)
    frozen = contraction(**spec, multiplier=0.)
    np.testing.assert_allclose(frozen["upper_per_s"], -24589.45477775, rtol=1e-7)
    live = contraction(**spec)
    assert max(live["upper_per_s"]) < -1.
    assert contraction(**dict(spec, incident_W=.6, peak_W=.36))["status"] == "unresolved_range"


if __name__ == "__main__":
    check()
