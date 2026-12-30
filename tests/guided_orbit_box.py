"""Fixed optical source control and real separation with a positive guard."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_cycle import depth_cycle
from os_photonics.guided_orbit_box import orbit_box


def check():
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., incident_W=.6,
                peak_W=.36, frequency_Hz=data["frequency_Hz"], degree=12, phases=32, order=8)
    cold = dict(spec, pump=dict(data["pump"], dn_dK=0., dk_dK=0.), incident_W=.2, peak_W=.12)
    true = depth_cycle(**cold, steps=5, tolerance_K=1e-10)
    t = 300.+np.fft.irfft(true["rise_fourier_K"], n=32, axis=0, norm="forward")
    a = orbit_box(**cold, rounds=2, guard_K=1e-6)
    low, high = a["boxes"][0]
    np.testing.assert_array_equal(low, high)
    np.testing.assert_allclose(t, low, rtol=0, atol=1e-10)
    hot = orbit_box(**spec, rounds=8, guard_K=1e-6)
    assert hot["status"] == "excluded" and hot["gap_K"] > .19
    assert orbit_box(**spec, rounds=8, guard_K=.3)["status"] == "unresolved_gap"
    for (l, h), (ll, hh) in zip(hot["boxes"], hot["boxes"][1:]):
        assert (l <= ll).all() and (h >= hh).all()


if __name__ == "__main__":
    check()
