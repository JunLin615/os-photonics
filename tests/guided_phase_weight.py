"""Continuous weight tests using a direct product and unweighted peak check."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_phase_trap import phase_trap
from os_photonics.guided_phase_weight import _drive, weighted_trap


def check():
    for w in (np.ones(1), np.array([1., .3j, -.1+.03j])):
        theta = np.arange(128)*2*np.pi/128
        expected = np.fft.irfft(w, n=128, norm="forward")*(.6+.36*np.cos(theta))
        got = np.fft.irfft(_drive(.6, .36, w), n=128, norm="forward")
        np.testing.assert_allclose(got, expected, rtol=0., atol=1e-15)

    data = example()
    case = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300.,
                incident_W=.6, peak_W=.36, frequency_Hz=data["frequency_Hz"],
                segments=64, rounds=24, guard_K=1e-5, expansion_K=.01,
                samples=64, order=12, cells=512, phases=256)
    original = phase_trap(**case)
    flat = weighted_trap(**case, iterations=0)
    assert flat["weight_bounds"] == [1., 1.]
    assert 0 <= flat["ratio"]-original["ratio"] <= .005
    assert flat["status"] == original["status"] == "excluded"
    held = weighted_trap(**dict(case, peak_W=.12), iterations=6)
    assert held["status"] == "unique_in_box"
    assert held["front_peak_K"][0] < 318.704165 < held["front_peak_K"][1]
    with np.testing.assert_raises(ValueError):
        weighted_trap(**case, iterations=128)

    joint = weighted_trap(**case, iterations=60, phase_residual=True)
    assert joint["status"] == "excluded"
    assert joint["weighted_radius_K"] < joint["weighted_residual_K"]/(1-joint["ratio"])
    assert joint["front_peak_K"][0] > 320.
    with np.testing.assert_raises(ValueError):
        weighted_trap(**case, iterations=6, phase_residual="true")


if __name__ == "__main__":
    check()
