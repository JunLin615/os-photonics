"""Independent drive extrema, a perturbed orbit and invalid input checks."""
from itertools import product
import numpy as np
from os_photonics.guided_thermal_report import assess, example
from os_photonics.guided_temperature_range import screened_cycle


def check():
    case = dict(example("weighted"), peak_W=.12, drive_errors_W=[.001, .001, .001])
    result = assess(**case)
    assert result["status"] == "unique_in_box"
    theta = np.arange(2048)*2*np.pi/2048
    basis = np.array([np.ones_like(theta), np.cos(theta), np.sin(theta)])
    errors = np.array(list(product(*[(-e, e) for e in case["drive_errors_W"]])))
    np.testing.assert_allclose(abs(errors @ basis).max(), result["power_error_W"], rtol=1e-13, atol=0.)
    # Move the phase origin to the peak for an independent Chebyshev solve.
    control = screened_cycle(pump=case["pump"], thermal=case["thermal"], bath_K=case["bath_K"],
                             incident_W=.601, peak_W=float(np.hypot(.121, .001)),
                             frequency_Hz=case["frequency_Hz"], degree=20, order=16, phases=64,
                             steps=200, tolerance_K=1e-10, segments=256, guard_K=1e-7)
    assert control["status"] == "computed"
    peak = 300.+max(np.fft.irfft(control["rise_fourier_K"][:, 0], n=8192, norm="forward"))
    low, high = result["physical_front_peak_K"]
    assert low < peak < high
    aligned = assess(**dict(case, align_peak=True))
    new_low, new_high = aligned["physical_front_peak_K"]
    assert low < new_low < peak < new_high < high
    expected = np.hypot(errors[:, 1]+case["peak_W"], errors[:, 2])
    np.testing.assert_allclose(abs(expected-case["peak_W"]).max(), aligned["amplitude_error_W"], rtol=1e-12)
    # Pure quadrature error has a quadratic effect on sinusoidal amplitude.
    held = assess(**dict(case, align_peak=True, peak_W=.27, drive_errors_W=[0., 0., .005]))
    amplitude = np.hypot(.27, .005)
    phase = np.arctan2(.005, .27)
    np.testing.assert_allclose(amplitude*np.cos(theta-phase), .27*np.cos(theta)+.005*np.sin(theta),
                               rtol=0., atol=5e-16)
    assert 0 < held["amplitude_error_W"] < .000047
    assert held["status"] == "unresolved_overlap"
    with np.testing.assert_raises(ValueError):
        assess(**dict(example("weighted"), align_peak=True))
    for invalid in ([.5, 0., 0.], [.01, -.001, 0.], [.001], [True, 0., 0.]):
        with np.testing.assert_raises(ValueError):
            assess(**dict(case, drive_errors_W=invalid))


if __name__ == "__main__":
    check()
