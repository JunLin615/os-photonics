"""Second derivative, projection crossings and phase chord checks."""
import numpy as np
from os_photonics.guided_thermal_report import assess, example
from os_photonics.guided_feedback import pump_jacobian
from os_photonics.guided_depth_trap import _source
from os_photonics.guided_phase_trap import _projection_gap, _linear_error


def check():
    low, high = np.array([300., 303.]), np.array([320., 317.])
    values = np.array([[299., 320.], [310., 299.], [322., 305.]])
    gap, change = _projection_gap(values, low, high)
    assert gap > 0. and change > 0.
    clipped = np.clip(values, low, high)
    for t in np.linspace(0., 1., 129):
        x = values*(1-t)+t*np.roll(values, -1, axis=0)
        y = clipped*(1-t)+t*np.roll(clipped, -1, axis=0)
        assert abs(np.clip(x, low, high)-y).max() <= gap+1e-12

    coeff = np.array([1., .3-.4j, .08j, .1])
    phase = np.fft.irfft(coeff, n=32, norm="forward")
    mid = np.fft.irfft(coeff, n=64, norm="forward")[1::2]
    assert abs(mid-.5*(phase+np.roll(phase, -1))).max() <= _linear_error(coeff, 32)

    data = example("weighted")
    pump = data["pump"]
    temp = np.linspace(304., 318., 32)
    curvature = _source(pump, temp-1., temp+1., second=True)[3]
    for step in (np.ones(32), np.tile([1., -1.], 16)):
        up = pump_jacobian(**pump, temperature_K=temp+.01*step)[1]
        down = pump_jacobian(**pump, temperature_K=temp-.01*step)[1]
        assert (abs((up-down) @ step/.02) < curvature).all()

    row = assess(**dict(data, peak_W=.12, interpolate=True))
    assert row["status"] == "unique_in_box"
    a, b = row["physical_front_peak_K"]
    assert a < 318.704165 < b


if __name__ == "__main__":
    check()
