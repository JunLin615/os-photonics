"""Necessary ranges at discrete phases and depth nodes."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_temperature_range import screened_cycle
from os_photonics.guided_orbit_box import fixed_point


def compare(power, ratio, fraction, rounds=20):
    data = example()
    for degree, phases, order in ((12, 32, 8), (20, 64, 16)):
        spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                    frequency_Hz=float(ratio*np.sqrt(1000)/4e-4), incident_W=power,
                    peak_W=power*fraction, degree=degree, phases=phases, order=order)
        orbit = screened_cycle(**spec, tolerance_K=1e-10, steps=200, segments=256, guard_K=1e-7)
        row = fixed_point(**spec, rounds=rounds, guard_K=1e-6, expansion_K=1e-5, inclusion_K=1e-8,
                          max_ratio=.99, segments=256, range_guard_K=1e-7)
        center = row.pop("center_K", None)
        radius = row.pop("radius_K", None)
        print(power, ratio, fraction, rounds, degree, orbit["status"], row, flush=True)
        if orbit["status"] == "computed" and center is not None:
            t = spec["bath_K"]+np.fft.irfft(orbit["rise_fourier_K"], n=phases, axis=0, norm="forward")
            print("slack K", (radius-abs(center-t)).min())


if __name__ == "__main__":
    for fraction in (.2, .3, .4, .5, .6, .45):
        compare(.6, 1.75, fraction)
    compare(.2, 1.75, .6)
    for ratio in (.1, .5):
        compare(.6, ratio, .6)
    compare(.2, 1.75, .6, 12)
