"""Mixed extrema and the unchanged rejection of the fourth iterate."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_cycle import depth_cycle
from os_photonics.guided_temperature_range import extrema


def check():
    angles = np.arange(13)*np.pi/12
    rise = np.zeros((6, 13), complex)
    rise[0] = 4.
    rise[5] = .5*np.cos(3*angles)*np.exp(.331j)
    row = extrema(rise_fourier_K=rise, bath_K=300., segments=128)
    lo, hi = row["minimum_K"]
    assert lo <= 303. <= hi
    lo, hi = row["maximum_K"]
    assert lo <= 305. <= hi
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., incident_W=.6,
                peak_W=.36, frequency_Hz=data["frequency_Hz"], degree=12, phases=32,
                order=8, steps=200, tolerance_K=1e-10)
    r = depth_cycle(**spec)
    assert r["status"] == "unresolved_range" and r["iterations"] == 4
    assert r["temperature_interval_K"][1] > 320.
    rejected = extrema(rise_fourier_K=r["rejected_rise_fourier_K"], bath_K=300., segments=256)
    assert 319.975 < rejected["maximum_K"][0] < rejected["maximum_K"][1] < 319.976


if __name__ == "__main__":
    check()
