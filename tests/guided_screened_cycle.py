"""Keep the original refusal and distinguish the next out-of-range update."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_cycle import depth_cycle
from os_photonics.guided_temperature_range import screened_cycle


def check():
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., incident_W=.6,
                frequency_Hz=data["frequency_Hz"], degree=12, phases=32, order=8,
                steps=200, tolerance_K=1e-10)
    rule = dict(segments=256, guard_K=1e-7)
    old = depth_cycle(**spec, peak_W=.36)
    new = screened_cycle(**spec, peak_W=.36, **rule)
    assert old["status"] == new["status"] == "unresolved_range"
    assert old["iterations"] == 4 and new["iterations"] == 5
    assert new["sampled_violation"] and new["extrema"]["maximum_K"][0] > 320.33
    conservative = screened_cycle(**spec, peak_W=.36, segments=256, guard_K=.05)
    assert conservative["iterations"] == 4 and not conservative["sampled_violation"]
    original = depth_cycle(**spec, peak_W=.12)
    accepted = screened_cycle(**spec, peak_W=.12, **rule)
    np.testing.assert_array_equal(original["rise_fourier_K"], accepted["rise_fourier_K"])
    held = screened_cycle(**spec, peak_W=.27, **rule)
    assert held["status"] == "computed" and held["extrema"]["maximum_K"][1] < 319.831


if __name__ == "__main__":
    check()
