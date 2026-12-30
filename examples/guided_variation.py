"""Continuous lateral variation for the original 16-strip power series."""
import numpy as np
from os_photonics.guided_strip_tail import strip_variation
from os_photonics.guided_lateral import lateral_cycle
from os_photonics.guided_cycle import example
from guided_feedback import case


def study(ratio):
    spec = case(8, .2)
    spec.pop("incident_W")
    dc = .2/16*(1+.5*np.repeat([1., -1.], 8))
    hz = ratio*1e3**.5/4e-4
    row = lateral_cycle(**spec, incident_W=dc, peak_W=.2*dc, length_m=1e-4,
                        frequency_Hz=hz, modes=256, order=12, phases=64)
    for m, subs, phases in ((256, 16, 128), (1024, 64, 256)):
        r = strip_variation(thermal=spec["thermal"], power_W=row["power_W"], length_m=1e-4,
                            frequency_Hz=hz, modes=m, mean_modes=256, mechanics=example()["mechanics"],
                            phases=phases, subdivisions=subs, bath_K=300.)
        lo, hi = r["max_deviation_K"]
        status = "within" if hi <= .01 else "exceeds" if lo > .01 else "unresolved"
        print(ratio, m, r["interval_K"], r["point_tail_K"], r["space_K"], [lo, hi], status)


if __name__ == "__main__":
    for ratio in (.1, .5):
        study(ratio)
