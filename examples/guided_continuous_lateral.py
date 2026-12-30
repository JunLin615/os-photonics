"""A posteriori full-x local feedback test around stripwise constant temperatures."""
import numpy as np
from os_photonics.guided_lateral import lateral_cycle
from os_photonics.guided_strip_tail import lateral_bound
from os_photonics.guided_cycle import example
from guided_feedback import case


def study(ratio, integral=False):
    spec = case(8, .2)
    dc = .2/16*(1+.5*np.repeat([1., -1.], 8))
    spec.update(incident_W=dc, peak_W=.2*dc, length_m=1e-4, frequency_Hz=ratio*1e3**.5/4e-4)
    check = {k: v for k, v in spec.items() if k not in ("steps", "tolerance_K")}
    row = lateral_cycle(**spec, modes=256, order=12, phases=64)
    for radius in (.75, 1., 1.5):
        result = lateral_bound(**check, modes=256, power_W=row["power_W"], mechanics=example()["mechanics"],
                               phases=512, radius_K=radius, pump_strip=.1,
                               integral=integral, continuous=dict(modes=1024, subdivisions=64, phases=256))
        print(ratio, radius, result)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--integral", action="store_true")
    args = parser.parse_args()
    for ratio in (.1, .5):
        study(ratio, args.integral)
