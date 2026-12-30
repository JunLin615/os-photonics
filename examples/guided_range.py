"""Synthetic continuous range check for the finite periodic source."""
import numpy as np
from os_photonics.guided_periodic import periodic
from os_photonics.guided_range import film_range
from guided_feedback import DATA, case, MECH


def study():
    probe = dict(DATA["coating"], valid_K=[300., 320.],
                 layers=[dict(DATA["coating"]["layers"][0], expansion_per_K=0.)])
    for power in (.2, .6):
        for amplitude in (.01, .2, .6):
            for ratio in (.1, 1.75):
                hz = ratio*float(np.sqrt(1e3))/4e-4
                spec = case(8, power)
                result = periodic(**spec, **MECH, frequency_Hz=hz, peak_W=power*amplitude,
                                  order=12, phases=64, coating=probe)
                print(power, amplitude, ratio, result["status"])
                if result["status"] != "computed":
                    continue
                for n in (1, 4):
                    r = film_range(thermal=spec["thermal"], power_W=result["power_W"],
                                   frequency_Hz=hz, bath_K=300., valid_K=probe["valid_K"],
                                   subdivisions=n, phases=64*n)
                    np.testing.assert_allclose(result["surface_rise_K"], r["rise_K"][:, 0],
                                               atol=1e-11, rtol=0.)
                    margin = r["depth_margin_K"]+r["phase_margin_K"]
                    print(n, r["interval_K"], r["status"], margin, margin <= .01)


if __name__ == "__main__":
    study()
