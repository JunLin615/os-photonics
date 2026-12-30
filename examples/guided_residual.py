"""Synthetic local feedback bounds around a finite periodic source."""
import numpy as np
from os_photonics.guided_periodic import periodic
from os_photonics.guided_residual import feedback_bound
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
                for n in (128, 1024):
                    r = feedback_bound(thermal=spec["thermal"], power_W=result["power_W"],
                                       frequency_Hz=hz, bath_K=300., pump=spec["pump"],
                                       incident_W=power, peak_W=power*amplitude,
                                       subdivisions=4, phases=n, radius_K=.01)
                    print(n, r["status"], r.get("gain"), r.get("residual_K"), r.get("error_K"))


if __name__ == "__main__":
    study()
