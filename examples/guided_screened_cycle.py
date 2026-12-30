"""Curvature-screened periodic temperature iteration and grid checks."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_temperature_range import screened_cycle


def compare(power, ratio, fraction):
    print("W ratio fraction", power, ratio, fraction)
    data = example()
    values = []
    for degree, phases, order in ((12, 32, 8), (20, 64, 16)):
        row = screened_cycle(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                             frequency_Hz=float(ratio*np.sqrt(1000)/4e-4), incident_W=power,
                             peak_W=power*fraction, tolerance_K=1e-10, steps=200, degree=degree,
                             phases=phases, order=order, segments=256, guard_K=1e-7)
        print(degree, row["status"], row.get("iterations"), row.get("sampled_violation"),
              row.get("extrema", {}).get("maximum_K"), row.get("residual_K"))
        if row["status"] == "computed":
            values.append(np.array([row[k][:3] for k in ("top_K", "absorbed_W", "support_W")]))
    if len(values) == 2:
        change = abs(values[0]-values[1])
        print("K W W", values[-1], "difference", change, "pass", change <= np.array([1e-7, 1e-9, 1e-9])[:, None])


if __name__ == "__main__":
    for fraction in (.2, .3, .4, .5, .6, .45):
        compare(.6, 1.75, fraction)
    compare(.2, 1.75, .6)
    for ratio in (.1, .5):
        compare(.6, ratio, .6)
