"""Compare forward flux shooting with direct dissipation collocation."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_flux_shoot import flux_shoot
from os_photonics.guided_depth_harmonic import depth_harmonic


def compare(power, ratio, frozen):
    data = example()
    args = dict(pump=data["pump"], thermal=data["thermal"], incident_W=power, bath_K=data["bath_K"],
                frequency_Hz=float(ratio*np.sqrt(1000)/4e-4), peak_W=.01*power, frozen=frozen)
    rows = [flux_shoot(**args, steps=n, steady_steps=512, steady_limit=1e-11, residual_limit=1e-10, condition_limit=1e12)
            for n in (128, 256)]
    rows.append(depth_harmonic(**args, nodes=33, tolerance=1e-9, max_nodes=2049))
    print(power, ratio, frozen, rows)
    if all(v["status"] == "computed" for v in rows):
        a, b, c = np.array([[v[k] for k in ("top_K", "absorbed_W", "support_W")] for v in rows])
        for name, error in (("grid", abs(a-b)), ("cross", abs(b-c))):
            print(name, error, error <= [1e-7, 1e-9, 1e-9])


if __name__ == "__main__":
    for frozen in (False, True):
        for power in (.04, .2):
            for ratio in (0., .1, .5, 1.75):
                compare(power, ratio, frozen)
