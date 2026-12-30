"""Synthetic paired drift challenge. #7 8234344370."""
import json
import numpy as np
from os_photonics.ramp_dark import solve
from os_photonics.utilities import guide


def study():
    rng = np.random.Generator(np.random.PCG64(613))
    case = guide("ramp_read")["example"]
    del case["equal_gain"], case["dark_free"]
    case.update(linear_poisson=True)
    for n in (10**4, 10**6, 10**8):
        for i in range(128):
            for label, frame in case["states"][0]["cells"][0].items():
                bg = n*np.array([.7, .5])
                signal = n*np.array([.65*1.1, .35])
                frame["ports"] = rng.poisson(signal+bg*[1.05, .95]).tolist()
                frame["dark"] = dict(id="blocked-"+label, ports=rng.poisson(4*bg).tolist(),
                                     duration_ratio=4)
            for key, gain, drift in (("full", [1.09, 1.11], [.95, 1.05]),
                                     ("stable", [1.09, 1.11], [1, 1]),
                                     ("equal", [1, 1], [.95, 1.05])):
                report = solve(**case, gain_ratio=gain, dark_factor=drift)
                bounds = report["difference_W"]
                yield dict(n=n, i=i, model=key, report=report,
                           missed=None if not bounds else not bounds[0] <= .0003 <= bounds[1],
                           positive=None if not bounds else bounds[0] > 0)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
