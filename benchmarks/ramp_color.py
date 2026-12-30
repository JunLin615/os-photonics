"""Common effective spectral gain, paired dark frames. #7 8235609427."""
import json
import numpy as np
from os_photonics.ramp_dark import solve


def case(n, sign, rng):
    states, slopes = [], {}
    for edge, p, s in ((500, .65, .12), (600, .351, -.12)):
        cell = {}
        for label in ("falling", "rising"):
            name = label+str(edge)
            bg = n*np.array([.02, .03])
            light = n*np.array([p*(1+sign*s), 1-p])
            cell[label] = dict(id=name, ports=rng.poisson(light+bg).tolist(),
                               dark=dict(id="off-"+name, ports=rng.poisson(4*bg).tolist(),
                                         duration_ratio=4))
            slopes[name] = s
        states.append(dict(edges_nm=[edge, edge+2], knots_nm=[edge, edge+1, edge+2],
                           density_W_nm=[0, .001, 0], curvature_per_nm2=0, cells=[cell]))
    return dict(source="synthetic two-color gain", kind="synthetic", states=states, risk=.01,
                bias_modes=[], independent=True, stationary=True, unsaturated=True,
                linear_poisson=True, gain_ratio=[1, 1], gain_mode=slopes, dark_factor=[1, 1])


def study():
    rng = np.random.Generator(np.random.PCG64(1313))
    for n in (10**6, 10**8, 10**10):
        for sign in (-1, 1):
            for i in range(32):
                args = case(n, sign, rng)
                for panels in (0, 1, 16, 128):
                    report = solve(**args, panels=panels) if panels else solve(**dict(args, gain_mode=None))
                    bounds = report["difference_W"]
                    yield dict(n=n, sign=sign, i=i, panels=panels, report=report,
                               covers=bool(bounds and bounds[0] <= 2e-6 <= bounds[1]),
                               positive=bool(bounds and bounds[0] > 0),
                               negative=bool(bounds and bounds[1] < 0))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
