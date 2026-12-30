"""Independent Cartesian network and top response comparison. #7 8236818730."""
from itertools import product
import json
import numpy as np
from os_physics import solve
from os_photonics.cooling_cells import deposit
from os_photonics.top_moment import response
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    length, k = case["length_m"], case["conductivity_W_mK"]
    base = dict(length_m=length, conductivity_W_mK=k)
    held = [[.327e-6, .453e-6, .389e-6], [.691e-6, .582e-6, .614e-6]]
    for hold, n, method in product((False, True), (8, 12, 16), ("linear", "cubic")):
        source = dict(points_m=held if hold else case["points_m"], power_W=case["power_W"])
        boxes = deposit(**source, length_m=length, cells=n, method=method)
        points, power = boxes["points_m"], boxes["power_W"]
        h = length/n
        loads = np.zeros((n, n, n))
        np.add.at(loads, tuple(np.floor(points.T/h).astype(int)), power)
        grid = dict(shape=[n]*3, spacing_m=[h]*3, frame="bench", k_W_mK=k,
                    faces={"z-": {"temperature_K": 300.}})
        out = solve(dict(kind="thermal", grid=grid, power_W=(1e8*loads).ravel(order="F").tolist()))
        balance = sum(out["environment_W"])/1e8-sum(source["power_W"])
        top = (np.reshape(out["temperature_K"], (n, n, n), order="F")[:, :, -1]-300)/1e8
        phase = np.pi*(np.arange(n)+.5)/n
        for mode in ((0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (2, 2)):
            actual = float(np.cos(mode[0]*phase)@top@np.cos(mode[1]*phase)/n**2)
            exact = response(**base, mode=mode, **source)
            discrete = response(**base, mode=mode, cells=n, points_m=points, power_W=power)
            yield dict(held=hold, n=n, method=method, mode=mode, balance_W=balance,
                       physics_K=actual, continuous_K=exact, discrete_K=discrete,
                       agree=abs(actual-discrete) <= 1e-16, within=abs(actual-exact) <= 1e-12)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
