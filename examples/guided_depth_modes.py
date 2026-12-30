"""Numerical argument changes and bracketed thermal rates."""
import numpy as np
from scipy.optimize import brentq
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_modes import depth_modes
from os_photonics.guided_free_heat import free_heat


def winding(fun, center, radius, count):
    samples = center+radius*np.exp(2j*np.pi*np.arange(count)/count)
    values = fun(samples)
    if np.any(values == 0):
        return None, None
    unit = values/abs(values)
    angles = np.angle(np.roll(unit, -1)*unit.conj())
    turns = angles.sum()/(2*np.pi)
    maximum = max(abs(angles))
    valid = maximum <= np.pi/2 and abs(turns-round(turns)) <= 1e-8
    return round(turns) if valid else None, maximum


def compare(power, multiplier):
    data = example()
    settings = dict(pump=data["pump"], thermal=data["thermal"], incident_W=power,
                    bath_K=data["bath_K"], multiplier=multiplier)
    fv = free_heat(**dict(settings, thermal=dict(data["thermal"], count=32)),
                   support_cells=256, tolerance_K=1e-10, steps=200)
    print("W multiplier FV", power, multiplier, fv["status"], fv.get("dominant_per_s"))
    previous = None
    for steps, count in ((64, 128), (128, 256)):
        result = depth_modes(**settings, nodes=33, tolerance=1e-9, max_nodes=2049, steps=steps)
        if result["status"] != "computed":
            print(result)
            previous = None
            continue
        fun = result["determinant"]
        turns = [winding(fun, c, r, count) for c, r in ((0., 1e5), (1e6, 1e6))]
        grid = np.linspace(-1e5, 2e6, 211)
        y = fun(grid).real
        roots = [brentq(lambda x: float(fun(x).real), grid[i], grid[i+1])
                 for i in np.flatnonzero(y[:-1]*y[1:] < 0)]
        roots = sorted(roots+list(grid[y == 0]))
        print("steps count turns/max-angle roots", steps, count, turns, roots)
        indices = [j for j, _ in turns]
        if previous:
            stable = [a == b and a is not None for a, b in zip(indices, previous[0])]
            print("repeat", stable)
            if len(roots) == len(previous[1]) == 1 and abs(roots[0]) > 1:
                rate = roots[0]
                diff = abs(previous[1][0]/rate-1)
                print("refinement", diff, diff <= 1e-4, "growth" if rate > 0 else "decay")
                if fv["status"] == "computed":
                    error = abs(fv["dominant_per_s"]/rate-1)
                    print("finite-volume error", error, error <= .01)
        previous = indices, roots
        if power == .2 and multiplier == 1 and steps == 128:
            print("additional right disk", [winding(fun, 1e6, 1e6, n) for n in (512, 1024)])


if __name__ == "__main__":
    for power in (.04, .2):
        for multiplier in (1., 0., 40.):
            compare(power, multiplier)
