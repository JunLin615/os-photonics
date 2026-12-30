"""Simultaneous reference photons for the alternating gain controls. #7 8237484339."""
from fractions import Fraction as F
from itertools import product
import json
import numpy as np
from pupil_moment_counts import calibration, capture, check, ctx
from os_photonics.gain_guard import solve


def study():
    with ctx.workprec(112):
        model = calibration()
    for dose, order in product((10**10, 10**12), ([0,1,2,3,4,5,6,7], [0,4,1,5,2,6,3,7])):
        times = {"m"+str(i): j for j, i in enumerate(order)}
        case = capture(model, dose, 1000)
        rng = np.random.default_rng(1702)
        gain = {k: 1.001 if t%2 else .999 for k, t in times.items()}
        for row, m in zip(case["frames"], model["moments"]):
            row["T"] = int(rng.poisson(dose*gain[row["id"]]*(1+float(F(m)))/2+300))
        for count, radius, stride in product((10**8, 10**10, 10**12), (0, .0001), (1, 2)):
            rng = np.random.default_rng(1703)
            refs = []
            for key, t in times.items():
                a, b, c, d = map(int, rng.poisson([count*gain[key]/2+300, count/2+500, 3000, 5000]))
                if t%stride == 0:
                    refs.append(dict(frame_id=key, id="ref"+key, T=a, C=b,
                                     plus_share=[.5-radius, .5+radius],
                                     dark=dict(id="off"+key, T=c, C=d, duration_ratio=10)))
            for rate in (0, .002):
                row = solve(measurement=dict(case, outward=True, times_s=times,
                                             gain_rate_per_s=rate), standards=refs,
                            simultaneous_gain=True, independent_standards=True)
                if rate:
                    check(row)
                lo, hi = row.get("power_W", [None, None])
                covered = all(a <= float(F(m)) <= b for (a,b),m in
                              zip(row["observed"], model["moments"])) if lo is not None else False
                yield dict(dose=dose, order=order, count=count, radius=radius, stride=stride,
                           rate=rate, status=row["status"], power_W=[lo, hi], covered=covered,
                           within=lo is not None and lo > 0 and hi-lo < 1e-4)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
