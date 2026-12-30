"""Paired independent standards for a shared color mode. #7 8235633945."""
import json
import numpy as np
from ramp_color import case
from os_photonics.ramp_dark import solve


def exposures():
    rng, ref = [np.random.Generator(np.random.PCG64(i)) for i in (1313, 1314)]
    for n in (10**6, 10**8, 10**10):
        for sign in (-1, 1):
            for i in range(32):
                args = case(n, sign, rng)
                args["gain_ratio"] = [.98, 1.02]
                standards = []
                for j, s in enumerate((.12, -.12)):
                    bg = n*np.array([.02, .03])
                    light = n*np.array([.5*(1+sign*s), .5])
                    standards.append(dict(id=f"ref{j}", gain_coefficient=s,
                                          ports=ref.poisson(light+bg).tolist(),
                                          dark=dict(id=f"dark{j}", ports=ref.poisson(4*bg).tolist(),
                                                    duration_ratio=4)))
                yield n, sign, i, args, standards


def study():
    for n, sign, i, args, standards in exposures():
        for width in (0., .0005, .002):
            for swap in (False, True):
                refs = [dict(row, plus_share=[.5-width, .5+width],
                             gain_coefficient=row["gain_coefficient"]*(-1 if swap else 1))
                        for row in standards]
                for panels in (1, 16):
                    r = solve(**args, references=refs, panels=panels)
                    b = r["difference_W"]
                    yield dict(n=n, sign=sign, i=i, panels=panels, swap=swap, width=width,
                               report=r, covers=bool(b and b[0] <= 2e-6 <= b[1]),
                               positive=bool(b and b[0] > 0), negative=bool(b and b[1] < 0))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
