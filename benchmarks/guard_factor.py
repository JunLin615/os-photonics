"""Bound uncertainty in transferring concurrent pilot gains. #7 8237577324."""
from fractions import Fraction as F
import json
from guard_design import trials, solve


def study():
    for meta, case, refs in trials():
        previous = None
        for ppm in (0, 10, 100, 1000):
            factor = [1-ppm*1e-6, 1+ppm*1e-6]
            pilots = [dict(ref, gain_factor=factor) for ref in refs]
            row = solve(measurement=case, standards=pilots, simultaneous_gain=True,
                        independent_standards=True)
            a, b = row["power_W"]
            if previous:
                assert a <= previous[0] and b >= previous[1]
            previous = a, b
            covered = all(l <= float(F(v)) <= h for (l, h), v in
                          zip(row["observed"], row["model"]["moments"]))
            yield dict(**meta, ppm=ppm, covered=covered, power_W=[a, b],
                       width_W=b-a, within=a > 0 and b-a < 1e-4)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
