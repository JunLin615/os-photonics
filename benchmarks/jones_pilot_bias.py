"""Existential pilot-bias audit. #1110 comment 8234189277."""
from fractions import Fraction
import json
import sys
from os_photonics.jones_affine import solve


def trial(row, radii=(0, 1/2048, 1/256, 1/128, 1/64)):
    target = row["weight"]+row["offset"]
    for radius in radii:
        # A common reading within r of both weights exists iff their
        # separation is at most 2r. Search this union only once.
        result = solve(source="synthetic bounded pilot bias", channels=row["channels"],
                       plateau_weight=row["weight"], weight_radius=1/64, depth=32,
                       weight_pilot=[target, 2*radius])
        if result["status"] == "compatible":
            w = Fraction(result["weight"])
            pilot = (Fraction(target)+w)/2
            if max(abs(pilot-Fraction(target)), abs(pilot-w)) > radius:
                raise ArithmeticError("invalid shared timing witness")
            result["pilot_reading"] = str(pilot)
        yield dict(row, target=target, pilot_radius=radius, possible=result)


if __name__ == "__main__":
    for line in sys.stdin:
        for case in trial(json.loads(line)):
            print(json.dumps(case, allow_nan=False), flush=True)
