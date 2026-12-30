"""Independent duty-fraction pilot. #1110 comment 8234094524."""
import json
import sys
from os_photonics.jones_affine import solve


def trial(row):
    weight = row["weight"]
    for radius in (0, 1/2048, 1/256, 1/128):
        pilot = [weight+row["offset"], radius]
        result = solve(source="synthetic timed gates", channels=row["channels"],
                       plateau_weight=weight, weight_radius=1/64, depth=32,
                       weight_pilot=pilot)
        yield dict(row, pilot=pilot, timed=result)


if __name__ == "__main__":
    for line in sys.stdin:
        for case in trial(json.loads(line)):
            print(json.dumps(case, allow_nan=False), flush=True)
