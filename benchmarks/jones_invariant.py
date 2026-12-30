"""Check necessary gate intervals against prior witnesses. #1110 comment 8234341432."""
import json
import sys
from os_photonics.jones_invariant import screen


def trial(row):
    if "possible" in row:
        radius, answer = row["pilot_radius"], row["possible"]
    else:
        radius, answer = row["excluded_radius"], row["exclusion"]
    target = row["weight"]+row["offset"]
    result = screen(channels=row["channels"], plateau_weight=row["weight"], weight_radius=1/64,
                    weight_pilot=[target, 2*radius])
    if answer["status"] == "compatible" and result["status"] == "incompatible":
        raise ArithmeticError("lost a previous witness")
    return dict(row, invariant=result)


if __name__ == "__main__":
    for line in sys.stdin:
        print(json.dumps(trial(json.loads(line)), allow_nan=False))
