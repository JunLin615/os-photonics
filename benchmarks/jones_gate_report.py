"""Integrated gate audit. #1110 comment 8234431392."""
import json
import sys
from os_photonics.jones_invariant import solve


def trial(row):
    if "possible" in row:
        radius, answer = row["pilot_radius"], row["possible"]
    else:
        radius, answer = row["excluded_radius"], row["exclusion"]
    result = solve(source="synthetic bounded pilot bias", channels=row["channels"],
                   depth=32, plateau_weight=row["weight"], weight_radius=1/64,
                   weight_pilot=[row["weight"]+row["offset"], 2*radius])
    expected = dict(answer)
    expected.pop("pilot_reading", None)
    if (result["search"] != expected or result["squared"] != row["invariant"]
            or result["shared"] != row["cross"] or result["status"] != answer["status"]):
        raise ArithmeticError("prior result changed")
    return result


if __name__ == "__main__":
    for line in sys.stdin:
        print(json.dumps(trial(json.loads(line)), allow_nan=False), flush=True)
