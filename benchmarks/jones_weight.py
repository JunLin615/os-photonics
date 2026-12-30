"""Shared time fractions for two complementary exposures. #1110 comment 8233867353."""
from itertools import product
import json
import sys
from os_photonics.jones_affine import solve


def trial(row, weight, offset, control):
    channels = []
    for item in row["channels"]:
        (_, a, e), (_, b, f) = item["observations"]
        flipped = item["quantity"] == "torque_Nm" and control == "opposite"
        w = weight-offset if flipped else weight+offset
        mixture = [[i, u*a+(1-u)*b, u*e+(1-u)*f]
                   for i, u in enumerate((w, 1-w))]
        channels.append(dict(item, observations=mixture))
    args = dict(source="synthetic complementary exposures", channels=channels, depth=32,
                plateau_weight=weight)
    return dict(gamma=row["gamma"], first_rad=row["first_rad"], weight=weight,
                offset=offset, control=control, nominal=solve(**args),
                fitted=solve(**args, weight_radius=1/64), channels=channels)


if __name__ == "__main__":
    for line in sys.stdin:
        data = json.loads(line)
        if data["gamma"] == .3 or data["scale"] != 1:
            continue
        labels = ["swapped"] if data["swap"] else ["original", "opposite"]
        for args in product((.75, .625), (1/128, -1/137), labels):
            print(json.dumps(trial(data, *args), allow_nan=False), flush=True)
