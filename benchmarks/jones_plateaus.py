"""Known finite phase averages against an instantaneous assumption. #1110 comment 8233808920."""
import json
import sys
from os_photonics.jones_affine import solve


def trial(row, weight):
    channels = []
    for item in row["channels"]:
        (_, a, e), (_, b, f) = item["observations"]
        mixture = [[i, u*a+(1-u)*b, u*e+(1-u)*f]
                   for i, u in enumerate((weight, 1-weight))]
        channels.append(dict(item, observations=mixture))
    args = dict(source="synthetic two-plateau average", channels=channels, depth=32)
    point = solve(**args)
    for item in channels:
        for obs, u in zip(item["observations"], (weight, 1-weight)):
            obs[0] = [u, 1-u]
    return dict(gamma=row["gamma"], first_rad=row["first_rad"], scale=row["scale"],
                swap=row["swap"], weight=weight, point=point, average=solve(**args),
                channels=channels)


if __name__ == "__main__":
    for line in sys.stdin:
        data = json.loads(line)
        for weight in (.75, .625):
            print(json.dumps(trial(data, weight), allow_nan=False), flush=True)
