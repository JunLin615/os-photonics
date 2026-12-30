"""Analytic triangle on a constant response, both source curvatures."""
from fractions import Fraction as F
from os_photonics.ramp_threshold import threshold

args = dict(polynomial=[0], knot=".5", width=1, change="-1/400", maximum=".1", tolerance="1e-10")
for direction in (-1, 1):
    for d in ([1, 0, 1], [0, 1, 0]):
        # Jump magnitude four, so the upper increment is 2d².
        row = threshold(**args, density=d, direction=direction)
        lo, hi = row["distance"]
        assert lo*lo < F(1, 800) <= hi*hi and hi-lo <= F("1e-10")
    assert threshold(**args, density=[1, 1, 1], direction=direction)["status"] == "negative"
    assert threshold(**dict(args, polynomial=[1]), density=[1, 0, 1],
                     direction=direction)["status"] == "unresolved"
