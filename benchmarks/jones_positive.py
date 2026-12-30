"""Nonnegative power response in gain-calibrated boxes. #1110 comment 8236082815."""
from fractions import Fraction
from itertools import product
import json
import sys
from os_photonics.jones_probe import positive_lower
from jones_gain import setup, disturbed, KEYS, SHIFT, gain_intervals


def trial(row, data):
    _, held, refs, probes = data
    for key, tol in zip(KEYS[2:], SHIFT[2:]):
        args = disturbed(row, key, held, probes, .07, None)
        del args["inputs"]
        box = [1-.07, 1+.07]
        e = Fraction(row["checks"][key]["error"])
        for slope in (1, 100):
            for width in (1, 100, 10000, 1000000):
                out = gain_intervals(**args, gains=[box]*16, anchor_gains=[box]*9,
                                     first_background=(e*(37-width), e*(37+width)),
                                     first_slope=(e*(6-slope), e*(6+slope)))
                for (i, v), tie in product(enumerate(held), ("lower", "midpoint")):
                    bound = positive_lower(intervals=out["intervals"], squared_norm=2, vector=v, tie=tie)
                    yield dict(radius_nm=row["table"]["radius_nm"], fixed=row["fixed"], scale=row["scale"],
                               quantity=key, state=i, tie=tie, width=width, slope=slope, reference=refs[i][key],
                               tolerance=tol, **bound)


if __name__ == "__main__":
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        if item["segments"] == 8 and item["ratio"] == .875 and item["forward_fraction"] == [.5, .5]:
            r, w = (item["table"][k] for k in ("radius_nm", "wavelength_nm"))
            if (r, w) not in cache:
                cache[r, w] = setup(r, w)
            for record in trial(item, cache[r, w]):
                print(json.dumps(record, allow_nan=False))
