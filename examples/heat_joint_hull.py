"""Retain the common denominator inside each material projection. #7 8234414258."""
from functools import partial
import json
import sys
import numpy as np
from os_photonics.clock_hull import forecast
from heat_material import study, inputs, EPS


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        pairs = {(r["shift"], r["power"]): r for r in map(json.loads, f)}
    for item in inputs():
        if item["axis"] != "x":
            continue
        for panels in (1, 8):
            for row in study(item, settings=[(1e-6, 1e-6)], predictor=partial(forecast, panels=panels)):
                record = pairs[row["shift"], row["power"]]
                held = row["external"]
                gap = np.array(record["gap_K"])
                pred = np.array(held["prediction_K"])
                if np.any(pred[..., 1]-pred[..., 0] < gap):
                    raise ArithmeticError("forecast narrower than witness separation")
                row.update(panels=panels, separated=int((gap > 2*EPS).sum()))
                print(json.dumps(row, allow_nan=False), flush=True)
