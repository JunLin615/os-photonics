"""Transfer the same material witnesses to new pulse histories. #7 8234630122."""
import json
import sys
from functools import lru_cache
import numpy as np
from heat_material import source, L, PHYS, boxes, prepare, inputs, PULSES, direct, TIME, PAD, EPS

PROTOCOLS = dict(PULSES,
                 R=np.array([[0., .012, .8], [.019, .055, 1.2]])*[TIME, TIME, 1.],
                 S=np.array([[.003, .016, 1.1], [.021, .025, .6], [.04, .08, .45]])*[TIME, TIME, 1.])


def table(row, order):
    v = source(row, 1)
    return prepare(**PHYS, points_m=v["points_m"]+L/2, power_W=v["power_W"],
                   receivers_m=boxes(row["target"], False)[1], order=order)


def replay(prepared, records):
    @lru_cache(maxsize=256)
    def reading(key, rate):
        y, tail = direct(prepared, rate, PROTOCOLS[key])
        return y[:, 4:] if key == "Q" else y, tail

    for row in records:
        for key in PROTOCOLS:
            values = []
            for x in row["parameters"]:
                if max(x["training_errors_K"]) > EPS:
                    raise ValueError("training mismatch in saved witness")
                factor = x["clock"] if key == "Q" else 1.
                y, tail = reading(key, factor*x["k"]/x["capacity"])
                m = x["power"]/x["k"]
                values.append([(y+tail)*m+PAD, (y-tail)*m-PAD])
            a, b = np.moveaxis(np.array(values), 1, 0)
            gap = b.max(0)-a.min(0)
            if key == "P":
                np.testing.assert_array_equal(gap, row["gap_K"])
            yield dict(shift=row["shift"], power=row["power"], protocol=key,
                       separated=int((gap > 2*EPS).sum()), gap_K=gap.tolist(),
                       pairs=np.stack([a.argmin(0), b.argmax(0)], axis=-1).tolist())


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        records = list(map(json.loads, f))
    for item in inputs():
        if item["axis"] == "x":
            for result in replay(table(item, 56), records):
                print(json.dumps(result, allow_nan=False), flush=True)
