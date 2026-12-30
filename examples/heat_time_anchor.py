"""Independent early receiver exposures and unseen protocols. #7 8234652950."""
from functools import lru_cache
from itertools import product
import json
import sys
import numpy as np
from os_photonics.clock_hull import forecast
from os_photonics.clock_fit import restrict
from heat_material import (study, inputs, L, source, boxes, PHYS, prepare, direct, envelope,
                           EPS, PAD, G, D, TIME)
from heat_multigate import PROTOCOLS


def experiment(item, records):
    v = source(item, 1)
    extra = (np.array(list(product((.375, .625), repeat=3)))[..., None]+[-.0625, .0625])*L
    receivers = np.vstack((boxes(item["target"], False)[1], extra))
    models = {n: prepare(**PHYS, points_m=v["points_m"]+L/2, power_W=v["power_W"],
                         receivers_m=receivers, order=n) for n in (48, 56)}

    def protocol(n, key):
        t = models[n]
        if key == "Q":
            return dict(t, rows=t["rows"][12:]), np.array([[.002, .002]])*TIME, np.zeros(8)
        return dict(t, rows=t["rows"][:12]), G, D

    def build(key):
        t, g, d = protocol(48, key)
        return envelope(prepared=t, history=PROTOCOLS[key], gates=g, offsets_s=d, radius=3e-6)

    @lru_cache(maxsize=4096)
    def ref(key, rate):
        t, g, d = protocol(56, key)
        return direct(t, rate, PROTOCOLS[key], g, d)

    envelopes = {key: build(key) for key in PROTOCOLS}
    for row in study(item, settings=[(1e-6, 1e-6)], include_cover=True):
        boxes8 = []
        for box in row["cover"]:
            lo, hi, x, y = box["external"]
            nodes = np.linspace(lo, hi, 9)
            boxes8.extend((a, b, x, y) for a, b in zip(nodes, nodes[1:]))
        power = row["power"]
        saved = records[row["shift"], power]["parameters"]

        def readings(key):
            truth, tail = ref(key, 1.)
            bounds = []
            for candidate in saved:
                m = candidate["power"]/candidate["k"]
                value, err = ref(key, candidate["k"]/candidate["capacity"])
                bounds.append([m*(value-err)-PAD, m*(value+err)+PAD])
            return power*truth, power*tail+PAD, np.moveaxis(np.array(bounds), 1, 0)

        data = {key: readings(key) for key in PROTOCOLS}
        center, slack, (low, high) = data["Q"]
        for ids in ([], [2, 6], list(range(8))):
            subset = boxes8
            valid = np.ones(len(saved), bool)
            if ids:
                full = envelopes["Q"]
                selected = dict(full, coeff=full["coeff"][:, ids], error_K=full["error_K"][:, ids])
                bands = center[..., None]+(EPS+slack[..., None])*np.array([-1., 1.])
                subset = restrict(model=selected, boxes=boxes8, bands_K=bands[:, ids], padding_K=PAD)
                valid = np.all((low[:, :, ids] >= (center+slack-EPS)[:, ids])
                               & (high[:, :, ids] <= (center-slack+EPS)[:, ids]), axis=(1, 2))
            record = dict(shift=row["shift"], power=power, ids=ids, boxes=len(subset),
                          valid=np.flatnonzero(valid).tolist(),
                          retained=any(a <= 0 <= b and x <= power <= y for a, b, x, y in subset))
            for key in "PRS":
                if not subset:
                    continue
                truth, tail, (a, b) = data[key]
                pred = forecast(model=envelopes[key], boxes=subset, padding_K=PAD)
                delta = pred-truth[..., None]
                within = np.max(abs(delta), axis=-1)+tail <= EPS
                gap = a[valid].max(0)-b[valid].min(0) if valid.any() else np.zeros_like(truth)
                separated = gap > 2*EPS
                if np.any(within & separated):
                    raise ArithmeticError("inconsistent separation")
                record[key] = dict(within=int(within.sum()), separated=int(separated.sum()),
                                   covered=int(((delta[..., 0] <= -tail) & (delta[..., 1] >= tail)).sum()),
                                   prediction_K=pred.tolist(), target_K=truth.tolist(), gap_K=gap.tolist())
            yield record


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        records = {(r["shift"], r["power"]): r for r in map(json.loads, f)}
    for item in inputs():
        if item["axis"] == "x":
            for result in experiment(item, records):
                print(json.dumps(result, allow_nan=False), flush=True)
