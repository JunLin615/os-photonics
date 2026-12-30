"""Design two extra training observations without using held gates. #7 8233620895."""
from itertools import product
import json
import sys
import numpy as np
from heat_scale_fit import (source, PHYS, L, boxes, prepare, envelope, predict,
                            inputs, direct, G, D, PULSES, PAD)
from heat_clock_scale import TIME
from os_photonics.clock_fit import choose_pair, restrict


def study(row, records):
    v = source(row, 1)
    args = dict(**PHYS, points_m=v["points_m"]+L/2, power_W=v["power_W"])
    centers = np.array(list(product((.375, .625), repeat=3)))
    extra = (centers[..., None]+np.array([-.0625, .0625]))*L
    gates = np.array([[.002, .002], [.012, .002]])*TIME
    delays = np.zeros(len(extra))
    regions = boxes(row["target"], False)[1]
    all_boxes = np.vstack([regions, extra])
    base = prepare(**args, receivers_m=all_boxes, order=48)

    def sub(section):
        return dict(base, rows=base["rows"][section])

    q = PULSES["Q"]
    initial = envelope(prepared=sub(slice(4)), gates=G, offsets_s=D[:4], history=q, radius=.01)
    proposed = envelope(prepared=sub(slice(12, None)), gates=gates, offsets_s=delays, history=q, radius=.01)
    plan = choose_pair(baseline=initial, proposed=proposed)
    pair = plan["selected"]
    yield dict(plan=plan)
    held = {k: envelope(prepared=sub(slice(4 if k == "Q" else 0, 12)), gates=G,
                        offsets_s=D[4:] if k == "Q" else D, history=p, radius=.01)
            for k, p in PULSES.items()}
    fine = prepare(**args, receivers_m=all_boxes, order=56)
    for r in records:
        if r["count"] != 53 or r["prior"][0] == 1:
            continue
        t, power = r["shift"], r["power"]
        y, tail = direct(dict(fine, rows=fine["rows"][12:]), 1+t, q, gates, delays)
        bands = power*y[..., None]+(1e-12+power*tail[..., None]+PAD)*np.array([-1., 1.])
        for name, indices in (("design", pair), ("first", (0, 1)),
                              ("single", pair[:1]), ("all", tuple(range(16)))):
            ids = list(indices)
            selected = dict(proposed, coeff=proposed["coeff"].reshape(1, 16, 6)[:, ids],
                            divided=np.array([True]), error_K=proposed["error_K"].reshape(1, 16)[:, ids])
            narrowed = restrict(model=selected, boxes=r["fit"]["boxes"],
                                bands_K=bands.reshape(1, 16, 2)[:, ids], padding_K=PAD)
            result = dict(shift=t, power=power, design=name, indices=ids, boxes=narrowed,
                          retained=any(a <= t <= b and x <= power <= z for a, b, x, z in narrowed))
            if narrowed:
                for k, model in held.items():
                    pred = predict(model=model, boxes=narrowed, padding_K=PAD)
                    gap = pred-np.array(r[k]["target_K"])[..., None]
                    err = power*direct(dict(fine, rows=fine["rows"][:12]), 1+t, PULSES[k])[1]+PAD
                    result[k] = dict(prediction_K=pred.tolist(),
                                     covered=int(((gap[..., 0] <= -err) & (gap[..., 1] >= err)).sum()),
                                     within=int((np.max(abs(gap), axis=-1)+err <= 1e-12).sum()))
            yield result


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        runs = list(map(json.loads, f))
    for item in inputs():
        if item["axis"] == "x":
            for r in study(item, runs):
                print(json.dumps(r, allow_nan=False), flush=True)
