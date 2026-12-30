"""Fit clock and power from four rolling boxes. #7 8233504481."""
import json
import numpy as np
from heat_clock_scale import (G, D, H, TIME, direct, prepare, envelope, source,
                              reduce_rings, inputs, boxes, PHYS, L)
from os_photonics.clock_fit import fit, predict

PAD = 1e-18
PULSES = {"Q": H, "P": np.array([[0., .045*TIME, 1.]])}


def study(row):
    full = source(row, 1)
    regions = boxes(row["target"], False)[1]

    def table(v, order):
        return prepare(**PHYS, points_m=v["points_m"]+L/2, power_W=v["power_W"],
                       receivers_m=regions, order=order)

    fine = table(full, 56)
    for count in (53, 17, 9):
        reduced = full if count == 53 else reduce_rings(**full, azimuth=53, count=count)
        coarse = table(reduced, 48)
        models = {k: envelope(prepared=coarse, history=pulses, gates=G, offsets_s=D, radius=.01)
                  for k, pulses in PULSES.items()}
        q = models["Q"]
        train = dict(q, coeff=q["coeff"][:, :4], error_K=q["error_K"][:, :4])
        for shift in (-.0037, 0., .0061):
            ref = {k: direct(fine, 1+shift, h) for k, h in PULSES.items()}
            for power in (.998, 1.002):
                y, tail = ref["Q"]
                bands = power*y[:, :4, None]+(1e-12+power*tail[..., None]+PAD)*np.array([-1., 1.])
                for prior in ((.995, 1.005), (1., 1.)):
                    result = fit(model=train, bands_K=bands, multiplier=prior,
                                 resolution=1e-8, max_nodes=8192, padding_K=PAD)
                    outer = result["boxes"]
                    record = dict(count=count, shift=shift, power=power, prior=prior,
                                  retained=any(a <= shift <= b and x <= power <= z
                                               for a, b, x, z in outer), fit=result)
                    if outer:
                        for k, (value, rem) in ref.items():
                            start = 4 if k == "Q" else 0
                            pred = predict(model=models[k], boxes=outer, padding_K=PAD)[:, start:]
                            change = pred-power*value[:, start:, None]
                            err = power*rem+PAD
                            record[k] = dict(prediction_K=pred.tolist(), target_K=(power*value[:, start:]).tolist(),
                                             covered=int(((change[..., 0] <= -err) & (change[..., 1] >= err)).sum()),
                                             within=int((np.max(abs(change), axis=-1)+err <= 1e-12).sum()))
                    yield record


if __name__ == "__main__":
    for item in inputs():
        if item["axis"] == "x":
            for r in study(item):
                print(json.dumps(r, allow_nan=False), flush=True)
