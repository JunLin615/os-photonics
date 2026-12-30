"""Joint material and clock transfer on a finite receiver. #7 8234104316."""
import json
from itertools import product
import numpy as np
from os_photonics.material_clock import project
from os_photonics.thermal_standard import clock, scale
from os_photonics.clock_fit import fit, predict, restrict
from heat_scale_fit import (source, PHYS, L, boxes, prepare, inputs, PULSES, PAD,
                            direct, envelope, G, D)
from heat_clock_scale import TIME

EPS = 1e-12


def band(x, r):
    return x-r, x+r


def setup_models(row):
    v = source(row, 1)
    points = v["points_m"]+L/2
    w = v["power_W"]
    steady = w@points[:, 2]/L**2
    assert points[:, 2].max() < .875*L and PHYS["conductivity_W_mK"] == 1
    extra = (np.array(list(product((.375, .625), repeat=3)))[[2, 6], :, None]
             + np.array([-.0625, .0625]))*L
    regions = np.vstack((boxes(row["target"], False)[1], extra))
    tables = {n: prepare(**PHYS, points_m=points, power_W=w,
                         receivers_m=regions, order=n) for n in (48, 56)}

    def setup(indices, protocol, gates, offsets, radius):
        def table(n):
            t = tables[n]
            return dict(t, rows=t["rows"][indices])

        pulse = PULSES[protocol]
        model = envelope(prepared=table(48), history=pulse, gates=gates,
                         offsets_s=offsets, radius=radius)

        def ref(factor):
            return direct(table(56), factor, pulse, gates, offsets)

        return model, ref

    train, base = setup(slice(4), "Q", G, D[:4], .01001)
    aug, more = setup(slice(12, 14), "Q", [[.002*TIME, .002*TIME]], np.zeros(2), .01001)
    common, q = setup(slice(4, 12), "Q", G, D[4:], .01001)
    external, p = setup(slice(12), "P", G, D, .000003)

    return steady, train, base, aug, more, common, q, external, p


def study(row, *, settings=None, predictor=predict, include_cover=False):
    steady, train, base, aug, more, common, q, external, p = setup_models(row)
    if settings is None:
        settings = list(product((0., 5e-7, 1e-6), (0., 1e-6, .01)))
    for shift, power in product((-.0037, 0., .0061), (.998, 1.002)):
        f = 1+shift

        def bands(fn):
            y, tail = fn(f)
            return power*y[..., None]+(EPS+power*tail[..., None]+PAD)*np.array([-1., 1.])

        amp = scale(nominal_K=band(steady, PAD), observed_K=band(steady*power, EPS))
        early, late = 1e-5*power*np.exp(-f*np.array([.1, 1.1]))
        delay = clock(early_K=band(early, EPS), late_K=band(late, EPS),
                      separation_s=TIME, lifetime_s=(TIME, TIME))
        fit_q = fit(model=train, bands_K=bands(base), multiplier=amp, resolution=1e-8,
                    max_nodes=8192, padding_K=PAD)
        outer = restrict(model=aug, boxes=fit_q["boxes"], bands_K=bands(more), padding_K=PAD)
        for r, h in settings:
            cover = project(boxes=outer, conductivity=band(1., r), capacity=band(1., r),
                            clock=band(1., .01), power=band(1., .005),
                            decay=[1+a for a in delay], lifetime=band(1., h))

            def contains(b, key, t):
                a, z, x, y = b[key]
                return a <= t <= z and x <= power <= y

            record = dict(shift=shift, power=power, material=r, lifetime=h, extra=[2, 6],
                          search=fit_q["status"], boxes=len(cover),
                          retained=any(contains(b, "common", shift) and contains(b, "external", 0.)
                                       for b in cover))
            if include_cover:
                record["cover"] = cover
            if cover:
                for key, model, ref in (("common", common, q(f)), ("external", external, p(1.))):
                    y, tail = ref
                    pred = predictor(model=model, boxes=[b[key] for b in cover], padding_K=PAD)
                    diff = pred-power*y[..., None]
                    err = power*tail+PAD
                    record[key] = dict(prediction_K=pred.tolist(), target_K=(power*y).tolist(),
                                       covered=int(((diff[..., 0] <= -err) & (diff[..., 1] >= err)).sum()),
                                       within=int((np.max(abs(diff), axis=-1)+err <= EPS).sum()))
            yield record


if __name__ == "__main__":
    for item in inputs():
        if item["axis"] == "x":
            for result in study(item):
                print(json.dumps(result, allow_nan=False), flush=True)
