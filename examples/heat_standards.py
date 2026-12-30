"""Supplement selected training with steady and exponential standards. #7 8233680202."""
import json
import sys
import numpy as np
from os_photonics.thermal_standard import scale, clock, intersect
from os_photonics.thermal_slab import observe
from heat_scale_fit import (source, PHYS, L, boxes, prepare, envelope, predict,
                            inputs, G, D, PULSES, PAD)
from heat_clock_scale import TIME

EPS = 1e-12


def study(row, covers, truth):
    v = source(row, 1)
    depth, w = v["points_m"][:, 2]+L/2, v["power_W"]
    steady = observe(depth_m=depth, power_W=w, height_m=L, area_m2=L**2,
                     conductivity_W_mK=1., slabs_m=[[.875*L, L]])["rise_K"][0]
    actual = w@depth/L**2
    assert depth.max() < .875*L and abs(steady-actual) <= PAD
    regions = boxes(row["target"], False)[1]
    table = prepare(**PHYS, points_m=v["points_m"]+L/2, power_W=w, receivers_m=regions, order=48)
    held = {key: envelope(prepared=table, history=h, gates=G, offsets_s=D, radius=.01)
            for key, h in PULSES.items()}

    def band(x, half=EPS):
        return x-half, x+half

    for run in covers:
        if run.get("design") != "design":
            continue
        t, power = run["shift"], run["power"]
        ref = truth[t, power]
        watts = scale(nominal_K=band(steady, PAD), observed_K=band(actual*power))
        early, late = 1e-5*power*np.exp(-(1+t)*np.array([.1, 1.1]))
        for tol in (None, 0., 1e-6, 1e-5):
            delay = None
            if tol is not None:
                delay = clock(early_K=band(early), late_K=band(late), separation_s=TIME,
                              lifetime_s=band(TIME, tol*TIME))
                assert delay is not None
            for use in (False, True):
                subset = intersect(boxes=run["boxes"], offset=delay, multiplier=watts if use else None)
                result = dict(shift=t, power=power, steady_K=steady, analytical_K=actual,
                              use_steady=use, uncertainty=tol, offsets=delay, multipliers=watts,
                              boxes=len(subset), retained=any(a <= t <= b and x <= power <= y
                                                              for a, b, x, y in subset))
                if subset:
                    for key, model in held.items():
                        start = 4 if key == "Q" else 0
                        pred = predict(model=model, boxes=subset, padding_K=PAD)[:, start:]
                        diff = pred-np.array(ref[key]["target_K"])[..., None]
                        # Direct reference shell bound from the original L study.
                        z = np.pi**2*G[:, 0:1]*(1+t)/TIME
                        err = (56/np.pi**2*np.exp(-z*56**2)/(-np.expm1(-z*113))
                               *PULSES[key][:, 2].sum()*table["source_scale"]*power+PAD)
                        result[key] = dict(prediction_K=pred.tolist(),
                                           covered=int(((diff[..., 0] <= -err) & (diff[..., 1] >= err)).sum()),
                                           within=int((np.max(abs(diff), axis=-1)+err <= EPS).sum()))
                yield result


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        covers = list(map(json.loads, f))
    with open(sys.argv[2]) as f:
        truth = {(r["shift"], r["power"]): r for r in map(json.loads, f)
                 if r["count"] == 53 and r["prior"][0] < 1}
    for item in inputs():
        if item["axis"] == "x":
            for r in study(item, covers, truth):
                print(json.dumps(r, allow_nan=False), flush=True)
