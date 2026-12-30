"""Fixed resources, displaced standards, held time orders. #7 8237758968."""
import json
from fractions import Fraction as F
from itertools import product

import numpy as np
from guard_design import calibration, capture, ctx, observe, select, check
from os_photonics.gain_guard import timed


def study():
    with ctx.workprec(112):
        model = calibration()
    template = capture(model, 10**12, 1000)
    chosen = select(model=model, frames=template["frames"], count=4)
    for order, seed in product(("31507264", "64203571"), range(2150, 2166)):
        rng = np.random.default_rng([seed, int(order)])
        times = {"m"+i: j for j, i in enumerate(order)}
        frames, refs = [], {}
        for i, (row, moment) in enumerate(zip(template["frames"], model["moments"])):
            key = row["id"]
            sign = 1 if times[key] % 2 else -1
            a, b, c, d = observe(rng, 10**12, 1+sign*.0008, float(F(moment)))
            frames.append(dict(row, T=a, C=b, dark=dict(row["dark"], T=c, C=d)))
            factor = 1.0001 if i % 2 else .9999
            a, b, c, d = observe(rng, 10**10, (1+sign*.0004)*factor, 0)
            refs[key] = dict(id="ref"+key, frame_id=key, T=a, C=b, plus_share=[.5, .5],
                             dark=dict(id="off"+key, T=c, C=d, duration_ratio=10))
        measurement = dict(template, frames=frames, outward=True, times_s=times, gain_rate_per_s=.0016)
        plans = dict(weight=chosen, odd=[k for k in times if times[k] % 2])
        for (name, ids), lag, ppm in product(plans.items(), (.25, 0), (100, 0)):
            factor = [1-ppm*1e-6, 1+ppm*1e-6]
            result = timed(measurement=measurement, shared_drift=True, independent_standards=True,
                           standards=[dict(refs[k], gain_factor=factor) for k in ids],
                           reference_times_s={refs[k]["id"]: times[k]+lag for k in ids})
            report = dict(order=order, seed=seed, plan=name, ids=ids, lag_s=lag, ppm=ppm,
                          status=result["status"])
            if result["status"] == "outer_only":
                lo, hi = result["power_W"]
                covered = all(F(str(a)) <= F(m) <= F(str(b)) for (a, b), m in
                              zip(result["observed"], model["moments"]))
                if covered and seed == 2150:
                    check(result)
                report.update(power_W=[lo, hi], moments_covered=covered,
                              nominal_covered=lo <= .00001280680 and hi >= .00001280682,
                              within=lo > 0 and hi-lo < 1e-4, wrong_sign=hi < 0)
            yield report


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
