"""Preselected reference exposures at equal total dose. #7 8237528500."""
from fractions import Fraction as F
import json
import numpy as np
from pupil_moment_counts import calibration, capture, check, ctx
from os_photonics.gain_guard import solve, select


def observe(rng, count, gain, moment):
    p = (1+moment)/2
    return list(map(int, rng.poisson([count*gain*p+300, count*(1-p)+500, 3000, 5000])))


def study():
    with ctx.workprec(112):
        model = calibration()
    template = capture(model, 10**12, 1000)
    selected = select(model=model, frames=template["frames"], count=4)
    for order in ([0,1,2,3,4,5,6,7], [0,4,1,5,2,6,3,7]):
        times = {"m"+str(i): j for j, i in enumerate(order)}
        gain = {k: 1.001 if t%2 else .999 for k, t in times.items()}
        plans = dict(weight=selected, even=[k for k in times if times[k]%2 == 0], all=list(times))
        for seed in range(1800, 1816):
            main, half, full = [np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(3)]
            references = {}
            for row, m in zip(template["frames"], model["moments"]):
                key = row["id"]
                a, b, c, d = observe(main, 10**12, gain[key], float(F(m)))
                row.update(T=a, C=b, dark=dict(row["dark"], T=c, C=d))
                for size, rng in ((4, full), (8, half)):
                    a, b, c, d = observe(rng, 4*10**10//size, gain[key], 0)
                    references[size, key] = dict(frame_id=key, id="ref"+key, T=a, C=b,
                                                plus_share=[.5, .5], dark=dict(
                                                    id="off"+key, T=c, C=d, duration_ratio=10))
            for plan, ids in plans.items():
                refs = [references[len(ids), key] for key in ids]
                result = solve(measurement=dict(template, outward=True, times_s=times,
                                                gain_rate_per_s=.002), standards=refs,
                               simultaneous_gain=True, independent_standards=True)
                if result["status"] != "outer_only":
                    yield dict(seed=seed, order=order, plan=plan, ids=ids, status=result["status"],
                               covered=False, within=False)
                    continue
                covered = all(a <= float(F(m)) <= b for (a, b), m in
                              zip(result["observed"], model["moments"]))
                if covered:
                    check(result)
                lo, hi = result["power_W"]
                yield dict(seed=seed, order=order, plan=plan, ids=ids, status=result["status"],
                           covered=covered, width_W=hi-lo, power_W=[lo, hi],
                           within=lo > 0 and hi-lo < 1e-4)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
