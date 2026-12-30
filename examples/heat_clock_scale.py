"""Clock uncertainty in pulse edges, rolling delays and width. #7 8233444265."""
import json
import numpy as np
from os_photonics.cooling_clock import prepare, envelope, deviation
from heat_protocol import inputs, source, boxes, PHYS, L, HISTORY, GATES, TIME, reduce_rings

G = np.array(GATES)*TIME
D = np.arange(12)*.0002*TIME
H = np.array(HISTORY["Q"])*[TIME, TIME, 1.]


def direct(table, factor, pulses=H, gates=G, delays=D):
    rates = table["rates"]*factor
    pulse = sum(level*np.exp(-a*rates)*(-np.expm1(-(b-a)*rates)) for a, b, level in pulses)
    data = table["rows"]*np.exp(-delays[:, None]*rates)*pulse
    values, tails = [], []
    for t, w in gates:
        window = -np.expm1(-w*rates)/(w*rates) if w else 1.
        values.append(data@(np.exp(-t*rates)*window))
        z = np.pi**2*t*factor/TIME
        n = table["order"]
        tails.append(56/np.pi**2*np.exp(-z*n*n)/(-np.expm1(-z*(2*n+1)))
                     *pulses[:, 2].sum()*table["source_scale"])
    return np.array(values), np.array(tails)[:, None]


def trial(row):
    full = source(row, 1)
    regions = boxes(row["target"], False)[1]
    refs = {}
    for count in (53, 9, 17):
        v = full if count == 53 else reduce_rings(**full, azimuth=53, count=count)
        args = dict(**PHYS, points_m=v["points_m"]+L/2, power_W=v["power_W"], receivers_m=regions)
        base, fine = [prepare(**args, order=n) for n in (48, 56)]
        for r in (1e-5, .001, .01):
            model = envelope(prepared=base, history=H, gates=G, offsets_s=D, radius=r)
            if count == 53:
                refs[r] = model
            ref = refs[r]
            center = model["coeff"][..., 0]
            absolute = deviation(model)
            independent = absolute+deviation(ref)+abs(center-ref["coeff"][..., 0])
            common = deviation(model, ref)
            checks = []
            for shift in (-r, r, -.37*r, .61*r):
                expected, tail = direct(fine, 1+shift)
                y = model["coeff"]@(shift**np.arange(6))
                y[model["divided"]] /= 1+shift
                over = abs(y-expected)-tail-model["error_K"]
                checks.append(dict(shift=shift, excess_K=over.max(),
                                   direct_change_K=(expected-center).tolist()))
            yield dict(count=count, radius=r, checks=checks,
                       verified=bool(max(v["excess_K"] for v in checks) <= 1e-18),
                       absolute_K=absolute.tolist(), independent_K=independent.tolist(),
                       common_K=None if count == 53 else common.tolist())


if __name__ == "__main__":
    for item in inputs():
        if item["axis"] == "x":
            for result in trial(item):
                print(json.dumps(result, allow_nan=False), flush=True)
