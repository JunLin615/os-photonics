"""Independent time-base limits over a similarity family. #7 8233774249."""
import json
import numpy as np
from os_photonics.clock_hull import ranges
from heat_scale_fit import (source, PHYS, L, boxes, prepare, inputs, G, D, PULSES,
                            PAD, direct, envelope)

BUDGET = 1e-12


def study(row):
    v = source(row, 1)
    args = dict(**PHYS, points_m=v["points_m"]+L/2, power_W=v["power_W"],
                receivers_m=boxes(row["target"], False)[1])
    tables = {n: prepare(**args, order=n) for n in (48, 56)}
    pulse = PULSES["P"]
    models = {n: envelope(prepared=t, gates=G, offsets_s=D, history=pulse, radius=5e-6)
              for n, t in tables.items()}

    def check(r, order, panels):
        # Other priors are inactive. Effective rate k/C spans
        # (1-r)/(1+r) through (1+r)/(1-r).
        limits = -2*r/(1+r), 2*r/(1-r)
        outer = ranges(model=models[order], offsets=limits, panels=panels, padding_K=PAD)
        tests = [direct(tables[56], 1+x, pulse) for x in np.linspace(*limits, 5)]
        lower, upper = outer["lower_K"], outer["upper_K"]
        excess = max(max(np.max(lower-y-tail), np.max(y-tail-upper)) for y, tail in tests)
        y, e = tests[0]
        z, h = tests[-1]
        half = (abs(z-y)-e-h)/2-PAD
        small = outer["radius_K"] <= BUDGET
        separated = half > BUDGET
        if np.any(small & separated) or excess > 0:
            raise ArithmeticError("inconsistent range")
        return dict(radius=r, order=order, panels=panels, within=int(small.sum()),
                    separated=int(separated.sum()), excess_K=excess,
                    center_K=outer["center_K"].tolist(), radius_K=outer["radius_K"].tolist(),
                    lower_radius_K=half.tolist())

    for r in (5e-7, 1e-6, 2e-6):
        for panels in (1, 16):
            yield check(r, 48, panels)
    for order in (48, 56):
        lo, hi = 0., 2e-6
        left, right = check(lo, order, 16), check(hi, order, 16)
        if left["within"] != 36 or not right["separated"]:
            yield dict(order=order, status="unresolved", left=left, right=right)
            continue
        for criterion in ("within", "separated"):
            a, b = lo, hi
            for _ in range(18):
                m = (a+b)/2
                report = check(m, order, 16)
                if criterion == "within":
                    if report["within"] == 36:
                        a = lo = m
                        left = report
                    else:
                        b = m
                elif report["separated"]:
                    b = hi = m
                    right = report
                else:
                    a = m
        assert lo <= hi
        yield dict(order=order, bracket=[lo, hi], width=hi-lo, left=left, right=right,
                   status="resolved" if hi-lo <= 1e-10 else "unresolved")


if __name__ == "__main__":
    for item in inputs():
        if item["axis"] == "x":
            for r in study(item):
                print(json.dumps(r, allow_nan=False), flush=True)
