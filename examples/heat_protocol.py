"""Different thermal histories and staggered holdouts. #7 8232894760."""
import json
import sys
import numpy as np
from heat_rings import source, boxes, L, PHYS, observe, reduce_rings

TIME = 1e6*L**2
HISTORY = dict(P=[(0., .045, 1.)], Q=[(0., .006, .4), (.011, .038, 1.3)])
GATES = [(.001, 0.), (.003, .005), (.019, .013)]


def profiles(row):
    full = source(row, 1)
    yield "fine", full
    yield "coarse", source(row, 0)
    for m in (9, 17, 27):
        reduced = reduce_rings(**full, azimuth=53, count=m)
        if reduced["status"] == "computed":
            yield str(m), {k: reduced[k] for k in full}
        else:
            yield str(m), None


def study(row):
    regions = boxes(row["target"], row["axis"] == "z")[1]
    checks = {}
    for name, data in profiles(row):
        if data is None:
            yield dict(axis=row["axis"], profile=name, status="unresolved")
            continue
        values = {}
        for order in (48, 64):
            for label, pulses in HISTORY.items():
                history = [(a*TIME, b*TIME, g) for a, b, g in pulses]
                # Duplicate the receivers to reuse the source transform.
                out = observe(**PHYS, points_m=data["points_m"]+L/2, power_W=data["power_W"],
                              gates=np.array(GATES)*TIME, history=history, order=order,
                              receivers_m=np.tile(regions, (2, 1, 1)),
                              offsets_s=np.r_[np.zeros(12), np.arange(12)*.0002*TIME])
                values[order, label] = np.array([out["rise_K"], out["tail_K"]])
        if name == "fine":
            reference = values
            continue
        for label in HISTORY:
            def gap(a, b):
                return abs(a[0]-b[0])+a[1]+b[1]

            errors = [gap(values[k, label], reference[k, label]) for k in (48, 64)]
            if name == "coarse":
                checks[label] = max(np.max(errors), np.max(gap(reference[48, label],
                                                                reference[64, label])))
            valid = checks[label] <= 1e-13
            yield dict(profile=name, axis=row["axis"], history=label,
                       reference_gap_K=checks[label], reference_K=reference[64, label][0].tolist(),
                       errors_K=np.array(errors).tolist(), max_K=np.max(errors),
                       status=("covered" if np.max(errors) <= 1e-12 else "failed") if valid else "unresolved")


def inputs():
    for r in map(json.loads, sys.stdin):
        if (r["kind"] == "interior" and r["n"] == 12
                and (r["axis"], r["pair"][0], r["weights"][0][0]) in
                (("x", -1, .5), ("z", -2, 1.))):
            yield r


if __name__ == "__main__":
    for row in inputs():
        for out in study(row):
            print(json.dumps(out, allow_nan=False), flush=True)
