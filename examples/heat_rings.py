"""Optical ring thinning against complete source quadrature. #7 8232832490."""
import json
import sys
import numpy as np
from green_thermal_modes import BOX, optical, point_heat, deposit, project
from heat_observed import observed, boxes, L, PHYS, GATES, SELECT, flatten, observe
from os_photonics.ring_heat import reduce_rings


def source(row, level):
    frame = np.eye(3) if row["axis"] == "z" else np.eye(3)[[2, 0, 1]]
    out = optical(row["pair"], [complex(*w) for w in row["weights"]], level)
    v = point_heat(out, source="synthetic", axes_bench=frame)
    return dict(points_m=v["points_m"], power_W=v["power_W"])


def grid(v, n):
    step = L/n
    g = deposit(**v, shape=[n]*3, origin_m=[-L/2]*3, spacing_m=[step]*3)
    return np.array(g["generation_W_m3"])*step**3


def study(rows):
    row = rows[0]
    full = source(row, 1)
    ref, tail, check, rest, optical_gap, order_gap = observed(row)
    z = row["axis"] == "z"
    regions = boxes(row["target"], z)[1][SELECT]
    mode = [2, 1, 1] if z else [1, 2, 1]
    j = 6 if z else 5
    target = row["reference_K"][j]
    total = row["total_W"]
    for method in ("nearest", "fourier"):
        for count in (9, 17, 27):
            reduced = reduce_rings(**full, azimuth=53, count=count, method=method)
            result = dict(method=method, count=count, axis=row["axis"],
                          optical_gap_K=max(optical_gap), order_gap_K=max(order_gap))
            if reduced["status"] != "computed":
                yield dict(result, **reduced)
                continue
            p, w = reduced["points_m"], reduced["power_W"]
            v = dict(points_m=p, power_W=w)
            m = project(**dict(BOX, modes=BOX["modes"]+[mode]), **v)
            train = np.r_[(w/total)@(p/L+.5), m["source_W"][:-1]/total]
            training = max(abs(train-row["training"][1:]))
            signal = m["projection_K"][-1]
            errors = []
            for order, values, tails in [(32, ref, tail), (40, check, rest)]:
                data = observe(**PHYS, points_m=p+L/2, power_W=w,
                               receivers_m=regions, gates=GATES, order=order)
                errors.append((abs(flatten(data["rise_K"])-values)
                               +flatten(data["tail_K"])+tails).tolist())
            result.update(raw_gap_W=reduced["raw_W"]-total, gap_W=w.sum()-total,
                          training=training, radius_m=max(np.linalg.norm(p, axis=1)),
                          error_K=errors, signal_K=signal, reference_K=target,
                          relative=abs(signal/target-1) if row["valid"][j] else None)
            for record in rows:
                n = record["n"]
                a, b = grid(full, n), grid(v, n)
                movement = abs(b-a).sum()/total
                outside = np.linalg.norm(np.indices((n,)*3)+.5-n/2, axis=0).ravel() > n/4
                ok = (abs(result["gap_W"]) <= 1e-22 and result["radius_m"] <= L/4
                      and movement <= record["relative_l1"] and training <= 1e-9
                      and np.max(errors) <= 1e-12)
                valid = max(max(optical_gap), max(order_gap)) <= 1e-13
                yield dict(result, n=n, movement=movement, limit=record["relative_l1"],
                           outside_W=b[outside].sum(), baseline_outside_W=a[outside].sum(),
                           status=("covered" if ok else "failed") if valid else "unresolved",
                           held=bool(result["relative"] <= .01) if row["valid"][j] else None)


if __name__ == "__main__":
    records = list(map(json.loads, sys.stdin))
    for axis, first, weight in (("x", -1, .5), ("z", -2, 1.)):
        group = [r for r in records if r["kind"] == "interior"
                 and (r["axis"], r["pair"][0], r["weights"][0][0]) == (axis, first, weight)]
        assert [r["n"] for r in group] == [8, 12]
        for out in study(group):
            print(json.dumps(out, allow_nan=False), flush=True)
