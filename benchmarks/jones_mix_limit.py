"""Can any fixed convex mixture reach all budgets? #1110 comment 8238143977."""
import json
import numpy as np
from os_photonics.contrast_phase import endpoint_boxes
from jones_cubic import mix, VIEWS, session, rotated, central, reference, BASE, material
from jones_fourfold_grid import average, phase_bounds, SHIFT, CAP
from jones_compatibility import WINDOWS


def inputs(data):
    return [average(data[1])[0], average(mix(data, (.5, .5)))[0], average(data[0])[0],
            average(mix(data, (.2, .8)))[0]]


def trial(values, centers, refs, gap):
    oblique, half, axial, check = values

    def delta(w):
        return oblique + w*(axial-oblique) + 4*w*(1-w)*(half-.5*(oblique+axial))

    validation = abs(delta(.2)-check).max(axis=(0, 1))
    np.testing.assert_array_less(validation, SHIFT)
    for depth in (5, 10):
        t = np.linspace(0, 1, 2**depth+1)
        nodes = delta(t[:, None, None, None])
        for low in (True, False):
            axis = 0 if low else -1
            center = centers[axis]
            table = np.array([center+delta(w)[axis] for w in np.linspace(0, 1, 5)])
            predictions = (center+nodes[:, axis]).swapaxes(0, 1)
            lower, actual, targets, limits, endpoints = [], [], [], [], []
            for arc in WINDOWS:
                target = phase_bounds(refs[axis], *arc)
                tolerance = np.minimum(CAP, .05*abs(target))
                if not np.all(tolerance > 0):
                    raise ArithmeticError("relative budget vanishes")
                boxes = endpoint_boxes(table, *arc, depth=depth)
                miss = np.maximum(0., np.maximum(boxes["lower"]-target, target-boxes["upper"]))
                lower.append(miss/tolerance)
                pred = phase_bounds(predictions, *arc).swapaxes(0, 1)
                actual.append(abs(pred-target)/tolerance)
                endpoints.append(pred)
                targets.append(target)
                limits.append(tolerance)
            lower = np.array(lower).max(axis=(0, 2, 3))
            actual = np.array(actual).max(axis=(0, 2, 3))
            i = np.argmin(actual)
            witness = t[i]
            # A failed highest-order endpoint suffices to reject this finite rule.
            # No passing conclusion here even if the internal drift were negligible.
            yield dict(depth=depth, level="coarse" if low else "fine", windows=WINDOWS,
                       keys=["Fz_N", "Tz_Nm", "net_W", "other_W"], heat_gap_W=float(gap),
                       check=validation.tolist(), ref=np.array(targets).tolist(),
                       tolerance=np.array(limits).tolist(), pred=np.array(endpoints)[:, i].tolist(),
                       z_weight=float(witness), lower=float(lower.min()), upper=float(actual[i]),
                       surviving=int((lower <= 1).sum()),
                       status="excluded" if lower.min() > 1 else "unresolved")


if __name__ == "__main__":
    with session() as worker:
        grids = [[rotated(worker, axis, x, period*j/16) for j in range(16)]
                 for axis, x, period in VIEWS]
    for item in trial(inputs(grids), central(), *reference(BASE, material, start=1)):
        print(json.dumps(item, allow_nan=False))
