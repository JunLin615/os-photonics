"""Map interior point powers onto uniform cubic cells."""
from itertools import product
import numpy as np


def deposit(*, points_m, power_W, length_m, cells, method):
    """Return uniform source boxes plus centroid diagnostics, no boundary extrapolation."""
    x, w = np.asarray(points_m, float), np.asarray(power_W, float)
    if (type(cells) is not int or cells < 1 or not 0 < length_m < np.inf
            or method not in ("nearest", "linear") or not w.size or x.shape != (w.size, 3)
            or w.ndim != 1 or not np.all((x >= 0) & (x <= length_m))
            or not np.all(w >= 0) or not 0 < w.sum() < np.inf):
        raise ValueError("invalid point powers, cube or deposition rule")
    h = length_m/cells
    if not h > 0:
        raise ArithmeticError("unresolved cell width")
    loads = {}
    for point, power in zip(x, w):
        local = point/h-.5
        # Respect the closed interval of first and last representable centers.
        local = np.where(point == (cells-.5)*h, cells-1, local)
        if method == "nearest":
            index = tuple(np.minimum(cells-1, np.floor(local+.5)).astype(int))
            loads[index] = loads.get(index, 0.)+power
            continue
        if np.any(local < 0) or np.any(local > cells-1):
            raise ValueError("source outside the cell-center hull")
        base = np.floor(local).astype(int)
        t = local-base
        for delta in product((0, 1), repeat=3):
            weight = np.prod(np.where(delta, t, 1-t))
            if weight:
                index = tuple(base+delta)
                loads[index] = loads.get(index, 0.)+power*weight
    centers = (np.array(list(loads))+.5)*h
    powers = np.array(list(loads.values()))
    shift = (powers/powers.sum())@centers-(w/w.sum())@x
    return dict(points_m=centers, power_W=powers, widths_m=np.full_like(centers, h),
                centroid_shift_m=shift, power_error_W=float(powers.sum()-w.sum()))
