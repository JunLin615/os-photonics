"""Map interior point powers onto uniform cubic cells."""
from itertools import product
import numpy as np


def _spline(t):
    """Cubic cardinal weights at indices floor(x) + (-1,0,1,2)."""
    return np.array([(1-t)**3, 4-6*t*t+3*t**3, 1+3*t+3*t*t-3*t**3, t**3])/6


def deposit(*, points_m, power_W, length_m, cells, method):
    """Return uniform source boxes plus centroid diagnostics, no boundary extrapolation."""
    x, w = np.asarray(points_m, float), np.asarray(power_W, float)
    if (type(cells) is not int or cells < 1 or not 0 < length_m < np.inf
            or method not in ("nearest", "linear", "cubic") or not w.size or x.shape != (w.size, 3)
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
        margin = 1 if method == "cubic" else 0
        if np.any(local < margin) or np.any(local > cells-1-margin):
            raise ValueError("source outside the cell-center hull")
        base = np.floor(local).astype(int)
        t = local-base
        if method == "cubic":
            table, offsets = _spline(t), (-1,0,1,2)
        else:
            table, offsets = np.array([1-t,t]), (0,1)
        for delta in product(offsets, repeat=3):
            weight = np.prod([table[k+margin,j] for j,k in enumerate(delta)])
            if weight:
                index = tuple(base+delta)
                loads[index] = loads.get(index, 0.)+power*weight
    centers = (np.array(list(loads))+.5)*h
    powers = np.array(list(loads.values()))
    shift = (powers/powers.sum())@centers-(w/w.sum())@x
    return dict(points_m=centers, power_W=powers, widths_m=np.full_like(centers, h),
                centroid_shift_m=shift, power_error_W=float(powers.sum()-w.sum()))
