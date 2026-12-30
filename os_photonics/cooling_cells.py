"""Map interior point powers onto uniform cubic cells."""
from itertools import product
import numpy as np


def _spline(t):
    """Cubic cardinal weights at indices floor(x) + (-1,0,1,2)."""
    return np.array([(1-t)**3, 4-6*t*t+3*t**3, 1+3*t+3*t*t-3*t**3, t**3])/6


_HALF = ((25,4,3,2,1,0), (500,305,150,75,40,25), (1350,1340,1210,960,710,500))


def _gaussian(t):
    """Six nonnegative weights matching Gaussian moments through degree five."""
    from math import comb
    table = np.array(_HALF)
    basis = np.array([comb(5,k)*t**k*(1-t)**(5-k) for k in range(6)])
    return np.vstack([table, table[::-1,::-1]])@basis/2400


def deposit(*, points_m, power_W, length_m, cells, method):
    """Return uniform source boxes plus centroid diagnostics, no boundary extrapolation."""
    x, w = np.asarray(points_m, float), np.asarray(power_W, float)
    if (type(cells) is not int or cells < 1 or not 0 < length_m < np.inf
            or method not in ("nearest", "linear", "cubic", "gaussian5") or not w.size or x.shape != (w.size, 3)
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
        margin = {"linear":0, "cubic":1, "gaussian5":2}[method]
        if np.any(local < margin) or np.any(local > cells-1-margin):
            raise ValueError("source outside the cell-center hull")
        base = np.floor(local).astype(int)
        t = local-base
        if method == "gaussian5":
            table, offsets = _gaussian(t), range(-2,4)
        elif method == "cubic":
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


def folded(*, points_m, power_W, length_m, cells, odd_bath=True):
    """Equivalent image weights, not physical deposition. Even bath is a control."""
    x, w = np.asarray(points_m, float), np.asarray(power_W, float)
    if (type(cells) is not int or cells < 4 or type(odd_bath) is not bool
            or not 0 < length_m < np.inf or w.ndim != 1 or not w.size or x.shape != (w.size, 3)
            or not np.all((x >= 0) & (x <= length_m)) or not np.all(w >= 0)
            or not 0 < w.sum() < np.inf):
        raise ValueError("expected covered point powers and at least four cells")
    step = length_m/cells
    if not step > 0:
        raise ArithmeticError("unresolved grid spacing")

    def axis_weights(value, odd):
        local = value/length_m*cells-.5
        base = int(np.floor(local))
        weights = {}
        for i, v in zip(range(base-1, base+3), _spline(local-base)):
            j = -1-i if i < 0 else 2*cells-1-i if i >= cells else i
            weights[j] = weights.get(j, 0.)+(-v if i < 0 and odd else v)
        if min(weights.values()) < 0:
            raise ArithmeticError("unresolved image cancellation")
        return weights

    loads = {}
    removed = []
    for point, watts in zip(x, w):
        axes = [axis_weights(v, j == 2 and odd_bath) for j, v in enumerate(point)]
        # A lower ghost center is reflected with opposite sign. Its
        # contribution to the loss of total weight is twice its mass.
        z = point[2]/length_m*cells-.5
        k = int(np.floor(z))
        lost = 2*sum(v for i,v in zip(range(k-1, k+3), _spline(z-k)) if i < 0)
        removed.append(watts*lost if odd_bath else 0.)
        for index in product(*axes):
            mass = watts*np.prod([a[i] for a,i in zip(axes,index)])
            loads[index] = loads.get(index, 0.)+mass
    centers = (np.array(list(loads))+.5)*step
    return dict(equivalent=dict(points_m=centers, power_W=np.array(list(loads.values())),
                                widths_m=np.full_like(centers, step)),
                cancelled_W=removed, input_W=float(w.sum()))
