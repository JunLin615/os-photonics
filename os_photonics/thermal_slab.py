"""Mean rise in full cross-section slabs of an insulated thermal column."""
import numpy as np


def _mean_min(z, width, a, b):
    """Average min(S,V), S centered at z and V uniform on [a,b]."""
    # Split at a and b. The average over V is linear, quadratic, constant.
    lo, hi = z-width/2, z+width/2
    left, right = np.clip(lo, a, b), np.clip(hi, a, b)
    t = np.minimum(hi, a)
    d = np.maximum(0, t-lo)
    mid = (left+right)/2
    var = (right-left)**2/12
    integral = (d*((lo+t)/2)
                +(right-left)*(mid-((mid-a)**2+var)/(2*(b-a)))
                +np.maximum(0, hi-np.maximum(lo, b))*((a+b)/2))
    value = np.minimum(z, b)-np.clip(z-a, 0, b-a)**2/(2*(b-a))
    return np.divide(integral, hi-lo, out=value, where=hi > lo)


def observe(*, depth_m, power_W, height_m, area_m2, conductivity_W_mK, slabs_m,
            widths_m=0., orders=()):
    """Analytic continuum rise and optional truncated sine sums in K.

    Depth is measured from the isothermal face. The opposite face and
    sides are insulated. Each source has integrated watts and is uniform
    over a full depth width or concentrated at a depth for zero width.
    The absolute tail bound excludes floating-point and source errors.
    """
    z, power, slabs, widths = [np.asarray(x, float) for x in
                               (depth_m, power_W, slabs_m, widths_m)]
    h = height_m
    orders = tuple(orders)
    if (not all(0 < x < np.inf for x in (h, area_m2, conductivity_W_mK))
            or z.ndim != 1 or not len(z) or power.shape != z.shape
            or widths.shape not in ((), z.shape) or slabs.ndim != 2
            or slabs.shape[1] != 2 or not len(slabs)
            or not all(np.isfinite(x).all() for x in (z, power, slabs, widths))
            or np.any(power < 0) or np.any(widths < 0)
            or np.any((z < 0) | (z > h))
            or np.any(widths/2 > np.minimum(z, h-z)+8*np.spacing(h))
            or np.any((slabs < 0) | (slabs > h)) or np.any(slabs[:, 0] >= slabs[:, 1])
            or any(type(n) is not int or n <= 0 for n in orders)):
        raise ValueError("invalid thermal column, sources, slabs or truncation orders")
    factor = h/(area_m2*conductivity_W_mK)
    z, widths, slabs = z/h, widths/h, slabs/h
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        direct = np.array([power@_mean_min(z, widths, a, b) for a, b in slabs])*factor
        sums, tails = {}, {}
        if orders:
            mean = slabs.mean(axis=1)
            size = slabs[:, 1]-slabs[:, 0]
            # Stream terms so memory need not scale as sources times modes.
            total = np.zeros_like(mean)
            for i in range(max(orders)):
                f = i+.5
                wave = np.pi*f
                source = power@(np.sin(wave*z)*np.sinc(f*widths/2))
                total += 2*factor*source*np.sin(wave*mean)*np.sinc(f*size/2)/wave**2
                if i+1 in orders:
                    sums[i+1] = total.copy()
                    tails[i+1] = 2*factor*power.sum()/(np.pi**3*size*(i+1)**2)
    if not all(np.isfinite(v).all() for v in (direct, *sums.values(), *tails.values())):
        raise ArithmeticError("unresolved thermal column")
    return dict(rise_K=direct, series_K=sums, tail_K=tails)
