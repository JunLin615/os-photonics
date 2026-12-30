"""Thermal transfer from finite coatings to the support."""

from .film_loads import _finite


def tanhc(v):
    import numpy as np
    return np.divide(np.tanh(v), v, out=np.ones_like(v), where=v != 0)


def cap_response(*, support_argument, support_resistance, lateral_per_m2, omega, thickness_m,
                 conductivity_W_mK, capacity_J_m3K, contact_m2K_W, slices=None, source_depth_m=0.,
                 source_fractions=None):
    """Return per-incident-flux thermal responses of lateral cosine orders.

    support_argument is the complex diffusion wavenumber times height,
    support_resistance the support height divided by conductivity.
    The heat sheet lies source_depth_m inward from the exposed face.
    Alternatively source_fractions gives fractions of total heat in equal
    thickness cells from the exposed face, each with uniform generation.
    Optional slice means are yielded from the exposed side inward.
    """
    import numpy as np

    if (not all(_finite(x) and x > 0 for x in
                (support_resistance, thickness_m, conductivity_W_mK, capacity_J_m3K))
            or not all(_finite(x) and x >= 0 for x in (contact_m2K_W, omega))):
        raise ValueError("need positive thermal constants and nonnegative contact and frequency")
    if not _finite(source_depth_m) or not 0 <= source_depth_m <= thickness_m:
        raise ValueError("heat sheet outside coating")
    a, lateral = np.asarray(support_argument, complex), np.asarray(lateral_per_m2, float)
    if (a.shape != lateral.shape or not np.isfinite(a).all() or not np.isfinite(lateral).all()
            or np.any(lateral < 0) or np.any(a.real < 0) or np.any(a.imag < 0)):
        raise ValueError("need matching diffusion arguments and squared lateral wavenumbers")

    z = support_resistance*tanhc(a)
    base = z+contact_m2K_W
    resistance = thickness_m/conductivity_W_mK
    b = thickness_m*np.sqrt(lateral+1j*omega*capacity_J_m3K/conductivity_W_mK)
    if slices is not None and (type(slices) is not int or slices < 1):
        raise ValueError("need a positive integer number of thermal slices")
    if source_fractions is not None:
        if (source_depth_m != 0. or not isinstance(source_fractions, (tuple, list))
                or not all(_finite(p) and p >= 0 for p in source_fractions)
                or abs(sum(source_fractions)-1) > 1e-12):
            raise ValueError("supply normalized cell powers without a buried sheet")
        return _volume(z, base, resistance, b, slices, source_fractions)

    # Use homogeneous solutions scaled by the growing exponential
    # from the contact (left) and the insulated face (right).
    def scaled_sinhc(v):
        return np.divide(-np.expm1(-2*v), 2*v, out=np.ones_like(v), where=v != 0)

    def left(t):
        return base*(1+np.exp(-2*b*t))/2+resistance*t*scaled_sinhc(b*t)

    def right(t):
        return (1+np.exp(-2*b*(1-t)))/2

    s = 1-source_depth_m/thickness_m
    denominator = right(0)*(1+base*thickness_m*(conductivity_W_mK*lateral
                            +1j*omega*capacity_J_m3K)*tanhc(b))
    flux = np.exp(-b*s)*right(s)/denominator
    top = np.exp(-b*(1-s))*left(s)/denominator
    low, high = right(s)/denominator, left(s)/denominator

    def integral(u, v, below):
        length = v-u
        if length <= 0:
            return 0.
        center = (u+v)/2
        factor = length*scaled_sinhc(b*length/2)
        if below:
            return factor*low*left(center)*np.exp(-b*(s-v))
        return factor*high*right(center)*np.exp(-b*(u-s))

    def cell(u, v):
        # Split any interval crossing the derivative jump.
        return (integral(u, min(s, v), True)+integral(max(s, u), v, False))/(v-u)

    mean = cell(0., 1.)
    result = dict(flux_ratio=flux, mean_m2K_W=mean, top_m2K_W=top, support_m2K_W=z*flux)
    if not all(np.isfinite(x).all() for x in result.values()):
        raise ValueError("nonfinite cap response")
    if slices is not None:
        result["slices_m2K_W"] = (cell((i-1)/slices, i/slices) for i in range(slices, 0, -1))
    return result


def _volume(z, base, resistance, b, slices, powers):
    """Condense from the support outward, recover fluxes from the insulated face."""
    import numpy as np

    count, layers = len(powers), slices or 1
    # Union of both depth partitions in integer ticks, including non-nested grids.
    ticks = sorted(set(range(0, count*layers+1, count)) | set(range(0, count*layers+1, layers)))

    cache, cells = {}, []
    for lo, hi in zip(ticks, ticks[1:]):
        span = hi-lo
        if span not in cache:
            width = span/(count*layers)
            cache[span] = _factors(b*width, resistance*width)
        cells.append((lo//count, span/count, powers[lo//layers]*span/layers, 0., cache[span]))
    return _transport(z, base, cells, [1/layers]*layers, slices is not None)


def layered_response(*, support_argument, support_resistance, lateral_per_m2, omega,
                     layers, source_fractions):
    """Homogeneous cells from the exposed face inward, with contacts below each."""
    import numpy as np

    if (not _finite(support_resistance) or support_resistance <= 0 or not _finite(omega) or omega < 0
            or not isinstance(layers, (list, tuple)) or not layers
            or not isinstance(source_fractions, (list, tuple)) or len(source_fractions) != len(layers)
            or not all(_finite(v) and v >= 0 for v in source_fractions)
            or abs(sum(source_fractions)-1) > 1e-12):
        raise ValueError("match thermal layers to normalized heat shares")
    a, lateral = np.asarray(support_argument, complex), np.asarray(lateral_per_m2, float)
    if (a.shape != lateral.shape or not np.isfinite(a).all() or not np.isfinite(lateral).all()
            or np.any(lateral < 0) or np.any(a.real < 0) or np.any(a.imag < 0)):
        raise ValueError("need matching diffusion arguments and squared lateral wavenumbers")
    z = support_resistance*tanhc(a)
    cache, cells, thickness = {}, [], []
    keys = ("thickness_m", "conductivity_W_mK", "capacity_J_m3K", "contact_m2K_W")
    for j, (layer, power) in enumerate(zip(layers, source_fractions)):
        if not isinstance(layer, dict) or set(layer) != set(keys) or not all(map(_finite, layer.values())):
            raise ValueError("supply finite layer constants")
        d, k, c, contact = (layer[key] for key in keys)
        if min(d, k, c) <= 0 or contact < 0:
            raise ValueError("need positive layer properties and nonnegative contact")
        if (d, k, c) not in cache:
            x = d*np.sqrt(lateral+1j*omega*c/k)
            cache[d, k, c] = _factors(x, d/k)
        cells.append((j, 1., power, contact, cache[d, k, c]))
        thickness.append(d)
    total = sum(thickness)
    return _transport(z, z, cells, [d/total for d in thickness], True)


def _factors(x, r):
    import numpy as np

    decay = np.exp(-x)
    sech = 2*decay/(1+decay**2)
    t, half = tanhc(x), tanhc(x/2)
    # Mean of the zero-Dirichlet particular solution, in units of p*r.
    small = abs(x) < .01
    m = np.divide(1-half, x*x, out=np.zeros_like(x), where=~small)
    u = np.where(small, x*x, 0.)
    return sech, t, x*x*t/r, half, r, np.where(small, 1/12-u/120+17*u*u/20160, m)


def _transport(z, base, cells, weights, emit):
    import numpy as np

    impedance, offset = base, 0.
    history = []
    for j, share, p, contact, coeff in reversed(cells):
        below = impedance
        impedance = impedance+contact
        sech, t, g, half, r, _ = coeff
        # T = impedance*q + offset at each cut, q positive toward support.
        den = 1+g*impedance
        history.append((j, share, p, impedance, offset, below, coeff))
        offset = (sech*offset+p*t*(impedance+r*half/2))/den
        impedance = (impedance+r*t)/den

    top = temp = offset
    flux = 0.
    means = [0.]*len(weights)
    for j, share, p, impedance, offset, below, coeff in reversed(history):
        sech, t, g, half, r, m = coeff
        flux = (sech*flux+p*t-g*offset)/(1+g*impedance)
        bottom = impedance*flux+offset
        means[j] = means[j]+share*((temp+bottom)*half/2+p*r*m)
        temp = below*flux+offset
    result = dict(flux_ratio=flux, mean_m2K_W=sum(w*t for w, t in zip(weights, means)),
                  top_m2K_W=top, support_m2K_W=z*flux)
    if not all(np.isfinite(x).all() for x in (*result.values(), *means)):
        raise ValueError("nonfinite volume response")
    if emit:
        result["slices_m2K_W"] = iter(means)
    return result
