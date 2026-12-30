"""Positive-step transient envelope for independent film, support and contact errors."""
from functools import lru_cache

from .guided_tail_modes import WEIGHTS


@lru_cache(maxsize=16, typed=True)
def layer_modes(bits, radius_ppm, thickness_ppm=0):
    """Bound the residual on the film, relative to the actual front DC rise.

    Each layer's conductivity and volumetric heat capacity, and contact
    conductance, have separate constant multipliers in the same box.
    """
    from flint import arb, ctx
    if type(bits) is not int or bits != ctx.prec or bits < 64:
        raise ValueError("supply current precision of at least 64 bits")
    if type(radius_ppm) is not int or not 0 <= radius_ppm < 10**6:
        raise ValueError("invalid radius")
    from .guided_optical_phase import thickness_factor
    depth = thickness_factor(thickness_ppm)
    scale = arb(1, arb(radius_ppm)/10**6)
    rf = depth*arb('101e-9')/(arb('1.5')*arb('1e-8')*scale)
    cf = depth*arb('101e-9')*arb('1e-8')*1700000*scale
    rs, cs, rc = 100/scale, arb('1e-6')*scale, 10/scale
    # At the support entrance the DC/front ratio is at most rs/(rs+rc).
    ratio = 100*scale.upper()/(100*scale.upper()+10*scale.lower())
    n = 4096
    total = [arb(0)]*n
    film = arb(0)
    entries = []
    for j, weight in enumerate(WEIGHTS):
        a = arb(weight)/10**8
        v = (2*j+1)*arb.pi()/2*(1 if j%2 else arb('.997'))
        rate = v*v/(rs*cs)
        u = (rate*rf*cf).sqrt()
        flux = u*u.sin()/rf
        top = u.cos()-rc*flux

        def value(x):
            return top*(v*x).cos()-flux*rs*(v*x).sin()/v

        if not (a > 0 and rate > 0 and u > 0 and u < arb.pi()/2 and value(1) > 0):
            raise ArithmeticError("thermal mode boundary unresolved")
        cells = [value(arb(2*k+1, 1)/(2*n)) for k in range(n)]
        if j == 0:
            slow, minimum = cells, u.cos()
        film += a*u.cos()
        total = [s+a*c for s, c in zip(total, cells)]
        entries.append((rate.lower(), a))
    if not all(x > 0 for x in slow):
        raise ArithmeticError("first mode sign unresolved")
    # Add just enough of the positive first mode to dominate the
    # initial DC profile on each closed cell and throughout the film.
    extra = ((1-film)/minimum).max(0).upper()
    for k, (s, b) in enumerate(zip(total, slow)):
        gap = (1-arb(k)/n)*ratio-s
        extra = extra.max(gap/b).upper()
    if not extra.is_finite():
        raise ArithmeticError("initial comparison unresolved")
    entries[0] = entries[0][0], (entries[0][1]+extra).upper()
    return tuple(entries)


def layer_tail(elapsed, radius_ppm, thickness_ppm=0):
    """Dimensionless residual ceiling. Elapsed time in seconds."""
    from flint import arb, ctx
    t = arb(elapsed)
    if not (t.is_finite() and t >= 0):
        raise ValueError("nonnegative finite elapsed time required")
    return sum(a*(-rate*t).exp() for rate, a in layer_modes(ctx.prec, radius_ppm, thickness_ppm))
