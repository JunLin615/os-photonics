"""Exact positive scale factors preserving linear cube and clock observations."""
from fractions import Fraction as F
from itertools import product


def equivalent(*, clock, lifetime, power, conductivity, capacity):
    """Return coordinate projections and attaining points of one equivalent family.

    All inputs are intervals of ratios to a fixed model. Require the same
    dimensionless ages, steady temperature scale and standard decay rate.
    """
    intervals = [tuple(map(F, pair)) for pair in (clock, lifetime, power, conductivity, capacity)]
    if any(not 0 < a <= b for a, b in intervals):
        raise ValueError("require ordered strictly positive ratios")
    x, y, z, w, c = intervals
    time = max(x[0], y[0]), min(x[1], y[1])
    heat = max(z[0], w[0]), min(z[1], w[1])
    # In log coordinates this is a rectangle intersected with a strip.
    # Evaluate vertices directly as rational products and quotients.
    candidates = set(product(time, heat))
    for m in c:
        candidates.update((f, m/f) for f in time)
        candidates.update((m/k, k) for k in heat)
    points = [dict(clock=f, lifetime=f, power=k, conductivity=k, capacity=f*k)
              for f, k in sorted(candidates) if time[0] <= f <= time[1] and heat[0] <= k <= heat[1]
              and c[0] <= f*k <= c[1]]
    if not points:
        return dict(status="incompatible", vertices=[])
    ranges = {key: (min(p[key] for p in points), max(p[key] for p in points))
              for key in points[0]}
    return dict(status="equivalent", ranges=ranges, vertices=points)
