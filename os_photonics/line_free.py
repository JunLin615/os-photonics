"""Exact free-center feasibility for identically broadened spectral components."""
from fractions import Fraction as F

from .line_metamer import moments


def _parameters(half_width, shape):
    h = F(half_width)
    if not 0 <= h <= 1 or shape not in ("uniform", "triangle"):
        raise ValueError("require half-width in [0,1] and uniform or triangle shape")
    return 1-h, h*h/(3 if shape == "uniform" else 6)


def broaden(centers, half_width, shape):
    """Moments 0..3 of X=(1-h)t+hU for normalized positive center masses."""
    a, variance = _parameters(half_width, shape)
    weights = {F(t): F(p) for t, p in centers.items()}
    if (len(weights) != len(centers) or sum(weights.values()) != 1 or
            any(abs(t) > 1 or p <= 0 for t, p in weights.items())):
        raise ValueError("require distinct normalized centers and positive unit mass")
    mass, m, v, w = moments(weights)
    return mass, a*m, a*a*v+variance, a**3*w+3*a*m*variance


def witness(target, half_width, shape):
    """Return a sparse rational center distribution or None for impossibility.

    U has density 1/2 (uniform) or 1-|u| (triangle) on [-1,1].
    With h and shape fixed, t may have any probability law on [-1,1].
    The returned distribution matches moments, without optimizing force.
    """
    a, variance = _parameters(half_width, shape)
    values = tuple(map(F, target))
    if len(values) != 4 or values[0] != 1:
        raise ValueError("require raw moments 0..3 with unit mass")
    if not a:
        return {F(0): F(1)} if values == (1, 0, variance, 0) else None
    _, mean, second, third = values
    m, v, w = mean/a, (second-variance)/a**2, (third-3*mean*variance)/a**3
    if not m*m <= v <= 1:
        return None
    left, right = (1-m)/2, (1+m)/2
    weights = {}
    if v == 1:
        if w != m:
            return None
    else:
        # The mean under weight (1-t^2) must lie strictly inside.
        c = (m-w)/(1-v)
        if abs(c) >= 1:
            return None
        weights[c] = (1-v)/(1-c*c)
        # Endpoint weights equal E[(1±t)(t-c)^2] / (2(±1-c)^2).
        left -= weights[c]*(1-c)/2
        right -= weights[c]*(1+c)/2
    if min(left, right) < 0:
        return None
    for endpoint, weight in ((-1, left), (1, right)):
        if weight:
            weights[F(endpoint)] = weight
    if broaden(weights, half_width, shape) != values:
        raise ArithmeticError("failed exact reconstruction")
    return weights


def triangle_red(centers, half_width, ramp):
    """Exact red fraction for a centered linear splitter clipped at ±ramp.

    X has the triangular mixture used by broaden. The red response rises
    from zero at -ramp to one at +ramp and saturates beyond both ends.
    """
    h, r = F(half_width), F(ramp)
    if not 0 < h <= 1 or r <= 0:
        raise ValueError("require triangular half-width in (0,1] and positive ramp")
    broaden(centers, h, "triangle")

    def hinge(z):
        # Twice integrate the positive part against the two uniform
        # summands of a triangular variate, each of full width h.
        return (max(0, z+h)**3-2*max(0, z)**3+max(0, z-h)**3)/(6*h*h)

    def red(c):
        return (hinge(c+r)-hinge(c-r))/(2*r)

    return sum(F(p)*red((1-h)*F(t)) for t, p in centers.items())
