"""Finite-slope incident densities with piecewise linear target bias."""
from fractions import Fraction as F

from flint import arb, arb_poly

from .line_free import broaden
from .line_uniform import restore, support


def vertices(points, target, half_width):
    """Positive vertices on fixed candidate centers, all sharing 0<h<1."""
    h = F(half_width)
    if not 0 < h < 1:
        raise ValueError("triangle reconstruction requires 0<h<1")
    values = tuple(map(F, target))
    mass, m, v, w = values
    # The uniform law has h²/6 more variance and the same centered skew.
    equivalent = mass, m, v+h*h/6, w+m*h*h/2
    result = restore(points, equivalent, h)
    if any(broaden(s, h, "triangle") != values for s in result):
        raise ArithmeticError("failed triangular moment reconstruction")
    return result


def average(pair, t, half_width, transition):
    """Integrate a line_uniform.response pair over a triangular component before tail."""
    t, h, g = map(F, (t, half_width, transition))
    if not h > 0:
        raise ValueError("positive triangular half-width required")
    a, b = pair
    c = (1-h)*t
    total = arb(0)
    for lo, hi in support(t, h, g):
        knots = [lo, c, hi] if lo < c < hi else [lo, hi]
        for u, v in zip(knots, knots[1:]):
            mid = (u+v)/2
            rho = (arb_poly([0, arb(str(1/g))]) if abs(mid) < g
                   else arb_poly([(mid > 0)-(mid < 0)]))
            slope = (1 if mid < c else -1)/h**2
            density = arb_poly([arb(str(1/h-c*slope)), arb(str(slope))])
            primitive = ((a+rho*b)*density).integral()
            total += primitive(arb(str(v)))-primitive(arb(str(u)))
    return total
