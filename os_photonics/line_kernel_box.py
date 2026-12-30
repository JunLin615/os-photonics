"""Signed broadening with one mixing fraction and local wavelength biases."""
from math import comb
from flint import arb, arb_poly
from .radial_enclosure import _real


def curves(model, points, bias_range):
    """At each incident atom form the two bias-endpoint polynomials in q."""
    low, high = map(_real, bias_range)
    if not (low <= high and abs(3*low) <= 1 and abs(3*high) <= 1):
        raise ValueError("require a nonnegative density at each bias endpoint")
    c = model["coefficients_N"]
    if not c or not points:
        raise ValueError("require a polynomial and support points")
    n = (len(c)+2)//2
    nodes = [arb.legendre_p_root(n, j, weight=True) for j in range(n)]

    def at(t):
        if not -1 <= t <= 1:
            raise ValueError("normalized support outside [-1,1]")
        sign = (t > 0)-(t < 0)
        x = arb(str(t))
        base, slope = arb_poly(), arb_poly()
        for u, w in nodes:
            y = arb_poly([x, u-x])
            a = b = arb_poly()
            for value in reversed(c[1:]):
                a, b = 2*y*a-b+value, a
            term = (y*a-b+c[0])*(w/2)
            base += term
            slope += term*(3*sign*u)
        return base+slope*low, base+slope*high

    return {t: at(t) for t in points}


def controls(poly, left, right, degree):
    """Power coefficients on the local unit interval to Bernstein ordinates."""
    if degree < poly.degree():
        raise ValueError("insufficient Bernstein degree")
    local = poly(arb_poly([left, right-left]))
    return [sum((local[j]*comb(i, j)/comb(degree, j) for j in range(i+1)), arb(0))
            for i in range(degree+1)]


def envelope(curve, weights, mixing_range, remainder_N):
    """One q shared across support, with a separate bias per wavelength."""
    lo, hi = map(_real, mixing_range)
    if not 0 <= lo <= hi <= 1 or not remainder_N >= 0 or not curve:
        raise ValueError("require a calibrated mixing interval and nonnegative force tail")
    degree = max(0, max(p.degree() for pair in curve.values() for p in pair))
    coefficients = [arb(0)]*(degree+1)
    total = arb(0)
    for t, mass in weights.items():
        weight = arb(str(mass))
        total += abs(weight)
        x, y = [controls(p, lo, hi, degree) for p in curve[t]]
        coefficients = [c+weight*a.union(b) for c, a, b in zip(coefficients, x, y)]
    hull = coefficients[0]
    for c in coefficients[1:]:
        hull = hull.union(c)
    return hull+arb(0, total*remainder_N)
