"""Curvature control for residuals observed through two linear ramps."""
from fractions import Fraction as F
from math import comb
from .ramp_shape import _hull


def coefficients(*, edges, knots, density):
    """Cell coefficients for falling/rising mean errors and a curvature bound.

    The continuous source density is linear between knots. A row gives
    signed ramp sensitivities, then the absolute curvature sensitivity.
    """
    e, k, p = [list(map(F, v)) for v in (edges, knots, density)]
    if (len(e) < 2 or len(k) < 2 or len(k) != len(p) or e[0] != k[0] or e[-1] != k[-1]
            or any(a >= b for v in (e, k) for a, b in zip(v, v[1:]))):
        raise ValueError("need matching domains and increasing partitions")
    slopes = [(q-r)/(y-x) for x, y, r, q in zip(k, k[1:], p, p[1:])]
    result = []
    for a, b in zip(e, e[1:]):
        h = b-a
        left, right = p[0]+slopes[0]*(a-k[0]), p[0]+slopes[0]*(b-k[0])
        rem = F(0)
        for x, u, v in zip(k[1:], slopes, slopes[1:]):
            jump = v-u
            if x <= a:
                left += jump*(a-x)
                right += jump*(b-x)
            elif x < b:
                c = (x-a)/h
                # Endpoint values of the affine L2 projection of (t-c)+.
                left -= h*jump*c*(1-c)**2
                right += h*jump*(1+c)*(1-c)**2
                rem += abs(jump)*h**4*c**2*(1-c)**2/24
        result.append((h*left/2, h*right/2, rem))
    return result


def derivative(poly):
    return [i*c for i, c in enumerate(poly) if i]


def bump():
    """Power coefficients of d²/dt² [t⁵(1-t)⁵] on the unit cell."""
    return derivative(derivative([F(0)]*5+[F((-1)**i*comb(5, i)) for i in range(6)]))


def peak(poly):
    """Absolute Bernstein bound on [0,1]."""
    return max(abs(x) for j in range(16) for x in _hull(poly, F(j, 16), F(j+1, 16)))
