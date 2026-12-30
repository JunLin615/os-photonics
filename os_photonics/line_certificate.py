"""Continuous lower bounds on oriented force after signed spectral broadening."""
from math import comb
from flint import arb, arb_poly
from .radial_enclosure import _real


def _powers(coeff):
    x = arb_poly([0, 1])
    a, b = arb_poly([1]), x
    result = a*coeff[0]+b*coeff[1]
    for c in coeff[2:]:
        a, b = b, 2*x*b-a
        result += c*b
    return result.coeffs()


def _integral(coeff, q, b):
    # Conditional density (1+3bu)/2, x=(1-q)t+qu.
    result = [arb(0)]*len(coeff)
    for j, c in enumerate(coeff):
        for k in range(j+1):
            moment = 3*b/(k+2) if k % 2 else arb(1)/(k+1)
            result[j-k] += c*comb(j, k)*(1-q)**(j-k)*q**k*moment
    return arb_poly(result)


def sample(*, model, mixing, bias_range, segments):
    """One grid on each half, with both one-sided limits at zero."""
    if type(segments) is not int or segments < 1 or len(bias_range) != 2:
        raise ValueError("require a positive grid and bias endpoints")
    q = _real(mixing)
    bounds = list(map(_real, bias_range))
    if not 0 <= q <= 1 or not all(abs(3*b) <= 1 for b in bounds):
        raise ValueError("invalid signed density")
    if (len(model["coefficients_N"]) < 2
            or not all(isinstance(x, arb) and x.is_finite() for x in model["coefficients_N"])
            or not isinstance(model["remainder_N"], arb) or not model["remainder_N"].is_finite()
            or not model["remainder_N"] >= 0):
        raise ValueError("require a finite force polynomial and nonnegative residual")
    coeff = _powers(model["coefficients_N"])
    points, values = [], []
    curvature = arb(0)
    for side in (-1, 1):
        grid = [side*arb(i)/segments for i in range(segments+1)]
        points.extend(grid)
        polys = [_integral(coeff, q, side*b) for b in bounds]
        for poly in polys:
            limit = sum((abs(c) for c in poly.derivative().derivative().coeffs()), arb(0))
            curvature = max(curvature, limit.upper())
        values.extend(polys[0](x).union(polys[1](x)) for x in grid)
    return dict(points=points, values_N=values, curvature_N=curvature,
                remainder_N=model["remainder_N"], segments=segments)


def lower(*, grid, limits, direction, slopes_N):
    """Recheck a proposed polynomial against the continuous domain."""
    if type(direction) is not int or direction not in (1, -1) or len(slopes_N) != 3:
        raise ValueError("require a sign and three cubic coefficients")
    if any(len(limits[key]) != 2 or not -1 <= limits[key][0] <= limits[key][1] <= 1
           for key in ("normalized_mean", "second", "third")):
        raise ValueError("require ordered normalized moment intervals")
    a, b, c = map(_real, slopes_N)
    residual = min((direction*y-x*(a+x*(b+x*c))).lower()
                   for x, y in zip(grid["points"], grid["values_N"]))
    cost = (grid["curvature_N"]+2*abs(b)+6*abs(c))/(8*grid["segments"]**2)
    expectation = sum(coef*arb(lo).union(arb(hi)) for coef, (lo, hi) in zip(
        (a, b, c), (limits["normalized_mean"], limits["second"], limits["third"])))
    return (residual-cost-grid["remainder_N"]+expectation).lower()


def fixed_bias(*, model, limits, mixing, segments, direction, proposals, floor_N):
    """Recheck two endpoint proposals for one common bias over the full spectrum.

    Supply pairs (bias, slopes_N) in either order. The coefficients
    can differ at the endpoints because each is an independent lower bound.
    """
    floor = _real(floor_N)
    if not floor >= 0 or len(proposals) != 2:
        raise ValueError("require a nonnegative force floor and two endpoint proposals")
    bounds = []
    for bias, slopes in proposals:
        grid = sample(model=model, mixing=mixing, bias_range=[bias]*2, segments=segments)
        bounds.append(lower(grid=grid, limits=limits, direction=direction, slopes_N=slopes))
    value = min(bounds)
    return dict(lower_N=value, endpoints_N=bounds, status="excluded" if value > floor else "unresolved")
