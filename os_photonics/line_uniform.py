"""Uniform neighborhoods of incident spectral atoms and a signed target response."""
from fractions import Fraction as F
from math import comb
from flint import arb, arb_poly


def transferred(moments, half_width):
    """First four exact moments under X=(1-h)t+hU, U uniform on [-1,1]."""
    h = F(half_width)
    mass, m, v, w = map(F, moments)
    a = 1-h
    if not 0 <= h <= 1:
        raise ValueError("require a normalized half-width in [0,1]")
    return mass, a*m, a*a*v+mass*h*h/3, a**3*w+a*m*h*h


def response(coefficients_N, mixing, bias):
    """Integrate over the target's uniform coordinate, leaving A(x)+rho(x)B(x)."""
    q, b = F(mixing), F(bias)
    if not coefficients_N or not 0 <= q <= 1 or abs(3*b) > 1:
        raise ValueError("require coefficients and a nonnegative broadening density")
    x = arb_poly([0, 1])
    previous, current = arb_poly([1]), x
    poly = arb_poly([coefficients_N[0]])
    for value in coefficients_N[1:]:
        poly += value*current
        previous, current = current, 2*x*current-previous
    a, slope = arb_poly(), arb_poly()
    for i in range(poly.degree()+1):
        for j in range(i+1):
            weight = comb(i, j)*(1-q)**j*q**(i-j)
            if (i-j) % 2:
                slope += poly[i]*arb(str(weight*3*b/(i-j+2)))*x**j
            else:
                a += poly[i]*arb(str(weight/(i-j+1)))*x**j
    return a, slope


def support(t, h, g):
    """Partition a uniform component at every change of the target ramp."""
    t, h, g = map(F, (t, h, g))
    if not -1 <= t <= 1 or not 0 <= h <= 1 or g < 0:
        raise ValueError("invalid normalized center or width")
    center = (1-h)*t
    left, right = center-h, center+h
    knots = sorted({left, right} | {u for u in (-g, F(0), g) if left < u < right})
    return list(zip(knots, knots[1:])) or [(center, center)]


def average(pair, t, half_width, transition):
    """Polynomial response of a single uniform incident component, in N before tail."""
    h, g = F(half_width), F(transition)
    a, b = pair
    total = arb(0)
    for u, v in support(t, h, g):
        mid = (u+v)/2
        rho = arb_poly([0, arb(str(1/g))]) if abs(mid) < g else arb_poly([(mid > 0)-(mid < 0)])
        poly = a+rho*b
        if not h:
            return poly(arb(str(u)))
        primitive = poly.integral()
        total += (primitive(arb(str(v)))-primitive(arb(str(u))))/arb(str(2*h))
    return total


def restore(points, target, half_width):
    """Enumerate extreme positive mixtures with prescribed moments 0..3.

    At least four distinct candidate centers are required. For h<1
    the transferred moment matrix is an invertible triangular transform
    of a Vandermonde matrix. Each vertex has at most four active centers.
    """
    from itertools import combinations
    from .line_metamer import moments

    t = sorted(map(F, points))
    h = F(half_width)
    values = tuple(map(F, target))
    if (not 0 <= h < 1 or len(t) < 4 or len(t) != len(set(t)) or t[0] < -1 or t[-1] > 1
            or len(values) != 4 or values[0] != 1):
        raise ValueError("require distinct normalized centers, unit mass and half-width below one")
    _, m, v, w = values
    a = 1-h
    latent = (F(1), m/a, (v-h*h/3)/a**2, (w-m*h*h)/a**3)
    results = {}
    for block in combinations(t, 4):
        weights = {}
        for center in block:
            # Apply the latent moment functional to a Lagrange cardinal cubic.
            x, y, z = (u for u in block if u != center)
            c = (-x*y*z, x*y+y*z+x*z, -(x+y+z), F(1))
            weight = sum(u*r for u, r in zip(c, latent))/((center-x)*(center-y)*(center-z))
            if weight < 0:
                break
            if weight:
                weights[center] = weight
        else:
            if transferred(moments(weights), h) != values:
                raise ArithmeticError("failed exact moment reconstruction")
            results[tuple(weights.items())] = weights
    return list(results.values())
