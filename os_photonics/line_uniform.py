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
