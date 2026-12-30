"""Enclose a ramp-modulated polynomial response from exact monitor means."""
from fractions import Fraction as F

from flint import arb, arb_poly


def certify(*, response, target, transition, ramp, red, coefficients, panels, remainder):
    """Enclose the expectation for any probability law on [-1,1].

    response is the polynomial pair A,B defining A+clip(x/g,-1,1)*B
    up to absolute remainder. Supply four raw moments including unit
    mass and one mean red fraction E[(1+clip(x/r,-1,1))/2]. The five
    coefficients multiply 1,x,x²,x³ and the red fraction respectively.
    Assumes these readings have a common underlying distribution.
    """
    m = tuple(map(F, target))
    if not isinstance(remainder, arb):
        remainder = arb(str(F(remainder)))
    p, r, g = map(F, (red, ramp, transition))
    c = tuple(map(F, coefficients))
    if (len(m) != 4 or m[0] != 1 or any(abs(v) > 1 for v in m)
            or len(c) != 5 or not 0 <= p <= 1 or min(r, g) <= 0
            or type(panels) is not int or panels < 1 or not remainder >= 0):
        raise ValueError("invalid moments, coefficients, widths, panels or residual")
    base = arb(str(sum(a*b for a, b in zip(c, m+(p,)))))
    a, b = response
    residual = a-arb_poly([arb(str(v)) for v in c[:4]])-arb(str(c[4]/2))
    x = arb_poly([0, 1])
    points = {F(2*i, panels)-1 for i in range(panels+1)}
    points = sorted(points | {z for z in (-g, g, -r, r) if abs(z) < 1})
    hull = None
    for left, right in zip(points, points[1:]):
        mid = (left+right)/2

        def slope(width):
            if abs(mid) < width:
                return x*arb(str(1/width))
            return arb_poly([1 if mid > 0 else -1])

        diff = residual+slope(g)*b-slope(r)*arb(str(c[4]/2))
        local = diff(arb_poly([arb(str(mid)), 1]))
        value = local(arb(0, arb(str((right-left)/2))))
        hull = value if hull is None else hull.union(value)
    return base+hull+arb(0, remainder)
