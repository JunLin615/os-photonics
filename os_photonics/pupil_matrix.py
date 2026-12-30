"""Characteristic-matrix transmission bounds for constant lossless pupil stacks."""
from math import cos, inf, isfinite, nextafter, pi, radians, sin, sqrt

from .sector_pupil import _interval, _number


class _Range:
    """Scalar interval with one-ulp expansion of arithmetic endpoints."""

    def __init__(self, lo, hi):
        self.lo = nextafter(lo, -inf)
        self.hi = nextafter(hi, inf)
        if not (isfinite(self.lo) and isfinite(self.hi)):
            raise ArithmeticError("matrix overflow")

    def __mul__(self, other):
        corners = (self.lo*other.lo, self.lo*other.hi, self.hi*other.lo, self.hi*other.hi)
        return _Range(min(corners), max(corners))

    def __add__(self, other):
        return _Range(self.lo+other.lo, self.hi+other.hi)

    def __sub__(self, other):
        return _Range(self.lo-other.hi, self.hi-other.lo)

    def square(self):
        a, b = self.lo**2, self.hi**2
        return _Range(0 if self.lo <= 0 <= self.hi else min(a, b), max(a, b))

    def inverse(self):
        if self.lo <= 0:
            raise ArithmeticError("unresolved positive denominator")
        return _Range(1/self.hi, 1/self.lo)

    def oscillation(self, function, derivative):
        if max(abs(self.lo), abs(self.hi)) > 1e6:
            raise ArithmeticError("large phase")
        center = (self.lo+self.hi)/2
        radius = max(center-self.lo, self.hi-center)
        delta = abs(derivative(center))*radius+radius*radius/2+1e-12
        value = function(center)
        return _Range(max(-1, value-delta), min(1, value+delta))


def _panel(layers, substrate, pol, angle_lo, angle_hi, k):
    h = _Range(sin(radians(angle_lo))-1e-13, sin(radians(angle_hi))+1e-13).square()

    def medium(index):
        n2 = _Range(index, index).square()
        q2 = n2-h
        if q2.lo <= 0:
            raise ArithmeticError("cutoff")
        q = _Range(sqrt(q2.lo), sqrt(q2.hi))
        return q, q if pol == "s" else n2*q.inverse()

    # Multiply matrices [[a, i b], [i c, d]] from air to substrate.
    a = d = _Range(1, 1)
    b = c = _Range(0, 0)
    for index, thickness in layers:
        q, y = medium(index)
        phase = k*q*_Range(thickness, thickness)
        x, z = phase.oscillation(cos, sin), phase.oscillation(sin, cos)
        u, v = z*y.inverse(), z*y
        a, b, c, d = a*x-b*v, a*u+b*x, c*x+d*v, d*x-c*u
    air, glass = medium(1)[1], medium(substrate)[1]
    product = air*glass
    den = (air*a+glass*d).square()+(c+product*b).square()
    power = _Range(4, 4)*product*den.inverse()
    lo, hi = max(0., power.lo-1e-9), min(1., power.hi+1e-9)
    return (lo, hi) if lo <= hi else (0., 1.)


def enclose(*, stack, polarization, angle_deg, wavelength_nm, scale_range=(1, 1), panels=16):
    """Enclose T for propagation from air across continuous angle, wavelength and scale."""
    if set(stack)-{"incident_n", "substrate_n", "layers"} or _number(stack.get("incident_n", 1)) != 1:
        raise ValueError("expected a semi-infinite stack in air")
    layers = [(float(_number(row["n"])), float(_number(row["thickness_nm"])))
              for row in stack.get("layers", [])]
    substrate = float(_number(stack["substrate_n"]))
    left, right = map(float, _interval(angle_deg))
    lo, hi = map(float, _interval(wavelength_nm))
    small, large = map(float, _interval(scale_range))
    if (polarization not in ("s", "p") or type(panels) is not int or panels < 1 or
            not 0 <= left <= right < 90 or min(lo, small, substrate) <= 0 or
            any(n <= 0 or d < 0 for n, d in layers)):
        raise ValueError("require positive constant indices, wavelength and scale, and incidence below 90°")
    try:
        k = _Range(2*pi, 2*pi)*_Range(small, large)*_Range(lo, hi).inverse()
        edges = [left]+[left+(right-left)*i/panels for i in range(1, panels)]+[right]
        results = [_panel(layers, substrate, polarization, a, b, k) for a, b in zip(edges, edges[1:])]
        return min(a for a, _ in results), max(b for _, b in results)
    except ArithmeticError:
        return 0., 1.
