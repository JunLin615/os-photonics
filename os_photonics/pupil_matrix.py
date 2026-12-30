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

    def root(self):
        if self.lo <= 0:
            raise ArithmeticError("cutoff")
        return _Range(sqrt(self.lo), sqrt(self.hi))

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


class _Taylor:
    """First derivatives in angle coordinate, line center and signed detuning."""

    __slots__ = "v", "x", "y", "z", "error", "radius"

    def __init__(self, value, x=0., y=0., z=0., error=0.):
        self.v, self.x, self.y, self.z = value, x, y, z
        size = abs(x)+abs(y)+abs(z)
        self.error = error+1e-14*(1+abs(value)+size)
        self.radius = size+self.error
        if not isfinite(self.radius):
            raise ArithmeticError("unresolved remainder")

    def __add__(a, b):
        return _Taylor(a.v+b.v, a.x+b.x, a.y+b.y, a.z+b.z, a.error+b.error)

    def __sub__(a, b):
        return _Taylor(a.v-b.v, a.x-b.x, a.y-b.y, a.z-b.z, a.error+b.error)

    def __mul__(a, b):
        return _Taylor(a.v*b.v, a.x*b.v+a.v*b.x, a.y*b.v+a.v*b.y, a.z*b.v+a.v*b.z,
                       abs(a.v)*b.error+abs(b.v)*a.error+a.radius*b.radius)

    def square(self):
        return self*self

    def _compose(self, value, slope, curvature):
        return _Taylor(value, slope*self.x, slope*self.y, slope*self.z,
                       abs(slope)*self.error+curvature*self.radius*self.radius/2)

    def inverse(self):
        if self.v <= self.radius:
            raise ArithmeticError("unresolved positive denominator")
        return self._compose(1/self.v, -1/self.v**2, 2/(self.v-self.radius)**3)

    def root(self):
        if self.v <= self.radius:
            raise ArithmeticError("cutoff")
        return self._compose(sqrt(self.v), .5/sqrt(self.v), .25/(self.v-self.radius)**1.5)

    def oscillation(self, function, derivative):
        if abs(self.v)+self.radius > 1e6:
            raise ArithmeticError("large phase")
        return self._compose(function(self.v), derivative(self.v), 1)


def _propagate(layers, substrate, pol, h, k, constant):
    def medium(index):
        n2 = constant(index).square()
        q = (n2-h).root()
        return q, q if pol == "s" else n2*q.inverse()

    # Multiply matrices [[a, i b], [i c, d]] from air to substrate.
    a = d = constant(1)
    b = c = constant(0)
    for index, thickness in layers:
        q, y = medium(index)
        phase = k*q*constant(thickness)
        x, z = phase.oscillation(cos, lambda value: -sin(value)), phase.oscillation(sin, cos)
        u, v = z*y.inverse(), z*y
        a, b, c, d = a*x-b*v, a*u+b*x, c*x+d*v, d*x-c*u
    air, glass = medium(1)[1], medium(substrate)[1]
    product = air*glass
    den = (air*a+glass*d).square()+(c+product*b).square()
    return constant(4)*product*den.inverse()


def _panel(layers, substrate, pol, angle_lo, angle_hi, k):
    h = _Range(sin(radians(angle_lo))-1e-13, sin(radians(angle_hi))+1e-13).square()
    power = _propagate(layers, substrate, pol, h, k, lambda x: _Range(x, x))
    lo, hi = max(0., power.lo-1e-9), min(1., power.hi+1e-9)
    return (lo, hi) if lo <= hi else (0., 1.)


def _inputs(stack, polarization, angle_deg, wavelength_nm, scale_range, panels):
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
    return layers, substrate, left, right, lo, hi, small, large


def enclose(*, stack, polarization, angle_deg, wavelength_nm, scale_range=(1, 1), panels=16):
    """Enclose T for propagation from air across continuous angle, wavelength and scale."""
    layers, substrate, left, right, lo, hi, small, large = _inputs(
        stack, polarization, angle_deg, wavelength_nm, scale_range, panels)
    try:
        k = _Range(2*pi, 2*pi)*_Range(small, large)*_Range(lo, hi).inverse()
        edges = [left]+[left+(right-left)*i/panels for i in range(1, panels)]+[right]
        results = [_panel(layers, substrate, polarization, a, b, k) for a, b in zip(edges, edges[1:])]
        return min(a for a, _ in results), max(b for _, b in results)
    except ArithmeticError:
        return 0., 1.


def paired(*, stack, polarization, angle_deg, center_nm, excursion_nm, scale_range=(1, 1), panels=16):
    """Enclose mean transmission at wavelengths center ± detuning for one ray."""
    layers, substrate, left, right, lo, hi, small, large = _inputs(
        stack, polarization, angle_deg, center_nm, scale_range, panels)
    spread = float(_number(excursion_nm))
    if not 0 <= spread < lo:
        raise ValueError("require nonnegative excursion below the smallest center")
    try:
        # In a constant-index stack, scaling all thicknesses divides
        # both center and signed detuning by exactly the same factor.
        a, b = lo/large, hi/small
        line = _Taylor((a+b)/2, y=(b-a)/2, z=spread/small)
        k = _Taylor(2*pi)*line.inverse()
        first, last = sin(radians(left))**2-1e-12, sin(radians(right))**2+1e-12
        radius = (last-first)/(2*panels)
        low, high = 1., 0.
        for i in range(panels):
            h = _Taylor(first+(2*i+1)*radius, x=radius)
            t = _propagate(layers, substrate, polarization, h, k, _Taylor)
            # Opposite detunings cancel only the linear z coefficient.
            width = abs(t.x)+abs(t.y)+t.error+1e-9
            low, high = min(low,t.v-width), max(high,t.v+width)
        if low > 1 or high < 0:
            return 0., 1.
        return max(0., low), min(1., high)
    except ArithmeticError:
        return 0., 1.
