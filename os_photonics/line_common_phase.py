"""Common phase offset over an incident band, given two quadrature bounds."""
from flint import arb

from .radial_enclosure import _real


def phase_interval(cosine, sine, radius_rad):
    """Enclose A cos(delta) + B sin(delta) in a symmetric phase interval.

    A and B may be correlated. On either side of zero the sine has a
    fixed sign and the cosine is nonnegative. Enclose each corner's
    extremum at an endpoint or a stationary point within that side.
    """
    r = _real(radius_rad)
    if not 0 <= r < arb.pi()/2:
        raise ValueError("require a nonnegative common phase radius below pi/2")

    def maximum(a, b):
        slope = abs(b).upper()
        x = a.upper()
        edge = x*r.cos()+slope*r.sin()
        if x <= 0 or slope*r.cos() > x*r.sin():
            return edge
        return (x*x+slope*slope).sqrt()

    return (-maximum(-cosine, sine)).union(maximum(cosine, sine))
