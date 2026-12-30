"""Uniform monitor-coordinate errors with identical apparent spectra."""
from fractions import Fraction as F

from flint import arb, arb_poly

from .line_common_phase import phase_interval
from .radial_enclosure import _real


def slope(*, cosine, sine, remainder_N, transition, radius_rad, panels):
    """Bound force change per normalized coordinate plus uniform tail.

    Both candidates share the exact apparent law and phase offset.
    Each true coordinate can differ from its apparent coordinate by at
    most d, staying inside [-1,1]. Half the absolute force difference
    is bounded by d*slope_N + residual_N. No tail derivative is used.
    """
    g = F(transition)
    r = _real(radius_rad)
    rem = remainder_N if isinstance(remainder_N, arb) else _real(remainder_N)
    if (g <= 0 or type(panels) is not int or panels <= 0 or not rem.is_finite()
            or not rem >= 0 or not 0 <= r < arb.pi()/2):
        raise ValueError("invalid transition, panels, force remainder or phase radius")
    knots = {F(2*i, panels)-1 for i in range(panels+1)}
    nodes = sorted(knots | ({-g, g} if g < 1 else set()))
    ramp = arb_poly([0, arb(str(1/g))])
    parts = [[(a+rho*b).derivative() for a, b in (cosine, sine)] for rho in (-1, ramp, 1)]
    limit = arb(0)
    for lo, hi in zip(nodes, nodes[1:]):
        a, b = parts[0 if hi <= -g else 2 if lo >= g else 1]
        x = arb(str(lo)).union(arb(str(hi)))
        local = phase_interval(a(x), b(x), radius_rad)
        limit = max(limit, abs(local).upper())
    return dict(slope_N=limit, residual_N=(rem*(1+r.sin().upper())).upper())
