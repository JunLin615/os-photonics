"""Axial force extrema under common and independent bounded phase changes."""
from flint import arb, ctx
from .radial_enclosure import _real


def _range(a, b, d):
    # F(x)=a cos(x)+b sin(x). A window shorter than pi contains at
    # most one derivative zero unless the function vanishes identically.
    if d.is_zero():
        return a
    c, s = d.cos(), d.sin()
    ends = (a*c-b*s).union(a*c+b*s)
    left, right = a*s+b*c, -a*s+b*c
    amplitude = (a*a+b*b).nonnegative_part().sqrt()
    if not (left < 0 or right > 0):
        ends = ends.union(amplitude)
    if not (left > 0 or right < 0):
        ends = ends.union(-amplitude)
    return ends


def extrema(*, lines_N, error_rad, bits=224):
    """Each pair is the weighted force at extra phases 0 and pi/2.

    Use incoherent spectral lines, equal counter amplitude and signed Arb
    forces. Include each line weight exactly once. Return intervals in N.
    """
    if (type(bits) is not int or not 96 <= bits <= 512 or not lines_N
            or any(len(row) != 2 or not all(isinstance(v, arb) and v.is_finite() for v in row)
                   for row in lines_N)):
        raise ValueError("require finite pairs of phase quadratures")
    with ctx.workprec(bits):
        d = _real(error_rad)
        if not 0 <= d < arb.pi()/2:
            raise ValueError("require a half width below pi/2")
        a, b = map(sum, zip(*lines_N))
        return dict(nominal_N=a, common_N=_range(a, b, d),
                    independent_N=sum(_range(u, v, d) for u, v in lines_N))
