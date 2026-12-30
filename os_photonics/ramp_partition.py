"""Sharp source-weighted limits for exact paired ramps on a spectral partition."""
from fractions import Fraction as F
from bisect import bisect_right
from .ramp_extrema import _block


def integrate(*, edges, means, knots, density):
    """Local falling/rising means and nonnegative continuous affine source pieces.

    Each window may straddle at most one source knot. Return extreme
    signed integrals and attaining piecewise constant responses.
    """
    e, k, p = [tuple(map(F, row)) for row in (edges, knots, density)]
    if (len(e) < 2 or len(k) < 2 or len(e) != len(means)+1 or len(k) != len(p)
            or min(p) < 0 or e[0] < k[0] or e[-1] > k[-1]
            or any(x >= y for v in (e, k) for x, y in zip(v, v[1:]))):
        raise ValueError("require covered increasing partition and source data")
    out = {key: dict(value=F(0), segments=[]) for key in ("lower", "upper")}
    slopes = [(b-a)/(v-u) for u, v, a, b in zip(k, k[1:], p, p[1:])]
    for lo, hi, pair in zip(e, e[1:], means):
        a, b = map(F, pair)
        if max(abs(a), abs(b)) > 1:
            raise ValueError("contrast outside [-1,1]")
        j = bisect_right(k, lo)-1
        if j+2 < len(k) and k[j+2] < hi:
            raise ValueError("more than one internal knot")
        knot = k[j+1]
        jump = slopes[j+1]-slopes[j] if knot < hi else F(0)

        def primitive(t):
            x = t-k[j]
            return p[j]*x+(slopes[j]*x*x+jump*max(0, t-knot)**2)/2

        for key, orientation in (("lower", 1), ("upper", -1)):
            sign = -orientation if jump < 0 else orientation
            u, v = _block((2+sign*(a+b))/4, (1+sign*b)/4)
            left, right = lo+u*(hi-lo), lo+v*(hi-lo)
            out[key]["value"] += sign*(2*(primitive(right)-primitive(left))-primitive(hi)+primitive(lo))
            out[key]["segments"].extend((x, y, level) for x, y, level in
                                        ((lo, left, -sign), (left, right, sign), (right, hi, -sign))
                                        if x < y)
    return out
