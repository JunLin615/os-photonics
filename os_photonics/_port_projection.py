"""Exact projection on 3D half-spaces clipped to the unit ball."""
from fractions import Fraction
from math import gcd, lcm


def plane(row):
    """Clear rational denominators once for a fixed observed half-space."""
    (x, y, z), b = row
    values = (x, y, z, b)
    k = lcm(*(v.denominator for v in values))
    p = tuple(v.numerator*(k//v.denominator) for v in values)
    g = gcd(*p) or 1
    return tuple(v//g for v in p)


def _cross(a, b):
    x, y, z = a
    i, j, k = b
    return y*k-z*j, z*i-x*k, x*j-y*i


def _dot(a, b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def _project(rows, stop, center, normals):
    # A point (x,y,z,d) represents (x,y,z)/d with d positive.
    # Project from the affine origin, not the last feasible iterate.
    point = center
    for i in range(stop):
        ax, ay, az, bound = rows[i]
        x, y, z, d = point
        if ax*x+ay*y+az*z <= bound*d:
            continue
        a = ax, ay, az
        if not normals:
            v = a
        elif len(normals) == 1:
            n = normals[0]
            v = _cross(n, _cross(a, n))
        elif len(normals) == 2:
            v = _cross(*normals)
        else:
            return None
        # v lies in the current affine tangent and is parallel to the
        # new projected normal. A zero slope means parallel exclusion.
        slope = _dot(a, v)
        if not slope:
            return None
        numerator = bound*center[3]-_dot(a, center)
        q = tuple(slope*c+numerator*t for c, t in zip(center, v))
        denominator = center[3]*slope
        if _dot(q, q) > denominator**2:
            return None
        g = gcd(*q, denominator)
        if denominator < 0:
            g = -g
        origin = tuple(c//g for c in (*q, denominator))
        point = _project(rows, i, origin, normals+(a,))
        if point is None:
            return None
    return point


def nearest(rows):
    p = _project(rows, len(rows), (0, 0, 0, 1), ())
    if p is None:
        return None
    return tuple(Fraction(x, p[3]) for x in p[:3])


def _common(values):
    d = lcm(*(x.denominator for x in values))
    return tuple(x.numerator*(d//x.denominator) for x in values), d


def envelope(rows, sign):
    """Exact extremum of an append-only list of rational affine functions."""
    cache = []

    def evaluate(state):
        for c, u in rows[len(cache):]:
            cache.append(_common((c, *u)))
        vector, denominator = _common((1, *state))
        best = None
        for row, (v, d) in zip(rows, cache):
            n = sum(x*y for x, y in zip(vector, v))
            if best is not None:
                diff = sign*(n*scale-numerator*d)
                # Keep the original lexicographic tie break.
                if diff < 0 or (not diff and (row <= best if sign > 0 else row >= best)):
                    continue
            best, numerator, scale = row, n, d
        return Fraction(numerator, denominator*scale), *best

    return evaluate
