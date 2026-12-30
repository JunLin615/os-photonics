"""Shared calibration of simultaneous complementary analyzer counts."""
from fractions import Fraction
from itertools import combinations
from math import isfinite, lcm


def _interval(pair):
    if (not isinstance(pair, (list, tuple)) or len(pair) != 2
            or not all(type(x) in (int, float) and isfinite(x) for x in pair)
            or pair[1] < pair[0]):
        raise ValueError("expected finite closed interval")
    return tuple(Fraction(str(x)) for x in pair)


def _integer_plane(row):
    scale = lcm(*(x.denominator for x in row))
    return tuple(int(x * scale) for x in row)


def _vertices(conditions):
    # Planes p*r + q*a + s*b <= k. Integer Cramer determinants keep
    # zero-width calibrations and boundary contacts exact during clipping.
    planes = list(dict.fromkeys(map(_integer_plane, conditions)))
    result = set()
    for (p,q,s,k), (v,w,x,y), (i,j,m,n) in combinations(planes, 3):
        u, t, h = w*m-x*j, x*i-v*m, v*j-w*i
        d = p*u+q*t+s*h
        if not d:
            continue
        r = k*u+y*(s*j-q*m)+n*(q*x-s*w)
        a = k*t+y*(p*m-s*i)+n*(s*v-p*x)
        b = k*h+y*(q*i-p*j)+n*(p*w-q*v)
        if d < 0:
            r,a,b,d = -r,-a,-b,-d
        if all(P*r+Q*a+S*b <= K*d for P,Q,S,K in planes):
            result.add((Fraction(r,d), Fraction(a,d), Fraction(b,d)))
    return sorted(result)


def _calibration(point):
    r,a,b = point
    return dict(gain_ratio=float(r), dark_T=float(a), dark_C=float(b/r))


def _share(point, T, C):
    r,a,b = point
    return (T-a)/(T-a+r*C-b)


def compare(*, source, gain_ratio, dark_T, dark_C, readings):
    """Bound each held T share with fit-only calibration and test joint agreement.

    T and C are simultaneous analyzer and complementary counts. gain_ratio
    is the T gain divided by the C gain. See docs/res2.md for conventions.
    """
    if (not isinstance(source, str) or not source.strip()
            or not isinstance(readings, list) or not 2 <= len(readings) <= 32
            or {row["split"] for row in readings} != {"fit", "holdout"}):
        raise ValueError("expected provenance and 2–32 fit and holdout rows")
    r0,r1 = _interval(gain_ratio)
    a0,a1 = _interval(dark_T)
    c0,c1 = _interval(dark_C)
    if r0 <= 0:
        raise ValueError("expected positive T/C gain ratio")
    report = dict(source=source, gain_ratio=gain_ratio, dark_T=dark_T, dark_C=dark_C)
    # Coordinates (r, a, b) = (gain ratio, dark T, r * dark C).
    fit = [(-1,0,0,-r0), (1,0,0,r1), (0,-1,0,-a0), (0,1,0,a1),
           (c0,0,-1,0), (-c1,0,1,0)]
    held = []
    for index,row in enumerate(readings):
        if row.get("saturated") is not False:
            return dict(report, status="unresolved", index=index, reason="unknown or clipped counts")
        T0,T1 = _interval(row["T"])
        C0,C1 = _interval(row["C"])
        l,h = _interval(row["share"])
        if not 0 <= l <= h <= 1:
            raise ValueError("expected a power share within [0,1]")
        if T0 <= a1 or C0 <= c1:
            return dict(report, status="unresolved", index=index, reason="possibly dark channel")
        # Require max inferred share >= l and min inferred share <= h.
        pair = [(l*C0,1-l,-l,(1-l)*T1), (-h*C1,h-1,h,(h-1)*T0)]
        if row["split"] == "fit":
            fit.extend(pair)
        else:
            held.append((index,T0,T1,C0,C1,l,h,pair))
    vertices = _vertices(fit)
    if not vertices:
        return dict(report, status="fit_mismatch")
    tests = []
    joint = fit.copy()
    for index,T0,T1,C0,C1,l,h,pair in held:
        low,left = min((_share(v,T0,C1),v) for v in vertices)
        high,right = max((_share(v,T1,C0),v) for v in vertices)
        tests.append(dict(index=index, inferred_share=[float(low),float(high)],
                          intersects=low <= h and high >= l,
                          endpoints=[_calibration(left),_calibration(right)]))
        joint.extend(pair)
    accepted = _vertices(joint)
    return dict(report, status="not_excluded" if accepted else "holdout_mismatch",
                fit_gain_ratio=[float(vertices[0][0]),float(vertices[-1][0])],
                holdout=tests, joint_calibration=_calibration(accepted[0]) if accepted else None)


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(compare(**json.load(sys.stdin)), allow_nan=False))
