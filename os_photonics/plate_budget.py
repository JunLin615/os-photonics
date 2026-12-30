"""Tolerance on left fractions for a common two-spot detector ceiling."""
from fractions import Fraction as F
import numpy as np
from .common_plate import response
from .plate_coupling import vertices


def budget(*, pairs, powers, nominal, thickness_nm, panels, ceiling, steps):
    """Bracket an absolute per-line allocation radius at fixed incident marginals."""
    p, x = list(map(F,powers)), list(map(F,nominal))
    left = sum(v*w for v,w in zip(p,x))
    a,b = thickness_nm
    if (not 0 <= a < b < np.inf or not 0 < ceiling < 1 or type(steps) is not int
            or steps < 1 or type(panels) is not int or panels < 1 or not 1 <= len(x) <= 8
            or not len(pairs) == len(p) == len(x) or min(p) <= 0 or not all(0 <= v <= 1 for v in x)):
        raise ValueError("invalid marginals, threshold or grid")
    h = np.linspace(a,b,panels+1)
    if not np.all(np.diff(h) > 0):
        raise ArithmeticError("unresolved depth grid")
    scores, floor = [], 0.
    for i,pair in enumerate(pairs):
        if len(pair) != 2 or pair[0]["rate"] != pair[1]["rate"]:
            raise ValueError("expected a spot pair at the same phase rate")
        k = 1-ceiling if i == 0 else -ceiling
        costs, minima = [], []
        for channel in pair:
            y,c = response(channel,h)
            e = channel.get("spatial_error",0.)
            if not 0 <= e < np.inf:
                raise ValueError("invalid spatial error")
            rem = e+c*np.max(np.diff(h))**2/8
            minima.append(max(0.,y.min()-rem))
            # The affine score peaks at a node. Violation witnesses
            # need the spatial error there but no interpolation error.
            costs.append(np.stack([k*y+abs(k)*rem,k*y-abs(k)*e]))
        scores.append(costs)
        floor += min(minima)
    if not floor > 0:
        return dict(status="unresolved",reason="refine total count bound")
    scores = np.array(scores)

    def extreme(radius, j):
        intervals = [(max(0,t-radius),min(1,t+radius)) for t in x]
        choices = vertices(powers=p,left_power=left,left_bounds=intervals)
        z = np.array(choices,float)
        values = z@scores[:,0,j]+(1-z)@scores[:,1,j]
        if not np.isfinite(values).all():
            raise ArithmeticError("unresolved weighted score")
        i,k = np.unravel_index(values.argmax(),values.shape)
        return dict(score=float(values[i,k]), radius=str(radius), depth_nm=float(h[k]),
                    left=[str(f) for f in choices[i]])

    zero, full = extreme(F(0),0), extreme(F(1),1)
    if zero["score"] > 0:
        test = extreme(F(0),1)
        return dict(status="nominal_excluded" if test["score"] > 0 else "unresolved", test=test)
    if full["score"] <= 0:
        all_ok = extreme(F(1),0)
        if all_ok["score"] <= 0:
            return dict(status="all_within",safe=all_ok)
        return dict(status="unresolved",safe=zero,reason="no upper witness")
    safe, failed = zero, full
    for j in (0,1):
        lo,hi = F(0),F(1)
        for _ in range(steps):
            mid = (lo+hi)/2
            row = extreme(mid,j)
            if row["score"] > 0:
                hi = mid
                if j == 1:
                    failed = row
            else:
                lo = mid
                if j == 0:
                    safe = row
    return dict(status="bounded", safe=safe, violation=failed)
