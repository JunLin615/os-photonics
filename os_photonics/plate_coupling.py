"""One shared assignment of spectral lines to two incoherent spots."""
from fractions import Fraction as F
from itertools import product
import numpy as np
from .common_plate import scan


def vertices(*, powers, left_power, left_bounds):
    """Exact left fractions for an equality slice of a box, up to eight lines."""
    p = list(map(F,powers))
    bounds = [tuple(map(F,row)) for row in left_bounds]
    if (not 1 <= len(p) <= 8 or len(p) != len(bounds) or min(p) <= 0
            or not all(0 <= a <= b <= 1 for a,b in bounds)):
        raise ValueError("expected positive line powers and left fraction intervals")
    left = F(left_power)
    result = set()
    for j,w in enumerate(p):
        for edges in product(*(bounds[:j]+bounds[j+1:])):
            row = list(edges)
            row.insert(j,F(0))
            row[j] = (left-sum(x*y for x,y in zip(p,row)))/w
            if bounds[j][0] <= row[j] <= bounds[j][1]:
                result.add(tuple(row))
    return sorted(result)


def mix(pair, left):
    """Each input strip already contains the full power of this line."""
    a,b = pair
    if a["rate"] != b["rate"] or not 0 <= left <= 1:
        raise ValueError("need two spots at the same round-trip phase rate")
    f = float(left)
    return dict(rate=a["rate"], loop=np.r_[a["loop"],b["loop"]],
                mass=np.r_[f*a["mass"],(1-f)*b["mass"]],
                spatial_error=f*a.get("spatial_error",0)+(1-f)*b.get("spatial_error",0))


def compare(*, pairs, powers, left_power, left_bounds, thickness_nm, panels, ceiling):
    """The first line is the target. Return per-depth-panel assignment evidence."""
    if len(pairs) != len(powers):
        raise ValueError("one pair per line required")
    rows = vertices(powers=powers,left_power=left_power,left_bounds=left_bounds)
    if not rows:
        return dict(status="inconsistent_marginals")
    reports = []
    for row in rows:
        lines = [mix(pair,x) for pair,x in zip(pairs,row)]
        result = scan(target=lines[0], others=lines[1:], thickness_nm=thickness_nm,
                      panels=panels, ceiling=ceiling)
        if result["status"] != "bounded":
            return dict(status="unresolved", reason=result["reason"])
        reports.append(result)
    within = np.array([r["within"] for r in reports])
    above = np.array([r["above"] for r in reports])
    good, bad = within.all(0), above.all(0)
    split = within.any(0) & above.any(0)
    return dict(status="bounded", assignments=rows, depths_nm=reports[0]["depths_nm"],
                lower=np.array([r["lower"] for r in reports]),
                upper=np.array([r["upper"] for r in reports]),
                all_within=good, all_above=bad, opposite=split, unresolved=~(good|bad|split),
                within_index=np.where(within.any(0),within.argmax(0),-1),
                above_index=np.where(above.any(0),above.argmax(0),-1))
