"""Wrapped quadratic transmission phase with a free common intercept."""
from fractions import Fraction as F
from math import ceil, floor
from .paired_scale import _clip


def solve(*, frequency_Hz, phase_turns, radius_turns, center_Hz, delay_s,
          slope_s_per_Hz, budget):
    """Project each winding branch onto a polygon in delay and frequency slope."""
    def number(x):
        return F(str(x))

    lo, hi = map(number, delay_s)
    a, b = map(number, slope_s_per_Hz)
    center = number(center_Hz)
    if (type(budget) is not int or budget < 1 or not 0 < center or lo > hi or a > b
            or not len(frequency_Hz) == len(phase_turns) == len(radius_turns) >= 2):
        raise ValueError("invalid phase data, derivative limits or branch budget")
    rows = []
    for f,p,r in zip(frequency_Hz,phase_turns,radius_turns):
        f,p,r = map(number,(f,p,r))
        if f <= 0 or (rows and f-center <= rows[-1][0]) or r < 0:
            raise ValueError("need increasing positive frequencies and nonnegative radii")
        # A full turn is uninformative. Avoid artificial branch replication.
        rows.append((f-center,(f-center)**2/2,p-r,p+r))
    rows = [row for row in rows if row[3]-row[2] < 1]
    if len(rows) < 2:
        return dict(status="unresolved", tested=0, branches=None)
    u,v,l,h = rows[0]
    states = [([(lo,a),(hi,a),(hi,b),(lo,b)], [0])]
    tested = 0
    for x,y,left,right in rows[1:]:
        following = []
        for poly, turns in states:
            relative = [(x-u)*t+(y-v)*g for t,g in poly]
            for n in range(ceil(l+min(relative)-right),floor(h+max(relative)-left)+1):
                if tested == budget:
                    return dict(status="unresolved", tested=tested, branches=None)
                tested += 1
                candidate = poly
                for (i,j,start,end),k in zip(rows,turns):
                    candidate = _clip(candidate,x-i,y-j,right+n-start-k)
                    candidate = _clip(candidate,i-x,j-y,end+k-left-n)
                    if not candidate:
                        break
                else:
                    following.append((candidate,turns+[n]))
        states = following
        if not states:
            break
    result = []
    for polygon, turns in states:
        points = list(dict.fromkeys(polygon))
        t,g = points[0]
        phase = max(start+k-x*t-y*g for (x,y,start,end),k in zip(rows,turns))
        result.append(dict(turns=turns, vertices=[list(map(str,p)) for p in points],
                           phase_at_first_vertex_turns=str(phase)))
    return dict(status="compatible" if states else "excluded", tested=tested,
                used_Hz=[str(row[0]+center) for row in rows], branches=result)


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
