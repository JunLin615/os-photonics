"""A shared count ambiguity that also preserves independent spectral moments."""
from fractions import Fraction as F
import json
import sys
from .pupil_budget import _span
from .pupil_gauge import _bernstein, _prepare
from .pupil_meter_lines import _ray
from .pupil_moments import _moment
from .sector_pupil import _number


def _first_null(rows):
    # Eliminate in increasing degree. The first column without a
    # pivot is the earliest one expressible by its predecessors.
    table = [list(row) for row in rows]
    for j in range(len(table)+1):
        pivot = next((i for i in range(j,len(table)) if table[i][j]),None)
        if pivot is None:
            return [-row[j] for row in table[:j]]+[F(1)]
        table[j],table[pivot] = table[pivot],table[j]
        table[j] = [v/table[j][j] for v in table[j]]
        for i,row in enumerate(table):
            if i!=j and row[j]:
                table[i] = [u-row[j]*v for u,v in zip(row,table[j])]


def solve(*,offsets_nm,scale_nm,anchor_nm,compensation_nm,slope,curvature,powers_by_state,
          standards_x,order,maximum,panels=32):
    if (type(order) is not int or not 0<=order<=4 or type(panels) is not int or not 1<=panels<=256
            or not 1<=len(standards_x)<=12 or len(set(map(_number,standards_x)))!=len(standards_x)):
        raise ValueError("give 1–12 distinct standards, order 0–4 and 1–256 panels")
    states = [[F(v) if isinstance(v,str) else _number(v) for v in row] for row in powers_by_state]
    if len(states)!=2 or any(len(row)!=len(offsets_nm) or not row or min(row)<0 for row in states):
        raise ValueError("supply one nonnegative integrated power per knot for each of two states")
    powers = [str(a+b) for a,b in zip(*states)]
    status,prepared = _prepare(offsets_nm,scale_nm,anchor_nm,compensation_nm,
                               slope,curvature,powers,standards_x,maximum,panels)
    if status!="ready":
        return dict(status=status,reason="passivity not established")
    knots,_,h,cap = prepared
    count = 2*(order+1)
    moments = [[sum(p*_moment(knots,i,k) for i,p in enumerate(row))
                for k in range(len(h)+count+order)] for row in states]
    rows = [[sum(a*b for a,b in zip(h,values[j+k:])) for k in range(count+1)]
            for values in moments for j in range(order+1)]
    free = _first_null(rows)
    f = [F(0)]*(len(h)+len(free)-1)
    for i,u in enumerate(h):
        for j,v in enumerate(free):
            f[i+j] += u*v
    integer = _ray(f)
    bound = max(map(abs,_bernstein(integer,panels)))
    coeff = [cap*a/bound for a in integer]
    if any(sum(a*b for a,b in zip(coeff,v[j:])) for v in moments for j in range(order+1)):
        raise ArithmeticError("moment constraint violated")
    return dict(status="constructed",degree=len(coeff)-1,coefficients=list(map(str,coeff)),
                moments_by_state=[list(map(str,v[:order+1])) for v in moments],
                multiplier=_span([1-cap,1+cap]))


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
