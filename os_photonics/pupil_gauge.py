"""Reciprocal source and detector changes at identical count means."""
from fractions import Fraction as F
from math import comb
import json
import sys

from .pupil_budget import _span
from .pupil_moments import _moment
from .sector_pupil import _number


def _bernstein(poly,panels):
    # On each uniform panel bound the polynomial by its Bernstein hull.
    n = len(poly)-1
    length = F(2,panels)
    for i in range(panels):
        a = -1+length*i
        power = [sum(poly[j]*comb(j,k)*a**(j-k) for j in range(k,n+1))*length**k
                 for k in range(n+1)]
        for q in range(n+1):
            yield sum(power[k]*comb(q,k)/comb(n,k) for k in range(q+1))


def solve(*,offsets_nm,scale_nm,anchor_nm,compensation_nm,slope,curvature,core_powers,
          standards_x,order,maximum,panels=32):
    """Build zero-mean modulations preserving every shared count kernel."""
    if (type(order) is not int or not 1<=order<=4 or type(panels) is not int or
            not 1<=panels<=256 or not 1<=len(standards_x)<=12):
        raise ValueError("give 1–12 standards, order 1–4 and 1–256 panels")
    status,prepared = _prepare(offsets_nm,scale_nm,anchor_nm,compensation_nm,
                               slope,curvature,core_powers,standards_x,maximum,panels)
    if status!="ready":
        return dict(status=status,reason="passivity not established")
    knots,powers,h,cap = prepared
    moments = [sum(p*_moment(knots,i,k) for i,p in enumerate(powers))
               for k in range(len(h)+order)]
    u,v = [sum(y*m for y,m in zip(h,moments[j:])) for j in (0,order)]
    # h(x) (u x^k - v) integrates to exactly zero. If both moments
    # vanish, h already satisfies every requested condition.
    if not u and not v:
        v = F(-1)
    f = [u*a-v*b for a,b in zip([0]*order+h,h+[0]*order)]
    bound = max(map(abs,_bernstein(f,panels)))
    coeff = [a*cap/bound for a in f]
    if sum(a*b for a,b in zip(moments,coeff)):
        raise ArithmeticError("modulation changes integrated power")
    return dict(status="constructed",coefficients=list(map(str,coeff)),core_power=str(sum(powers)),
                multiplier=_span([1-cap,1+cap]))


def _prepare(offsets_nm,scale_nm,anchor_nm,compensation_nm,slope,curvature,
             core_powers,standards_x,maximum,panels):
    anchor,scale,ref,d,c,cap = map(_number,(anchor_nm,scale_nm,compensation_nm,slope,curvature,maximum))
    if not 0<scale<anchor or ref<=0 or not 0<cap<1:
        raise ValueError("require positive band, compensation and fractional cap below one")
    knots = [_number(x)/scale for x in offsets_nm]
    powers = [F(x) if isinstance(x,str) else _number(x) for x in core_powers]
    if (not 2<=len(knots)<=32 or max(map(abs,knots))>1 or any(a>=b for a,b in zip(knots,knots[1:]))
            or len(powers)!=len(knots) or min(powers)<0 or not sum(powers)):
        raise ValueError("supply increasing core knots and nonnegative nonzero powers")
    h = [F(1)]
    for x in map(_number,standards_x):
        if abs(x)>1:
            raise ValueError("standards must be in the normalized band")
        h = [a-x*b for a,b in zip([0]+h,h+[0])]
    # Require the compensated incident efficiency to stay below one
    # even after division by the smallest allowed source multiplier.
    response = [F(1),d,c]
    margin = [anchor*(1-cap)-ref,scale*(1-cap)-ref*d,-ref*c]
    if min(_bernstein(response,panels))<=0 or min(_bernstein(margin,panels))<0:
        return "unresolved",None
    return "ready",(knots,powers,h,cap)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
