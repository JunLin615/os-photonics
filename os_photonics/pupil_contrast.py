"""Complementary spectral analyzer diagonal in two orthogonal core states."""
from fractions import Fraction as F
import json
import sys
from .analyzer_state import _axis
from .pupil_budget import _span
from .pupil_meter_lines import _integral
from .sector_pupil import _number


def _basis(nodes,axes,contrast,degree=2):
    a,b = map(_axis,axes)
    if sum(x*x for x in a)!=1 or any(x+y for x,y in zip(a,b)):
        raise ValueError("require antipodal pure Stokes states")
    if not 2<=len(nodes)<=4 or any(u>=v for u,v in zip(nodes,nodes[1:])):
        raise ValueError("use two to four increasing knots")
    y = list(map(_number,contrast))
    if len(y)!=2*len(nodes) or max(map(abs,y))>1:
        raise ValueError("give one contrast in [-1,1] per knot and state")
    for i in range(len(nodes)):
        hat = [F(i==j) for j in range(len(nodes))]
        area = _integral(nodes,hat)
        for k in (0,1):
            yield tuple(_integral(nodes,hat,y[k::2],*([nodes]*m))/area for m in range(degree+1))


def _model(offsets_nm,scale_nm,mixture_axes,slope,curvature,outside_totals):
    scale = _number(scale_nm)
    offsets = list(map(_number,offsets_nm))
    if scale<=0 or not offsets or max(map(abs,offsets))>scale:
        raise ValueError("require positive scale covering the offsets")
    nodes = [x/scale for x in offsets]
    d,c = _number(slope),_number(curvature)
    if (1+c<=abs(d) or c>0 and abs(d)<2*c and d*d>=4*c):
        raise ValueError("require a positive reference response")
    extra = [F(x) if isinstance(x,str) else _number(x) for x in outside_totals]
    if any(x<=0 for x in extra):
        raise ValueError("require positive outside totals")
    n = 2*len(nodes)
    def response(pattern):
        return [x+d*y+c*z for x,y,z in _basis(nodes,mixture_axes,pattern)]
    return n,response,extra


def select(*,offsets_nm,scale_nm,mixture_axes,slope,curvature,points,outside_totals=()):
    """Maximize the difference of two normalized shares at unit visibility."""
    n,response,extra = _model(offsets_nm,scale_nm,mixture_axes,slope,curvature,outside_totals)
    if len(points)!=2:
        raise ValueError("require two power vectors")
    totals = response([1]*n)+extra
    def normalized(point):
        p = [F(x) if isinstance(x,str) else _number(x) for x in point]
        if len(p)!=len(totals) or min(p)<0 or sum(p)!=1:
            raise ValueError("use unit-sum power vectors in meter order")
        total = sum(x*y for x,y in zip(p,totals))
        return [x/total for x in p]
    a,b = map(normalized,points)
    delta = [x-y for x,y in zip(a,b)]
    scores = [sum(x*y for x,y in zip(delta,response([int(i==j) for i in range(n)])))
              for j in range(n)]
    # Outside contrast is zero, so the difference is linear in the
    # knot values even if the two photon denominators differ.
    return dict(contrast=[1 if x>=0 else -1 for x in scores],
                ideal_gap=_span([sum(map(abs,scores))/2]))


def match(*,offsets_nm,scale_nm,mixture_axes,slope,curvature,response_W,
          outside_totals=(),limit=1):
    """Make the differential count numerator proportional to a signed power."""
    n,response,extra = _model(offsets_nm,scale_nm,mixture_axes,slope,curvature,outside_totals)
    target = list(map(_number,response_W))
    cap = _number(limit)
    if len(target)!=n+len(extra) or not any(target) or not 0<cap<=1:
        raise ValueError("provide a nonzero response vector and a limit in (0,1]")
    columns = [response([int(i==j) for i in range(n)]) for j in range(n)]
    # Hat Gram matrix with a strictly positive spectral weight and
    # positive row normalization. Invert exactly before rounding commands.
    rows = [list(r)+[v] for r,v in zip(zip(*columns),target)]
    for i in range(n):
        pivot = rows[i][i]
        rows[i] = [x/pivot for x in rows[i]]
        for j in range(n):
            if i!=j:
                rows[j] = [x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    ideal = [r[-1] for r in rows]+[v/t for v,t in zip(target[n:],extra)]
    scale = cap/max(map(abs,ideal))
    commands = [float(scale*x) for x in ideal]
    actual = response(commands[:n])+[t*_number(x) for t,x in zip(extra,commands[n:])]
    error = max(abs(a/scale-v) for a,v in zip(actual,target))
    return dict(contrast=commands[:n],outside_contrast=commands[n:],
                scale_per_W=str(scale),rounding_W=_span([error])[1])


if __name__=="__main__":
    method = match if "--match" in sys.argv else select
    print(json.dumps(method(**json.load(sys.stdin)),allow_nan=False))
