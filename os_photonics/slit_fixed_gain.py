"""Exact disk feasibility for a fixed numerical specimen and detector readings."""
import json
import sys
from decimal import Decimal,localcontext
from .complex_gain import _disk,_points,_inside,_real


def check(*,source,readings,radius):
    """Compare model = gain * measured + discrepancy on decimal input data."""
    if (not isinstance(source,str) or not source.strip() or not isinstance(readings,list)
            or not readings or not 0<=_real(radius)<1):
        raise ValueError("need provenance, nonempty readings and radius below one")
    disks = {-1:_disk([1,0],[1,0],radius)}
    for i,row in enumerate(readings):
        disk = _disk(row["measured"],row["model"],row["error"])
        if disk is False:
            return dict(source=source,status="excluded",conflict=[i])
        if disk is not True:
            disks[i] = disk
    # Check exact circular vertices on a growing subset. Add a violated
    # constraint until a point works everywhere or the subset is empty.
    def find(keys):
        subset = [disks[i] for i in keys]
        return next((p for p in _points(subset) if all(_inside(p,d) for d in subset)),None)
    active = [-1]
    while True:
        point = find(active)
        if point is None:
            for i in list(active):
                rest = [j for j in active if j!=i]
                if find(rest) is None:
                    active = rest
            return dict(source=source,status="excluded",conflict=sorted(active))
        missing = next((i for i,d in disks.items() if not _inside(point,d)),None)
        if missing is None:
            def decimal(t):
                return Decimal(t.numerator)/Decimal(t.denominator)
            with localcontext() as ctx:
                ctx.prec = 40+max(abs(t.numerator).bit_length() for t in point)
                x,y,u,v,q = map(decimal,point)
                approx = [float(x+u*q.sqrt()),float(y+v*q.sqrt())]
            return dict(source=source,status="compatible",approximate_gain=approx,
                        radical=[[t.numerator,t.denominator] for t in point])
        active.append(missing)


if __name__=="__main__":
    json.dump(check(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
