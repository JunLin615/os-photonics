"""Peak temperature rise for two fixed spatial heating profiles."""
from fractions import Fraction
from math import isfinite


def _q(v):
    if type(v) not in (float,int) or not isfinite(v) or v<0:
        raise ValueError("expected a finite nonnegative quantity")
    return Fraction(v)


def _minimum(lines,low,high):
    # On the upper envelope slopes increase. Pop a line if its successor
    # overtakes it before its own first point on the envelope.
    hull = []
    for m,c,j in sorted(lines,key=lambda row:(row[0],-row[1],row[2])):
        if hull and hull[-1][0]==m:
            continue
        while hull:
            prev,offset,_,start = hull[-1]
            hit = (offset-c)/(m-prev)
            if start is None or hit>start:
                break
            hull.pop()
        hull.append((m,c,j,hit if hull else None))
    optimum = high
    for m,c,j,start in hull:
        if m>=0:
            optimum = low if start is None else max(low,min(start,high))
            break
    return optimum


def _edge(line,planes,a,b):
    # Parameterize an active boundary by x when possible, otherwise y.
    i,j,k = line
    if j:
        x,y,dx,dy,high = Fraction(0),k/j,Fraction(1),-i/j,a
    elif i:
        x,y,dx,dy,high = k/i,Fraction(0),Fraction(0),Fraction(1),b
    else:
        return None
    low = Fraction(0)
    for p,q,r in planes:
        slope = p*dx+q*dy
        spare = r-p*x-q*y
        if slope>0:
            high = min(high,spare/slope)
        elif slope<0:
            low = max(low,spare/slope)
        elif spare<0:
            return None
    if low<=high:
        return x,y,dx,dy,low,high


def peak(data):
    """Bound cell peaks on the feasible heat polygon using exact comparisons."""
    source = data["source"]
    total = data["total_W"]
    lo,hi = map(_q,total) if isinstance(total,list) else (_q(total),_q(total))
    a,b = map(_q,data["absorbed_W"])
    first,second = data["rise_K_per_W"]
    if not (isinstance(source,str) and source.strip() and 0<lo<=hi and a>0 and b>0
            and len(first)==len(second) and len(first)>0):
        raise ValueError("positive total interval, two capacities and matching responses required")
    response = [(_q(x),_q(y)) for x,y in zip(first,second)]
    planes = [(1,1,hi),(-1,-1,-lo),(1,0,a),(-1,0,0),(0,1,b),(0,-1,0)]
    for probe in data.get("probes",[]):
        if probe.get("saturated") is not False:
            return dict(status="unresolved",reason="unverified temperature probe")
        i = probe["index"]
        l,h = map(_q,probe["rise_K"])
        if type(i) is not int or not 0<=i<len(response) or l>h:
            raise ValueError("invalid cell index or temperature interval")
        u,v = response[i]
        planes.extend([(u,v,h),(-u,-v,-l)])
    planes = [tuple(map(Fraction,row)) for row in planes]
    # The maximum of nonnegative linear responses is nondecreasing
    # in each heat power, so extrema are attained on the boundary.
    candidates = []
    shares = []
    for line in (planes[:1] if lo==hi else planes):
        edge = _edge(line,planes,a,b)
        if edge is None:
            continue
        x,y,dx,dy,low,high = edge
        lines = [(p*dx+q*dy,p*x+q*y,j) for j,(p,q) in enumerate(response)]
        for t in (low,high,_minimum(lines,low,high)):
            value,j = max((m*t+c,j) for m,c,j in lines)
            u,v = x+dx*t,y+dy*t
            candidates.append((value,u,v,j))
            shares.append(u/(u+v))
    if not candidates:
        return dict(status="incompatible")

    def point(row):
        value,u,v,j = row
        return dict(peak_K=float(value),index=j,heat_W=[float(u),float(v)],
                    fractions=[float(u/a),float(v/b)])
    return dict(status="bounded",source=source,first_share=[float(min(shares)),float(max(shares))],
                minimum=point(min(candidates)),maximum=point(max(candidates)))


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(peak(json.load(sys.stdin)),allow_nan=False))
