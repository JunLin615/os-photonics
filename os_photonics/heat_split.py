"""Peak temperature rise for two fixed spatial heating profiles."""
from fractions import Fraction
from math import isfinite


def _q(v):
    if type(v) not in (float,int) or not isfinite(v) or v<0:
        raise ValueError("expected a finite nonnegative quantity")
    return Fraction(v)


def peak(data):
    """Use exact rational comparisons on supplied numerical response coefficients."""
    source = data["source"]
    p = _q(data["total_W"])
    a,b = map(_q,data["absorbed_W"])
    first,second = data["rise_K_per_W"]
    if not (isinstance(source,str) and source.strip() and p>0 and a>0 and b>0
            and len(first)==len(second) and len(first)>0):
        raise ValueError("expected two positive absorption capacities and matching cell responses")
    # u is the share of heat in the first template. Each cell's rise is m*u+c.
    low,high = max(0,1-b/p),min(1,a/p)
    lines = [(p*(_q(x)-_q(y)),p*_q(y),j) for j,(x,y) in enumerate(zip(first,second))]
    for probe in data.get("probes",[]):
        if probe.get("saturated") is not False:
            return dict(status="unresolved",reason="unverified temperature probe")
        i = probe["index"]
        l,h = map(_q,probe["rise_K"])
        if type(i) is not int or not 0<=i<len(lines) or l>h:
            raise ValueError("invalid cell index or temperature interval")
        m,c,_ = lines[i]
        if m:
            endpoints = [(l-c)/m,(h-c)/m]
            low,high = max(low,min(endpoints)),min(high,max(endpoints))
        elif not l<=c<=h:
            return dict(status="incompatible")
    if low>high:
        return dict(status="incompatible")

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

    def point(u):
        y,j = max((m*u+c,j) for m,c,j in lines)
        heat = [p*u,p*(1-u)]
        return dict(peak_K=float(y),index=j,heat_W=list(map(float,heat)),
                    fractions=[float(heat[0]/a),float(heat[1]/b)])
    return dict(status="bounded",source=source,first_share=[float(low),float(high)],
                minimum=point(optimum),maximum=max(map(point,(low,high)),key=lambda r:r["peak_K"]))


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(peak(json.load(sys.stdin)),allow_nan=False))
