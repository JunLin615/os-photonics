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


def footprint(grid,low_m,high_m):
    """Volume-average cell weights for an axis-aligned bench box."""
    shape = grid["shape"]
    origin = grid["origin_m"]
    step = grid["spacing_m"]
    if not (grid["frame"]=="bench" and all(len(x)==3 for x in (shape,origin,step,low_m,high_m))
            and all(type(n) is int and n>0 for n in shape)
            and all(type(v) in (int,float) and isfinite(v)
                    for values in (origin,step,low_m,high_m) for v in values)):
        raise ValueError("expected three finite bench coordinates and grid dimensions")
    axes = []
    for n,o,h,l,r in zip(shape,origin,step,low_m,high_m):
        if h<=0 or l>=r:
            raise ValueError("expected positive spacing and box extent")
        a,b = (l-o)/h,(r-o)/h
        if not (-1e-12<=a<b<=n+1e-12):
            raise ValueError("unresolved or incomplete footprint")
        a,b = max(0.,a),min(float(n),b)
        if b-a<1e-10:
            raise ValueError("unresolved footprint width")
        axes.append([(j,(min(b,j+1)-max(a,j))/(b-a))
                     for j in range(int(a),min(n,int(b)+1)) if j<b])
    return [[x+shape[0]*(y+shape[1]*z),u*v*w]
            for z,w in axes[2] for y,v in axes[1] for x,u in axes[0]]


def _readout(record,response):
    if ("index" in record)==("weights" in record):
        raise ValueError("specify either index or normalized footprint weights")
    entries = record["weights"] if "weights" in record else [[record["index"],1]]
    if not isinstance(entries,list) or not entries:
        raise ValueError("missing footprint")
    p = q = mass = Fraction(0)
    seen = set()
    for j,w in entries:
        if type(j) is not int or j in seen or not 0<=j<len(response):
            raise ValueError("expected distinct valid cell indices")
        seen.add(j)
        weight = _q(w)
        mass += weight
        p += weight*response[j][0]
        q += weight*response[j][1]
    if abs(mass-1)>Fraction(1,10**12):
        raise ValueError("footprint must cover unit weight")
    return p/mass,q/mass


def _ambiguity(candidate,response,power,left,right,minimum):
    # Two heat shares are indistinguishable if their reading intervals
    # overlap. For a convex peak, a worst pair touches a domain endpoint.
    a,b = _readout(candidate,response)
    error = _q(candidate["error_K"])
    width = right-left if a==b else 2*error/(power*abs(a-b))

    def height(t):
        return power*max(u*t+v*(1-t) for u,v in response)
    pairs = [(left,min(left+width,minimum)),(right,max(right-width,minimum))]
    outer,inner = max(pairs,key=lambda pair:height(pair[0])-height(pair[1]))
    high,low = height(outer),height(inner)
    common = power*(b+(a-b)*(outer+inner)/2)
    return dict(ambiguity_K=float(high-low),first_shares=[float(inner),float(outer)],
                peaks_K=[float(low),float(high)],common_rise_K=float(common))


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
        l,h = map(_q,probe["rise_K"])
        if l>h:
            raise ValueError("invalid temperature interval")
        u,v = _readout(probe,response)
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
    extra = {}
    if "candidates" in data:
        options = data["candidates"]
        if lo!=hi or not isinstance(options,list) or not options:
            raise ValueError("planning requires fixed total heat and a nonempty candidate list")
        scores = [_ambiguity(row,response,lo,min(shares),max(shares),
                             min(candidates)[1]/lo) for row in options]
        extra = dict(scores=scores)
    return dict(status="bounded",source=source,**extra,first_share=[float(min(shares)),float(max(shares))],
                minimum=point(min(candidates)),maximum=point(max(candidates)))


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(peak(json.load(sys.stdin)),allow_nan=False))
