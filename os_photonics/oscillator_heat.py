"""Two shared fractions of absorbed optical energy converted to local heat."""
from fractions import Fraction
from itertools import combinations
from math import inf, isfinite, nextafter


def _number(x):
    if type(x) not in (int,float) or not isfinite(x) or x<0:
        raise ValueError("expected finite nonnegative values")
    return Fraction(x)


def _outward(q, direction):
    x = float(q)
    return nextafter(x,direction*inf) if direction*(q-Fraction(x))>0 else x


def _vertices(planes):
    # All polygons include axis bounds, including segments and singletons.
    vertices = set()
    for (u,v,w),(r,s,t) in combinations(planes,2):
        det = u*s-v*r
        if det:
            x,y = (w*s-v*t)/det,(u*t-w*r)/det
            if all(i*x+j*y<=k for i,j,k in planes):
                vertices.add((x,y))
    return vertices


def _box(x0=0,x1=1,y0=0,y1=1):
    return [tuple(map(Fraction,row)) for row in
            [(1,0,x1),(-1,0,-x0),(0,1,y1),(0,-1,-y0)]]


def _reach(records,goal,rates):
    # Carry each side of the wavelength axis toward the target.
    # A polygon plus an axis-aligned rectangle can have only old
    # facet normals and the four axis normals. Tighten the latter
    # explicitly before every expansion, including degenerate polygons.
    result = _box()
    paths = []
    for sign in (-1,1):
        side = sorted([row for row in records if (row[0]-goal)*sign>0],
                      key=lambda row:abs(row[0]-goal),reverse=True)
        planes = _box()
        steps = []
        for index,(wl,cuts) in enumerate(side):
            planes = planes+cuts
            vertices = _vertices(planes)
            if not vertices:
                return [],[]
            distance = abs(wl-(side[index+1][0] if index+1<len(side) else goal))
            dx,dy = (r*distance for r in rates)
            steps.append((wl,planes,dx,dy))
            x,y = zip(*vertices)
            axes = _box(max(0,min(x)-dx),min(1,max(x)+dx),
                        max(0,min(y)-dy),min(1,max(y)+dy))
            planes = axes+[(a,b,c+dx*abs(a)+dy*abs(b)) for a,b,c in planes[4:]]
        paths.append(steps)
        result.extend(planes)
    for wl,cuts in records:
        if wl==goal:
            result.extend(cuts)
    return result,paths


def _trace(paths,goal,start):
    points = {goal:start}
    for steps in paths:
        x,y = start
        for wl,planes,dx,dy in reversed(steps):
            x,y = min(_vertices(planes+_box(x-dx,x+dx,y-dy,y+dy)))
            points[wl] = (x,y)
    return [dict(wavelength_nm=float(w),fractions=list(map(float,points[w])))
            for w in sorted(points)]


def bound(case):
    """Calibrate two energy fractions on a fixed, single-layer specimen."""
    from os_photonics import session
    source = case["source"]
    groups = case["groups"]
    stack = case["stack"]
    readings = case["readings"]
    if not (isinstance(source,str) and source.strip() and len(stack["layers"])==1
            and set(stack)<={"incident_n","substrate_n","angle_deg","layers"}
            and isinstance(groups,list) and all(type(i) is int for i in groups)
            and set(groups)=={0,1} and len(groups)==len(
                stack["layers"][0]["oriented_lorentz"]["terms"])
            and isinstance(readings,list) and len(readings)<=24):
        raise ValueError("expected a single oriented layer with two labeled groups")
    target = case["target"]
    if set(target)!={"incident_W","wavelength_nm"}:
        raise ValueError("target is held out, supply only incident_W and wavelength_nm")
    rates = list(map(_number,case.get("max_change_per_nm",[0,0])))
    if len(rates)!=2:
        raise ValueError("expected two absolute slope bounds")
    records = []
    evidence = []
    with session() as run:
        for index,row in enumerate([*readings,target]):
            power = _number(row["incident_W"])
            if power<=0:
                raise ValueError("positive normal incident power required")
            if index<len(readings) and set(row)-{"wavelength_nm","incident_W","heat_W","saturated","jones"}:
                raise ValueError("unrecognized heat observation field")
            drive = dict(source=source,jones=row.get("jones",case["jones"]),integral=True,
                         oscillator_integrals=True,intervals=8)
            out = run(dict(stack,task="oblique",wavelength_nm=row["wavelength_nm"],
                           excitation=drive))["result"]["profile"]["layers"][0]
            if abs(out["partition_error"])>1e-10 or abs(out["volume_A"]-out["A"])>1e-9:
                raise ValueError("unresolved power accounting")
            parts = [_number(v)*power for v in out["oscillator_A"]]
            a,b = [sum((p for p,j in zip(parts,groups) if j==k),Fraction())
                   for k in range(2)]
            evidence.append(dict(wavelength_nm=row["wavelength_nm"],
                                 absorption_W=[float(a),float(b)],jones=drive["jones"]))
            if index==len(readings):
                break
            if row.get("saturated") is not False:
                return dict(status="unresolved",reason="unknown or saturated heat observation")
            low,high = map(_number,row["heat_W"])
            if low>high:
                raise ValueError("reversed heat interval")
            records.append((_number(row["wavelength_nm"]),[(a,b,high),(-a,-b,-low)]))

    goal = _number(target["wavelength_nm"])
    planes,paths = _reach(records,goal,rates)
    feasible = [(a*x+b*y,x,y) for x,y in _vertices(planes)]
    context = dict(source=source,group_absorption=evidence)
    if not feasible:
        return dict(status="incompatible",**context)
    lo,hi = min(feasible),max(feasible)
    return dict(status="bounded",**context,
                profiles_at_limits=[_trace(paths,goal,row[1:]) for row in (lo,hi)],
                heat_W=[_outward(lo[0],-1),_outward(hi[0],1)],
                fractions_at_limits=[[float(x),float(y)] for _,x,y in (lo,hi)],
                other_W=[_outward(a+b-hi[0],-1),_outward(a+b-lo[0],1)])


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(bound(json.load(sys.stdin)),allow_nan=False))
