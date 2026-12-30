"""Two shared fractions of absorbed optical energy converted to local heat."""
from fractions import Fraction
from itertools import combinations
from math import inf, isfinite, nextafter, hypot, sqrt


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


def _extremes(feasible,basis,paths,goal,jones,cap):
    a,b = map(lambda z: complex(*z),jones)
    size = hypot(abs(a),abs(b))
    a,b = a/size,b/size
    c,d = -b.conjugate(),a.conjugate()
    # Each fixed input gives a linear objective on the heat polygon.
    # At a vertex the remaining optimization is a 2x2 Hermitian problem.
    best = {}
    for _,x,y in feasible:
        p,s,diag,r = [float(g*x+h*y) for g,h in basis]
        mean = (p+s)/2
        z = complex(diag-mean,mean-r)
        # Rotate H into the nominal and orthogonal Jones basis.
        h0,h1 = p*a+z*b,z.conjugate()*a+s*b
        p0 = (a.conjugate()*h0+b.conjugate()*h1).real
        cross = (c.conjugate()*h0+d.conjugate()*h1).conjugate()
        p,s,z = p0,2*mean-p0,cross
        delta = (p-s)/2
        radius = hypot(delta,abs(z))
        for key,sign in (("min",-1),("max",1)):
            if not radius:
                u,v = 1.,0j
            elif sign*delta>=0:
                u,v = radius+sign*delta,sign*z.conjugate()
            else:
                u,v = sign*z,radius-sign*delta
            scale = hypot(abs(u),abs(v))
            u,v = u/scale,v/scale
            if abs(v)**2>cap:
                # Constrained optimum lies on the latitude boundary.
                u = sqrt(1-cap)
                v = sign*sqrt(cap)*(z.conjugate()/abs(z) if z else 1.)
            value = p*abs(u)**2+s*abs(v)**2+2*(u.conjugate()*z*v).real
            if key in best and sign*(best[key]["heat_W"]-value)>=0:
                continue
            state = [[t.real,t.imag] for t in (u*a+v*c,u*b+v*d)]
            best[key] = dict(heat_W=value,jones=state,orthogonal_fraction=abs(v)**2,fractions=[float(x),float(y)],
                             profile=_trace(paths,goal,(x,y)))
    return best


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
    if set(target)-{"angular_weights"}!={"incident_W","wavelength_nm"}:
        raise ValueError("target is held out, supply incident_W, wavelength_nm and optional angular_weights")
    rates = list(map(_number,case.get("max_change_per_nm",[0,0])))
    if len(rates)!=2:
        raise ValueError("expected two absolute slope bounds")
    records = []
    evidence = []
    with session() as run:
        def ray(jones,row,power,angle):
            drive = dict(source=source,jones=jones,integral=True,
                         oscillator_integrals=True,intervals=8)
            out = run(dict(stack,task="oblique",angle_deg=angle,wavelength_nm=row["wavelength_nm"],
                           excitation=drive))["result"]["profile"]["layers"][0]
            if abs(out["partition_error"])>1e-10 or abs(out["volume_A"]-out["A"])>1e-9:
                raise ValueError("unresolved power accounting")
            parts = [_number(v)*power for v in out["oscillator_A"]]
            return [sum((p for p,j in zip(parts,groups) if j==k),Fraction())
                   for k in range(2)]

        def absorbed(jones,row,power):
            weights = row.get("angular_weights",[[stack.get("angle_deg",0),1]])
            if not isinstance(weights,list) or not 1<=len(weights)<=16:
                raise ValueError("expected 1 to 16 incoherent directions")
            total = sum(_number(v) for _,v in weights)
            if total<=0:
                raise ValueError("empty angular illumination")
            rays = []
            for angle,v in weights:
                if type(angle) not in (int,float) or not abs(angle)<90 or v<=0:
                    raise ValueError("expected signed degrees and positive normal power weights")
                rays.append(ray(jones,row,power*_number(v)/total,angle))
            return [sum(col) for col in zip(*rays)]

        for index,row in enumerate([*readings,target]):
            power = _number(row["incident_W"])
            if power<=0:
                raise ValueError("positive normal incident power required")
            if index<len(readings) and set(row)-{"wavelength_nm","incident_W","heat_W","saturated","jones","angular_weights"}:
                raise ValueError("unrecognized heat observation field")
            jones = row.get("jones",case["jones"])
            a,b = absorbed(jones,row,power)
            evidence.append(dict(wavelength_nm=row["wavelength_nm"],
                                 angular_weights=row.get("angular_weights",[[stack.get("angle_deg",0),1]]),
                                 absorption_W=[float(a),float(b)],jones=jones))
            if index==len(readings):
                break
            if row.get("saturated") is not False:
                return dict(status="unresolved",reason="unknown or saturated heat observation")
            low,high = map(_number,row["heat_W"])
            if low>high:
                raise ValueError("reversed heat interval")
            records.append((_number(row["wavelength_nm"]),[(a,b,high),(-a,-b,-low)]))

        scan = case.get("all_polarizations",False)
        if type(scan) is not bool:
            raise ValueError("expected boolean all_polarizations")
        cap = _number(case.get("max_orthogonal_fraction",1))
        if cap>1 or (scan and "max_orthogonal_fraction" in case):
            raise ValueError("use either all_polarizations or max_orthogonal_fraction in [0,1]")
        scan = scan or "max_orthogonal_fraction" in case
        if scan:
            t = sqrt(.5)
            basis = [absorbed(state,target,power) for state in (
                [[1,0],[0,0]],[[0,0],[1,0]],[[t,0],[t,0]],[[t,0],[0,t]])]

    goal = _number(target["wavelength_nm"])
    planes,paths = _reach(records,goal,rates)
    feasible = [(a*x+b*y,x,y) for x,y in _vertices(planes)]
    context = dict(source=source,group_absorption=evidence)
    if not feasible:
        return dict(status="incompatible",**context)
    lo,hi = min(feasible),max(feasible)
    if scan:
        context["polarization"] = _extremes(feasible,basis,paths,goal,case["jones"],float(cap))
    return dict(status="bounded",**context,
                profiles_at_limits=[_trace(paths,goal,row[1:]) for row in (lo,hi)],
                heat_W=[_outward(lo[0],-1),_outward(hi[0],1)],
                fractions_at_limits=[[float(x),float(y)] for _,x,y in (lo,hi)],
                other_W=[_outward(a+b-hi[0],-1),_outward(a+b-lo[0],1)])


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(bound(json.load(sys.stdin)),allow_nan=False))
