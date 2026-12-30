"""Continuous prism gap optimization for a finite set of evanescent rays."""
from math import asinh, cos, isfinite, log, pi, radians, sinh, sqrt


def optimize(stack, *, source, angles_deg, gap_n, bounds_nm, tolerance_nm=0., run=None):
    """Maximize worst finite-layer absorption for fixed s or p illumination."""
    if run is None:
        from . import solve as run
    low,high = bounds_nm
    if not (isinstance(source,str) and source.strip() and
            set(stack)<=set(("wavelength_nm","polarization","incident_n","substrate_n","layers"))
            and 1<=len(angles_deg)<=64 and 1<=len(stack["layers"])<=128
            and all(isfinite(x) and abs(x)<90 for x in angles_deg)
            and isfinite(gap_n) and gap_n>0 and isfinite(high)
            and 0<=low<=high and 0<=tolerance_nm<=(high-low)/2):
        raise ValueError("expected sourced finite stack, angles and feasible gap range")
    def case(angle,d):
        gap = dict(n=gap_n,thickness_nm=d)
        return dict(stack,task="film",angle_deg=angle,layers=[gap,*stack["layers"]])
    rays = []
    data = run([case(angle,0.) for angle in angles_deg])
    for angle,shot in zip(angles_deg,data):
        r = shot["result"]
        field = r["fields"][0]
        q = complex(*field["q"])
        if q.real!=0 or q.imag<=0 or r["A"]<=0:
            raise ValueError("requires an evanescent gap and positive coating absorption")
        n = r["indices"][0][0]
        y = n*cos(radians(angle))
        z = q
        if stack["polarization"]=="p":
            y = n*n/y
            z = gap_n**2/q
        f = (y-z)/(y+z)
        u = complex(*field["forward_left"])
        if not abs(u)>1e-14:
            raise ValueError("unresolved gap field")
        g = complex(*field["backward_left"])/u
        if not 1e-12<abs(g)<1e12:
            raise ValueError("unresolved downstream reflection")
        h = abs(1+f*(g/abs(g)))**2
        rate = 4*pi*q.imag/stack["wavelength_nm"]
        if h<1e-12 or not isfinite(rate) or rate<=0:
            raise ValueError("ill-conditioned feedback")
        peak = r["A"]*(1+(abs(g)-1)**2/(abs(g)*h))
        if not 0<peak<=1+1e-8:
            raise ValueError("unresolved peak")
        rays.append(dict(angle_deg=angle,center_nm=log(abs(g))/rate,
                         peak=peak,rate_per_nm=rate,h=h))
    def feasible(target):
        a,b = low+tolerance_nm,high-tolerance_nm
        for r in rays:
            if target>r["peak"]:
                return None
            half = 2*asinh(sqrt(r["h"]*(r["peak"]/target-1))/2)/r["rate_per_nm"]
            radius = half-tolerance_nm
            if radius<0:
                return None
            a,b = max(a,r["center_nm"]-radius),min(b,r["center_nm"]+radius)
            if a>b:
                return None
        return a,b
    floor,cap = 0.,min(r["peak"] for r in rays)
    for _ in range(48):
        mid = (floor+cap)/2
        if feasible(mid):
            floor = mid
        else:
            cap = mid
    if not floor>1e-13:
        return dict(status="unresolved",source=source)
    a,b = feasible(floor)
    best = (a+b)/2
    gaps = sorted({best-tolerance_nm,best+tolerance_nm})
    shots = run([case(r["angle_deg"],d) for r in rays for d in gaps])
    audit = []
    for i,item in enumerate(shots):
        r,d = rays[i//len(gaps)],gaps[i%len(gaps)]
        x = r["rate_per_nm"]*(d-r["center_nm"])/2
        predicted = r["peak"]/(1+4*sinh(x)**2/r["h"])
        out = item["result"]
        audit.append(dict(angle_deg=r["angle_deg"],gap_nm=d,A=out["A"],
                          discrepancy=out["A"]-predicted,balance_error=out["balance_error"]))
    err = max(max(abs(r["discrepancy"]),abs(r["balance_error"])) for r in audit)
    return dict(source=source,stack=stack,gap_n=gap_n,bounds_nm=bounds_nm,
                tolerance_nm=tolerance_nm,status="sampled" if err<1e-9*floor else "unresolved",
                rays=rays,gap_nm=best,worst_bracket=[floor,cap],checks=audit)


def verify(design, *, range_deg, minimum, max_intervals=512, run=None):
    """Check all angles and placement errors when no power exits the substrate."""
    from math import sin
    if run is None:
        from . import solve as run
    if design["status"]!="sampled":
        return dict(status="unresolved")
    stack = design["stack"]
    a,b = range_deg
    # Require plain real exterior indices. No normal transmission, so
    # a reflection ceiling gives a coating absorption floor directly.
    n,ns = stack["incident_n"],stack["substrate_n"]
    if not (all(type(x) in (float,int) and isfinite(x) and x>0 for x in (n,ns))
            and 0<a<b<90 and 0<minimum<1
            and n*sin(radians(a))>max(design["gap_n"],ns)):
        raise ValueError("require evanescent gap and exit throughout the angular range")
    d,t = design["gap_nm"],design["tolerance_nm"]
    queries = []
    for gap in sorted({d-t,d+t}):
        sample = dict(stack,layers=[dict(n=design["gap_n"],thickness_nm=gap),*stack["layers"]])
        queries.append(dict(task="anglebound",method="homogeneous",stack=sample,
                            wavelength_nm=stack["wavelength_nm"],polarization=stack["polarization"],
                            quantity="R",range_deg=range_deg,limit=1-minimum,
                            max_intervals=max_intervals))
    checks = [dict(gap_nm=q["stack"]["layers"][0]["thickness_nm"],**r["result"])
              for q,r in zip(queries,run(queries))]
    statuses = {r["status"] for r in checks}
    status = ("violation" if "violation" in statuses else
              "bounded" if statuses=={"bounded"} else "unresolved")
    return dict(status=status,checks=checks,minimum=minimum,source=design["source"])


def optimize_band(stack, *, source, range_deg, gap_n, bounds_nm,
                  tolerance_nm=0., atol=.01, rounds=6, max_intervals=1024, run=None):
    """Bracket the best worst-case absorption across a continuous angle band."""
    if not (0<atol<1 and type(rounds)==int and 1<=rounds<=32):
        raise ValueError("expected absolute absorption tolerance and 1..32 rounds")
    a,b = range_deg
    angles = [a,b]
    history = []
    for _ in range(rounds):
        trial = optimize(stack,source=source,angles_deg=angles[:],gap_n=gap_n,
                         bounds_nm=bounds_nm,tolerance_nm=tolerance_nm,run=run)
        if trial["status"]!="sampled":
            return dict(status="unresolved",history=history,design=trial)
        upper = trial["worst_bracket"][1]
        target = upper-atol
        # Fitting a subset gives an upper bound. Verify the same gap
        # to get a lower one, or add an angle that refutes the target.
        if target<=0:
            verify(trial,range_deg=range_deg,minimum=atol,run=run,max_intervals=1)
            return dict(status="bounded",criterion="passive_floor",design=trial,
                        history=history,range_deg=range_deg,optimum=[0.,upper])
        audit = verify(trial,range_deg=range_deg,minimum=target,
                       run=run,max_intervals=max_intervals)
        peak = max(audit["checks"],key=lambda r:r["peak"]["value"])
        witness = peak["peak"]
        angle = witness["angle_deg"]
        history.append(dict(active_deg=angles[:],upper=upper,nominal_nm=trial["gap_nm"],
                            attempted_floor=target,status=audit["status"],
                            sample_deg=angle,sample_gap_nm=peak["gap_nm"],
                            sample_A=1-witness["value"]))
        if audit["status"]=="bounded":
            return dict(status="bounded",design=trial,history=history,audit=audit,
                        range_deg=range_deg,optimum=[target,upper])
        if audit["status"]!="violation" or angle in angles:
            break
        angles.append(angle)
    return dict(status="unresolved",design=trial,history=history,audit=audit,
                range_deg=range_deg,optimum=[0.,upper])


def exposure(design, *, source, ray_W, p_fraction, atol_W, max_intervals=256, max_designs=None, run=None):
    """Bound worst coating watts. Set max_designs to optimize the nominal gap."""
    from heapq import heappush, heappop
    from math import fsum, exp
    if run is None:
        from . import solve as run
    rays = design["rays"]
    lo,hi = p_fraction
    if not (isinstance(source,str) and source.strip() and design["status"]=="sampled"
            and design["stack"]["polarization"]=="s" and len(ray_W)==len(rays)
            and all(isfinite(x) and x>=0 for x in ray_W) and 0<fsum(ray_W)
            and 0<=lo<=hi<=1 and isfinite(atol_W) and atol_W>0
            and type(max_intervals)==int and 1<=max_intervals<=4096):
        raise ValueError("expected s design, ray watts, total p fraction interval and absolute tolerance")
    if max_designs is not None and not (type(max_designs)==int and 1<=max_designs<=1024):
        raise ValueError("expected a positive design budget up to 1024")
    total = fsum(ray_W)
    stack = dict(design["stack"],polarization="p")
    other = optimize(stack,source=source,angles_deg=[r["angle_deg"] for r in rays],
                     gap_n=design["gap_n"],bounds_nm=design["bounds_nm"],
                     tolerance_nm=design["tolerance_nm"],run=run)
    if other["status"]!="sampled":
        return dict(status="unresolved",reason="p_response")
    pairs = list(zip(rays,other["rays"]))
    def value(r,d):
        t = exp(-abs(d-r["center_nm"])*r["rate_per_nm"])
        return r["peak"]*r["h"]*t/((1-t)**2+r["h"]*t)
    def evaluate(d):
        s,p = zip(*[(value(a,d),value(b,d)) for a,b in pairs])
        order = sorted(range(len(rays)),key=lambda j:p[j]-s[j])
        allocation = [0.]*len(rays)
        used = 0.
        for j in order:
            cap = hi if p[j]<s[j] else lo
            allocation[j] = max(0.,min(ray_W[j],cap*total-used))
            used += allocation[j]
        watts = fsum((w-y)*u+y*v for w,y,u,v in zip(ray_W,allocation,s,p))
        return watts,allocation
    # A fixed allocation has an upper bound M on its second derivative.
    # Every such chord is above the minimum endpoint value, even if
    # different rays consume the p allowance at the opposite ends.
    curvature = fsum(w*max(2*r["peak"]*r["rate_per_nm"]**2*(1+4/r["h"])
                            for r in pair) for w,pair in zip(ray_W,pairs))
    if not isfinite(curvature):
        return dict(status="unresolved",reason="curvature")
    center,tol = design["gap_nm"],design["tolerance_nm"]
    def assess(center):
        heap = []
        def add(a,b,left,right):
            lower = max(0.,min(left,right)-curvature*(b-a)**2/8)
            heappush(heap,(lower,a,b,left,right))
        a,b = center-tol,center+tol
        left,right = evaluate(a)[0],evaluate(b)[0]
        best,x = min((left,a),(right,b))
        add(a,b,left,right)
        while best-heap[0][0]>atol_W/2 and len(heap)<max_intervals:
            lower,a,b,left,right = heappop(heap)
            mid = (a+b)/2
            if not a<mid<b:
                add(a,b,left,right)
                break
            v = evaluate(mid)[0]
            best,x = min((best,x),(v,mid))
            add(a,mid,left,v)
            add(mid,b,v,right)
        lower = heap[0][0]
        return lower,best,x,len(heap)

    lower,best,x,intervals = assess(center)
    designs = 1
    upper = None
    if max_designs is not None:
        from math import copysign
        queue = []
        def slope(r,d):
            u = (d-r["center_nm"])*r["rate_per_nm"]
            t = exp(-abs(u))
            den = (1-t)**2+r["h"]*t
            return -copysign(value(r,d)*r["rate_per_nm"]*(1-t*t)/den,u)
        def consider(a,b,c,trial):
            nonlocal lower,best,x,intervals,center
            if trial[0]>lower:
                lower,best,x,intervals = trial
                center = c
            # Freeze the observed adverse placement offset and allocation.
            # This gives an upper response for every nominal gap in [a,b].
            _,witness,d,_ = trial
            ys = evaluate(d)[1]
            gradient = fsum((w-y)*slope(s,d)+y*slope(p,d)
                            for w,y,(s,p) in zip(ray_W,ys,pairs))
            cap = witness+max(gradient*h+curvature*h*h/2 for h in (a-c,b-c))
            heappush(queue,(-min(total,cap),a,b))
        start,stop = design["bounds_nm"]
        consider(start+tol,stop-tol,center,(lower,best,x,intervals))
        while -queue[0][0]-lower>atol_W and designs+2<=max_designs:
            _,a,b = queue[0]
            mid = (a+b)/2
            if not a<mid<b:
                break
            heappop(queue)
            for left,right in ((a,mid),(mid,b)):
                c = (left+right)/2
                consider(left,right,c,assess(c))
            designs += 2
        upper = max(best,-queue[0][0])
    allocation = evaluate(x)[1]
    cases = [dict(stack,task="film",angle_deg=r["angle_deg"],polarization=pol,
                  layers=[dict(n=design["gap_n"],thickness_nm=x),*stack["layers"]])
             for r in rays for pol in ("s","p")]
    powers = [v for w,y in zip(ray_W,allocation) for v in (w-y,y)]
    direct = fsum(w*r["result"]["A"] for w,r in zip(powers,run(cases)))
    error = abs(direct-best)
    cap = best if upper is None else upper
    ok = lower<=best<=cap and cap-lower<=atol_W and error<=atol_W
    return dict(source=source,status="bounded" if ok else "unresolved",
                nominal_nm=center,designs=designs,optimum_W=None if upper is None else [lower,upper],
                minimum_W=[lower,best],witness_gap_nm=x,ray_W=ray_W,ray_p_W=allocation,
                angles_deg=[r["angle_deg"] for r in rays],p_fraction=p_fraction,
                direct_W=direct,discrepancy_W=error,intervals=intervals,
                curvature_W_nm2=curvature,atol_W=atol_W)
