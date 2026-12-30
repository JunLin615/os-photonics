"""Standalone reader for incoherent, front-illuminated film power intervals."""
import json
import math
import sys


def number(x):
    return type(x) in (int, float) and math.isfinite(x)


def interval(x):
    if not isinstance(x, (list, tuple)) or len(x)!=2 or not all(map(number,x)) or x[0]>x[1]:
        raise ValueError("expected ordered finite pair")
    return x


def support(box, weights):
    """Optimize a linear merit over intersecting box and unit power simplex."""
    if set(box)!=set("RTA") or any(not 0<=interval(b)[0]<=b[1]<=1 for b in box.values()):
        raise ValueError("expected passive R,T,A intervals")
    lower = math.fsum(b[0] for b in box.values())
    upper = math.fsum(b[1] for b in box.values())
    if lower>1+1e-12 or upper<1-1e-12:
        raise ValueError("no conservative power partition")

    def extreme(high):
        left = max(0.,1-lower)
        values = {q:b[0] for q,b in box.items()}
        for q in sorted(box,key=weights.get,reverse=high):
            take = min(left,box[q][1]-values[q])
            values[q] += take
            left -= take
        return math.fsum(weights[q]*values[q] for q in box)
    return [extreme(False),extreme(True)]


def cover(cells, state, band, angles):
    """Cover a closed box by closed cells. Return a gap witness if incomplete."""
    start, end = band
    bottom, top = angles
    hits = []
    edges = {start,end}
    for c in cells:
        if c["polarization"]!=state:
            continue
        l,h = c["range_nm"]
        a,b = c["angle_range_deg"]
        if h<start or l>end or b<bottom or a>top:
            continue
        hits.append(c)
        edges.update((max(start,l),min(end,h)))
    axis = sorted(edges)
    if start==end:
        axis.append(end)
    # Between successive cuts every intersecting cell either spans
    # the entire open strip or none of it. Closedness covers the seams.
    for x,y in zip(axis,axis[1:]):
        spans = sorted(tuple(c["angle_range_deg"]) for c in hits
                       if c["range_nm"][0]<=x and y<=c["range_nm"][1])
        current = bottom
        for a,b in spans:
            if a>current:
                break
            current = max(current,b)
            if current>=top:
                break
        if not spans or spans[0][0]>bottom or current<top:
            stop = min([a for a,b in spans if a>current]+[top])
            return [],dict(polarization=state,range_nm=[x,y],angle_range_deg=[current,stop])
    return [c["box"] for c in hits],None


def allocate(rows, budget, high):
    """Order the p-minus-s incremental merit, with a possible fractional row."""
    sign = -1 if high else 1
    choices = [(sign*(p-s),i,power) for i,(power,s,p) in enumerate(rows)]
    powers = [0.]*len(rows)
    required, allowed = budget
    for delta,i,power in sorted(choices):
        take = min(power,allowed if delta<0 else max(0.,required))
        powers[i] = take
        required -= take
        allowed -= take
    value = math.fsum((power-x)*s+x*p for x,(power,s,p) in zip(powers,rows))
    return value,powers


def transported_p(k, inward):
    """Local p analyzer in the shortest-rotation pupil frame of cone."""
    for v in (k,inward):
        if (not isinstance(v,(list,tuple)) or len(v)!=3 or not all(map(number,v))
                or abs(math.hypot(*v)-1)>1e-12):
            raise ValueError("expected unit propagation and inward normal")
    x,y,z = k
    cosine = math.fsum(a*b for a,b in zip(k,inward))
    if z<=0 or cosine<=0:
        raise ValueError("expected forward pupil ray incident on front face")
    # Pull the normal back by the inverse minimal rotation. Its
    # transverse projection spans the p analyzer up to an overall sign.
    factor = (inward[2]+cosine)/(1+z)
    a,b = inward[0]-x*factor,inward[1]-y*factor
    sine = math.hypot(a,b)
    if sine<=1e-14:
        return 0.,[1.,0.,0.]
    a,b = a/sine,b/sine
    return math.degrees(math.atan2(sine,cosine)),[a*a-b*b,2*a*b,0.]


def common_support(model, rays, budget):
    """Normalized Stokes ball clipped by calibrated linear readings."""
    if (not isinstance(model,dict) or set(model)-{"source","p_axes","degree_max","monitors"} or
            not isinstance(model.get("source"),str) or not model["source"].strip() or
            any(r["polarization"]!="unknown" for r in rays)):
        raise ValueError("supply sourced common polarization for unknown rays only")
    axes = model.get("p_axes")
    radius = model.get("degree_max",1.)
    if (not isinstance(axes,list) or len(axes)!=len(rays) or not number(radius) or
            not 0<=radius<=1 or any(not isinstance(a,list) or len(a)!=3 or
            not all(map(number,a)) or abs(math.hypot(*a)-1)>1e-12 for a in axes)):
        raise ValueError("expected unit p analyzer per ray and degree limit in [0,1]")
    axes = [[v/math.hypot(*a) for v in a] for a in axes]
    power = [ray["power_W"] for ray in rays]
    total = math.fsum(power)

    def combine(weights):
        return [math.fsum(w*a[j] for w,a in zip(weights,axes)) for j in range(3)]

    def dot(a,b):
        return math.fsum(x*y for x,y in zip(a,b))

    normal = combine(power)
    length = math.hypot(*normal)
    # The p allocation is (total + normal dot Stokes)/2.
    low,high = (2*w-total for w in budget)
    if low>radius*length or high < -radius*length:
        raise ValueError("p budget incompatible with shared Stokes vector")

    cuts = []
    if length:
        cuts.append(([v/length for v in normal],low/length,high/length))
    monitors = model.get("monitors",[])
    if not isinstance(monitors,list) or len(monitors)>8:
        raise ValueError("supply up to eight monitor rows")
    for m in monitors:
        if not isinstance(m,dict) or set(m)!={"response","fraction"}:
            raise ValueError("expected calibrated response and throughput interval")
        row = m["response"]
        if not isinstance(row,list) or len(row)!=4 or not all(map(number,row)):
            raise ValueError("expected finite first Mueller row")
        size = math.hypot(*row[1:])
        a,b = interval(m["fraction"])
        if row[0]-size < -1e-13 or row[0]+size > 1+1e-13 or not 0<=a<=b<=1:
            raise ValueError("expected passive monitor and fractional transmission")
        if not size:
            if not a<=row[0]<=b:
                raise ValueError("incompatible constant monitor")
            continue
        cuts.append(([x/size for x in row[1:]],(a-row[0])/size,(b-row[0])/size))

    def project(v,basis):
        for _ in range(2):
            for axis in basis:
                c = dot(v,axis)
                v = [x-c*y for x,y in zip(v,axis)]
        return v

    def sections(start,center,basis):
        # The projection of the origin onto each active affine space
        # is the center of its intersection with the Stokes ball.
        distance = math.hypot(*center)
        if distance>radius+1e-13:
            return
        yield center,basis,math.sqrt(max(0.,(radius-distance)*(radius+distance)))
        if len(basis)==3:
            return
        for i in range(start,len(cuts)):
            n,a,b = cuts[i]
            v = project(n,basis)
            size = math.hypot(*v)
            if size<1e-14:
                continue
            if size<1e-8:
                raise ValueError("poorly conditioned monitor intersection")
            axis = [x/size for x in v]
            for bound in sorted({a,b}):
                if abs(bound)>radius+1e-13:
                    continue
                step = (bound-dot(n,center))/size
                point = [x+step*y for x,y in zip(center,axis)]
                yield from sections(i+1,point,basis+[axis])

    disks = list(sections(0,[0.,0.,0.],[]))

    def extreme(rows, maximize):
        sign = 1 if maximize else -1
        gradient = combine([sign*w*(p-s) for w,s,p in rows])
        state = None
        for center,basis,reach in disks:
            v = project(gradient,basis)
            size = math.hypot(*v)
            point = center
            if len(basis)<3 and size>1e-14*math.hypot(*gradient):
                point = [x+reach*y/size for x,y in zip(center,v)]
            if all(a-1e-13<=dot(n,point)<=b+1e-13 for n,a,b in cuts):
                if state is None or dot(point,gradient)>dot(state,gradient):
                    state = point
        if state is None:
            raise ValueError("no resolved common Stokes state")
        watts = [w*min(1.,max(0.,(1+dot(a,state))/2)) for w,a in zip(power,axes)]
        value = math.fsum((w-x)*s+x*p for x,(w,s,p) in zip(watts,rows))
        return value,watts,state
    return extreme


def read(table, rays, weights=None, p_fraction=None, shared_stokes=None, transmitted_group=None):
    """Compute separate marginal bounds and a signed weighted sum in W."""
    if table.get("format")!="front-film-rta-1" or not table.get("source") or not table.get("cells"):
        raise ValueError("expected sourced front-film table")
    weights = {"R":0,"T":1,"A":1} if weights is None else weights
    if set(weights)!=set("RTA") or not all(map(number,weights.values())):
        raise ValueError("expected three dimensionless merit weights")
    if not isinstance(rays,list) or not rays:
        raise ValueError("supply incoherent rays")
    for c in table["cells"]:
        if c["polarization"] not in ("s","p") or interval(c["range_nm"])[0]<=0 or not (
                -90<interval(c["angle_range_deg"])[0]<=c["angle_range_deg"][1]<90):
            raise ValueError("invalid cell domain")
        support(c["box"],weights)
    objectives = {q:{x:int(x==q) for x in "RTA"} for q in "RTA"}
    objectives["merit"] = weights
    samples = {q:[[],[]] for q in objectives}
    unknown, fixed = [], []
    missing, gaps = [], []
    for j,ray in enumerate(rays):
        axes = set(ray)-{"polarization","power_W"}
        if axes=={"wavelength_nm","angle_deg"}:
            band = interval([ray["wavelength_nm"]]*2)
            angles = interval([ray["angle_deg"]]*2)
        elif axes=={"range_nm","angle_range_deg"}:
            band, angles = interval(ray["range_nm"]),interval(ray["angle_range_deg"])
        else:
            raise ValueError("expected point or rectangular wavelength and angle support")
        pol,p = ray.get("polarization"),ray.get("power_W")
        if (not number(p) or p<0 or pol not in ("s","p","unknown") or band[0]<=0 or
                angles[0]<=-90 or angles[1]>=90):
            raise ValueError("invalid power, polarization or support")
        if pol=="unknown":
            unknown.append(j)
        elif pol=="p":
            fixed.append(p)
        boxes = {}
        for state in ("sp" if pol=="unknown" else pol):
            hits,gap = cover(table["cells"],state,band,angles)
            if gap:
                gaps.append(dict(ray=j,**gap))
                if not missing or missing[-1]!=j:
                    missing.append(j)
                hits = [{q:[0,1] for q in "RTA"}]
            boxes[state] = hits
        for name,coeff in objectives.items():
            costs = {}
            for state,hits in boxes.items():
                v = [support(box,coeff) for box in hits]
                costs[state] = [min(x[0] for x in v),max(x[1] for x in v)]
            for k in range(2):
                s,t = (costs["s"][k],costs["p"][k]) if pol=="unknown" else (costs[pol][k],)*2
                samples[name][k].append((p if pol=="unknown" else 0,s,t))
    total = math.fsum(r["power_W"] for r in rays)
    free = math.fsum(rays[i]["power_W"] for i in unknown)
    known = math.fsum(fixed)
    lo,hi = (0.,1.) if p_fraction is None else interval(p_fraction)
    if not 0<=lo<=hi<=1:
        raise ValueError("expected p fraction of total incident W")
    eps = 8*math.ulp(total)
    budget = [max(0.,lo*total-known-eps),min(free,hi*total-known+eps)]
    if budget[0]>budget[1]:
        raise ValueError("polarization budget contradicts ray powers")
    common = common_support(shared_stokes,rays,budget) if shared_stokes is not None else None
    result = {"shared_stokes":shared_stokes} if common else {}
    for name,pair in samples.items():
        bounds = []
        for k,rows in enumerate(pair):
            if common:
                value,power,state = common(rows,k==1)
                if name=="merit":
                    result["upper_stokes" if k else "lower_stokes"] = state
            else:
                value,power = allocate(rows,budget,k==1)
            value += math.fsum(ray["power_W"]*rows[i][1] for i,ray in enumerate(rays)
                               if ray["polarization"]!="unknown")
            bounds.append(value)
            if name=="merit":
                result["upper_p_W" if k else "lower_p_W"] = [
                    (power[i] if ray["polarization"]=="unknown" else
                     ray["power_W"] if ray["polarization"]=="p" else 0.)
                    for i,ray in enumerate(rays)]
        result[name+"_W"] = bounds
    if transmitted_group is not None:
        if (not isinstance(transmitted_group,list) or not transmitted_group or
                any(type(i)!=int or not 0<=i<len(rays) for i in transmitted_group)
                or len(set(transmitted_group))!=len(transmitted_group)):
            raise ValueError("supply distinct zero-based ray indices for transmitted_group")
        group = set(transmitted_group)
        record = dict(indices=transmitted_group,range=None,status="unresolved_total")
        result["transmitted_share"] = record
        if result["T_W"][0]>64*math.ulp(total):
            record.update(status="bounded",range=[])
            for k in range(2):
                # Optimize N - f (N+D) at fixed trial share f. Negative
                # coefficients reverse the choice of interval endpoints.
                lo_f,hi_f = 0.,1.
                for _ in range(48):
                    f = (lo_f+hi_f)/2
                    terms = []
                    fixed_terms = []
                    for i,ray in enumerate(rays):
                        c = (1-f) if i in group else -f
                        w,s,p = samples["T"][k if c>0 else 1-k][i]
                        terms.append((w,c*s,c*p))
                        if ray["polarization"]!="unknown":
                            fixed_terms.append(ray["power_W"]*c*s)
                    if common:
                        score,_,state = common(terms,k==1)
                    else:
                        score,_ = allocate(terms,budget,k==1)
                    if score+math.fsum(fixed_terms)>0:
                        lo_f = f
                    else:
                        hi_f = f
                record["range"].append(hi_f if k else lo_f)
                if common:
                    record["upper_stokes" if k else "lower_stokes"] = state
    return dict(result,p_fraction=[lo,hi],source=table["source"],weights=weights,uncovered=missing,gaps=gaps,
                incident_W=total,
                uncovered_W=math.fsum(rays[i]["power_W"] for i in missing))


def build(source, stack, bands_nm, angles_deg, *, max_intervals=64, tolerance=.001, **process):
    """Export pointwise hulls over explicit wavelength and angle rectangles."""
    from os_photonics import session
    if not isinstance(source,str) or not source.strip() or not bands_nm or not angles_deg:
        raise ValueError("supply model provenance and nonempty axes")
    if set(process)-{"scale_range","layer_radius_nm","index_error"}:
        raise ValueError("use a single common film process domain")
    cells = []
    with session() as run:
        for angles in angles_deg:
            for band in bands_nm:
                for pol in "sp":
                    query = dict(task="bandbound",method="taylor",stack=stack,range_nm=band,
                                 angle_deg=sum(interval(angles))/2,angle_range_deg=angles,
                                 polarization=pol,max_intervals=max_intervals,tolerance=tolerance,**process)
                    box, evidence = {}, {}
                    for q in "RTA":
                        r = run(dict(query,quantity=q))["result"]
                        panels = r["intervals"]
                        box[q] = [min(x["min"] for x in panels),max(x["max"] for x in panels)]
                        evidence[q] = dict(panels=len(panels),integral_status=r["status"])
                    cells.append(dict(range_nm=band,angle_range_deg=angles,polarization=pol,
                                      box=box,evidence=evidence))
    return dict(format="front-film-rta-1",source=source,method="taylor",stack=stack,
                process=process,max_intervals=max_intervals,tolerance=tolerance,cells=cells)


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as stream:
        print(json.dumps(read(json.load(stream),**json.load(sys.stdin)),allow_nan=False))
