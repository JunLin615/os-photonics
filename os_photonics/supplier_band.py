"""Discrete, incoherent spectral mixtures sharing power calibration factors."""
import math
from .supplier_phase import _number, _key, joint, register


def _interval(pair):
    a,b = map(_number,pair)
    if not 0 <= a <= b:
        raise ValueError("expected nonnegative interval")
    return a,b


def _contract(box, equations, passes):
    # For each sum of nonnegative powers in [a*g,b*g], propagate through
    # every term in both directions. Stop early on an empty intersection.
    def narrow(key, lower, upper):
        lo,hi = box[key]
        x,y = max(lo,lower),min(hi,upper)
        if x > y:
            if x-y > 1e-13*max(1,x):
                return False
            return True
        box[key] = x,y
        return True

    for _ in range(passes):
        before = box.copy()
        for terms,gain,(a,b) in equations:
            low,high = (math.fsum(c*box[k][i] for k,c in terms.items()) for i in (0,1))
            if gain is not None:
                if b and not narrow(gain,low/b,high/a if a else math.inf):
                    return False
                a,b = a*box[gain][0],b*box[gain][1]
            if low>b+1e-13 or high<a-1e-13:
                return False
            for key,c in terms.items():
                rest = [k for k in terms if k != key]
                lower = (a-math.fsum(terms[k]*box[k][1] for k in rest))/c
                upper = (b-math.fsum(terms[k]*box[k][0] for k in rest))/c
                if not narrow(key,lower,upper):
                    return False
        if before == box:
            break
    return True


def _tighten(bands, rays, rows, index, equations, bounds):
    """Substitute a measured mixture into the incoherent diagonal sum."""
    from .supplier_phase import _cross, _projection
    from cmath import phase

    unknown = dict(fraction=[0.,1.],phase=None)
    for name,band in bands.items():
        for field,interval in band.items():
            terms = {}
            residual = [0.,0.]
            for ray in rays:
                if ray["band"] != name:
                    continue
                x,y = (complex(*ray["incident_sqrt_W"][p]) for p in "sp")
                pt = ray["wavelength_nm"],ray["angle_deg"]
                for q in "RT":
                    scale = (float(q=="R") if field=="reflected_W" else
                             float(q=="T") if field=="transmitted_W" else ray[q+"_A_W"])
                    if field=="charge_C":
                        scale *= ray["duration_s"]
                    for out in "sp":
                        pair = []
                        for p,z in zip("sp",(x,y)):
                            k = index.get((*pt,p,out,q))
                            pair.append(unknown if k is None else rows[k])
                            if k is None:
                                residual[1] += scale*abs(z)**2
                            else:
                                terms[k] = terms.get(k,0.)+scale*abs(z)**2
                        projection = _projection(_cross(*pair),phase(x.conjugate()*y))
                        for i in (0,1):
                            residual[i] += scale*2*abs(x)*abs(y)*projection[i]
            for weights,gain,reading in equations:
                if gain is None:
                    continue
                # Piecewise-linear bound in the substitution multiplier.
                for factor in {terms[k]/w for k,w in weights.items() if terms.get(k)}:
                    for i in (0,1):
                        value = residual[i]+factor*bounds[gain][i]*reading[i]
                        for k in terms.keys() | weights.keys():
                            c = terms.get(k,0.)-factor*weights.get(k,0.)
                            value += c*bounds[k][i if c>=0 else 1-i]
                        if interval[0]<=value<=interval[1]:
                            interval[i] = value


def _interpolate(rows, index, rays, patches):
    """Bilinear power and optionally lifted phase on explicitly licensed cells."""
    from itertools import product
    additions = {}
    for patch in patches:
        axes = [tuple(map(_number,patch[k])) for k in ("wavelength_nm","angle_deg")]
        (a,b),(c,d) = axes
        error = _number(patch["error_fraction"])
        if not (0<a<b and -90<c<d<90 and error>=0 and patch["source"].strip()):
            raise ValueError("invalid interpolation domain or bound")
        tail = _key(dict(patch,wavelength_nm=a,angle_deg=c))[2:]
        corners = [rows[index[(w,t)+tail]] for w,t in product(*axes)]
        if "turns" in patch:
            turns = patch["turns"]
            e = _number(patch["error_rad"])
            if (len(turns)!=4 or any(type(x)!=int for x in turns) or e<0 or
                    not all(r["phase"] for r in corners)):
                raise ValueError("require four measured phases, integer lifts and error")
        elif "error_rad" in patch:
            raise ValueError("supply phase lifts")
        for w,t in dict.fromkeys((r["wavelength_nm"],r["angle_deg"]) for r in rays):
            key = (w,t)+tail
            if key in index or not (a<=w<=b and c<=t<=d):
                continue
            if key in additions:
                raise ValueError("ambiguous overlapping interpolation domains")
            u,v = (w-a)/(b-a),(t-c)/(d-c)
            weights = [(1-u)*(1-v),(1-u)*v,u*(1-v),u*v]
            def mean(values):
                return math.fsum(x*y for x,y in zip(weights,values))
            lo,hi = [mean(r["fraction"][i] for r in corners) for i in (0,1)]
            phase = None
            if "turns" in patch:
                phase = dict(phase_rad=mean(r["phase"]["phase_rad"]+math.tau*k
                                            for r,k in zip(corners,turns)),
                             error_rad=e+mean(r["phase"]["error_rad"] for r in corners))
            additions[key] = dict(wavelength_nm=w,angle_deg=t,polarization=tail[0],
                                  output=tail[1],quantity=tail[2],phase=phase,
                                  fraction=[max(0.,lo-error),min(1.,hi+error)],
                                  source=patch["source"])
    return additions


def _feedback(bands, results, rays, meters, bounds, passes):
    # Use one current variable per illumination, shared across all time gates.
    values = bounds.copy()
    equations = []
    for i,(ray,result) in enumerate(zip(rays,results)):
        values[("I",i)] = tuple(ray["R_A_W"]*r+ray["T_A_W"]*t for r,t in
                                zip(result["reflected_W"],result["transmitted_W"]))
    for name,band in bands.items():
        for field in ("current_A","charge_C"):
            terms = {("I",i):1. if field=="current_A" else ray["duration_s"]
                     for i,ray in enumerate(rays) if ray["band"]==name}
            terms = {k:v for k,v in terms.items() if v}
            if terms:
                equations.append((terms,None,band[field]))
    exact = True
    for meter in meters:
        charge = "reading_C" in meter
        field = "charge_C" if charge else "current_A"
        g = meter["gain"]
        durations = meter.get("gate_s")
        if durations is not None and (not charge or len(durations)!=len(rays)):
            raise ValueError("gate_s requires charge and one duration per ray")
        terms = {}
        for i,ray in enumerate(rays):
            if ray["band"]!=meter["band"]:
                continue
            dt = ray["duration_s"] if durations is None else _number(durations[i])
            if not 0<=dt<=ray["duration_s"]:
                raise ValueError("gate outside illumination")
            if not charge or dt:
                terms[("I",i)] = dt if charge else 1.
        a,b = meter["reading_C" if charge else "reading_A"]
        interval = bands[meter["band"]][field] if durations is None else [
            math.fsum(w*values[k][i] for k,w in terms.items()) for i in (0,1)]
        lo,hi = max(a*values[g][0],interval[0]),min(b*values[g][1],interval[1])
        if lo-hi>1e-13*max(lo,hi):
            return None
        exact &= a*values[g][0]<=interval[0] and b*values[g][1]>=interval[1]
        if lo<=hi:
            interval[:] = lo,hi
        if terms:
            equations.append((terms,g,(a,b)))
    if not _contract(values,equations,passes):
        return None
    for g in bounds:
        bounds[g] = values[g]
    for i,result in enumerate(results):
        result["current_A"] = values[("I",i)]
    for terms,g,interval in equations:
        if g is None:
            lo,hi = [math.fsum(w*values[k][i] for k,w in terms.items()) for i in (0,1)]
            if max(lo,interval[0])<=min(hi,interval[1]):
                interval[:] = max(lo,interval[0]),min(hi,interval[1])
    return exact


def solve(*, table, gains, observations, rays, meters=(), blocks=1, passes=8,
          refine=False, patches=(), prefix=""):
    """Cover the feasible set by at most blocks calibration boxes."""
    if any(type(x) is not int or x<1 for x in (blocks,passes)) or not rays:
        raise ValueError("positive block and iteration counts and nonempty rays required")
    # Rebuild the registered prior from source records, not derived fields.
    table = register(spectrum=table["spectrum"],phase=table["phase"])
    if table["spectrum"].get("resolved_outputs") is not True:
        raise ValueError("need resolved channel powers")
    channels = table["channels"]
    box = {i:tuple(r["fraction"]) for i,r in enumerate(channels)}
    index = {_key(r):i for i,r in enumerate(channels)}
    for name,pair in gains.items():
        if not isinstance(name,str) or not name or _interval(pair)[0]<=0:
            raise ValueError("positive shared correction factors required")
        box[name] = _interval(pair)
    if type(refine)!=bool or not isinstance(prefix,str) or set(prefix)-set("01"):
        raise ValueError("expected boolean refine and binary prefix")
    if refine:
        for i,r in enumerate(channels):
            if r["phase"] and box[i][1]:
                phi = r["phase"]["phase_rad"]
                width = min(math.pi,r["phase"]["error_rad"])
                box["phase",i] = (phi-width,phi+width)
    columns = {}
    for key,i in index.items():
        columns.setdefault(key[:3],{})[i] = 1.
    equations = [(group,None,(0.,1.)) for group in columns.values()]
    for obs in observations:
        terms = {}
        for term in obs["terms"]:
            key = _key(term)
            weight = _number(term["weight"])
            if key not in index or weight<=0:
                raise ValueError("positive weights on registered channels required")
            i = index[key]
            terms[i] = terms.get(i,0.)+weight
        if not terms or obs["gain"] not in gains:
            raise ValueError("empty observation or unknown calibration")
        equations.append((terms,obs["gain"],_interval(obs["reading"])))
    points = list(dict.fromkeys(k[:2] for k in index))
    for ray in rays:
        if not isinstance(ray["band"],str) or not ray["band"]:
            raise ValueError("expected band name")
        for k in ("R_A_W","T_A_W","duration_s"):
            if _number(ray[k])<0:
                raise ValueError("negative detector coefficient or duration")

    for meter in meters:
        if meter["gain"] not in gains or meter["band"] not in {r["band"] for r in rays}:
            raise ValueError("unknown system band or gain")
        if ("reading_A" in meter)==("reading_C" in meter):
            raise ValueError("supply exactly one current or charge interval")
        _interval(meter.get("reading_A",meter.get("reading_C")))

    def evaluate(bounds):
        if not _contract(bounds,equations,passes):
            return None
        rows = [dict(r,fraction=bounds[i]) for i,r in enumerate(channels)]
        for i,r in enumerate(rows):
            if ("phase",i) in bounds:
                lo,hi = bounds["phase",i]
                r["phase"] = dict(phase_rad=(lo+hi)/2,error_rad=(hi-lo)/2)
        added = _interpolate(rows,index,rays,patches)
        current = dict(table,channels=rows+list(added.values()))
        def point(w,a,drive):
            return joint(table=current,wavelength_nm=w,angle_deg=a,incident_sqrt_W=drive)
        # Check dark calibration points too. Each point has independent phases.
        checks = [point(w,a,dict(s=[1,0],p=[0,0])) for w,a in points]
        results = [point(r["wavelength_nm"],r["angle_deg"],r["incident_sqrt_W"]) for r in rays]
        if any(x["status"]=="incompatible" for x in checks+results):
            return None
        bands = {}
        for ray,result in zip(rays,results):
            band = bands.setdefault(ray["band"],{})
            for i in (0,1):
                r,t = result["reflected_W"][i],result["transmitted_W"][i]
                amps = ray["R_A_W"]*r+ray["T_A_W"]*t
                for k,x in zip(("reflected_W","transmitted_W","current_A","charge_C"),
                               (r,t,amps,amps*ray["duration_s"])):
                    band.setdefault(k,[0.,0.])[i] += x
        _tighten(bands,rays,rows,index,equations,bounds)
        exact = all(a==b for a,b in bounds.values())
        if meters:
            consistent = _feedback(bands,results,rays,meters,bounds,passes)
            if consistent is None:
                return None
            exact &= consistent
        exact &= not added
        exact &= all(a*(bounds[g][0] if g else 1) <=
                     math.fsum(c*bounds[k][0] for k,c in terms.items()) <=
                     b*(bounds[g][1] if g else 1) for terms,g,(a,b) in equations)
        known = exact and all(x["status"]=="compatible" for x in checks+results)
        return dict(status="compatible" if known else "unresolved",
                    gains={k:bounds[k] for k in gains}, fractions=[r["fraction"] for r in rows],
                    phase_rad=[bounds.get(("phase",i)) for i in range(len(rows))],
                    interpolated=list(added.values()),bands=bands, rays=results)

    def split(bounds):
        widths = {k:1-bounds[k][0]/bounds[k][1] for k in gains}
        if refine:
            for k,(a,b) in bounds.items():
                if not isinstance(k,str):
                    widths[k] = (b-a)/(math.tau if isinstance(k,tuple) else 1.)
        for k in sorted(widths,key=widths.get,reverse=True):
            a,b = bounds[k]
            mid = a+(b-a)/2
            if a<mid<b:
                return [{**bounds,k:pair} for pair in ((a,mid),(mid,b))]
        return []

    # Prefix partitions the uncontracted prior so workers need no parent state.
    for bit in prefix:
        children = split(box)
        if not children:
            raise ValueError("prefix beyond available precision")
        box = children[int(bit)]
    pending = [(box,prefix)]
    leaves = []
    excluded = 0
    while pending:
        bounds,path = pending.pop(0)
        result = evaluate(bounds)
        if result is None:
            excluded += 1
            continue
        if len(leaves)+len(pending)+excluded+1 < blocks:
            children = split(bounds)
            if children:
                pending.extend((child,path+str(i)) for i,child in enumerate(children))
                continue
        leaves.append(result)
    status = "incompatible"
    bands = {}
    if leaves:
        status = "compatible" if any(l["status"]=="compatible" for l in leaves) else "unresolved"
        for name,values in leaves[0]["bands"].items():
            bands[name] = {k:[f(l["bands"][name][k][i] for l in leaves)
                              for i,f in enumerate((min,max))] for k in values}
    return dict(status=status, bands=bands, excluded=excluded, blocks=leaves,
                channel_keys=list(index),prefix=prefix)


def example():
    meta = dict(specimen="plate",side="front",planes="faces",basis="flux sp",
                source="synthetic",instrument="ideal",kind="synthetic")
    rows,terms,rays = [],[],[]
    for w,a in [(532,44),(640,46)]:
        pt = dict(wavelength_nm=w,angle_deg=a)
        rows.append(dict(pt,polarization="s",R_s=[.2,.6],R_p=[0,0],T_s=[.5,.5],T_p=[0,0]))
        terms.append(dict(pt,polarization="s",quantity="R",output="s",weight=.5))
        rays.append(dict(pt,band="monitor",incident_sqrt_W=dict(s=[.01,0],p=[0,0]),
                         R_A_W=.4,T_A_W=0,duration_s=.001))
    table = register(spectrum=dict(meta,passive_bounds=True,resolved_outputs=True,rows=rows),
                     phase=dict(meta,time="-iwt",rows=[]))
    return dict(table=table,gains=dict(meter=[.8,1.2]),rays=rays,blocks=8,
                observations=[dict(terms=terms,gain="meter",reading=[.3,.31])])
