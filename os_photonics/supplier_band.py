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


def solve(*, table, gains, observations, rays, meters=(), blocks=1, passes=8):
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
        _interval(meter["reading_A"])

    def evaluate(bounds):
        if not _contract(bounds,equations,passes):
            return None
        rows = [dict(r,fraction=bounds[i]) for i,r in enumerate(channels)]
        current = dict(table,channels=rows)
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
        for meter in meters:
            a,b = meter["reading_A"]
            lo,hi = bounds[meter["gain"]]
            interval = bands[meter["band"]]["current_A"]
            lower,upper = max(a*lo,interval[0]),min(b*hi,interval[1])
            if lower-upper > 1e-13*max(hi*b,interval[1]):
                return None
            exact &= a*lo<=interval[0] and b*hi>=interval[1]
            if lower<=upper:
                interval[:] = lower,upper
        exact &= all(a*(bounds[g][0] if g else 1) <=
                     math.fsum(c*bounds[k][0] for k,c in terms.items()) <=
                     b*(bounds[g][1] if g else 1) for terms,g,(a,b) in equations)
        known = exact and all(x["status"]=="compatible" for x in checks+results)
        return dict(status="compatible" if known else "unresolved",
                    gains={k:bounds[k] for k in gains}, fractions=[r["fraction"] for r in rows],
                    bands=bands, rays=results)

    pending = [box]
    leaves = []
    excluded = 0
    while pending:
        bounds = pending.pop(0)
        result = evaluate(bounds)
        if result is None:
            excluded += 1
            continue
        if len(leaves)+len(pending)+excluded+1 < blocks:
            widths = [(1-bounds[k][0]/bounds[k][1],k) for k in gains]
            if widths:
                _,k = max(widths)
                a,b = bounds[k]
                mid = a+(b-a)/2
                if a<mid<b:
                    pending.extend([dict(bounds,**{k:(a,mid)}),dict(bounds,**{k:(mid,b)})])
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
                channel_keys=list(index))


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
