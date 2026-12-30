"""Common sphere necessary conditions across monitored slit illuminations."""
import json
import sys
from cmath import exp
from math import fsum, hypot, isfinite, pi

from .complex_gain import _real
from .slit_counter import cycle
from .slit_direction import _force
from .slit_family import _coefficients, _field
from .slit_pole_ports import solve as read


def _mixture(rows):
    """Propose convex weights without SciPy. Always recheck original rows."""
    def score(row):
        b,p,q = row
        return b-abs(p)-fsum(map(abs,q))
    best = max(range(len(rows)),key=lambda i:score(rows[i]))
    weights = [float(i==best) for i in range(len(rows))]
    current = rows[best]
    for _ in range(12):
        b,p,q = current
        x = 1 if p>0 else -1 if p<0 else 0
        u = [v.conjugate()/abs(v) if v else 0j for v in q]
        def linear(i):
            a,r,d = rows[i]
            return a-x*r-sum((w*v).real for w,v in zip(u,d))
        k = max(range(len(rows)),key=linear)
        a,r,d = rows[k]
        def combine(t):
            s = 1-t
            return s*b+t*a,s*p+t*r,[s*y+t*z for y,z in zip(q,d)]
        lo,hi = 0.,1.
        for j in range(40):
            l,h = (2*lo+hi)/3,(lo+2*hi)/3
            if score(combine(l))>score(combine(h)):
                hi = h
            else:
                lo = l
        t = max((0.,.5,lo,hi,1.),key=lambda v:score(combine(v)))
        if not t:
            break
        weights = [(1-t)*v for v in weights]
        weights[k] += t
        current = combine(t)
    return weights


def _votes(rows):
    """Small problems can also average worst rows of projected subgradient steps."""
    steps = 512
    limit = max(abs(p)+sum(map(abs,q)) for b,p,q in rows)
    h = (1+len(rows[0][2]))**.5/(steps**.5*limit) if limit else 0.
    x = 0.
    u = [0j]*len(rows[0][2])
    weights = [0]*len(rows)
    def violation(i):
        b,p,q = rows[i]
        return b-p*x-sum((w*v).real for w,v in zip(q,u))
    for _ in range(steps):
        k = max(range(len(rows)),key=violation)
        weights[k] += 1
        b,p,q = rows[k]
        x = min(1.,max(-1.,x+h*p))
        for i,w in enumerate(q):
            u[i] += h*w.conjugate()
            u[i] /= max(1.,abs(u[i]))
    return weights


def _bound(rows, phases):
    """Minimize max(b - p*x - Re(q*u)), |x|, |u| <= 1."""
    # Each complex variable has its own unit disk. Keep sparse group tags
    # until the LP so unrelated transfers can vary independently.
    tags = sorted({tag for b,p,q,*extra in rows for tag in dict(extra)})
    rows = [(b,p,[q]+[dict(extra).get(tag,0j) for tag in tags]) for b,p,q,*extra in rows]
    try:
        from scipy.optimize import linprog
    except ImportError:
        weights = _mixture(rows)
        success = False
    else:
        facets = [exp(2j*pi*i/phases) for i in range(phases)]
        size = 2+2*(1+len(tags))
        A = [[-p,*[t for z in q for t in (z.imag,-z.real)],-1] for b,p,q in rows]
        for i in range(1,size-1,2):
            for v in facets:
                row = [0]*size
                row[i:i+2] = [v.imag,v.real]
                A.append(row)
        result = linprog([0]*(size-1)+[1],A_ub=A,
                         b_ub=[-b for b,p,q in rows]+[1]*(len(A)-len(rows)),
                         bounds=[(-1,1)]+[(None,None)]*(size-1))
        success = bool(result.success)
        weights = ([max(0.,-float(w)) for w in result.ineqlin.marginals[:len(rows)]]
                   if success else [])
    def replay(weights):
        def total(f):
            return fsum(w*f(b,p,q) for w,(b,p,q) in zip(weights,rows))
        score = total(lambda b,p,q:b)-abs(total(lambda b,p,q:p))
        for i in range(1+len(tags)):
            score -= hypot(total(lambda b,p,q:q[i].real),total(lambda b,p,q:q[i].imag))
        return score/fsum(weights)
    lower = max(b-abs(p)-fsum(map(abs,q)) for b,p,q in rows)
    if any(weights):
        lower = max(lower,replay(weights))
    if not success and len(rows)<=128:
        lower = max(lower,replay(_votes(rows)))
    if not isfinite(lower):
        raise ArithmeticError("invalid combined bound")
    return dict(status="excluded" if lower>0 else "unresolved",
                signed_lower=lower,proposal=success)


def _planes(report, config, result, directions, pole_error, force_error, scale, gain=0., labels=None):
    drive = result["drive"]
    z = complex(*drive["center"])
    radius = drive["radius"]
    field = []
    for angle,key in ((0,"forward"),(180,"backward")):
        disk = result["force"]["point_disks"][key]
        c,r,d,_,_,e = _field(report,z,angle,0,0,0,0)
        # S1 reversal exchanges the two poles.
        opposite = _field(report,0,180-angle,0,0,0,0)
        width = e+radius*sum(map(abs,opposite))+pole_error
        noise = width+disk["radius"]+gain*(abs(r)+abs(d)+width)
        offset = complex(*disk["center"])-c
        for w in directions:
            extra = [(labels[key],gain*w*c)] if gain else []
            field.append(((w*offset).real-abs(w)*noise,(w*r).real,w*d,*extra))
    if gain:
        return field,[]
    def force(counter):
        return _force(report,config["study"]["wavelength_nm"],counter,config["irradiance_W_m2"])
    def peak(counter):
        a,b,u,cost = force(counter)
        return abs(a)+abs(b)+abs(u)+sum(cost.values())
    c,r,d,cost = force(z)
    noise = (force_error+sum(cost.values())
             +radius*((2*abs(z)+radius)*peak(0)+peak(1j)))
    lo,hi = result["force"]["conditional_N"]
    return field, [((lo-c-noise)*scale,r*scale,d*scale),
                   ((c-hi-noise)*scale,-r*scale,-d*scale)]


def compare(**case):
    """Test a specified calibration radius."""
    return _compare(None,**case)


def registration_limit(*,steps,**case):
    """Return the largest excluded radius sampled by bisection, if any."""
    if type(steps) is not int or steps<1 or case.get("pole_transfer",{}).get("radius",0)<=0:
        raise ValueError("require positive step count and transfer search radius")
    return _compare(steps,**case)


def _compare(steps,/,*,family,direct,alpha,matched,pole_error,force_error_N,force_scale_per_N,
             phases=32,pole_transfer=None):
    """Test a uniform sphere with common radius and index. No feasibility claim."""
    if not isinstance(direct,list) or not direct or type(phases) is not int or phases<4:
        raise ValueError("require scans and at least four support directions")
    if (not 0<_real(alpha)<1 or _real(pole_error)<0 or _real(force_error_N)<0
            or _real(force_scale_per_N)<=0
            or _real(family["alpha"])+sum(_real(s["alpha"]) for s in direct)>_real(alpha)):
        raise ValueError("invalid risk, discrepancy or force scaling")
    config = family["slit"]["receiver"]
    study = config["study"]
    if matched is not True or any("drive" not in s or "annuli_deg" not in s or
            _real(s["wavelength_nm"])!=_real(study["wavelength_nm"]) or
            _real(s["irradiance_W_m2"])!=_real(config["irradiance_W_m2"]) for s in direct):
        return dict(status="unresolved",reason="require matched, monitored annular scans")
    reference = cycle(**family)
    original = reference.get("slit",{}).get("receiver",{})
    base = dict(alpha=alpha,family=reference)
    if "projection_plane" not in original:
        return dict(base,status="unresolved",reason="require bounded cycle")
    scans = [read(**s) for s in direct]
    base.update(direct=scans)
    if any(s["status"]!="bounded" or "point_disks" not in s.get("force",{}) for s in scans):
        return dict(base,status="unresolved",reason="require bounded force and poles")
    report = _coefficients(**{k:study[k] for k in ("wavelength_nm","radius_nm","n",
                                                  "max_order","radius_error_nm","index_radius")})
    def check(transfer):
        return _combine(base,report,config,scans,original,pole_error,force_error_N,
                        force_scale_per_N,phases,transfer)
    if steps is None:
        return check(pole_transfer)
    high = pole_transfer["radius"]
    low = 0.
    history = []
    last = None
    for i in range(steps+1):
        radius = high if i==0 else (low+high)/2
        if radius==0:
            break
        out = check(dict(pole_transfer,radius=radius))
        score = max(row["signed_lower"] for row in
                    [out["poles"],out["with_projection"],*out["individual"]])
        history.append(dict(radius=radius,signed_lower=score))
        if score>0:
            low,last = radius,out
            if i==0:
                break
        else:
            high = radius
    return dict(base,status="lower_bound" if last else "unresolved",
                excluded_through=low if last else None,history=history,force_used=False)


def _combine(base,report,config,scans,original,pole_error,force_error_N,
             force_scale_per_N,phases,pole_transfer):
    gain = 0.
    labels = [None]*len(scans)
    if pole_transfer is not None:
        gain = pole_transfer["radius"]
        labels = pole_transfer["labels"]
        if (not 0<=_real(gain)<1 or len(labels)!=len(scans)
                or any(set(row)!={"forward","backward"} or
                       any(not isinstance(t,str) or not t.strip() for t in row.values())
                       for row in labels)):
            raise ValueError("require transfer radius below one and two labels per scan")
    b,p,u,v = original["projection_plane"]
    directions = [exp(2j*pi*i/phases) for i in range(phases)]
    poles,forces,individual = [],[],[]
    for s,pair in zip(scans,labels):
        field,force = _planes(report,config,s,directions,pole_error,force_error_N,
                              force_scale_per_N,gain,pair)
        individual.append(_bound(field,phases))
        poles.extend(field)
        forces.extend(force)
    together = _bound(poles,phases)
    poles.append((b,p,complex(u,v)))
    projected = _bound(poles,phases)
    # The nominal force inversion relies on absolute pole calibration.
    if gain:
        excluded = any(row["status"]=="excluded" for row in individual+[together,projected])
        return dict(base,status="excluded" if excluded else "unresolved",individual=individual,
                    poles=together,with_projection=projected,pole_transfer=pole_transfer,
                    force_used=False)
    full = _bound(poles+forces,phases)
    excluded = any(row["status"]=="excluded" for row in individual+[together,projected,full])
    return dict(base,status="excluded" if excluded else "unresolved",individual=individual,
                poles=together,with_projection=projected,with_force=full)


if __name__=="__main__":
    case = json.load(sys.stdin)
    json.dump((registration_limit if "steps" in case else compare)(**case),sys.stdout,allow_nan=False)
