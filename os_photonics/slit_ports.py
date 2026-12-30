"""Uniform-sphere exclusion under known complex aperture and calibrated port scales."""
from cmath import exp
from itertools import combinations
from math import fsum,isfinite,log,radians,sqrt,sin,pi
import json
import sys
from .complex_gain import _real,_pair
from .count_limits import _mean_interval
from .slit_family import _coefficients,_links
from .slit_raw import _frame
from .slit_difference import support
from .slit_remainder import correlated_cost
from .slit_identify import clip
from .slit_samples import _operator,_weights
from .slit_solve import _validate,_proposal,_json


def _strip_hull(strips,cap):
    polygon = [(-cap,-cap),(cap,-cap),(cap,cap),(-cap,cap)]
    for a,b,(lo,hi) in strips:
        polygon = clip(polygon,lambda p:a*p[0]+b*p[1]-lo)
        polygon = clip(polygon,lambda p:hi-a*p[0]-b*p[1])
    if not polygon:
        return None
    x,y = zip(*polygon)
    center = complex((min(x)+max(x))/2,(min(y)+max(y))/2)
    return center,max(abs(complex(*p)-center) for p in polygon)


def disk(*,frame,steps_deg,gains,dark,transfer,alpha,uncertainty=None,all_steps=False):
    """Enclose the transfer-corrected complex field from four difference strips."""
    if not 1e-12<=_real(alpha)<1 or type(all_steps) is not bool:
        raise ValueError("expected a frame risk and boolean all_steps")
    errors = dict(transfer=0,gain=0,reference=0,step_rad=0,dark=0)
    if uncertainty is not None:
        if set(uncertainty)!=set(errors):
            raise ValueError("supply transfer, gain, reference, step_rad and dark errors")
        errors.update(uncertainty)
    if (not all(0<=_real(errors[k])<1 for k in ("transfer","gain","reference"))
            or not 0<=_real(errors["step_rad"])<=pi or _real(errors["dark"])<0):
        raise ValueError("invalid calibration uncertainty")
    z = complex(*_pair(transfer))
    if not abs(z):
        return None
    limits = []
    for j,k,n,_ in _frame(frame,[0,0],steps_deg,dark,gains):
        if type(n)!=int or not 0<=n<=10**15:
            raise ValueError("invalid raw count")
        low,high = _mean_interval(n,log(16/alpha))
        a = max(0.,low-dark[k]-errors["dark"])/(gains[k]*(1+errors["gain"]))
        b = (high-max(0.,dark[k]-errors["dark"]))/(gains[k]*(1-errors["gain"]))
        if b<a:
            return None
        limits.append((a,b))
    # Opposite-port sums determine |y|²+R² before transfer correction.
    N = frame["events_per_unit"]
    ref = [frame["reference"]*(1+sign*errors["reference"]) for sign in (-1,1)]
    power = min((a[1]+b[1])/N for a,b in zip(limits[::2],limits[1::2]))-ref[0]**2
    if power<0:
        return None
    cap = sqrt(power)
    phase = cap*2*sin(errors["step_rad"]/2)
    strips = []
    for i,t in enumerate(steps_deg):
        a,b = limits[2*i:2*i+2]
        direction = exp(-1j*radians(t))
        bounds = [v/(2*N*r) for r in ref for v in (a[0]-b[1],a[1]-b[0])]
        strips.append((direction.real,-direction.imag,(min(bounds)-phase,max(bounds)+phase)))
    boxes = []
    for (a,b,x),(c,d,y) in combinations(strips,2):
        det = a*d-b*c
        if abs(det)<=1e-10:
            continue
        corners = [complex(d*u-b*v,a*v-c*u)/det for u in x for v in y]
        center = sum(corners)/4
        radius = max(abs(v-center) for v in corners)
        if isfinite(radius+abs(center)):
            boxes.append((center,radius))
    if not boxes:
        return None
    if all_steps:
        hull = _strip_hull(strips,cap)
        if hull is None:
            return None
        boxes.append(hull)
    center,radius = min(boxes,key=lambda r:r[1])
    drift = errors["transfer"]
    return center/z,(radius+abs(center)*drift)/(abs(z)*(1-drift))


def bound(*,study,samples,alpha,calibrated,poisson,phases=32,
          shared_reference=False,correlated=False):
    """Use a proposed signed projection solely to lower-bound the maximum error."""
    if (not 1e-12<=_real(alpha)<1 or not 1<=len(study["readings"])<=64
            or type(phases)!=int or not 8<=phases<=128):
        raise ValueError("expected risk, 1–64 readings and 8–128 phases")
    if type(shared_reference) is not bool or type(correlated) is not bool:
        raise ValueError("declare shared reference and correlation explicitly")
    if calibrated is not True or poisson is not True:
        return dict(status="unresolved",reason="bounded port and field calibration and known aperture required")
    rows = []
    errors = []
    for item in study["readings"]:
        row = dict(item)
        if "observed" in row:
            raise ValueError("expected raw counts only")
        point = disk(**row.pop("ports"),alpha=alpha/len(study["readings"]))
        if point is None:
            return dict(status="unresolved",reason="degenerate quadratures")
        row["observed"] = _json(point[0])
        rows.append(row)
        errors.append(point[1])
    q = dict(study,readings=rows)
    _validate(q)
    weights,total = _weights(q,samples,[0,0],1)
    report = _coefficients(**{k:q[k] for k in ("wavelength_nm","radius_nm","n",
                                               "max_order","radius_error_nm","index_radius")})
    if report["status"]!="bounded":
        return dict(status="unresolved",reason="coefficient range")
    diff = q.get("differential_offset_deg",0)
    motion = q["offset_limit_deg"]+diff
    fraction = diff/motion if motion else 0.
    op = _operator(q,report,samples,weights,total,motion)
    terms = {id(row):op(row) for row in rows}
    proposal = _proposal(q,phases,None,lambda row:terms[id(row)])
    if "weighted" not in proposal:
        return proposal
    factors = [complex(*r["weight"]) for r in proposal["weighted"]]
    norm = fsum(map(abs,factors))
    names = {r["group"] for r in rows}
    gains = _links(names,q.get("gain_links"))
    shifts = _links(names,q.get("offset_links"))
    gain,shift = {},{}
    signal = width = radius = 0.
    angular = count = 0.
    index = 0j
    for row,w,noise in zip(rows,factors,errors):
        w /= norm
        c,r,d,a,g,e = terms[id(row)]
        signal += (w*(complex(*row["observed"])-c)).real
        radius += (w*r).real
        index += w*d
        j,k = gains[row["group"]],shifts[row["group"]]
        gain[j] = gain.get(j,0j)+w*g
        shift[k] = shift.get(k,0.)+(w*a).real*(1-fraction)
        angular += abs(w)*e
        count += abs(w)*noise
        width += abs(w)*q.get("differential_gain",0)*sum(map(abs,terms[id(row)]))
        width += abs((w*a).real)*fraction
    if correlated:
        # The same coefficient and pointing defects apply at every aperture
        # sample. Charge nonlinear terms after signed quadrature.
        expanded = ((r["group"],complex(*r["counter"]),r["angle_deg"]+q["slit_half_deg"]*v["x"],
                     int(r["channel"]=="S2"),None,w*h/total)
                    for r,w in zip(rows,factors) for v,h in zip(samples,weights))
        angular = min(angular,correlated_cost(report,expanded,norm,0,motion,fraction,
                                              q["gain_error"],gains,shifts,0,0))
    if shared_reference:
        cost = support(study["readings"],[complex(*r["observed"]) for r in rows],errors,
                       [w/norm for w in factors],alpha)
        if cost is not None:
            count = min(count,cost)
    cost = (abs(radius)+abs(index)+width+angular+count+sum(map(abs,gain.values()))+sum(map(abs,shift.values()))
            +q["margin"]+q.get("observation_error",0))
    if not isfinite(signal-cost):
        raise ArithmeticError("nonfinite projection")
    lower = max(0.,signal-cost)
    return dict(source=q["source"],status="excluded" if lower>q["error"] else "unresolved",
                angular_cost=angular,port_cost=count,
                lower=lower,signal=signal,cost=cost,weights=[_json(w) for w in factors],
                alpha=alpha,centers=[r["observed"] for r in rows],radii=errors)


if __name__=="__main__":
    json.dump(bound(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
