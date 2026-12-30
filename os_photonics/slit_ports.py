"""Uniform-sphere exclusion under known complex aperture and calibrated port scales."""
from cmath import exp
from itertools import combinations
from math import fsum,isfinite,log,radians
import json
import sys
from .complex_gain import _real,_pair
from .count_limits import _mean_interval
from .slit_family import _coefficients,_links
from .slit_raw import _frame
from .slit_samples import _operator,_weights
from .slit_solve import _validate,_proposal,_json


def disk(*,frame,steps_deg,gains,dark,transfer,alpha):
    """Enclose the transfer-corrected complex field from four difference strips."""
    if not 1e-12<=_real(alpha)<1:
        raise ValueError("expected a frame risk")
    z = complex(*_pair(transfer))
    if not abs(z):
        return None
    limits = []
    for j,k,n,_ in _frame(frame,[0,0],steps_deg,dark,gains):
        if type(n)!=int or not 0<=n<=10**15:
            raise ValueError("invalid raw count")
        limits.append([(v-dark[k])/gains[k] for v in _mean_interval(n,log(16/alpha))])
    strips = []
    for i,t in enumerate(steps_deg):
        a,b = limits[2*i:2*i+2]
        # Re(field * transfer * exp(-i t)) = (plus - minus)/(2 N R).
        p = z*exp(-1j*radians(t))
        scale = 2*frame["events_per_unit"]*frame["reference"]
        strips.append((p.real,-p.imag,[(a[0]-b[1])/scale,(a[1]-b[0])/scale]))
    boxes = []
    for (a,b,x),(c,d,y) in combinations(strips,2):
        det = a*d-b*c
        if abs(det)<=1e-10*abs(z)**2:
            continue
        corners = [complex(d*u-b*v,a*v-c*u)/det for u in x for v in y]
        center = sum(corners)/4
        radius = max(abs(v-center) for v in corners)
        if isfinite(radius+abs(center)):
            boxes.append((center,radius))
    return min(boxes,key=lambda r:r[1]) if boxes else None


def bound(*,study,samples,alpha,calibrated,poisson,phases=32):
    """Use a proposed signed projection solely to lower-bound the maximum error."""
    if (not 1e-12<=_real(alpha)<1 or not 1<=len(study["readings"])<=64
            or type(phases)!=int or not 8<=phases<=128):
        raise ValueError("expected risk, 1–64 readings and 8–128 phases")
    if calibrated is not True or poisson is not True:
        return dict(status="unresolved",reason="known port, field and aperture calibration required")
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
        width += abs(w)*(e+noise+q.get("differential_gain",0)*sum(map(abs,terms[id(row)])))
        width += abs((w*a).real)*fraction
    cost = (abs(radius)+abs(index)+width+sum(map(abs,gain.values()))+sum(map(abs,shift.values()))
            +q["margin"]+q.get("observation_error",0))
    if not isfinite(signal-cost):
        raise ArithmeticError("nonfinite projection")
    lower = max(0.,signal-cost)
    return dict(source=q["source"],status="excluded" if lower>q["error"] else "unresolved",
                lower=lower,signal=signal,cost=cost,weights=[_json(w) for w in factors],
                alpha=alpha,centers=[r["observed"] for r in rows],radii=errors)


if __name__=="__main__":
    json.dump(bound(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
