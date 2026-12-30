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


def _bound(rows, phases):
    """Minimize max(b - p*x - Re(q*u)), |x|, |u| <= 1."""
    from scipy.optimize import linprog
    # Use circumscribed index facets for a proposal only.
    facets = [exp(2j*pi*i/phases) for i in range(phases)]
    A = [[-p,q.imag,-q.real,-1] for b,p,q in rows]
    A.extend([0,v.imag,v.real,0] for v in facets)
    result = linprog([0,0,0,1],A_ub=A,b_ub=[-b for b,p,q in rows]+[1]*phases,
                     bounds=[(-1,1)]+[(None,None)]*3)
    def replay(weights):
        def total(f):
            return fsum(w*f(b,p,q) for w,(b,p,q) in zip(weights,rows))
        score = total(lambda b,p,q:b)-abs(total(lambda b,p,q:p))
        score -= hypot(total(lambda b,p,q:q.real),total(lambda b,p,q:q.imag))
        return score/fsum(weights)
    lower = max(b-abs(p)-abs(q) for b,p,q in rows)
    if result.success:
        weights = [max(0.,-float(w)) for w in result.ineqlin.marginals[:len(rows)]]
        if any(weights):
            lower = max(lower,replay(weights))
    if not isfinite(lower):
        raise ArithmeticError("invalid combined bound")
    return dict(status="excluded" if lower>0 else "unresolved",
                signed_lower=lower,proposal=bool(result.success))


def _planes(report, config, result, directions, pole_error, force_error, scale):
    drive = result["drive"]
    z = complex(*drive["center"])
    radius = drive["radius"]
    field = []
    for angle,key in ((0,"forward"),(180,"backward")):
        disk = result["force"]["point_disks"][key]
        c,r,d,_,_,e = _field(report,z,angle,0,0,0,0)
        # S1 reversal exchanges the two poles.
        opposite = _field(report,0,180-angle,0,0,0,0)
        noise = e+radius*sum(map(abs,opposite))+disk["radius"]+pole_error
        offset = complex(*disk["center"])-c
        for w in directions:
            field.append(((w*offset).real-abs(w)*noise,(w*r).real,w*d))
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


def compare(*,family,direct,alpha,matched,pole_error,force_error_N,force_scale_per_N,
            phases=32):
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
    b,p,u,v = original["projection_plane"]
    directions = [exp(2j*pi*i/phases) for i in range(phases)]
    poles,forces,individual = [],[],[]
    for s in scans:
        field,force = _planes(report,config,s,directions,pole_error,force_error_N,force_scale_per_N)
        individual.append(_bound(field,phases))
        poles.extend(field)
        forces.extend(force)
    together = _bound(poles,phases)
    poles.append((b,p,complex(u,v)))
    projected = _bound(poles,phases)
    full = _bound(poles+forces,phases)
    excluded = any(row["status"]=="excluded" for row in individual+[together,projected,full])
    return dict(base,status="excluded" if excluded else "unresolved",individual=individual,
                poles=together,with_projection=projected,with_force=full)


if __name__=="__main__":
    json.dump(compare(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
