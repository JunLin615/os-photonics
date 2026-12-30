"""Compare a uniform-family phase cycle with an independent polar scan."""
import json
import sys
from fractions import Fraction as Q
from math import nextafter,inf
from .complex_gain import _real,_pair
from .slit_counter import cycle
from .slit_pole_ports import solve as read


def _lens(a,r,b,s):
    """Enclose two intersecting complex disks via weighted squared distances."""
    A,B = (Q(a.real),Q(a.imag)),(Q(b.real),Q(b.imag))
    r,s = Q(r),Q(s)
    d = sum((u-v)**2 for u,v in zip(A,B))
    if d>(r+s)**2:
        return None
    t = min(1,max(0,(d+s*s-r*r)/(2*d))) if d else int(r<s)
    center = [t*u+(1-t)*v for u,v in zip(A,B)]
    rounded = list(map(float,center))
    offset = sum(abs(Q(x)-v) for x,v in zip(rounded,center))
    square = t*r*r+(1-t)*s*s-t*(1-t)*d
    # Avoid losing a tiny radius by squaring in floating point.
    from math import isqrt
    k = isqrt(square.numerator*square.denominator)
    upper = Q(k+int(k*k<square.numerator*square.denominator),square.denominator)
    # Small denominators require finer square-root resolution.
    if upper**2!=square:
        scaled = square*2**160
        k = isqrt(int(scaled))
        upper = min(upper,Q(k+1,2**80))
    radius = float(upper+offset)
    if Q(radius)<upper+offset:
        radius = nextafter(radius,inf)
    return dict(center=rounded,radius=radius)


def compare(*,family,direct,matched,alpha,force_error_N,common_drive=False,
            predict_drive=False):
    """Necessary consistency under a stated axial-force model discrepancy."""
    if type(common_drive) is not bool or type(predict_drive) is not bool or (
            common_drive and predict_drive):
        raise ValueError("choose at most one boolean drive mode")
    if not 0<_real(alpha)<1 or _real(force_error_N)<0 or (
            _real(family["alpha"])+_real(direct["alpha"])>_real(alpha)):
        raise ValueError("require joint risk and nonnegative force discrepancy")
    config = family["slit"]["receiver"]
    if (matched is not True or "drive" not in direct
            or _real(config["study"]["wavelength_nm"])!=_real(direct["wavelength_nm"])
            or _real(config["irradiance_W_m2"])!=_real(direct["irradiance_W_m2"])):
        return dict(status="unresolved",reason="require matched sample, basis and scale with a monitored drive")
    result = cycle(**family)
    observed = read(**direct)
    base = dict(alpha=alpha,family=result,direct=observed,force_error_N=force_error_N)
    label = {1:"+1",-1:"-1",1j:"+i",-1j:"-i"}
    command = complex(*_pair(config["counter"]))
    target = result.get("monitors",{}).get(label[command])
    drive = observed.get("drive")
    if any(v is None or v["status"]!="bounded" for v in (target,drive)):
        return dict(base,status="unresolved",reason="drive measurement unavailable")
    separation = abs(command*complex(*target["center"])-complex(*drive["center"]))
    base["drive_gap"] = separation-target["radius"]-drive["radius"]
    lens = _lens(command*complex(*target["center"]),target["radius"],
                 complex(*drive["center"]),drive["radius"])
    if predict_drive:
        from .slit_counter import _cycle
        result = _cycle(None,prediction=drive,**family)
        base.update(prediction_drive=drive,family=result)
    elif lens is None:
        return dict(base,status="incompatible",reason="drive disks disjoint")
    if common_drive:
        # Keep the same raw confidence events, including drive allocations.
        from .slit_counter import _cycle
        from .slit_pole_ports import _solve
        result = _cycle(lens,**family)
        observed = _solve(lens,**direct)
        base.update(common_drive=lens,family=result,direct=observed)
    left = result.get("slit",{}).get("receiver",{}).get("conditional_N")
    right = observed.get("force",{}).get("conditional_N")
    if left is None or right is None:
        return dict(base,status="unresolved",reason="require two conditional intervals")
    gap = max(0.,right[0]-left[1],left[0]-right[1])
    if gap>force_error_N:
        return dict(base,status="excluded",reason="joint force discrepancy",gap_N=gap)
    lo = max(left[0]-force_error_N,right[0])
    hi = min(left[1]+force_error_N,right[1])
    return dict(base,status="unresolved",reason="overlap is only necessary",
                gap_N=gap,conditional_N=[lo,hi])


if __name__=="__main__":
    json.dump(compare(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
