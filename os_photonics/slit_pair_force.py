"""Compare a uniform-family phase cycle with an independent polar scan."""
import json
import sys
from .complex_gain import _real,_pair
from .slit_counter import cycle
from .slit_pole_ports import solve as read


def compare(*,family,direct,matched,alpha,force_error_N):
    """Necessary consistency under a stated axial-force model discrepancy."""
    if not 0<_real(alpha)<1 or _real(force_error_N)<0 or (
            _real(family["alpha"])+_real(direct["alpha"])>_real(alpha)):
        raise ValueError("require joint risk and nonnegative force discrepancy")
    config = family["slit"]["receiver"]
    if (matched is not True or "drive" not in direct
            or _real(config["study"]["wavelength_nm"])!=_real(direct["wavelength_nm"])
            or _real(config["irradiance_W_m2"])!=_real(direct["irradiance_W_m2"])):
        return dict(status="unresolved",reason="require matched sample, drive, basis and scale")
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
    if base["drive_gap"]>0:
        return dict(base,status="incompatible",reason="drive disks disjoint")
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
