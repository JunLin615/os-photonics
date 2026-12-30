"""Independent complex ratio monitoring for extracted absolute S1 pole disks."""
import json
import sys
from math import isfinite
from .complex_gain import _pair,_real
from .slit_counter import calibrate,cycle
from .slit_family import _coefficients
from .slit_common import _combine


def _scaled(disk,divisor):
    z = complex(*_pair(disk["center"]))/divisor
    if _real(disk["radius"])<0:
        raise ValueError("require nonnegative absolute radii")
    r = disk["radius"]/abs(divisor)
    if not isfinite(abs(z)+r):
        raise ArithmeticError("unresolved pole normalization")
    return dict(center=[z.real,z.imag],radius=r)


def solve(*,family,scans,monitor,alpha,matched,pole_error,phases=32):
    """Monitor maps true model poles to the observed convention."""
    if not isinstance(scans,list) or not scans or type(phases) is not int or phases<4:
        raise ValueError("require reduced scans and at least four directions")
    risks = [_real(row["alpha"]) for row in [family,monitor,*scans]]
    if min(risks)<0 or not sum(risks)<=_real(alpha)<1 or _real(pole_error)<0:
        raise ValueError("invalid combined risk or pole discrepancy")
    config = family["slit"]["receiver"]
    study = config["study"]
    if matched is not True or any(not isinstance(row["source"],str) or not row["source"].strip()
            or _real(row["wavelength_nm"])!=_real(study["wavelength_nm"])
            or _real(row["irradiance_W_m2"])!=_real(config["irradiance_W_m2"]) for row in scans):
        return dict(status="unresolved",reason="require common source conditions and transfer")
    ratio = calibrate(**monitor,command=[1,0])
    base = dict(alpha=alpha,monitor=ratio,force_used=False)
    if ratio["status"]!="bounded":
        return dict(base,status="unresolved",reason="unresolved transfer")
    center = complex(*ratio["center"])
    radius = ratio["radius"]/abs(center)
    if not 0<radius<1:
        return dict(base,status="unresolved",reason="require finite nonzero relative disk below one")
    reduced = []
    for row in scans:
        poles = {k:_scaled(row[k],center) for k in ("forward","backward")}
        reduced.append(dict(drive=_scaled(row["drive"],1),force=dict(point_disks=poles)))
    reference = cycle(**family)
    base.update(family=reference,normalized=[r["force"]["point_disks"] for r in reduced])
    original = reference.get("slit",{}).get("receiver",{})
    if "projection_plane" not in original:
        return dict(base,status="unresolved",reason="require bounded cycle")
    report = _coefficients(**{k:study[k] for k in ("wavelength_nm","radius_nm","n",
                                                  "max_order","radius_error_nm","index_radius")})
    labels = [dict(forward="shared",backward="shared") for _ in scans]
    return _combine(base,report,config,reduced,original,pole_error,0.,1.,phases,
                    dict(labels=labels,radius=radius))


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
