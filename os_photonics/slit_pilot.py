"""Calibrate real linear electric weighting from swapped half-slit power counts."""
from math import sqrt, ceil, floor
import json
import sys
from .complex_gain import _real
from .slit_monitor import ratio
from .slit_counts import infer


def _invert(r):
    # Normalized right-minus-left power equals beta/(1+beta²/3).
    p = (r*r-1)/(r*r+1)
    return 2*p/(1+sqrt(1-4*p*p/3))


def calibrate(*, pilot, flat_phase, linear_amplitude, uniform_pilot):
    """Assume a common phase and nonnegative linear amplitude over the slit."""
    audit = ratio(**pilot)
    result = dict(pilot=audit)
    if audit["status"]!="bounded":
        return dict(result,status=audit["status"])
    if not all(v is True for v in (flat_phase,linear_amplitude,uniform_pilot)):
        return dict(result,status="unresolved",reason="half powers do not specify coherent weighting")
    lo,hi = audit["amplitude_ratio"]
    a,b = max(lo,1/sqrt(7)),min(hi,sqrt(7))
    if a>b:
        return dict(result,status="incompatible",reason="outside nonnegative linear family")
    return dict(result,status="bounded",slope=[max(-1.,_invert(a)),min(1.,_invert(b))])


def solve(*, pilot, receiver, alpha, flat_phase, linear_amplitude, uniform_pilot, matched):
    """Joint coverage for a pilot and one fixed coherent receiver projection."""
    if not 0<_real(alpha)<1 or _real(pilot["alpha"])+_real(receiver["alpha"])>_real(alpha):
        raise ValueError("combined risk exceeds budget")
    if receiver["study"].get("slit_phase_rad",0):
        raise ValueError("a phase ramp is incompatible with the flat pilot model")
    if {"slit_slope","slope_error","shared_slope"} & set(receiver["study"]):
        raise ValueError("pilot supplies the shared slope interval")
    audit = calibrate(pilot=pilot,flat_phase=flat_phase,linear_amplitude=linear_amplitude,
                      uniform_pilot=uniform_pilot)
    report = dict(alpha=alpha,calibration=audit)
    if audit["status"]!="bounded":
        return dict(report,status=audit["status"])
    if matched is not True:
        return dict(report,status="unresolved",reason="pilot and receiver match not established")
    a,b = audit["slope"]
    # Enclose the interval on a decimal grid so a physical endpoint
    # remains representable after conversion to center and half width.
    scale = 10**12
    left,right = floor(_real(a)*scale),ceil(_real(b)*scale)
    mid,width = (left+right)/(2*scale),(right-left)/(2*scale)
    study = dict(receiver["study"],slit_slope=mid,slope_error=width,shared_slope=True)
    result = infer(**dict(receiver,study=study))
    return dict(report,status=result["status"],receiver=result)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
