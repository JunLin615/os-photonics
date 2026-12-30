"""Fit a normalized linear field and phase ramp to coherent half-slit pilots."""
from cmath import exp
from math import sqrt, ceil, floor
import json
import sys

from .slit_counts import project, infer
from .slit_kernel import _transform
from .complex_gain import _real


def _half(sign,t):
    """Return intercept and slope of the mean over one unit half."""
    u = t/2
    shift = exp(1j*sign*u)
    even = _transform(u,0,False)
    odd = _transform(u,0,True)
    return shift*even,shift*(sign*even+odd)/2


def _disk(frame,risk,source):
    if set(frame)!={"reference","events_per_unit","counts","saturated"}:
        raise ValueError("supply one four-step frame per half")
    q = project(source=source,channels=[dict(frame,weight=[1,0])],alpha=risk,
                independent_poisson=True,stationary=True)
    # A 90-degree rotation has identical squared coefficients and event cap.
    return complex(*q["amplitudes"][0]),sqrt(2)*q["radius"]


def calibrate(*,source,alpha,left,right,slope,phase_rad,uniform_pilot,linear_profile,
              stationary,independent_poisson,shared_reference,phase_resolution=1e-6,
              budget=4096):
    """Return outer bounds. No prior on the common nonzero complex factor."""
    a,b = slope
    lo,hi = phase_rad
    if not (-1<_real(a)<=_real(b)<1 and -3.14<=_real(lo)<=_real(hi)<=3.14
            and 4e-12<=_real(alpha)<1 and _real(phase_resolution)>0
            and type(budget) is int and 1<=budget<=100000):
        raise ValueError("expected a positive amplitude, phase prior, resolution, budget and family risk")
    base = dict(source=source,alpha=alpha)
    if not all(x is True for x in (uniform_pilot,linear_profile,stationary,
                                   independent_poisson,shared_reference)):
        return dict(base,status="unresolved",reason="common coherent pilot required")
    L,dL = _disk(left,alpha/4,source)
    R,dR = _disk(right,alpha/4,source)
    # The absolute half integral is bounded by that of the real amplitude.
    # Its phase derivative costs the integral with one additional |x|.
    noise = dR*(1-a/2)+dL*(1+b/2)
    rate = abs(R)*(.5-a/3)+abs(L)*(.5+b/3)
    pending = [(lo,hi)]
    kept = []
    tested = 0
    while pending and tested<budget:
        l,h = pending.pop()
        tested += 1
        t = (l+h)/2
        l0,l1 = _half(-1,t)
        r0,r1 = _half(1,t)
        u,v = R*l0-L*r0,R*l1-L*r1
        # Necessary |u+v*beta| <= radius throughout this phase box.
        radius = noise+max(h-t,t-l)*rate
        x,y = a,b
        if abs(v):
            unit = v.conjugate()/abs(v)
            point = u*unit
            if abs(point.imag)>radius:
                continue
            span = sqrt(max(0.,(radius-abs(point.imag))*(radius+abs(point.imag))))
            x,y = max(a,(-point.real-span)/abs(v)),min(b,(-point.real+span)/abs(v))
            if x>y:
                continue
        elif abs(u)>radius:
            continue
        if h-l<=phase_resolution or t in (l,h):
            kept.append((l,h,x,y))
        else:
            pending.extend([(l,t),(t,h)])
    kept.extend((l,h,a,b) for l,h in pending)
    if not kept:
        return dict(base,status="incompatible",tested=tested)
    return dict(base,status="unresolved" if pending else "bounded",tested=tested,
                remaining=len(pending),slope=[min(k[2] for k in kept),max(k[3] for k in kept)],
                phase_rad=[min(k[0] for k in kept),max(k[1] for k in kept)],
                disk_radii=[dL,dR])


def solve(*,pilot,receiver,alpha,matched,center_calibrated):
    """Propagate coherent calibration ranges, not their midpoint alone."""
    if not 0<_real(alpha)<1 or _real(pilot["alpha"])+_real(receiver["alpha"])>_real(alpha):
        raise ValueError("combined risk exceeds budget")
    if {"slit_slope","slit_phase_rad","shared_slope","slope_error","phase_error_rad"} & set(receiver["study"]):
        raise ValueError("pilot supplies the angular response")
    result = calibrate(**pilot)
    base = dict(alpha=alpha,calibration=result)
    if result["status"]!="bounded":
        return dict(base,status=result["status"])
    if matched is not True or center_calibrated is not True:
        return dict(base,status="unresolved",reason="require matched response and calibrated center")
    def box(pair):
        size = 10**12
        a,b = floor(_real(pair[0])*size),ceil(_real(pair[1])*size)
        return (a+b)/(2*size),(b-a)/(2*size)
    beta,db = box(result["slope"])
    phase,dt = box(result["phase_rad"])
    study = dict(receiver["study"],slit_slope=beta,slope_error=db,slit_phase_rad=phase,
                 phase_error_rad=dt,shared_slope=True)
    out = infer(**dict(receiver,study=study))
    return dict(base,status=out["status"],receiver=out)


if __name__=="__main__":
    q = json.load(sys.stdin)
    json.dump((solve if "pilot" in q else calibrate)(**q),sys.stdout,allow_nan=False)
