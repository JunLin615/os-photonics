"""Transfer an independent coherent incident-beam monitor to the slit receiver."""
import json
import sys
from cmath import phase
from math import asin,degrees
from .complex_gain import _pair,_real
from .slit_reference import _disk
from .slit_moments import solve as moments, _ratio


def calibrate(*, forward, reverse, transfer, matched, ideal_steps, stationary,
              independent_poisson, source, alpha):
    """Estimate q in E_reverse = i q E_forward at the +i command."""
    if not 4e-12<=_real(alpha)<1 or not 0<=_real(transfer)<1:
        raise ValueError("expected monitor risk and relative transfer disk below one")
    if not all(v is True for v in (matched,ideal_steps,stationary,independent_poisson)):
        return dict(status="unresolved",reason="require independent calibrated center monitor")
    a,r = _disk(forward,alpha/4,source)
    b,s = _disk(reverse,alpha/4,source)
    if abs(a)<=r:
        return dict(status="unresolved",reason="forward monitor may vanish")
    # The measured ratio is the true multiplier times (1+d), |d|<=transfer.
    result = _ratio(-1j*b,s,a,r,transfer)
    q = complex(*result["center"])
    if abs(q)<=result["radius"]:
        return dict(status="unresolved",reason="reverse multiplier may vanish")
    return dict(result,status="bounded",source=source,alpha=alpha)


def solve(*,monitor,slit,alpha,symmetric=False,phase_cycle=False):
    """Both quadrature commands and force share one incident-field multiplier."""
    if not 0<_real(alpha)<1 or _real(monitor["alpha"])+_real(slit["alpha"])>_real(alpha):
        raise ValueError("monitor and slit risks exceed total risk")
    if type(symmetric) is not bool or type(phase_cycle) is not bool:
        raise ValueError("expected boolean symmetric and phase_cycle")
    commands = (1,-1,1j,-1j) if phase_cycle else (1j,-1j)
    receiver = dict(slit["receiver"])
    rows = receiver["study"]["readings"]
    if ({"common_amplitude_error","common_phase_deg","common_complex_error"} & receiver.keys()
            or complex(*_pair(receiver["counter"])) not in (1j,-1j)
            or any(complex(*_pair(r["counter"])) not in commands for r in rows)):
        raise ValueError("supply declared commands and quadrature force without separate beam errors")
    result = calibrate(**monitor)
    base = dict(monitor=result,alpha=alpha)
    if result["status"]!="bounded":
        return dict(base,status=result["status"])
    z = complex(*result["center"])
    radius = result["radius"]
    if symmetric:
        amplitude = abs(abs(z)-1)+radius
        angle = degrees(abs(phase(z))+asin(radius/abs(z)))
        if amplitude>=1 or angle>90:
            return dict(base,status="unresolved",reason="outside symmetric beam model")
        receiver.update(common_amplitude_error=amplitude,common_phase_deg=angle)
    else:
        def update(row):
            value = complex(*row["counter"])*z
            return dict(row,counter=[value.real,value.imag])
        receiver = update(receiver)
        receiver["study"] = dict(receiver["study"],readings=[update(r) for r in rows])
        receiver["common_complex_error"] = radius/abs(z)
    out = moments(**dict(slit,receiver=receiver))
    return dict(base,status=out["status"],slit=out)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
