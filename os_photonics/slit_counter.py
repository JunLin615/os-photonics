"""Transfer an independent coherent incident-beam monitor to the slit receiver."""
import json
import sys
from cmath import phase
from math import asin,degrees
from .complex_gain import _pair,_real
from .slit_reference import _disk
from .slit_moments import solve as moments, _ratio


def calibrate(*, forward, reverse, transfer, matched, ideal_steps, stationary,
              independent_poisson, source, alpha, command=(0,1)):
    """Estimate q in E_reverse = command * q * E_forward."""
    z = complex(*_pair(command))
    if z not in (1,-1,1j,-1j):
        raise ValueError("expected a phase-cycle command")
    if not 4e-12<=_real(alpha)<1 or not 0<=_real(transfer)<1:
        raise ValueError("expected monitor risk and relative transfer disk below one")
    if not all(v is True for v in (matched,ideal_steps,stationary,independent_poisson)):
        return dict(status="unresolved",reason="require independent calibrated center monitor")
    a,r = _disk(forward,alpha/4,source)
    b,s = _disk(reverse,alpha/4,source)
    if abs(a)<=r:
        return dict(status="unresolved",reason="forward monitor may vanish")
    # The measured ratio is the true multiplier times (1+d), |d|<=transfer.
    result = _ratio(b/z,s,a,r,transfer)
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
    if ({"common_amplitude_error","common_phase_deg","common_complex_error","beam_groups"} & receiver.keys()
            or complex(*_pair(receiver["counter"])) not in (1j,-1j)
            or any(complex(*_pair(r["counter"])) not in commands for r in rows)):
        raise ValueError("supply declared commands and quadrature force without separate beam errors")
    if "command" in monitor:
        raise ValueError("shared monitor must use the default +i command")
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


def cycle(*,monitors,slit,alpha):
    """Separate incident monitors per nominal command, indexed by command name."""
    return _cycle(None,monitors=monitors,slit=slit,alpha=alpha)


def _cycle(common, /, *,monitors,slit,alpha,prediction=None):
    names = {1:"+1",-1:"-1",1j:"+i",-1j:"-i"}
    receiver = dict(slit["receiver"])
    rows = receiver["study"]["readings"]
    target = complex(*_pair(receiver["counter"]))
    commands = [complex(*_pair(r["counter"])) for r in rows]
    if (target not in (1j,-1j) or not set(commands)<=set(names)
            or {"common_amplitude_error","common_phase_deg","common_complex_error","beam_groups"}
            & receiver.keys()):
        raise ValueError("supply nominal phase-cycle commands and quadrature target")
    required = set(commands)|{target}
    if set(monitors)!={names[z] for z in required}:
        return dict(status="unresolved",reason="one monitor required for every command")
    risk = sum(_real(m["alpha"]) for m in monitors.values())+_real(slit["alpha"])
    if not 0<_real(alpha)<1 or risk>_real(alpha):
        raise ValueError("combined monitor and slit risk exceeds budget")
    reports = {}
    ratios = {}
    for z in required:
        label = names[z]
        q = calibrate(command=[z.real,z.imag],**monitors[label])
        reports[label] = q
        if q["status"]!="bounded":
            return dict(status="unresolved",monitors=reports)
        if common is not None and z==target:
            adjusted = complex(*common["center"])/z
            if abs(adjusted)<=common["radius"]:
                return dict(status="unresolved",reason="common drive may vanish")
            reports[label] = q = dict(q,center=[adjusted.real,adjusted.imag],radius=common["radius"])
        ratios[label] = q["radius"]/abs(complex(*q["center"]))
    def update(row,z):
        v = z*complex(*reports[names[z]]["center"])
        return dict(row,counter=[v.real,v.imag])
    receiver = update(receiver,target)
    receiver["study"] = dict(receiver["study"],readings=[update(r,z) for r,z in zip(rows,commands)])
    receiver["common_complex_error"] = ratios[names[target]]
    if prediction is not None:
        # Only the force uses the independent illumination. The reading
        # groups below still use their original command-specific monitors.
        amplitude = abs(complex(*prediction["center"]))
        if amplitude<=prediction["radius"]:
            return dict(status="unresolved",reason="prediction drive may vanish",monitors=reports)
        receiver.update(counter=prediction["center"],
                        common_complex_error=prediction["radius"]/amplitude)
    receiver["beam_groups"] = dict(labels=[names[z] for z in commands],
                                   radii={names[z]:ratios[names[z]] for z in commands})
    result = moments(**dict(slit,receiver=receiver))
    return dict(status=result["status"],alpha=alpha,monitors=reports,slit=result)


if __name__=="__main__":
    q = json.load(sys.stdin)
    json.dump((cycle if "monitors" in q else solve)(**q),sys.stdout,allow_nan=False)
