"""Bound coherent sample contrast using a simultaneous reference channel."""
from math import hypot, isfinite
import json
import sys

from . import solve


def _disk(fit):
    x,y = fit["real_W"],fit["imag_W"]
    return complex(sum(x)/2,sum(y)/2),hypot(x[1]-x[0],y[1]-y[0])/2


def _product(left,right):
    x,r = left
    y,s = right
    return x*y,abs(x)*s+abs(y)*r+r*s


def _ratio(left,right):
    x,r = left
    y,s = right
    if abs(y)<=s:
        return None
    z = x/y
    return z,(r+abs(z)*s)/(abs(y)-s)


def infer(*,source,clock,shared_transfer,pilot_change_radius,blank,sample,run=solve):
    """Each state supplies paired simultaneous power frames on a shared clock."""
    if not all(isinstance(s,str) and s.strip() for s in (source,clock)):
        raise ValueError("require source and clock")
    def unknown(reason):
        return dict(status="unresolved",source=source,clock=clock,reason=reason)
    if shared_transfer is not True:
        return unknown("unverified_common_transfer")
    if pilot_change_radius is None:
        return unknown("pilot_drift_unknown")
    if not 0<=pilot_change_radius<1:
        raise ValueError("bound relative pilot field drift below unity")
    tasks = []
    for state in (blank,sample):
        for channel in ("science","pilot"):
            data = state.get(channel)
            if data is None:
                return unknown("missing_channel")
            frames = []
            for row in data["frames"]:
                a,b = row["plus_W"],row["minus_W"]
                if not all(isfinite(x) and x>=0 for x in (a,b)):
                    raise ValueError("expected nonnegative calibrated powers")
                frames.append(dict(phase_rad=row["phase_rad"],phase_error_rad=row["phase_error_rad"],
                                   balanced_W=a-b,error_W=row["error_W"],saturated=row.get("saturated")))
            tasks.append(dict(task="phasefit",source=source,stationary=data.get("stationary"),
                              cross_limit_W=data["cross_limit_W"],frames=frames))
        def windows(channel):
            return [tuple(row["window_s"]) for row in state[channel]["frames"]]
        times = windows("science")
        if times!=windows("pilot"):
            return unknown("different_windows")
        if not all(isfinite(a) and isfinite(b) and a<b for a,b in times):
            raise ValueError("invalid shutter times")
    fits = [r["result"] for r in run(tasks)]
    for f in fits:
        if f["status"]=="unresolved":
            return unknown(f["reason"])
    B,U,S,V = map(_disk,fits)
    if abs(U[0])<=U[1]:
        return unknown("weak_pilot")
    raw = _ratio(S,B)
    correction = _ratio(U,V)
    if raw is None or correction is None:
        return unknown("weak_denominator")
    z,r = _product(_product(raw,correction),(1.,pilot_change_radius))
    d = z-1
    r += 1e-13*(1+abs(z))
    if not isfinite(abs(d)+r):
        raise ValueError("unresolved ratio")
    return dict(source=source,clock=clock,status="bounded",contrast=[d.real,d.imag],
                radius=r,amplitude=[max(0.,abs(d)-r),abs(d)+r],
                change_resolved=abs(d)>r,
                relative_power_change=[max(0.,abs(z)-r)**2-1,(abs(z)+r)**2-1],fits=fits)


if __name__=="__main__":
    print(json.dumps(infer(**json.load(sys.stdin)),allow_nan=False))
