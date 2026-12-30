"""Steady net force conditional on absorbed power in a coherent beam pair."""
from math import hypot, isfinite, sqrt

from . import solve


def bounds(*, source, device, axis, ratio, visibility=1., heat_interval_W=None, run=solve):
    """Common degree of coherence for a pair with identical laboratory polarization."""
    def real(v):
        return type(v) in (float,int) and isfinite(v)
    if (not isinstance(source,str) or not source.strip() or len(axis)!=3
            or not all(map(real,axis)) or abs(hypot(*axis)-1)>1e-12 or not real(ratio)
            or ratio<=0 or not real(visibility) or not 0<=visibility<=1
            or device.get("task")!="cubewave" or "counter" in device
            or not real(device.get("force_irradiance_W_m2"))
            or device["force_irradiance_W_m2"]<=0):
        raise ValueError("use a sourced cubewave force request, unit axis and irradiance ratio")
    if heat_interval_W is not None and (len(heat_interval_W)!=2 or
            not all(map(real,heat_interval_W)) or not 0<=heat_interval_W[0]<=heat_interval_W[1]):
        raise ValueError("use an ordered absolute absorbed power interval in watts")
    scale = device["force_irradiance_W_m2"]*1e-18
    signals = [(1,1),(-1,1),(-1,-1),(1,-1)]
    requests = [dict(device,counter=dict(amplitude=[sqrt(ratio/2)*x,sqrt(ratio/2)*y]))
                for x,y in signals]
    rows = [r["result"] for r in run(requests)]
    report = dict(source=source,ratio=ratio,axis=axis,visibility=visibility,
                  heat_interval_W=heat_interval_W,probe_status=[r["status"] for r in rows])
    if len(rows)!=4 or any(r["status"]!="computed" for r in rows):
        return dict(report,status="unresolved")

    def fit(values):
        center = sum(values)/4
        gradient = [sum(v*s for v,s in zip(values,d))/(2*sqrt(2)) for d in zip(*signals)]
        return [center,*gradient]
    a,b,c = fit([r["absorption_nm2"]*scale for r in rows])
    f,g,h = fit([sum(x*y for x,y in zip(axis,r["momentum"]["force_N"])) for r in rows])
    size = hypot(b,c)
    report.update(absorption_W=[a,b,c],projection_N=[f,g,h],
                  absorption_range_W=[a-visibility*size,a+visibility*size])
    lo,hi = -visibility,visibility
    if heat_interval_W is not None:
        left,right = heat_interval_W
        guard = 1e-12*max(abs(a),size)
        report["roundoff_guard_W"] = guard
        left,right = left-guard,right+guard
        if right<a-size*visibility or left>a+size*visibility:
            return dict(report,status="incompatible")
        if size:
            lo,hi = max(lo,(left-a)/size),min(hi,(right-a)/size)
    u,v = (b/size,c/size) if size else (1.,0.)
    along,across = g*u+h*v,h*u-g*v
    length = hypot(along,across)

    def endpoint(sign):
        ideal = sign*visibility*along/length if length else 0.
        x = min(hi,max(lo,ideal))
        y = sqrt(max(0.,visibility**2-x*x))*(1 if sign*across>=0 else -1)
        p,q = u*x-v*y,v*x+u*y
        return dict(coherence=[p,q],force_N=f+g*p+h*q,absorbed_W=a+b*p+c*q)
    lower,upper = endpoint(-1),endpoint(1)
    return dict(report,status="computed",minimum=lower,maximum=upper,
                range_N=[lower["force_N"],upper["force_N"]])


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(bounds(**json.load(sys.stdin)),allow_nan=False))
