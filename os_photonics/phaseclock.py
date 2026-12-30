"""Joint timing uncertainty for rectangular phaseface exposures."""
from math import cos, sin, tau, fsum, isfinite
from . import solve


def balanced_shift(device, windows, offset_s, *, source, pieces=16):
    """Enclose a weighted sum of balanced counts under one clock shift."""
    if (device["task"]!="phaseface" or len(device["orders"])!=1 or
            "cells" in device["receiver_uv"] or not isinstance(source,str) or not source.strip()
            or type(pieces) is not int or not 1<=pieces<=64 or not 1<=len(windows)<=4):
        raise ValueError("use one triangular receiver, 1–4 windows and 1–64 shift bins")
    exposure = device["exposure"]
    if "window_s" in exposure:
        raise ValueError("supply windows separately")
    times, opd = exposure["times_s"], device["opd_nm"]
    start, end = offset_s
    if (not all(map(isfinite, (start,end))) or start>end or len(opd)!=len(times)
            or not 2<=len(times)<=4096 or not all(map(isfinite,times))
            or not all(b>a for a,b in zip(times,times[1:]))):
        raise ValueError("invalid history or offset interval")
    size = len(device["receiver_uv"]["vertices"])
    if any(len(row)!=size or not all(map(isfinite,row)) for row in opd):
        raise ValueError("one finite signed OPD per time and vertex required")
    if exposure.get("interpolation")!="linear":
        return dict(status="unresolved",reason="unknown_motion")
    shifts = [start+(end-start)*i/pieces for i in range(pieces)]+[end]
    edges = {}
    for a,b,weight in windows:
        if not all(map(isfinite,(a,b,weight))) or b<=a:
            raise ValueError("each shutter requires start, end and weight")
        if a+start<times[0] or b+end>times[-1]:
            return dict(status="unresolved",reason="time_coverage")
        edges[a] = edges.get(a,0.)-weight
        edges[b] = edges.get(b,0.)+weight
    cuts = sorted({t+s for t in edges for s in shifts})
    if any(a+s>=b+s for a,b,_ in windows for s in shifts):
        raise ValueError("rebase clock")
    batch = []
    for lo,hi in zip(cuts,cuts[1:]):
        # Keep original edge segments even under fractional clipping.
        i = max(j for j,t in enumerate(times) if t<=lo)
        j = next(k for k,t in enumerate(times) if t>=hi)
        clock = dict(exposure,times_s=times[i:j+1],window_s=[lo,hi])
        batch.append(dict(device,opd_nm=opd[i:j+1],exposure=clock))
    values = solve(batch)
    parts = []
    rate = exposure["rate_e_s"]
    theta = exposure["theta_rad"]
    for (lo,hi),item in zip(zip(cuts,cuts[1:]),values):
        result = item["result"]
        if result["status"]!="integrated":
            return result
        re,im = result["modes"][0]["mean_amplitude"]
        electrons = rate*(hi-lo)
        parts.append((electrons*(re*cos(theta)-im*sin(theta)),
                      electrons*result["time_error_bound"]))
    rows = []
    for s in shifts:
        counts, errors = [], []
        for t,(v,e) in zip(cuts,parts):
            coefficient = fsum(w for a,b,w in windows if a+s<=t<b+s)
            counts.append(coefficient*v)
            errors.append(abs(coefficient)*e)
        rows.append(dict(shift_s=s,balanced_e=fsum(counts),quadrature_e=fsum(errors)))
    slopes = [tau/device["wavelength_nm"]*max(abs(x-y) for x,y in zip(left,right))/(b-a)
              for a,b,left,right in zip(times,times[1:],opd,opd[1:])]
    bounds = []
    for left,right in zip(rows,rows[1:]):
        l,r = left["shift_s"],right["shift_s"]
        def speed(t):
            return max((v for a,b,v in zip(times,times[1:],slopes)
                        if b>t+l and a<t+r), default=0.)
        gap = rate*(r-l)**2/8*fsum(abs(w)*speed(t) for t,w in edges.items())
        bounds.append([min(q["balanced_e"]-q["quadrature_e"] for q in (left,right))-gap,
                       max(q["balanced_e"]+q["quadrature_e"] for q in (left,right))+gap])
    if not all(isfinite(v) for pair in bounds for v in pair):
        raise ValueError("unresolved count scale")
    return dict(status="bounded",source=source,clock=exposure["clock"],windows=windows,
                offset_s=offset_s,samples=rows,bin_bounds_e=bounds,
                balanced_e=[min(a for a,b in bounds),max(b for a,b in bounds)])
