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


def clock_candidates(device, frames, offset_s, *, gain, bias_e, source, pieces=16):
    """Retain common shift bins consistent with outer count intervals.

    Frame values are integrated plus-minus readings, with one additive
    readout bias per frame and a common positive multiplicative gain.
    Individual surviving bins need not have a single feasible shift.
    """
    if not 2 <= len(frames) <= 8:
        raise ValueError("supply 2–8 shutter readings")
    g0,g1 = gain
    b0,b1 = bias_e
    if not all(map(isfinite,(g0,g1,b0,b1))) or not (0 < g0 <= g1 and b0 <= b1):
        raise ValueError("invalid gain or bias limits")
    predictions = []
    for frame in frames:
        if frame.get("saturated") is not False:
            return dict(status="unresolved",reason="saturation_or_unknown")
        y,e = frame["balanced_e"],frame["error_e"]
        if not all(map(isfinite,(y,e,y-e,y+e))) or e<0:
            raise ValueError("invalid balanced reading")
        l,r = frame["window_s"]
        prediction = balanced_shift(device,[[l,r,1.]],offset_s,source=source,pieces=pieces)
        if prediction["status"] != "bounded":
            return prediction
        predictions.append(prediction)

    kept = []
    samples = predictions[0]["samples"]
    for k in range(pieces):
        # b must exceed all lower lines and lie below all upper lines.
        # For g positive and X in [L,H], y-e-gH <= b <= y+e-gL.
        lower,upper = [(b0,0.)],[(b1,0.)]
        for item,frame in zip(predictions,frames):
            L,H = item["bin_bounds_e"][k]
            y,e = frame["balanced_e"],frame["error_e"]
            lower.append((y-e,H))
            upper.append((y+e,L))
        lo,hi = g0,g1
        for a,h in lower:
            for b,l in upper:
                rhs,coef = b-a,l-h
                scale = max(1.,abs(a),abs(b),g1*abs(l),g1*abs(h))
                if not all(map(isfinite,(rhs,coef,scale))):
                    raise ValueError("unresolved calibration scale")
                rhs += 1e-12*scale
                if coef>0:
                    hi = min(hi,rhs/coef)
                elif coef<0:
                    lo = max(lo,rhs/coef)
                elif rhs<0:
                    hi = 0.
        if lo<=hi:
            kept.append(dict(offset_s=[samples[k]["shift_s"],samples[k+1]["shift_s"]],
                             gain=[lo,hi]))
    return dict(status="possible" if kept else "inconsistent",source=source,
                clock=device["exposure"]["clock"],frames=frames,gain=gain,bias_e=bias_e,
                offset_s=offset_s,candidates=kept,
                predicted_e=[p["bin_bounds_e"] for p in predictions])
