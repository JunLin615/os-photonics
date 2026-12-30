"""Joint timing uncertainty for rectangular phaseface exposures."""
from math import cos, sin, tau, fsum, isfinite
from . import solve
from .coherence import _predict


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
    bounds, chord = [], []
    for left,right in zip(rows,rows[1:]):
        l,r = left["shift_s"],right["shift_s"]
        def speed(t):
            return max((v for a,b,v in zip(times,times[1:],slopes)
                        if b>t+l and a<t+r), default=0.)
        gap = rate*(r-l)**2/8*fsum(abs(w)*speed(t) for t,w in edges.items())
        chord.append(gap+max(left['quadrature_e'],right['quadrature_e']))
        bounds.append([min(q["balanced_e"]-q["quadrature_e"] for q in (left,right))-gap,
                       max(q["balanced_e"]+q["quadrature_e"] for q in (left,right))+gap])
    if not all(isfinite(v) for pair in bounds for v in pair):
        raise ValueError("unresolved count scale")
    return dict(status="bounded",source=source,clock=exposure["clock"],windows=windows,
                offset_s=offset_s,samples=rows,bin_bounds_e=bounds,chord_error_e=chord,
                balanced_e=[min(a for a,b in bounds),max(b for a,b in bounds)])


def _clip_clock(vertices, x, y, limit):
    """Clip (gain, gain * fraction) against x*g+y*g*f <= limit."""
    result = []
    if not vertices:
        return result
    for a,b in zip(vertices[-1:]+vertices[:-1],vertices):
        va = x*a[0]+y*a[1]-limit
        vb = x*b[0]+y*b[1]-limit
        if not all(map(isfinite,(va,vb,va-vb))):
            raise ValueError("unresolved calibration scale")
        if (va>0) != (vb>0):
            t = va/(va-vb)
            result.append(((1-t)*a[0]+t*b[0],(1-t)*a[1]+t*b[1]))
        if vb<=0:
            result.append(b)
    return result


def clock_candidates(device, frames, offset_s, *, gain, bias_e, source, pieces=16, predict_window_s=None):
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

    future = None
    if predict_window_s is not None:
        l,r = predict_window_s
        future = balanced_shift(device,[[l,r,1.]],offset_s,source=source,pieces=pieces)
        if future["status"] != "bounded":
            return future
        if not isfinite(1/g0):
            raise ValueError("unresolved reciprocal gain")
    kept = []
    samples = predictions[0]["samples"]
    for k in range(pieces):
        # Let f be the shared fractional shift within this bin.
        # A count lies within d of A + f*D. With u=g*f the common
        # bias lies above y-e-g*(A+d)-u*D and below y+e-g*(A-d)-u*D.
        lower,upper = [(b0,0.,0.)],[(b1,0.,0.)]
        for item,frame in zip(predictions,frames):
            left,right = item["samples"][k:k+2]
            A = left["balanced_e"]
            D = right["balanced_e"]-A
            d = item["chord_error_e"][k]
            y,e = frame["balanced_e"],frame["error_e"]
            lower.append((y-e,A+d,D))
            upper.append((y+e,A-d,D))
        region = [(g0,0.),(g1,0.),(g1,g1),(g0,g0)]
        for a,h,m in lower:
            for b,l,n in upper:
                scale = max(1.,abs(a),abs(b),g1*abs(l),g1*abs(h),g1*abs(m),g1*abs(n))
                region = _clip_clock(region,l-h,n-m,b-a+1e-12*scale)
        if region:
            left,right = samples[k]["shift_s"],samples[k+1]["shift_s"]
            shifts = [left+(right-left)*(u/g) for g,u in region]
            gains = [g for g,u in region]
            candidate = dict(bin_index=k,offset_s=[min(shifts),max(shifts)],
                             gain=[min(gains),max(gains)])
            if future is not None:
                # Transform the polygon to (fraction, inverse gain).
                # Each bias plane a-h*g-m*u divided by g becomes
                # -m*f+a/g-h. The shared calibration projection can
                # now use the same active facets as coherence scans.
                polygon = [(u/g,1/g) for g,u in region]
                def planes(bounds):
                    return [(-m,a,-h) for a,h,m in bounds]
                curve = dict(samples=[s["balanced_e"] for s in future["samples"][k:k+2]],
                             interpolation_error=future["chord_error_e"][k])
                low,high = _predict(polygon,planes(lower),planes(upper),curve,0)
                if low>high:
                    raise ValueError("unresolved prediction scale")
                candidate["prediction_e"] = [low,high]
            kept.append(candidate)
    return dict(status="possible" if kept else "inconsistent",source=source,
                clock=device["exposure"]["clock"],frames=frames,gain=gain,bias_e=bias_e,
                offset_s=offset_s,candidates=kept,predict_window_s=predict_window_s,
                predicted_e=[p["bin_bounds_e"] for p in predictions])
