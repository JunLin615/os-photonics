"""Linear reflection analyzer with one shared angle registration error."""
from math import acos, atan2, cos, degrees, hypot, isfinite, pi, radians


def _finite(*values):
    return all(type(x) in (int,float) and isfinite(x) for x in values)


def _power(run,stack,row,parallel,leak):
    w,t,p = row["wavelength_nm"],row["incidence_deg"],row["incident_W"]
    a = row["analyzer_deg"]
    jones = row["jones"]
    if not (_finite(w,t,p,a) and w>0 and p>0 and abs(t)<90 and abs(a)<=360 and
            len(jones)==2 and all(len(z)==2 and _finite(*z) for z in jones)):
        raise ValueError("bad illumination or analyzer angle")
    u,v = (complex(*z) for z in jones)
    if abs(abs(u)**2+abs(v)**2-1)>1e-12:
        raise ValueError("expected unit power Jones input")
    response = run(dict(stack,task="oblique",wavelength_nm=w,angle_deg=t))["result"]
    # tangential E -> power amplitudes with the same +x p orientation
    # for both pass directions in the incident half-space.
    m = cos(radians(t))
    r = [[complex(*z) for z in line] for line in response["r"]]
    x,y = r[0][0]*u+r[0][1]*v/m,r[1][0]*m*u+r[1][1]*v
    I,Q,U = abs(x)**2+abs(y)**2,abs(x)**2-abs(y)**2,2*(x.conjugate()*y).real
    base = p*(parallel+leak)*I/2
    amplitude = p*(parallel-leak)*hypot(Q,U)/2
    phase = 2*radians(a)-atan2(U,Q)
    if not _finite(base,amplitude,phase):
        raise ValueError("unresolved reflected power")
    return base,amplitude,phase


def _value(form,d):
    b,r,phase = form
    return b+r*cos(2*d+phase)


def _angles(form,low,high):
    b,r,phase = form
    if r==0:
        return [(-pi/2,pi/2)] if low<=b<=high else []
    l,h = (low-b)/r,(high-b)/r
    if l>1+1e-13 or h< -1-1e-13:
        return []
    clip = lambda z:max(-1.,min(1.,z))
    u,v = acos(clip(h)),acos(clip(l))
    # Analyzer commands within one turn, offsets within a half turn.
    return [((x-phase)/2+k*pi,(y-phase)/2+k*pi)
            for x,y in ((u,v),(-v,-u)) for k in range(-4,5)]


def _intersect(intervals,mask):
    out = []
    for a,b in sorted((max(x,u),min(y,v)) for x,y in intervals for u,v in mask):
        if b<a-1e-14:
            continue
        if out and a<=out[-1][1]:
            out[-1][1] = max(b,out[-1][1])
        else:
            out.append([a,max(a,b)])
    return out


def _range(form,intervals):
    candidates = []
    for a,b in intervals:
        candidates.extend((a,b))
        for k in range(-8,9):
            d = (k*pi-form[2])/2
            if a<=d<=b:
                candidates.append(d)
    values = [(_value(form,d),degrees(d)) for d in candidates]
    ends = [min(values),max(values)]
    return dict(range_W=[v for v,_ in ends],offsets_deg=[d for _,d in ends])


def compare(case):
    """Predict holdout readings without using them to determine the offset."""
    from os_photonics import session
    stack = case["stack"]
    source = case["source"]
    lo,hi = case["offset_deg"]
    parallel,leak = case["parallel"],case["leak"]
    rows = case["readings"]
    if not (isinstance(source,str) and source.strip() and _finite(lo,hi,parallel,leak) and
            -90<=lo<=hi<=90 and 0<=leak<=parallel<=1 and
            set(stack)<={"incident_n","substrate_n","layers"} and
            2<=len(rows)<=128 and {r["split"] for r in rows}=={"fit","holdout"}):
        raise ValueError("expected sourced stack, bounded offset and separate holdout")
    if any(r.get("saturated") is not False for r in rows):
        return dict(status="unresolved",reason="unknown or clipped readings")
    accepted = [[radians(lo),radians(hi)]]
    held = []
    with session() as run:
        for i,row in enumerate(rows):
            low,high = row["range_W"]
            if not (_finite(low,high) and 0<=low<=high):
                raise ValueError("expected a hard power interval in watts")
            form = _power(run,stack,row,parallel,leak)
            mask = _angles(form,low,high)
            if row["split"]=="fit":
                accepted = _intersect(accepted,mask)
            else:
                held.append((i,form,mask))
    if not accepted:
        return dict(status="fit_mismatch",source=source)
    joint = accepted
    predictions = []
    for i,form,mask in held:
        predictions.append(dict(index=i,**_range(form,accepted)))
        joint = _intersect(joint,mask)
    def deg(arcs):
        return [[degrees(x),degrees(y)] for x,y in arcs]
    return dict(status="compatible" if joint else "holdout_mismatch",source=source,
                calibration_deg=deg(accepted),holdout=predictions,joint_deg=deg(joint))


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(compare(json.load(sys.stdin)),allow_nan=False))
