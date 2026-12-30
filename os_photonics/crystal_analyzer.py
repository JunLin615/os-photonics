"""Linear reflection analyzer with one shared angle registration error."""
from math import acos, atan2, cos, degrees, fsum, hypot, isfinite, pi, radians, sin


def _finite(*values):
    return all(type(x) in (int,float) and isfinite(x) for x in values)


def _component(run,stack,row):
    w,t,p = row["wavelength_nm"],row["incidence_deg"],row["incident_W"]
    jones = row["jones"]
    if not (_finite(w,t,p) and w>0 and p>0 and abs(t)<90 and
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
    if "retarder" in row:
        plate = row["retarder"]
        axis,delta = plate["axis_deg"],plate["relative_phase_rad"]
        if not (_finite(axis,delta) and abs(axis)<=360 and abs(delta)<=2*pi):
            raise ValueError("expected known retarder axis and signed relative phase")
        c,s = cos(radians(axis)),sin(radians(axis))
        along = c*x+s*y
        other = (-s*x+c*y)*complex(cos(delta),sin(delta))
        x,y = c*along-s*other,s*along+c*other
    return p*(abs(x)**2+abs(y)**2),p*(abs(x)**2-abs(y)**2),2*p*(x.conjugate()*y).real


def _power(run,stack,row,parallel,leak):
    a = row["analyzer_deg"]
    if not _finite(a) or abs(a)>360:
        raise ValueError("invalid analyzer angle")
    fields = {"wavelength_nm","incident_W","incidence_deg","jones","retarder"}
    components = row.get("components",[row])
    if not (isinstance(components,list) and 1<=len(components)<=32):
        raise ValueError("expected 1 to 32 incoherent components")
    if "components" in row and (fields.intersection(row) or any(set(c)-fields for c in components)):
        raise ValueError("specify illumination and retarder only on each component")
    # Perform the incoherent sum before solving for the common analyzer.
    I,Q,U = map(fsum,zip(*(_component(run,stack,c) for c in components)))
    port = row.get("port","transmitted")
    if port=="complement":
        # Lossless splitter. Swap axes to retain a nonnegative modulation.
        parallel,leak = 1-leak,1-parallel
        Q,U = -Q,-U
    elif port!="transmitted":
        raise ValueError("expected transmitted or complement port")
    base = (parallel+leak)*I/2
    amplitude = (parallel-leak)*hypot(Q,U)/2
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


def _vector(form):
    b,r,a = form
    return b,r*cos(a),-r*sin(a)


def _trig(v):
    b,u,w = v
    return b,hypot(u,w),atan2(-w,u)


def _diff(a,x,b,y):
    vec = [a*f-b*g for f,g in zip(x,y)]
    if not _finite(*vec):
        raise ValueError("unresolved gain scale")
    return _trig(vec)


def _compatible(domain,limits):
    # For positive powers one common gain exists precisely when every
    # lower gain limit is no larger than every upper limit. Include a
    # unit response to encode the calibrated gain bounds themselves.
    for i,(f,l,_) in enumerate(limits):
        for j,(g,_,h) in enumerate(limits):
            if i!=j and l:
                form = _diff(l,g,h,f)
                domain = _intersect(domain,_angles(form,-float("inf"),0))
                if not domain:
                    return []
    return domain


def _gain_range(target,domain,limits):
    # Each envelope branch is a scaled ratio of first harmonics.
    # Its derivative numerator is also a first harmonic.
    b,u,v = _vector(target)
    candidates = {x for arc in domain for x in arc}

    def roots(form):
        if form[1]:
            for l,h in _intersect(domain,_angles(form,0,0)):
                candidates.add(l)
                candidates.add(h)
    for i,(f,lo,hi) in enumerate(limits):
        a,s,t = f
        roots(_trig([v*s-u*t,v*a-b*t,b*s-u*a]))
        for g,l,h in limits[:i]:
            roots(_diff(lo,g,l,f))
            roots(_diff(hi,g,h,f))
    values = []
    for d in candidates:
        low,high = 0.,float("inf")
        for (a,s,t),l,h in limits:
            value = a+s*cos(2*d)+t*sin(2*d)
            if value<=0:
                raise ValueError("unresolved dark calibration")
            low,high = max(low,l/value),min(high,h/value)
        if not _finite(low,high) or low-high>1e-10*high:
            raise ValueError("unresolved calibration boundary")
        values.extend((_value(target,d)*g,degrees(d),g) for g in (low,high))
    ends = [min(values),max(values)]
    return dict(range_W=[x[0] for x in ends],offsets_deg=[x[1] for x in ends],
                gains=[x[2] for x in ends])


def _shared(source,domain,records,gain):
    a,b = gain
    if not (_finite(a,b) and 0<a<=b and len(records)<=32):
        raise ValueError("expected positive shared gain and at most 32 rows")
    calibration = [((1.,0.,0.),a,b)]
    held = []
    for i,split,form,low,high in records:
        # A blackout supplies no gain information. Refuse ill-conditioned
        # denominators instead of assigning an arbitrary calibration.
        if form[0]-form[1]<=1e-12*form[0]:
            return dict(status="unresolved",reason="potentially dark response")
        if split=="fit":
            calibration.append((_vector(form),low,high))
        else:
            held.append((i,form,low,high))
    accepted = _compatible(domain,calibration)
    if not accepted:
        return dict(status="fit_mismatch",source=source)
    predictions = [dict(index=i,**_gain_range(f,accepted,calibration)) for i,f,l,h in held]
    joint = _compatible(accepted,calibration+[(_vector(f),l,h) for i,f,l,h in held])
    def deg(arcs):
        return [[degrees(l),degrees(h)] for l,h in arcs]
    return dict(status="compatible" if joint else "holdout_mismatch",source=source,
                calibration_deg=deg(accepted),holdout=predictions,joint_deg=deg(joint))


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
    stack = dict(stack,source=source)
    accepted = [[radians(lo),radians(hi)]]
    held,records = [],[]
    with session() as run:
        for i,row in enumerate(rows):
            low,high = row["range_W"]
            if not (_finite(low,high) and 0<=low<=high):
                raise ValueError("expected a hard power interval in watts")
            form = _power(run,stack,row,parallel,leak)
            if "shared_gain" in case:
                records.append((i,row["split"],form,low,high))
                continue
            mask = _angles(form,low,high)
            if row["split"]=="fit":
                accepted = _intersect(accepted,mask)
            else:
                held.append((i,form,mask))
    if records:
        return _shared(source,accepted,records,case["shared_gain"])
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
