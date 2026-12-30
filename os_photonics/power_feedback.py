"""Power-only constraints on a reciprocal two-port followed by a mirror."""
from math import isfinite, sqrt


def _product(p,q):
    coefficients = [0.]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            coefficients[i+j] += x*y
    return coefficients


def _derivative(p):
    return [i*x for i,x in enumerate(p) if i]


def _turns(poly,a,b):
    # Partition at all derivative roots before bracketing sign changes.
    # Extra stationary points of derivatives are harmless candidates.
    while poly and not poly[-1]:
        poly = poly[:-1]
    if len(poly)<2:
        return []
    def value(x):
        result = 0.
        for v in reversed(poly):
            result = result*x+v
        return result
    inside = _turns(_derivative(poly),a,b)
    cuts = [a,*inside,b]
    for x,y in zip(cuts,cuts[1:]):
        left = value(x)
        if left*value(y)>=0:
            continue
        for _ in range(60):
            mid = (x+y)/2
            if left*value(mid)>0:
                x = mid
            else:
                y = mid
        inside.append((x+y)/2)
    return sorted(inside)


def _maxima(t0,t1,r1,u,mu,moment):
    # Maximal back magnitude d gives two rational branches in d.
    den = _product([1,0,-u*u] if moment else [1,-mu*u],[1,0,-u*u])
    factor = [1,2*mu*u,u*u] if moment else [1,mu*u]
    for lo,hi,linear in ((t0,min(t1,1-r1),True),(max(t0,1-r1),t1,False)):
        if lo>hi:
            continue
        f = 1+sqrt(r1)
        t = [f,-f] if linear else [1,0,-1]
        num = _product(t,factor)
        poly = [a-b for a,b in zip(_product(_derivative(num),den),
                                   _product(num,_derivative(den)))]
        a,b = (1-hi/f,1-lo/f) if linear else (sqrt(1-hi),sqrt(1-lo))
        yield lo
        yield hi
        for d in _turns(poly,a,b):
            yield min(hi,max(lo,f*(1-d) if linear else 1-d*d))



def bound(spectrum, *, wavelength_nm, angle_deg, polarization, rear_R, source, coherence=1.,
          phase_model="wrapped_cauchy"):
    """Bound phase-averaged transmitted fraction for a lossless rear coupler.

    Caller asserts one matched reciprocal power channel on each side,
    no other returning paths and hard bounds on direct port powers.
    """
    moment = phase_model=="first_moment"
    if not (phase_model in ("wrapped_cauchy","first_moment") and
            spectrum.get("passive_bounds") is True and "common_scale" not in spectrum
            and spectrum.get("kind") in ("synthetic","measured","fitted")
            and all(isinstance(x,str) and x.strip() for x in (source,spectrum.get("source")))
            and polarization in ("s","p") and isfinite(wavelength_nm) and wavelength_nm>0
            and isfinite(angle_deg) and abs(angle_deg)<90 and 0<=rear_R<1 and 0<=coherence<=1):
        raise ValueError("expected calibrated hard port powers, a selected mode and rear R below one")
    records = [r for r in spectrum["rows"] if r["wavelength_nm"]==wavelength_nm
               and r["angle_deg"]==angle_deg and r["polarization"]==polarization]
    info = dict(source=source,phase_model=phase_model,wavelength_nm=wavelength_nm,angle_deg=angle_deg,
                polarization=polarization,rear_R=rear_R,coherence=coherence,
                provenance={k:v for k,v in spectrum.items() if k not in ("rows","comparison")},
                observations=records,unused_rows=len(spectrum['rows'])-len(records))
    if not records:
        return dict(info,status="uncovered",transmission=[0.,1.])
    def interval(key):
        lo,hi = 0.,1.
        for row in records:
            value = row.get(key)
            width = row.get("abs_error_"+key)
            if value is None and width is None:
                continue
            if not (all(type(v) in (float,int) and isfinite(v) for v in (value,width)) and width>=0):
                raise ValueError("supply explicit absolute half widths")
            lo,hi = max(lo,value-width),min(hi,value+width)
        if lo>hi:
            raise ValueError("incompatible power intervals")
        return lo,hi
    r0,r1 = interval("R")
    t0,t1 = interval("T")
    t1 = min(t1,1-r0)
    if t0>t1:
        raise ValueError("no passive response")
    u = sqrt(rear_R)
    if 1-u<(1e-6 if coherence<1 else 1e-10):
        return dict(info,status="unresolved",transmission=[0.,1.])
    def endpoint(t,sign):
        a = sqrt(min(r1,1-t))
        d = 1-t/(1+a)
        if not moment and sign<0 and coherence<1 and t and u:
            # The least power can occur at an interior rear magnitude.
            lo = max(0.,t*(1+sqrt(r0))/(1-r0)-1)
            hi = d
            for _ in range(60):
                m = (lo+hi)/2
                v = u*m
                if v*(1-(coherence*v)**2)<coherence*(1-v*v):
                    lo = m
                else:
                    hi = m
            chosen = (lo+hi)/2
            if chosen<d and chosen<1:
                a = min(a,max(sqrt(r0),t/(1-chosen)-1))
            d = min(d,chosen)
        def section(x,y,z):
            return dict(source="synthetic admissible completion",
                        S=[[[x,0],[y,0]],[[y,0],[z,0]]])
        den = (1-rear_R)/(1+u)+u*t/(1+a) if sign>0 else 1+u*d
        law = {}
        if moment:
            # Relative phasors, before the sign in the rear reflection.
            v = u*d
            if sign<0:
                y = sqrt(1-coherence**2)
                law["phase_atoms"] = [[.5,coherence,y],[.5,coherence,-y]]
                power = (1-rear_R)*t/(1+2*coherence*v+v*v)
            else:
                p = (1+coherence)/2
                law["phase_atoms"] = [[p,1,0],[1-p,-1,0]]
                power = (1-rear_R)*t*(p/den**2+(1-p)/(1+v)**2)
        elif coherence==1:
            power = (1-rear_R)*t/den**2
        else:
            v = sign*u*d
            power = (1-rear_R)*t*(1+coherence*v)/((1-v*v)*(1-coherence*v))
        power = min(1.,power)
        return dict(front_R=a*a,front_T=t,back_R=d*d,fraction=power,
                    sections=[section(-sign*a,sqrt(t),sign*d),section(u,sqrt(1-rear_R),-u)],**law)
    knots = [t0,t1,1-r1,1-rear_R]
    if u:
        knots.append((1-rear_R)*(1+sqrt(r1))/(u*(1+u)))
    if coherence<1:
        knots = _maxima(t0,t1,r1,u,coherence,moment)
    lower = endpoint(t0,-1)
    upper = max((endpoint(t,1) for t in knots if t0<=t<=t1),key=lambda r:r["fraction"])
    return dict(info,status="bounded",transmission=[lower["fraction"],upper["fraction"]],
                minimum=lower,maximum=upper)
