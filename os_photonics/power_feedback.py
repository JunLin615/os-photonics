"""Power-only constraints on a reciprocal two-port followed by a mirror."""
from math import isfinite, sqrt


def bound(spectrum, *, wavelength_nm, angle_deg, polarization, rear_R, source):
    """Bound coherent transmitted fraction for a lossless rear coupler.

    Caller asserts one matched reciprocal power channel on each side,
    no other returning paths and hard bounds on direct port powers.
    """
    if not (spectrum.get("passive_bounds") is True and "common_scale" not in spectrum
            and spectrum.get("kind") in ("synthetic","measured","fitted")
            and all(isinstance(x,str) and x.strip() for x in (source,spectrum.get("source")))
            and polarization in ("s","p") and isfinite(wavelength_nm) and wavelength_nm>0
            and isfinite(angle_deg) and abs(angle_deg)<90 and 0<=rear_R<1):
        raise ValueError("expected calibrated hard port powers, a selected mode and rear R below one")
    records = [r for r in spectrum["rows"] if r["wavelength_nm"]==wavelength_nm
               and r["angle_deg"]==angle_deg and r["polarization"]==polarization]
    info = dict(source=source,wavelength_nm=wavelength_nm,angle_deg=angle_deg,
                polarization=polarization,rear_R=rear_R,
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
    if 1-u<1e-10:
        return dict(info,status="unresolved",transmission=[0.,1.])
    def endpoint(t,sign):
        a = sqrt(min(r1,1-t))
        d = 1-t/(1+a)
        # Opposite reflection signs and real transmission saturate
        # the passive completion disk at maximum rear magnitude.
        def section(x,y,z):
            return dict(source="synthetic admissible completion",
                        S=[[[x,0],[y,0]],[[y,0],[z,0]]])
        den = (1-rear_R)/(1+u)+u*t/(1+a) if sign>0 else 1+u*d
        power = min(1.,(1-rear_R)*t/den**2)
        return dict(front_R=a*a,front_T=t,back_R=d*d,fraction=power,
                    sections=[section(-sign*a,sqrt(t),sign*d),section(u,sqrt(1-rear_R),-u)])
    knots = [t0,t1,1-r1,1-rear_R]
    if u:
        knots.append((1-rear_R)*(1+sqrt(r1))/(u*(1+u)))
    lower = endpoint(t0,-1)
    upper = max((endpoint(t,1) for t in knots if t0<=t<=t1),key=lambda r:r["fraction"])
    return dict(info,status="bounded",transmission=[lower["fraction"],upper["fraction"]],
                minimum=lower,maximum=upper)
