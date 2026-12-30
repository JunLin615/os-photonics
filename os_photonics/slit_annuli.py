"""Recover absolute point-pole S1 disks from coherent solid-angle means."""
from math import radians,sin,fsum,isfinite
from .slit_anchors import _disk,infer,nodes
from .slit_response_matrix import _operator,_left
from .complex_gain import _real


def _mean(order,limits,sign):
    """Average T_m(cos theta) with uniform solid angle about either pole."""
    inner,outer = limits
    if not 0<=_real(inner)<_real(outer)<=90:
        raise ValueError("require increasing polar offsets between 0 and 90 degrees")
    t,h = radians((outer+inner)/2),radians((outer-inner)/2)
    def term(k):
        v = k*h
        return sin(k*t)*(sin(v)/v if v else 1.)
    if not term(1)>0:
        raise ArithmeticError("unresolved annulus")
    return [sign**m*(term(1+m)+term(1-m))/(2*term(1)) for m in range(order+1)]


def solve(*,annuli_deg,forward,backward,**scan):
    """Absolute S1 means on known uniform annuli, visible fields in scan units."""
    f,b = annuli_deg
    order = scan["order"]
    nodes(order)
    rows = scan["readings"]
    nodes(len(rows)-1)
    angles = [row["angle_deg"] for row in rows]
    half = scan["half_deg"]
    if not 0<=_real(half)<=90 or any(not 0<=_real(a)<=180 for a in angles):
        raise ValueError("invalid polar angles")
    gain = scan.get("gain_radius",0.)
    tail = scan["amplitude_tail"]
    if not 0<=_real(gain)<1 or _real(tail)<0:
        raise ValueError("invalid uncertainty budget")
    model = scan["response"]
    if set(model)=={"angles","S1","S2"}:
        if model["angles"]!=angles:
            raise ValueError("unmatched pixel centers")
        model = model["S1"]
    B,info = _operator(angles,half,0.,order,**model)
    B.extend([_mean(order,f,1),_mean(order,b,-1)])
    modes = range(order+1)
    if len(B)<len(modes):
        return dict(status="unresolved",reason="insufficient angular samples")
    D = _left(B,len(modes))
    if D is None:
        return dict(status="unresolved",reason="singular annular response")
    defect = max(sum(abs((i==j)-sum(x*y for x,y in zip(w,col)))
                     for j,col in enumerate(zip(*B))) for i,w in enumerate(D))
    norm = max(sum(map(abs,w[:-2])) for w in D)
    contraction = defect+norm*fsum(info["mode_errors"])
    if not isfinite(contraction) or contraction>=1:
        return dict(status="unresolved",reason="unstable annular inverse")
    data = [_disk(row["S1"]) for row in rows]
    poles = [_disk(d) for d in (forward,backward)]
    y = [v for v,r in data+poles]
    c = [sum(w*v for w,v in zip(row,y)) for row in D]
    noise = [(1+gain)*r+tail*info["mass_bound"] for v,r in data]
    ends = [r+tail for v,r in poles]
    def budget(w,e):
        return fsum(abs(u)*r for u,r in zip(w,e))+gain*abs(sum(u*v for u,v in zip(w[:-2],y)))
    cap = max(abs(v)+budget(w,noise+ends) for v,w in zip(c,D))/(1-contraction)
    err = info["mode_errors"]
    variation = fsum(err)*cap
    for _ in range(16):
        e = [r+variation for r in noise]+ends
        dc = [budget(w,e)+defect*cap for w in D]
        update = fsum(r*min(cap,abs(v)+d) for r,v,d in zip(err,c,dc))
        if update>=variation:
            break
        variation = update
    absolute = {}
    # Add (point - mean) to the observed mean, preserving cancellation
    # between the direct observation and its fitted correction.
    for j,(name,sign) in enumerate((("forward",1),("backward",-1))):
        delta = [sign**m-x for m,x in enumerate(B[j-2])]
        w = [sum(x*y for x,y in zip(delta,col)) for col in zip(*D)]
        w[j-2] += 1
        v = sum(x*y for x,y in zip(w,y))
        radius = budget(w,e)+sum(map(abs,delta))*defect*cap+tail
        absolute[name] = dict(center=[v.real,v.imag],radius=radius)
    out = infer(**scan,**absolute)
    return dict(out,point_disks=absolute,annular_defect=defect,annular_contraction=contraction)
