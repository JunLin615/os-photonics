"""Recover absolute point-pole S1 disks from coherent solid-angle means."""
from math import radians,sin,fsum,isfinite,cos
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


def _response(order,limits,sign,radius,moment):
    row = _mean(order,limits,sign)
    if _real(radius)<0:
        raise ValueError("require nonnegative L1 response mismatch")
    # mu = center + d*u. T_m derivatives have sup bounds m² and
    # m²(m²-1)/3. The response perturbation integrates to zero.
    a,b = [cos(radians(t)) for t in limits]
    x,d = (a+b)/2,(a-b)/2
    errors = [radius*d*m*m for m in range(order+1)]
    if moment is not None:
        value,e = _disk(moment)
        if abs(value)>radius+e:
            return None
        u,v = 0.,1.
        for m in range(1,order+1):
            slope = sign**m*d*m*v
            cost = abs(slope)*e+radius*d*d*m*m*(m*m-1)/6
            if cost<errors[m]:
                row[m] += value*slope
                errors[m] = cost
            u,v = v,2*x*v-u
    return row,errors


def solve(*,annuli_deg,forward,backward,annular_l1=(0.,0.),annular_moments=(None,None),**scan):
    """Absolute S1 on normalized annular receivers, visible fields in scan units."""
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
    if len(annular_l1)!=2 or len(annular_moments)!=2:
        raise ValueError("require two annular calibration records")
    pole_errors = []
    for j,(limits,sign) in enumerate(((f,1),(b,-1))):
        pair = _response(order,limits,sign,annular_l1[j],annular_moments[j])
        if pair is None:
            return dict(status="incompatible",reason="annular moment outside L1 bound")
        B.append(pair[0])
        pole_errors.append(pair[1])
    modes = range(order+1)
    if len(B)<len(modes):
        return dict(status="unresolved",reason="insufficient angular samples")
    D = _left(B,len(modes))
    if D is None:
        return dict(status="unresolved",reason="singular annular response")
    defect = max(sum(abs((i==j)-sum(x*y for x,y in zip(w,col)))
                     for j,col in enumerate(zip(*B))) for i,w in enumerate(D))
    err = [info["mode_errors"]]+pole_errors
    factors = [fsum(row) for row in err]
    contraction = defect+max(sum(map(abs,w[:-2]))*factors[0]+
                             fsum(abs(x)*r for x,r in zip(w[-2:],factors[1:])) for w in D)
    if not isfinite(contraction) or contraction>=1:
        return dict(status="unresolved",reason="unstable annular inverse")
    data = [_disk(row["S1"]) for row in rows]
    poles = [_disk(d) for d in (forward,backward)]
    y = [v for v,r in data+poles]
    c = [sum(w*v for w,v in zip(row,y)) for row in D]
    noise = [(1+gain)*r+tail*info["mass_bound"] for v,r in data]
    ends = [r+tail*(1+t) for (v,r),t in zip(poles,annular_l1)]
    def budget(w,e):
        return fsum(abs(u)*r for u,r in zip(w,e))+gain*abs(sum(u*v for u,v in zip(w[:-2],y)))
    cap = max(abs(v)+budget(w,noise+ends) for v,w in zip(c,D))/(1-contraction)
    variation = [r*cap for r in factors]
    for _ in range(16):
        e = [r+variation[0] for r in noise]+[r+t for r,t in zip(ends,variation[1:])]
        dc = [budget(w,e)+defect*cap for w in D]
        update = [min(old,fsum(r*min(cap,abs(v)+d) for r,v,d in zip(row,c,dc)))
                  for row,old in zip(err,variation)]
        if update==variation:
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
