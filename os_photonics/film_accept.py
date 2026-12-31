"""Continuous spectral checks by independent flux-normalized transfer products."""
from bisect import bisect_left
from cmath import exp
from collections import deque
from math import cosh, exp as real_exp, isfinite, log, pi, radians, sin, sinh, sqrt

from .finite_aperture import _number


def _index(spec, cuts):
    if isinstance(spec, dict):
        rows = spec.get("samples", [])
        if spec.get("model") or not rows or not spec.get("source"):
            raise ValueError("use sourced linear index tables")
        ws, ns, ks = zip(*rows)
        if (not all(_number(x) and x>0 for x in ws+ns) or any(ks)
                or any(a>=b for a,b in zip(ws,ws[1:]))
                or ws[0]>min(cuts) or ws[-1]<max(cuts)):
            raise ValueError("use ordered transparent tables covering the band")
        low,high = min(cuts),max(cuts)
        cuts.update(w for w in ws if low<w<high)

        def interpolate(w):
            i = bisect_left(ws,w)
            if w==ws[i]:
                return ns[i]
            return ns[i-1]+(ns[i]-ns[i-1])*(w-ws[i-1])/(ws[i]-ws[i-1])
        return interpolate
    if isinstance(spec,list) and len(spec)==2 and spec[1]==0:
        spec = spec[0]
    if not _number(spec) or spec<=0:
        raise ValueError("transparent positive indices required")
    return lambda w:spec


def _panel(indices,ds,x,pol,a,b):
    mid = (a+b)/2
    # log admittance and phase at the center, with independent radii.
    waves = []
    for index,d in zip(indices,ds):
        low,high = sorted((index(a),index(b)))
        if low<=abs(x):
            raise ValueError("require propagating media over the band")
        def q(n):
            return sqrt((n-x)*(n+x))
        def y(n):
            return log(q(n) if pol=="s" else n*n/q(n))
        critical = sqrt(2)*abs(x)
        extrema = [y(low),y(high)]
        if pol=="p" and low<critical<high:
            extrema.append(y(critical))
        n = index(mid)
        u = y(n)
        phase = 2*pi*d*q(n)/mid
        spread = max(phase-2*pi*d*q(low)/b,2*pi*d*q(high)/a-phase)
        waves.append((u,max(abs(v-u) for v in extrema),phase,spread))

    # Traverse from a unit exit wave. Each interface has singular values
    # exp(±eta), each propagation is unitary. Telescope product differences.
    f,r = 1,0
    growth = variation = rounding = 0.
    for i in range(len(waves)-2,-1,-1):
        u,du,phase,dp = waves[i]
        v,dv,_,_ = waves[i+1]
        eta,de = (u-v)/2,(du+dv)/2
        growth += abs(eta)+de
        variation += de+dp
        rounding += 1e-13*(1+abs(phase)+abs(u)+abs(v))
        if growth>350 or not isfinite(growth+variation+rounding):
            return [0.,1.],[0.,1.],None
        c,s = cosh(eta),sinh(eta)
        p = exp(-1j*phase)
        f,r = p*(c*f+s*r),p.conjugate()*(s*f+c*r)
    # |f|²−|r|²=1. Using only r avoids loss of accuracy near perfect T.
    norm = real_exp(growth)
    def bounds(radius):
        return [1/(1+z*z) for z in (abs(r)+radius,max(0.,abs(r)-radius))]
    return bounds(norm*(variation+rounding)),bounds(norm*rounding),1/(1+abs(r)**2)


def check(stack, *, id, range_nm, angle_deg, polarization, quantity, limits, max_intervals=1024):
    """Check inclusive pointwise limits at one direction and polarization."""
    if (not isinstance(id,str) or not id.strip() or quantity not in ("R","T")
            or not _number(angle_deg) or abs(angle_deg)>=90 or polarization not in ("s","p")
            or len(range_nm)!=2 or not all(map(_number,range_nm)) or not 0<range_nm[0]<range_nm[1]
            or len(limits)!=2 or not all(map(_number,limits)) or not 0<=limits[0]<=limits[1]<=1
            or type(max_intervals)!=int or max_intervals<1):
        raise ValueError("supply band, inclusive limits, direction, polarization and positive budget")
    if set(stack)-{"incident_n","substrate_n","layers"} or isinstance(stack.get("incident_n"),dict):
        raise ValueError("front films with constant entrance and semi-infinite substrate required")
    cuts = set(range_nm)
    indices = [_index(s,cuts) for s in [stack.get("incident_n",1),
               *(l["n"] for l in stack["layers"]),stack["substrate_n"]]]
    ds = [0]+[l["thickness_nm"] for l in stack["layers"]]+[0]
    if not all(_number(d) and d>=0 for d in ds):
        raise ValueError("invalid thickness")
    x = indices[0](range_nm[0])*sin(radians(angle_deg))
    knots = sorted(cuts)
    todo = deque(zip(knots,knots[1:]))
    if len(todo)>max_intervals:
        raise ValueError("budget must cover all material segments")
    unresolved = []
    lo,hi = 1.,0.
    count = 0
    while todo:
        a,b = todo.popleft()
        mid = (a+b)/2
        outer,point,value = _panel(indices,ds,x,polarization,a,b)
        if quantity=="R":
            outer,point = ([1-y,1-x0] for x0,y in (outer,point))
            value = None if value is None else 1-value
        if point[0]>limits[1] or point[1]<limits[0]:
            return dict(id=id,status="fail",wavelength_nm=mid,value=value,point_range=point)
        if outer[0]<limits[0] or outer[1]>limits[1]:
            if count+len(todo)+2<=max_intervals and a<mid<b:
                todo.extend(((a,mid),(mid,b)))
                continue
            unresolved.append([a,b])
        count += 1
        lo,hi = min(lo,outer[0]),max(hi,outer[1])
    return dict(id=id,status="unresolved" if unresolved else "pass",intervals=count,
                outer=[lo,hi],unresolved_nm=unresolved)
