"""Unobserved coherent pupil energy from matched intensity and mask data."""
from math import fsum,log,sqrt
from .complex_gain import _real
from .count_limits import _mean_interval


def monitor(*, count, dark, duration_ratio, scale, matched, unsaturated, poisson, stable_dark, risk):
    """Independent intensity channel in the same field units as the complex pilot."""
    if not all(flag is True for flag in (matched,unsaturated,poisson,stable_dark)):
        return dict(status="unresolved",reason="require matched unsaturated intensity and stable dark")
    a,b = scale
    if (not 0<_real(a)<=_real(b) or not 1e-9<=_real(duration_ratio)<=1e9
            or any(type(v)!=int or not 0<=v<=10**15 for v in (count,dark))
            or not 1e-12<=_real(risk)<1):
        raise ValueError("expected positive calibration, raw intensity and dark counts, and risk")
    lo,hi = _mean_interval(count,log(2/risk))
    p,q = _mean_interval(dark,log(2/risk))
    upper = (hi-p/duration_ratio)/a
    if upper<0:
        return dict(status="incompatible",reason="dark exceeds intensity")
    if upper==0:
        return dict(status="unresolved",reason="zero intensity")
    return dict(status="bounded",energy=[max(0.,(lo-q/duration_ratio)/b),upper])


def orthogonal(edges,amplitudes,disks,fabrication,upper):
    """Dual lower bound on energy in the piecewise constant probe subspace."""
    weights = [float(_real(b)-_real(a))/2 for a,b in zip(edges,edges[1:])]
    basis = [(1.,x,y) for x,y in amplitudes]
    values = [z for z,e in disks]
    radii = [e+d for (z,e),d in zip(disks,[0.]+fabrication)]
    def field(c):
        return [sum(u*v for u,v in zip(c,row)) for row in basis]
    def dot(x,y):
        return fsum(w*u*v for w,u,v in zip(weights,x,y))

    # Any complex coefficients yield a valid dual bound. Near-dependent
    # mask directions may be skipped without claiming an exact projection.
    vectors = []
    c = [0j]*3
    for j in range(3):
        u = [float(i==j) for i in range(3)]
        for vector in vectors:
            t = dot(field(u),field(vector))
            u = [v-t*w for v,w in zip(u,vector)]
        length = sqrt(dot(field(u),field(u)))
        if length<1e-9:
            continue
        u = [v/length for v in u]
        vectors.append(u)
        center = sum(t*z for t,z in zip(u,values))
        c = [v+t*center for v,t in zip(c,u)]
    support = sum((v.conjugate()*z).real-abs(v)*r for v,z,r in zip(c,values,radii))
    lower = max(0.,2*support-fsum(w*abs(z)**2 for w,z in zip(weights,field(c))))
    if lower>upper:
        return dict(status="incompatible",projected_min=lower)
    # The cell-mean residuals of x and x² are orthogonal to every
    # piecewise constant field. Integrate their squared norms locally.
    odd = fsum(w**3/3 for w in weights)
    even = fsum(4*x*x*w**3/3+4*w**5/45 for w,(x,y) in zip(weights,amplitudes))
    return dict(status="bounded",rank=len(vectors),projected_min=lower,
                residual_max=upper-lower,defect=[sqrt(v*(upper-lower)) for v in (odd,even)])
