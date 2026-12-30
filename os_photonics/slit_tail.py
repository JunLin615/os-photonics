"""Conditional driven amplitude bound over a passive radial index envelope."""
from fractions import Fraction as Q
from math import isqrt,nextafter,inf,isfinite
from .complex_gain import _real,_pair
from .slit_polar import nodes


def _number(x):
    _real(x)
    return Q(x)


def _upper(x):
    v = float(x)
    if Q(v)<x:
        v = nextafter(v,inf)
    if not isfinite(v):
        raise ArithmeticError("tail bound outside float range")
    return v


def bound(*,wavelength_nm,order,counter,counter_radius=0.,radius_max_nm,
          real_min,imag_max,abs_max,source):
    """Piecewise smooth nonmagnetic sphere in vacuum. Bounds both driven tails."""
    nodes(order)
    wave,R,a,b,N,r = map(_number,(wavelength_nm,radius_max_nm,real_min,imag_max,
                                   abs_max,counter_radius))
    _pair(counter)
    if (not isinstance(source,str) or not source.strip() or min(wave,R,a)<=0
            or N<a or b<0 or r<0):
        raise ValueError("invalid radial index envelope, scales or counter radius")
    l = order+1
    def fail(reason):
        return dict(status="unresolved",source=source,from_order=l,reason=reason)
    # Strict upper rational for pi, strict lower rational for sqrt(1/2).
    x = 2*Q(355,113)*R/wave
    x2 = x*x
    if not (l*(l+1)*(a*a-b*b)>x2*N**4 and l*(l+1)>x2*N*N):
        return fail("interior_energy")
    h = x2/(2*l)
    if h>=1:
        return fail("irregular_series")
    D = 1/(1-h)
    B = Q(7071067811865475,10**16)-(D+2*h*D*D/l-1)
    if B<=0:
        return fail("exterior_denominator")
    t = x2/(2*(2*l+3))
    # The omitted exponential terms from t²/2 have ratio at most t/3.
    exp_upper = 1+t+t*t/(2*(1-t/3))
    lead = x
    for j in range(1,l+1):
        lead *= x2/((2*j-1)*(2*j+1))
    A = lead*(1+Q(1,l))*exp_upper*(1+2*t/(l+1))
    if B<=A:
        return fail("exterior_denominator")
    C = A/(B-A)
    z2 = sum(Q(v)**2 for v in counter)
    # Ceil the square root in units of 2^-64.
    k = isqrt(int(z2*2**128))
    z = Q(k+int(k*k<z2*2**128),2**64)
    amplitude = 2*(1+z+r)*(2*l+1)*C/(1-x2/(2*l+1)**2)
    return dict(status="bounded",source=source,from_order=l,amplitude=_upper(amplitude),
                coefficient=_upper(C),counter_abs_max=_upper(z+r))
