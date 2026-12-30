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
          real_min,imag_max,abs_max,source,prefix=False):
    """Piecewise smooth nonmagnetic sphere in vacuum. Bounds both driven tails."""
    if type(prefix) is not bool:
        raise ValueError("prefix must be boolean")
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
    # Re(1/epsilon) = cos(2 arg n)/|n|². Bound the two factors
    # independently, keeping the older sufficient test as an option.
    denominator = N*N*min(N*N,a*a+b*b) if prefix else N**4
    if not (l*(l+1)*(a*a-b*b)>x2*denominator and l*(l+1)>x2*N*N):
        return fail("interior_energy")
    h = x2/(2*l)
    if h>=1:
        return fail("irregular_series")
    D = 1/(1-h)
    if prefix:
        # Up to p=floor(l/2), both boundary coefficients are positive
        # or zero. Bound only later terms in absolute value. For p<=l
        # the worst ratio over j>=l occurs at j=l.
        residual = Q(0)
        term = Q(1)
        for p in range(1,l+1):
            term *= x2/(2*p*(2*l-2*p+1))
            if 2*p>l:
                residual += term*(1+Q(2*p,l))
        # p=l+k, k>=1: sum h^k(3+2k/l).
        residual += term*h*(3*D+2*D*D/l)
    else:
        residual = D+2*h*D*D/l-1
    B = Q(7071067811865475,10**16)-residual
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
