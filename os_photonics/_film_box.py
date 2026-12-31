"""Complex disks for passive isotropic films at one fixed transverse momentum."""
import cmath
from math import isfinite, pi, sqrt


def _mul(x,y):
    a,r = x
    b,s = y
    return a*b, abs(a)*s+(abs(b)+s)*r


def _div(x,y):
    a,r = x
    b,s = y
    if abs(b)<=s:
        raise ArithmeticError("denominator disk contains zero")
    c = a/b
    return c,(r+abs(c)*s)/(abs(b)-s)


def _wave(index,h,dn,p):
    n = complex(*index)
    eps,e = _mul((n,dn),(n,dn))
    q = cmath.sqrt(eps-h*h)
    # Sum absolute nonconstant terms of the square-root series. The
    # physical segment approaches a negative real argument from above.
    if abs(q)**2<=e:
        raise ArithmeticError("cutoff in disk")
    dq = e/(abs(q)+sqrt(abs(q)**2-e))
    y = _div((eps,e),(q,dq)) if p else (q,dq)
    return (q,dq),y


def _side(modes,layers,wave):
    ys = [y for _,y in modes]
    def interface(i):
        (a,u),(b,v) = ys[i:i+2]
        return _div((a-b,u+v),(a+b,u+v))
    r,er = interface(len(layers))
    t,et = 1+r,er
    for i in reversed(range(len(layers))):
        phase,dp = _mul(modes[i+1][0],layers[i])
        z = cmath.exp(2j*pi*phase/wave)
        # Both endpoint phases have nonnegative imaginary part, hence
        # |d exp(i*x) / dx| <= 1 everywhere on their straight segment.
        dz = min(2,2*pi*dp/wave)
        b,eb = r*z*z, er+abs(r)*min(2,2*dz)
        f,ef = interface(i)
        g,eg = _mul((f,ef),(b,eb))
        den = 1+g,eg
        r,er = _div((f+b,ef+eb),den)
        t,et = _div(_mul((1+f,ef),(t*z,et+abs(t)*dz)),den)
    scale = sqrt(ys[-1][0].real/ys[0][0].real)
    return (r,er),(t*scale,et*scale)


def radii(indices,h,wave,layers,widths,samples):
    """Return operator radii for R/T from front then rear. Fallback is passivity."""
    if all(d==n==0 for d,n in widths):
        return [0]*4
    errors = [0]*4
    thickness = [(layer["thickness_nm"],dd) for layer,(dd,_) in zip(layers,widths)]
    for (n,k),(_,dn) in zip(indices[1:-1],widths):
        if n<=abs(dn.real) or k<abs(dn.imag):
            raise ValueError("require positive n and passive k throughout each sampled cell")
    shifts = [0]+[abs(dn) for _,dn in widths]+[0]
    try:
        for p in (0,1):
            modes = [_wave(n,h,e,p) for n,e in zip(indices,shifts)]
            values = _side(modes,thickness,wave)+_side(modes[::-1],thickness[::-1],wave)
            for i,(z,r) in enumerate(values):
                if p and i%2==0:
                    z = -z
                stored = complex(*samples[i]["matrix"][p][p])
                error = r+abs(z-stored)
                if not isfinite(error):
                    raise ArithmeticError("nonfinite disk")
                errors[i] = max(errors[i],min(2,error))
    except ArithmeticError:
        return [2]*4
    return errors
