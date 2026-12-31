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


def _side(modes,layers,wave,steps=None):
    ys = [y for _,y in modes]
    def interface(i):
        (a,u),(b,v) = ys[i:i+2]
        return _div((a-b,u+v),(a+b,u+v))
    r,er = interface(len(layers))
    t,et = 1+r,er
    for i in reversed(range(len(layers))):
        phase,dp = _mul(modes[i+1][0],layers[i][:2])
        z = cmath.exp(2j*pi*phase/wave)
        # Both endpoint phases have nonnegative imaginary part, hence
        # |d exp(i*x) / dx| <= 1 everywhere on their straight segment.
        dz = min(2,2*pi*dp/wave)
        if len(layers[i])==3:
            # Additional passive matched path referenced to the two faces.
            (z,dz) = _mul((z,dz),layers[i][2])
        b,eb = r*z*z, er+abs(r)*min(2,2*dz)
        f,ef = interface(i)
        g,eg = _mul((f,ef),(b,eb))
        den = 1+g,eg
        if steps is not None:
            steps.append((_div((1+f,ef),den),(z,dz),(r,er)))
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


def _fields(modes,layers,wave,incident):
    """Waves immediately inside each layer at their respective entry faces."""
    steps = []
    _side(modes,layers,wave,steps)
    field = incident/sqrt(modes[0][1][0].real),0
    values = []
    for enter,z,reflection in reversed(steps):
        left = _mul(field,enter)
        field = _mul(left,z)
        values.append((left,_mul(field,reflection)))
    return values


def _sum(x,y):
    return x[0]+y[0],x[1]+y[1]


def _heat(index,dn,thickness,q,wave,h,fields,nominal):
    """Bound L2 field changes in the layer coordinate z/d in [0,1]."""
    n,k = index
    d,dd = thickness
    if k==0 or d==0:
        return 0,0
    a,b = fields
    phase_error = min(2,2*pi*_mul(q,thickness)[1]/wave)
    # Phase error bounds each partial traversal. Each field disk
    # includes both launches, including any counter-propagating return.
    transverse = a[1]+b[1]+(abs(a[0])+abs(b[0]))*phase_error
    r,dr = _div((h,0),q)
    axial = (abs(r)+dr)*transverse+dr*(abs(a[0])+abs(b[0]))
    error = sqrt(transverse**2+axial**2)
    factor = 4*pi/wave
    rms = sqrt(nominal/(factor*n*k*d))
    low = factor*(n-abs(dn.real))*max(0,k-abs(dn.imag))*max(0,d-dd)
    high = factor*(n+abs(dn.real))*(k+abs(dn.imag))*(d+dd)
    return low*max(0,rms-error)**2,high*(rms+error)**2


def heat(indices,h,layers,widths,jobs,weights,powers,total):
    """Combine incoherent modal powers after bounding each coherent layer loss."""
    thickness = [(layer["thickness_nm"],dd) for layer,(dd,_) in zip(layers,widths)]
    shifts = [0]+[abs(dn) for _,dn in widths]+[0]
    spans = [[0,0] for _ in layers]
    try:
        for job,w,nominal in zip(jobs,weights,powers):
            wave,p = job["wavelength_nm"],job["polarization"]=="p"
            modes = [_wave(n,h,e,p) for n,e in zip(indices,shifts)]
            x,y = (complex(*v) for v in job["incident"])
            front = _fields(modes,thickness,wave,x)
            rear = _fields(modes[::-1],thickness[::-1],wave,y)[::-1]
            for i,span in enumerate(spans):
                pair = _sum(front[i][0],rear[i][1]),_sum(front[i][1],rear[i][0])
                lo,hi = _heat(indices[i+1],widths[i][1],thickness[i],modes[i+1][0],
                              wave,h if p else 0,pair,nominal[i])
                if not isfinite(lo+hi):
                    raise ArithmeticError("nonfinite layer loss")
                span[0] += w*lo
                span[1] += w*hi
    except ArithmeticError:
        return [[0,total if k else 0] for n,k in indices[1:-1]]
    return [[lo,min(total,hi)] for lo,hi in spans]
