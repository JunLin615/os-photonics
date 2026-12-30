"""Steady lossless delay cavity with an uncertain first circular moment."""
import cmath
import json
import math
import sys


def _atoms(m,d):
    """Split m along chord d to give two phases with nonnegative weights."""
    d /= abs(d)
    t = (m*d.conjugate()).real
    r = math.sqrt(max(0.,1-abs(m)**2)+t*t)
    if not r:
        return [[cmath.phase(m),1.]]
    return [[cmath.phase(m+d*(s*r-t)),(1+s*t/r)/2] for s in (-1,1)]


def bound(*,source,power_T,mean_phasor,radius=0.):
    """The unknown mean E exp(i detuning) lies in the specified closed disk."""
    x,y = power_T
    a,b = mean_phasor
    center = complex(a,b)
    if (not isinstance(source,str) or not source.strip() or not 1e-15<=x<=1 or not 1e-15<=y<=1
            or not radius>=0 or not abs(center)+radius<=1):
        raise ValueError("need labeled lossless mirrors and a disk inside the unit circle")
    g = math.sqrt((1-x)*(1-y))
    if 1-g<1e-9:
        raise ValueError("round-trip loss unresolved")
    p = x*y
    def denominator(m):
        return (1-g)**2+2*g*(1-m.real)
    def maximum(m):
        return p*(1+factor*max(0.,1-abs(m)**2))/denominator(m)
    factor = (2*g/((1-g)*(1+g)))**2
    left = center-radius
    best = center
    if radius and g and b==0 and a+radius==1:
        best = 1+0j
    elif radius and g:
        # At trial mean transmission h, maximize the concave quadratic
        # p*(1+factor*(1-|m|²)) - h*D over the disk by projection.
        lo,hi = 0.,p/(1-g)**2
        for _ in range(64):
            h = (lo+hi)/2
            target = h*g/(p*factor)
            delta = target-center
            candidate = target+0j if abs(delta)<=radius else center+radius*(delta/abs(delta))
            if maximum(candidate)>=h:
                best = candidate
                lo = h
            else:
                hi = h
    def endpoint(m,d,value):
        return dict(mean_phasor=[m.real,m.imag],atoms_rad_weight=_atoms(m,d),T=value)
    return dict(source=source,minimum=endpoint(left,1j,p/denominator(left)),
                maximum=endpoint(best,complex(denominator(best),-2*g*best.imag),maximum(best)))


if __name__=="__main__":
    print(json.dumps(bound(**json.load(sys.stdin)),allow_nan=False))
