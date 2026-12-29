"""Recover a monotone detector transfer from equal-aperture additivity data."""
import json
import math
import sys
from bisect import bisect_right


def finite(x):
    return type(x) in (float,int) and math.isfinite(x)


def sigma(a,b,both,dark):
    """Same integration time in all four frames, equal incoherent halves."""
    if not all(map(finite,(a,b,both,dark))) or min(a,b,both)<=dark:
        raise ValueError("require three positive dark-subtracted signals")
    return (both-dark)/((a-dark)+(b-dark))-1


def solve(*,source,wavelength_nm,reference,knots,apparent_T,equal_incoherent,unsaturated,
          reference_fraction=1.,apparent_radius=None):
    if not (isinstance(source,str) and source.strip() and isinstance(reference,str)
            and reference.strip() and finite(wavelength_nm) and wavelength_nm>0):
        raise ValueError("supply wavelength and reference illumination provenance")
    if equal_incoherent is not True or unsaturated is not True:
        return dict(status="unresolved",reason="aperture_or_detector_conditions")
    if not knots or not apparent_T or any(not finite(x) or not 0<=x<=1 for x in apparent_T):
        raise ValueError("supply knots and apparent transmission fractions")
    if not finite(reference_fraction) or not 0<reference_fraction<=1:
        raise ValueError("use a known reference flux within the calibrated axis")
    if apparent_radius is None:
        apparent_radius = [0.]*len(apparent_T)
    if len(apparent_radius)!=len(apparent_T) or not all(finite(r) and r>=0 for r in apparent_radius):
        raise ValueError("supply one nonnegative absolute error per apparent transmission")
    axis,low,high,center = [0.],[0.],[0.],[0.]
    for x,y,r in knots:
        if not all(map(finite,(x,y,r))) or not (axis[-1]<x<=1 and r>=0 and y-r>-1):
            raise ValueError("require increasing flux fraction, sigma and absolute radius")
        axis.append(x)
        low.append(y-r)
        high.append(y+r)
        center.append(y)
    if axis[-1]!=1:
        raise ValueError("must cover the reference level")
    # Bound d log(response)/dx from below by 1/x - 2 M/(1+min sigma).
    bound = max(max(abs(h-l0),abs(l-h0))/(x-x0)
                for x0,x,l0,l,h0,h in zip(axis,axis[1:],low,low[1:],high,high[1:]))
    B = 2*bound/(1+min(low))
    if not B<1:
        return dict(status="unresolved",reason="insufficient_monotonicity_margin")

    def bracket(x):
        j = min(len(axis)-2,bisect_right(axis,x)-1)
        return j,(x-axis[j])/(axis[j+1]-axis[j])

    def point(j,f,values):
        return math.log1p((1-f)*values[j]+f*values[j+1])

    def difference(x,y,which):
        j,f = bracket(x)
        k,g = bracket(y)
        if which is None:
            return point(j,f,center)-point(k,g,center)
        if x==y:
            return 0.
        if abs(j-k)>1:
            first,second = (high,low) if which is max else (low,high)
            return point(j,f,first)-point(k,g,second)
        # The ratio of the two positive affine forms is monotone
        # in each knot for fixed other coordinates. Enumerate corners.
        from itertools import product
        ids = sorted({j,j+1,k,k+1})
        corners = product(*[(low[i],high[i]) if low[i]!=high[i] else (low[i],) for i in ids])
        def value(corner):
            values = dict(zip(ids,corner))
            return point(j,f,values)-point(k,g,values)
        return which(value(c) for c in corners)

    def invert(T,which):
        if T in (0,1):
            return T
        # Align similar fluxes. Pad with sigma(0)=0 so each product
        # still contains exactly the same 56 nontrivial factors.
        offset = min(56,round(-math.log2(T))) if which else 0
        a,b = math.log(T)-2*B,min(0.,math.log(T)+2*B)
        target = math.log(T)
        base = reference_fraction
        for _ in range(56):
            u = (a+b)/2
            x = base*math.exp(u)
            ratio = math.fsum(difference(math.ldexp(x,offset-i) if i>=offset else 0.,
                                         math.ldexp(base,-i) if i<56 else 0.,which)
                              for i in range(56+offset))
            if u+ratio<target:
                a = u
            else:
                b = u
        return math.exp((a+b)/2)

    estimates = []
    for T,error in zip(apparent_T,apparent_radius):
        value = invert(T,None)
        lower = invert(max(0.,T-error),max) if error or low!=high else value
        upper = invert(min(1.,T+error),min) if error or low!=high else value
        estimates.append(dict(apparent_T=T,estimated_T=value,additive=value-T,
                              model_interval=[min(value,lower),max(value,upper)]))
    return dict(status="modeled",reference_fraction=reference_fraction,source=source,wavelength_nm=wavelength_nm,
                reference=reference,log_gain_tail=B*2**-56,estimates=estimates)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
