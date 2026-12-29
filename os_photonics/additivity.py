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


def solve(*,source,wavelength_nm,reference,knots,apparent_T,equal_incoherent,unsaturated):
    if not (isinstance(source,str) and source.strip() and isinstance(reference,str)
            and reference.strip() and finite(wavelength_nm) and wavelength_nm>0):
        raise ValueError("supply wavelength and reference illumination provenance")
    if equal_incoherent is not True or unsaturated is not True:
        return dict(status="unresolved",reason="aperture_or_detector_conditions")
    if not knots or not apparent_T or any(not finite(x) or not 0<=x<=1 for x in apparent_T):
        raise ValueError("supply knots and apparent transmission fractions")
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

    def log_gain(x,values):
        terms = []
        for _ in range(56):
            j = min(len(axis)-2,bisect_right(axis,x)-1)
            fraction = (x-axis[j])/(axis[j+1]-axis[j])
            terms.append(math.log1p((1-fraction)*values[j]+fraction*values[j+1]))
            x *= .5
        return math.fsum(terms)

    def invert(T,num,den):
        if T in (0,1):
            return T
        a,b = math.log(T)-2*B,min(0.,math.log(T)+2*B)
        target = math.log(T)+log_gain(1.,den)
        for _ in range(60):
            x = (a+b)/2
            if x+log_gain(math.exp(x),num)<target:
                a = x
            else:
                b = x
        return math.exp((a+b)/2)

    estimates = []
    for T in apparent_T:
        value = invert(T,center,center)
        estimates.append(dict(apparent_T=T,estimated_T=value,additive=value-T,
                              model_interval=[invert(T,high,low),invert(T,low,high)]))
    return dict(status="modeled",source=source,wavelength_nm=wavelength_nm,
                reference=reference,log_gain_tail=B*2**-56,estimates=estimates)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
