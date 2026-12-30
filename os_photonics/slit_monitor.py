"""Exchange the two sampled beams across detectors to estimate their amplitude ratio."""
from math import log, sqrt
import json
import sys

from .count_limits import _mean_interval
from .complex_gain import _real
from .slit_counts import infer


def ratio(*, source, alpha, direct, swapped, dark, dark_duration_ratio, power_response,
          simultaneous, common_beam_ratio, stable_detectors, unsaturated, poisson):
    """Equal direct/swap durations, one blocked exposure and unknown common gains."""
    if not isinstance(source,str) or not source.strip() or not 1e-12<=_real(alpha)<1:
        raise ValueError("expected source and fixed family risk")
    report = dict(source=source,alpha=alpha)
    if not all(flag is True for flag in (simultaneous,common_beam_ratio,stable_detectors,
                                         unsaturated,poisson)):
        return dict(report,status="unresolved",reason="missing monitor assumptions")
    lo,hi = power_response
    if not (0<_real(lo)<=_real(hi) and 1e-9<=_real(dark_duration_ratio)<=1e9):
        raise ValueError("positive response range and dark duration ratio required")
    threshold = log(12/alpha)
    def means(frame):
        if len(frame)!=2 or any(type(x)!=int or not 0<=x<=10**15 for x in frame):
            raise ValueError("expected two raw detector totals")
        return [_mean_interval(x,threshold) for x in frame]
    first,second,off = map(means,(direct,swapped,dark))
    ratios = []
    for i in (0,1):
        # Swapped/direct on detector 0, direct/swapped on detector 1.
        top,bottom = (second[i],first[i]) if not i else (first[i],second[i])
        dark_range = [v/dark_duration_ratio for v in off[i]]
        if min(top[1],bottom[1])<=dark_range[0]:
            return dict(report,status="incompatible",reason="no positive signals")
        if min(top[0],bottom[0])<=dark_range[1]:
            return dict(report,status="unresolved",reason="dark interval reaches signal")
        # For fixed on means the derivative in a shared dark rate has
        # constant sign. Retain the same background on both exposures.
        ratios.append([min((top[0]-v)/(bottom[1]-v) for v in dark_range),
                       max((top[1]-v)/(bottom[0]-v) for v in dark_range)])
    low = (ratios[0][0]*ratios[1][0])**.25/sqrt(hi)
    high = (ratios[0][1]*ratios[1][1])**.25/sqrt(lo)
    return dict(report,status="bounded",detector_ratios=ratios,amplitude_ratio=[low,high])


def solve(*, monitor, receiver, alpha):
    """Propagate monitor and coherent count risks with no selection on either result."""
    if not 0<_real(alpha)<1 or _real(monitor["alpha"])+_real(receiver["alpha"])>_real(alpha):
        raise ValueError("combined risk exceeds budget")
    if "common_amplitude_error" in receiver or complex(*receiver["counter"]) not in (1j,-1j):
        raise ValueError("supply nominal quadrature counter without a separate amplitude bound")
    audit = ratio(**monitor)
    report = dict(alpha=alpha,monitor=audit)
    if audit["status"]!="bounded":
        return dict(report,status=audit["status"])
    radius = max(abs(x-1) for x in audit["amplitude_ratio"])
    if radius>=1:
        return dict(report,status="unresolved",reason="ratio too far from nominal")
    result = infer(**receiver,common_amplitude_error=radius)
    return dict(report,status=result["status"],amplitude_error=radius,receiver=result)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
