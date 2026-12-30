"""Exchange the two sampled beams across detectors to estimate their amplitude ratio."""
from math import exp, log, sqrt
import json
import sys

from .count_limits import _mean_interval
from .complex_gain import _real
from .slit_counts import infer


def _log_ratio(direct,swapped,dark,duration,first,second,off,alpha):
    """Confidence radius for the log ratio before optical throughput correction."""
    center = variance = largest = remainder = 0.
    for i in (0,1):
        dark_slope = [0.,0.]
        for frame,limits,sign in ((direct,first,2*i-1),(swapped,second,1-2*i)):
            net = frame[i]-dark[i]/duration
            lo = limits[i][0]-off[i][1]/duration
            hi = limits[i][1]-off[i][0]/duration
            if min(net,lo)<=0:
                return None
            center += sign*log(net)/4
            # Linearize at the unknown true means. Bound the gradient
            # throughout the simultaneous box, sharing the blocked count.
            slope = sorted((sign/(4*lo),sign/(4*hi)))
            dark_slope[0] -= slope[1]/duration
            dark_slope[1] -= slope[0]/duration
            largest = max(largest,1/(4*lo))
            variance += limits[i][1]/(4*lo)**2
            remainder += (max(net-lo,hi-net)/lo)**2/8
        b = max(map(abs,dark_slope))
        largest = max(largest,b)
        variance += off[i][1]*b*b
    t = log(4/alpha)
    stochastic = sqrt(2*t*variance)+largest*t/3
    return dict(center=center,stochastic=stochastic,remainder=remainder)


def ratio(*, source, alpha, direct, swapped, dark, dark_duration_ratio, power_response,
          simultaneous, common_beam_ratio, stable_detectors, unsaturated, poisson, independent_log=False):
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
    if type(independent_log) is not bool:
        raise ValueError("explicitly declare independence for log projection")
    threshold = log((24 if independent_log else 12)/alpha)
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
    if independent_log:
        stats = _log_ratio(direct,swapped,dark,dark_duration_ratio,first,second,off,alpha)
        if stats is not None:
            report["log_projection"] = stats
            radius = stats["stochastic"]+stats["remainder"]
            # The box already holds on the same joint coverage event.
            # Intersect in log space to avoid exponentiating a loose bound.
            a = max(log(low),stats["center"]-radius-log(hi)/2)
            b = min(log(high),stats["center"]+radius-log(lo)/2)
            if a>b:
                return dict(report,status="incompatible",reason="empty joint confidence set")
            low,high = exp(a),exp(b)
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
