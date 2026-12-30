"""All-time difference of two first-order detectors on a common cooling signal."""
from math import exp, fsum, isfinite, log, log1p


def bound(*, rates_per_s, amplitudes_K, tail_K, initial_K, gain, tau_s):
    """Common initial rise and gain. Tail bounds the same omitted input for all time."""
    a,b = sorted(tau_s)
    if (not 0 < a <= b < float("inf") or not 0 < gain < float("inf")
            or not 0 <= tail_K < float("inf") or not isfinite(initial_K)
            or len(rates_per_s)!=len(amplitudes_K)
            or not all(isfinite(x) and x>=0 for x in rates_per_s)
            or not all(isfinite(x) for x in amplitudes_K)):
        raise ValueError("invalid detector or thermal modes")
    if a == b:
        return dict(peak=0.,difference_K=0.,half_width_K=0.)
    # Max of exp(-t/b)-exp(-t/a), with integral b-a.
    delta = b-a
    exponent = log1p(delta/a) if delta <= a else log(b)-log(a)
    peak = exp(-exponent*(a/delta))*(delta/b)
    first = peak*abs(fsum(amplitudes_K)-initial_K)
    modes = fsum(abs(x)*min(peak,delta*r) for x,r in zip(amplitudes_K,rates_per_s))
    # Impulse response difference has L1 norm twice the step peak.
    difference = gain*(first+modes+2*peak*tail_K)
    if not isfinite(difference):
        raise ArithmeticError("unresolved uniform comparison")
    return dict(peak=peak,difference_K=difference,half_width_K=difference/2)


def interpolate(*, rates_per_s, amplitudes_K, tail_K, initial_K, gain, tau_s,
                horizon_s, panels, padding_K):
    """Upper-bound later times by decay and earlier times by interpolation."""
    import numpy as np
    from .cooling_points import reset_weight
    coarse = bound(rates_per_s=rates_per_s, amplitudes_K=amplitudes_K, tail_K=tail_K,
                   initial_K=initial_K, gain=gain, tau_s=tau_s)
    if not 0 < horizon_s < float("inf") or type(panels) is not int or panels < 1 or not (
            0 <= padding_K < float("inf")):
        raise ValueError("invalid horizon, panel count or numerical pad")
    rates = np.asarray(rates_per_s,float)
    amp = np.asarray(amplitudes_K,float)
    if amp.ndim != 1 or rates.shape != amp.shape:
        raise ValueError("need one-dimensional modal vectors")
    # Very small modes can be charged entirely to the common tail.
    keep = abs(amp)>padding_K/max(len(amp),1)
    tail = tail_K+abs(amp[~keep]).sum()
    rates, amp = rates[keep], amp[keep]
    times = np.linspace(0.,horizon_s,panels+1)
    size = max(abs(initial_K),abs(amp).sum())
    derivative = abs(amp)@rates
    late = abs(amp)@np.exp(-rates*horizon_s/2)
    curvature = decay = 0.
    curves = []
    for tau in tau_s:
        curvature += derivative/tau+2*size/tau**2
        decay += size*exp(-horizon_s/(2*tau))+late
        values = np.exp(-times/tau)*initial_K
        for i in range(1,len(times),128):
            t = times[i:i+128,None]
            span = t/tau
            weights = reset_weight(t*rates,span)*(-np.expm1(-span))
            values[i:i+128] += weights@amp
        curves.append(values)
    sampled = max(abs(curves[0]-curves[1]))
    error = curvature*(horizon_s/panels)**2/8
    pad = 2*coarse["peak"]*tail
    scale = gain/2
    result = dict(sample_K=sampled*scale, interpolation_K=error*scale,
                  later_K=decay*scale, omitted_K=pad*scale,
                  half_width_K=(max(sampled+error,decay)+pad)*scale+padding_K)
    if not all(isfinite(x) for x in result.values()):
        raise ArithmeticError("unresolved grid or response")
    return {k: float(v) for k,v in result.items()}
