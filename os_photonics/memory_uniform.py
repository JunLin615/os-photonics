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
