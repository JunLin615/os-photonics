"""Uniform error floor for distinguishing two ideal step lifetimes."""
from math import exp, isfinite, log1p


def contrast(*, tau_s, alternative_s, amplitude_K):
    """Return the best alternative's offset change for y=A+B exp(-t/tau), B=amplitude_K."""
    if not all(type(x) in (float, int) and isfinite(x)
               for x in (tau_s, alternative_s, amplitude_K)) or min(tau_s, alternative_s) <= 0:
        raise ValueError("need finite amplitude and positive lifetimes")
    slow, fast = max(tau_s, alternative_s), min(tau_s, alternative_s)
    excess = (slow-fast)/fast
    if not isfinite(excess):
        raise ArithmeticError("unresolved lifetime ratio")
    if excess == 0:
        return dict(offset_K=0., peak_s=None, shared_halfwidth_K=0.)
    t = log1p(excess)/excess
    peak = slow*t
    gap = exp(-t)*(excess/(1+excess))
    offset = amplitude_K*gap/2 if tau_s > alternative_s else -amplitude_K*gap/2
    if not peak or (amplitude_K and not offset/2):
        raise ArithmeticError("unresolved response scale")
    return dict(offset_K=offset, peak_s=peak, shared_halfwidth_K=abs(offset)/2)
