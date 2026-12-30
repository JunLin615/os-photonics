"""Conditional two-port uncertainty for a preselected linear statistic."""
from math import fsum, isfinite, log, sqrt
from numbers import Integral


def allocate(*, weights, total):
    """Reserve one count per channel then apportion by absolute sensitivity."""
    w = [abs(float(x)) for x in weights]
    scale = fsum(w)
    if not 0 < scale < float("inf") or type(total) is not int or not len(w) <= total <= 10**15:
        raise ValueError("need finite nonzero sensitivity and adequate integer total")
    quotas = [(x/scale)*(total-len(w)) for x in w]
    numbers = [1+int(q) for q in quotas]
    left = total-sum(numbers)
    if not 0 <= left <= len(w):
        raise ArithmeticError("unresolved count apportionment")
    for i in sorted(range(len(w)), key=lambda j: int(quotas[j])-quotas[j])[:left]:
        numbers[i] += 1
    return numbers


def interval(*, weights, counts, risk, bias_modes, remainder):
    """One independent conditional binomial per [plus, minus] count pair.

    Each bias mode is an additive contrast vector times a separate
    unknown scalar in [-1,1]. Remainder bounds the unobserved integral.
    """
    w = list(map(float, weights))
    if (not w or not all(map(isfinite, w)) or len(counts) != len(w)
            or not 1e-15 <= risk < 1 or not 0 <= remainder < float("inf")):
        raise ValueError("invalid weights, count dimension, risk or remainder")
    bias = []
    for mode in bias_modes:
        if len(mode) != len(w) or not all(map(isfinite, mode)):
            raise ValueError("invalid bias mode")
        bias.append(abs(fsum(a*float(b) for a, b in zip(w, mode))))
    terms, variance, missing = [], [], False
    for a, (x, y) in zip(w, counts):
        if any(isinstance(t, bool) or not isinstance(t, Integral) or t < 0 for t in (x, y)):
            raise ValueError("expected nonnegative integer counts")
        x, y = int(x), int(y)
        if x+y:
            terms.append(a*((x-y)/(x+y)))
            variance.append(a*a/(x+y))
        elif a:
            missing = True
    if missing:
        return dict(status="unresolved", bounds=None)
    center = fsum(terms)
    noise = sqrt(2*log(2/risk)*fsum(variance))
    drift = fsum(bias)
    radius = noise+drift+float(remainder)
    if not isfinite(abs(center)+radius):
        raise ArithmeticError("unresolved statistic")
    return dict(status="outer", bounds=[center-radius, center+radius], center=center,
                noise=noise, drift=drift, remainder=float(remainder))
