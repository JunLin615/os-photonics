"""Exact two-color ambiguity with independent unknown exposure scales."""
from fractions import Fraction as F


def alternative(*, plus_shares, mode_amplitude, sign, baseline_limit, half_width):
    """Minimize equal-power contrast at fixed net means and balanced reference truth.

    Nominal baseline is one and the shared mode is at an endpoint.
    The two sample shares are constant over their respective ramps.
    """
    p, q = map(F, plus_shares)
    a, limit, h = map(F, (mode_amplitude, baseline_limit, half_width))
    if (not 0 < p < 1 or not 0 < q < 1 or sign not in (-1, 1)
            or not 0 <= a < 1 or limit < 1 or not 0 <= h < F(1, 2)):
        raise ValueError("invalid shares, mode, baseline limit or reference half-width")
    # Reference odds limit the smaller gain to (1-a)*(1+2h)/(1-2h).
    # The larger gain cannot exceed that ceiling plus 2a. For the
    # baseline-limited case equal shifts need not be optimal, so only
    # accept widths where this joint maximizer is feasible.
    shift = (1-a)*4*h/(1-2*h)
    if 1+shift > limit:
        raise ValueError("reference-limited formula exceeds baseline limit")
    gains = (1+sign*a, 1-sign*a)

    def match(share, gain):
        adjusted = gain+shift
        # Keep both port means, including the absolute minus-port mean.
        scale = 1-share+share*gain/adjusted
        return dict(gain=adjusted, plus=1-(1-share)/scale, scale=scale)

    samples = [match(v, g) for v, g in zip((p, q), gains)]
    references = [match(F(1, 2), g) for g in gains]
    return dict(baseline=1+shift, mode=sign, samples=samples, references=references,
                minimum_contrast=sum(row["plus"] for row in samples)-1)


def zero_bracket(*, upper, tolerance, **case):
    """Bracket the first nonpositive contrast within the reference-limited regime."""
    lo, hi, tol = F(0), F(upper), F(tolerance)

    def minimum(h):
        return alternative(**case, half_width=h)["minimum_contrast"]

    if not tol > 0 or minimum(lo) <= 0 or minimum(hi) > 0:
        raise ValueError("expected a positive-to-nonpositive bracket and positive tolerance")
    while hi-lo > tol:
        mid = (lo+hi)/2
        if minimum(mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo, hi
