"""Exact two-color ambiguity with independent unknown exposure scales."""
from fractions import Fraction as F


def alternative(*, plus_shares, mode_amplitude, sign, baseline_limit, half_width,
                sample_radius=None, reference_radius=None, ratio_radius=None):
    """Minimize equal-power contrast at fixed net means and balanced reference truth.

    Nominal baseline is one and the shared mode is at an endpoint.
    The two sample shares are constant over their respective ramps.
    """
    p, q = map(F, plus_shares)
    a, limit, h = map(F, (mode_amplitude, baseline_limit, half_width))
    if (not 0 < p < 1 or not 0 < q < 1 or sign not in (-1, 1)
            or not 0 <= a < 1 or limit < 1 or not 0 <= h < F(1, 2)):
        raise ValueError("invalid shares, mode, baseline limit or reference half-width")
    gains = (1+sign*a, 1-sign*a)

    def scale_cap(share, radius):
        if radius is None:
            return None
        r = F(radius)
        if not 0 <= r < 1:
            raise ValueError("invalid exposure scale radius")
        return share/(share-r) if r < share else None

    def ratio_cap(share):
        if ratio_radius is None:
            return None
        r = F(ratio_radius)
        if not 0 <= r < 1:
            raise ValueError("invalid reference-to-sample scale radius")
        distance = abs(share-F(1, 2))
        # u=1-G/G' >= 0. Ratio displacement is (share-1/2)*u/(1-share*u).
        denominator = distance-r*(1-share)
        return (distance+r*share)/denominator if denominator > 0 else None

    # For gain G' the required scale is 1-p+pG/G'. The lower
    # scale endpoint bounds G' above. Maximizing both gains never
    # needs to decrease either below its nominal value.
    caps = []
    for share, gain in zip((p, q), gains):
        factors = [(1+2*h)/(1-2*h), scale_cap(share, sample_radius),
                   scale_cap(F(1, 2), reference_radius), ratio_cap(share)]
        caps.append(gain*min(v for v in factors if v is not None))
    best = [min(caps[i], caps[1-i]+2*a) for i in (0, 1)]
    base = sum(best)/2
    if base > limit:
        raise ValueError("componentwise optimum exceeds baseline limit")
    mode = (best[0]-best[1])/(2*a) if a else F(0)

    def match(share, gain, adjusted):
        scale = 1-share+share*gain/adjusted
        return dict(gain=adjusted, plus=1-(1-share)/scale, scale=scale)

    samples = [match(v, g, u) for v, g, u in zip((p, q), gains, best)]
    references = [match(F(1, 2), g, u) for g, u in zip(gains, best)]
    return dict(baseline=base, mode=int(mode) if mode.denominator == 1 else mode, samples=samples, references=references,
                minimum_contrast=sum(row["plus"] for row in samples)-1)


def zero_bracket(*, upper, tolerance, **case):
    """Bracket the first nonpositive contrast as reference uncertainty grows."""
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
