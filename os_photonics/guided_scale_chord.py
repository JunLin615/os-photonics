"""Endpoint comparison retaining a shared conductivity scale in the heat tails."""
from fractions import Fraction
from .guided_ramp_arb import _depth_floor, _drifting, _lower
from .guided_scale_band import _settings
from .guided_tail_modes import tail


def _point(dc, factors, transients):
    """Minimum endpoint quotient, valid for a concave scaled lower bound."""
    return ((dc-transients[0])/factors[0]).min((dc-transients[1])/factors[1]).lower()


def chord_band(max_ratio, *, radius_ppm, drift_mW=5, segments=256, steps=96):
    """Independent common material scales, with a time-varying three-term drift box."""
    from flint import arb
    delta, floor = _settings(max_ratio, radius_ppm, False, drift_mW, segments, steps)
    radius = arb(radius_ppm)/10**6
    factors = [1-radius, 1+radius]
    periods = [x/(1+radius)*arb('.0004')/(arb(max_ratio)*arb(1000).sqrt()) for x in factors]
    arc = arb(5)/8
    lags = [t*arc/steps for t in periods]
    end = (arb.pi()/4).cos()
    cosines = [(arb.pi()*(2*j*arc/steps-1)).cos().min(end) for j in range(steps)]
    powers = [floor]+[_drifting(c, delta, "box") for c in cosines]
    base = arb(110)
    rf = arb('101e-9')/(arb('1.5')*arb('1e-8'))
    weights = [base+rf*(2*j+1)/(2*segments) for j in range(segments)]
    tails = [[tail(lag*j) for j in range(1, steps+1)] for lag in lags]
    previous = [arb(0)]*segments
    increments = []
    rises = [arb(0)]*segments
    front = arb(0)
    for j, power in enumerate(powers):
        source = _lower(rises[0], segments, refine=True, coupled=True, local=rises)
        current = [a.max((power*b/segments).lower()).lower() for a, b in zip(previous, source)]
        if not all(a >= b for a, b in zip(current, previous)):
            raise ArithmeticError("uncertain increment")
        step = sum((a-b)*r for a, b, r in zip(current, previous, weights))
        increments.append(step.upper())
        previous = current
        # The first increment has one extra cycle of age. The others
        # are one to j phase intervals old in reverse order.
        transients = []
        for period, lag, kernel in zip(periods, lags, tails):
            warm = increments[0]*tail(period+j*lag)
            rest = sum(q*k for q, k in zip(reversed(increments[1:]), kernel))
            transients.append((warm+rest).upper())
        dc = sum(a*r for a, r in zip(current, weights))
        front = front.max(_point(dc, factors, transients)).lower()
        if not front.is_finite():
            raise ArithmeticError("nonfinite front")
        if front > arb('20.00001'):
            break
        # Same source on both sides. Retain a common depth profile
        # before computing the next absorption lower bounds.
        static = _depth_floor(current, arb(0), base, rf)
        rises = [old.max(_point(d, factors, transients)).min(20).lower()
                 for old, d in zip(rises, static)]
    excluded = front > arb('20.00001')
    return dict(status="exit" if excluded else "unresolved", max_ratio=max_ratio,
                radius_ppm=radius_ppm, drift_mW=drift_mW, segments=segments, steps=steps,
                limit_cycles=str(1+Fraction(5*j, 8*steps)) if excluded else None,
                limit_s=None, comparison_rise_K=str(front))
