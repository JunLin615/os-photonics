"""Construct latent means for an equal-dose set of calibrated complementary monitors."""
from fractions import Fraction
from math import log
from .count_limits import _mean_interval
from .spectral_centroid import infer


def _intersect(*intervals):
    return max(a for a, b in intervals), min(b for a, b in intervals)


def _choose(interval):
    a, b = interval
    if a > b:
        raise ArithmeticError("empty latent interval")
    return (a+b)/2


def _box(channel, alpha, fraction):
    # Use the same count limits and physical declarations as the monitor.
    infer(**channel, center_nm=2, half_nm=1, source="fixed candidate",
          kind="synthetic", alpha=alpha)
    threshold = log(8/alpha)
    duration = Fraction(channel["dark_duration_ratio"])
    error = Fraction(channel["efficiency_error"])
    split = Fraction(channel["split_error"])
    arm = []
    for n, d, gain in zip(channel["counts"], channel["dark_counts"],
                          (channel["red_gain"], (1, 1))):
        light = tuple(map(Fraction, _mean_interval(n, threshold)))
        dark = tuple(map(Fraction, _mean_interval(d, threshold)))
        g, h = map(Fraction, gain)
        a = max(0, light[0]-dark[1]/duration)/(h*(1+error))
        b = (light[1]-dark[0]/duration)/(g*(1-error))
        if b < a:
            return None
        arm.append((light, dark, g, h, a, b))
    l, u = max(0, fraction-split), min(1, fraction+split)
    a, b = arm[0][-2:]
    c, d = arm[1][-2:]
    # Actual red fraction lies in [l,u], [a/N,b/N] and [1-d/N,1-c/N].
    # Intersect all pairwise restrictions on N, including zero fractions.
    if (u == 0 and a > 0) or (l == 1 and c > 0):
        return None
    lower = max(a+c, a/u if u else 0, c/(1-l) if l < 1 else 0)
    upper = min(b+d, b/l if l else b+d, d/(1-u) if u < 1 else b+d)

    def construct(nominal):
        red = _choose(_intersect((l, u), (a/nominal, b/nominal),
                                 (1-d/nominal, 1-c/nominal)))
        rows = []
        for part, (light, dark, g, h, _, _) in zip((red, 1-red), arm):
            rate = nominal*part
            net = _choose(_intersect((light[0]-dark[1]/duration, light[1]-dark[0]/duration),
                                     (rate*g*(1-error), rate*h*(1+error))))
            gain = _choose(_intersect((g, h), (net/(rate*(1+error)), net/(rate*(1-error))))) if rate else g
            efficiency = net/(rate*gain) if rate else Fraction(1)
            blank = _choose(_intersect(dark, ((light[0]-net)*duration, (light[1]-net)*duration)))
            expected = nominal*part*gain*efficiency+blank/duration
            if not (light[0] <= expected <= light[1] and dark[0] <= blank <= dark[1]
                    and g <= gain <= h and abs(efficiency-1) <= error and abs(red-fraction) <= split):
                raise ArithmeticError("failed latent mean check")
            rows.append(dict(gain=str(gain), efficiency=str(efficiency),
                             light_mean=str(expected), dark_mean=str(blank)))
        return dict(red_fraction=str(red), split_shift=str(red-fraction), arms=rows)

    return (lower, upper), construct


def fit(*, channels, red_fractions, alpha, nominal_range=None):
    """Return exact rational witnesses relative to binary64 confidence endpoints."""
    if (not channels or len(channels) != len(red_fractions) or type(alpha) not in (float, int)
            or not len(channels)*1e-12 <= alpha < 1):
        raise ValueError("require paired monitor observations and a valid risk budget")
    fractions = list(map(Fraction, red_fractions))
    if not all(0 <= x <= 1 for x in fractions):
        raise ValueError("require power fractions in [0,1]")
    intervals = []
    if nominal_range is not None:
        lo, hi = map(Fraction, nominal_range)
        if not 0 < lo <= hi:
            raise ValueError("require positive ordered nominal count limits")
        intervals.append((lo, hi))
    models = [_box(c, alpha/len(channels), f) for c, f in zip(channels, fractions)]
    if any(x is None for x in models):
        return dict(status="incompatible")
    interval = _intersect(*intervals, *(x[0] for x in models))
    if interval[0] > interval[1] or interval[1] <= 0:
        return dict(status="incompatible")
    value = _choose(interval)
    return dict(status="compatible", nominal=str(value), closure=list(map(str, interval)),
                channels=[model(value) for _, model in models])


def shared(*, channels, red_pairs, alpha, nominal_counts):
    """Check two fixed spectra with the very same per-channel nuisance values."""
    n = Fraction(nominal_counts)
    if (not channels or len(channels) != len(red_pairs) or n <= 0
            or type(alpha) not in (int, float) or not len(channels)*1e-12 <= alpha < 1):
        raise ValueError("require positive nominal counts, channel pairs and valid risk")
    risk = alpha/len(channels)
    threshold = log(8/risk)
    result = []
    for channel, pair in zip(channels, red_pairs):
        if len(pair) != 2 or not all(0 <= Fraction(x) <= 1 for x in pair):
            raise ValueError("require two feasible fractions per monitor")
        infer(**channel, center_nm=2, half_nm=1, source="paired spectra", kind="synthetic", alpha=risk)
        duration = Fraction(channel["dark_duration_ratio"])
        e, split = (Fraction(channel[k]) for k in ("efficiency_error", "split_error"))
        red = list(map(Fraction, pair))
        shifts, arms = [(-split, split)], []
        for j, (count, blank, gain) in enumerate(zip(channel["counts"], channel["dark_counts"],
                                                     (channel["red_gain"], (1, 1)))):
            parts = [1-x if j else x for x in red]
            lo, hi = min(parts), max(parts)
            a, b = map(Fraction, _mean_interval(count, threshold))
            c, d = map(Fraction, _mean_interval(blank, threshold))
            g, h = map(Fraction, gain)
            low, high = n*g*(1-e), n*h*(1+e)
            # Both light means must fit with one common background.
            if hi > lo:
                high = min(high, (b-a)/(hi-lo))
            left, right = max(Fraction(0), a-d/duration), b-c/duration
            if low > high or right < 0:
                return dict(status="incompatible")
            shift = (left/high-lo, min(Fraction(1), right/low)-hi)
            shifts.append((-shift[1], -shift[0]) if j else shift)
            arms.append((parts, a, b, c, d, low, high, left, right, g, h))
        interval = _intersect(*shifts)
        if interval[0] > interval[1]:
            return dict(status="incompatible")
        delta = _choose(interval)
        witnesses = []
        for j, (parts, a, b, c, d, low, high, left, right, g, h) in enumerate(arms):
            actual = [x+(-delta if j else delta) for x in parts]
            lo, hi = min(actual), max(actual)
            scale = _choose((max(low, left/lo) if lo else low,
                             min(high, right/hi) if hi else high))
            gain = _choose(_intersect((g, h), (scale/(n*(1+e)), scale/(n*(1-e)))))
            efficiency = scale/(n*gain)
            blank = _choose(_intersect((c, d), ((a-scale*lo)*duration, (b-scale*hi)*duration)))
            light = [n*x*gain*efficiency+blank/duration for x in actual]
            if not (0 <= lo <= hi <= 1 and abs(delta) <= split and g <= gain <= h
                    and abs(efficiency-1) <= e and c <= blank <= d and all(a <= x <= b for x in light)):
                raise ArithmeticError("paired witness verification failed")
            witnesses.append(dict(gain=str(gain), efficiency=str(efficiency), dark_mean=str(blank),
                                  light_means=list(map(str, light))))
        result.append(dict(split_shift=str(delta), arms=witnesses))
    return dict(status="compatible", nominal=str(n), channels=result)
