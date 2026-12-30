"""Complex readout disks with shuttered Poisson backgrounds and bounded gain."""
from math import hypot, isfinite, log, ulp
from .count_limits import _mean_interval


def infer(*, counts, photons, dark_counts, dark_duration_ratio, efficiency_error,
          stable_dark, alpha, dark_change_counts=None):
    """Signal means are nominal photons times (1 ± coordinate) times gain, plus dark."""
    drift = 0.
    if stable_dark is False and type(dark_change_counts) in (int, float) and 0 <= dark_change_counts <= 1e15:
        drift = dark_change_counts
    elif stable_dark is not True or dark_change_counts is not None:
        raise ValueError("declare stable dark or bound the mean change per light exposure")
    if (not counts or len(counts) != len(dark_counts)
            or not all(type(x) in (int, float) and isfinite(x)
                       for x in (photons, dark_duration_ratio, efficiency_error, alpha))
            or not 1e-9 <= photons <= 1e15 or not 1e-9 <= dark_duration_ratio <= 1e9
            or not 0 <= efficiency_error < 1 or not 1e-15 <= alpha < 1):
        raise ValueError("require shuttered backgrounds and calibrated photon scales")
    threshold = log(16*len(counts)/alpha)
    centers, errors = [], []
    for light, dark in zip(counts, dark_counts):
        if (len(light) != 4 or len(dark) != 4 or
                not all(type(x) is int and 0 <= x <= 10**15 for x in (*light, *dark))):
            raise ValueError("require four integer light and dark counts per line")
        arms = []
        for n, d in zip(light, dark):
            lo, hi = _mean_interval(n, threshold)
            a, b = _mean_interval(d, threshold)
            low = max(0., lo-b/dark_duration_ratio-drift)/(photons*(1+efficiency_error))
            high = (hi-max(0., a/dark_duration_ratio-drift))/(photons*(1-efficiency_error))
            if high < low:
                return dict(status="incompatible")
            arms.append((low, high))
        center, radius = [], []
        for i in (0, 2):
            (a, b), (c, d) = arms[i:i+2]
            # Each channel alone bounds the same normalized coordinate.
            lower, upper = max(-1., a-1, 1-d), min(1., b-1, 1-c)
            if lower > upper:
                return dict(status="incompatible")
            center.append((lower+upper)/2)
            radius.append((upper-lower)/2)
        centers.append(complex(center[0], -center[1]))
        errors.append(hypot(*radius)+32*ulp(1.))
    return dict(status="outer_bound", centers=centers, errors=errors)
