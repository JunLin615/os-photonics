"""Power centroid bounds from a complementary spectral splitter and two darks."""
import json
from math import isfinite, log
import sys
from .count_limits import _mean_interval


def infer(*, source, kind, center_nm, half_nm, counts, dark_counts, dark_duration_ratio,
          red_gain, efficiency_error, split_error, alpha, stable_dark, stationary,
          linear_poisson, unsaturated, power_response):
    """Red first. Bound the centroid of power per vacuum wavelength."""
    scalars = (center_nm, half_nm, dark_duration_ratio, efficiency_error, split_error, alpha,
               *red_gain)
    if (not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured")
            or len(counts) != 2 or len(dark_counts) != 2 or len(red_gain) != 2
            or any(type(v) not in (float, int) or not isfinite(v) for v in scalars)
            or any(type(n) is not int or not 0 <= n <= 10**12 for n in (*counts, *dark_counts))
            or not 0 < half_nm < center_nm or not 1e-12 <= alpha < 1
            or not 1e-9 <= dark_duration_ratio <= 1e9 or not 0 <= efficiency_error < 1
            or not 0 <= split_error <= 1 or not 1e-9 <= red_gain[0] <= red_gain[1] <= 1e9
            or not all(v is True for v in (stable_dark, stationary, linear_poisson,
                                            unsaturated, power_response))):
        raise ValueError("require valid red/blue counts, support, calibration and exposure assumptions")
    # Two tails each for two signal and two dark means.
    threshold = log(8/alpha)
    result = dict(source=source, kind=kind, alpha=alpha, net=[])
    for n, d in zip(counts, dark_counts):
        a, b = _mean_interval(n, threshold)
        c, e = _mean_interval(d, threshold)
        low = max(0., a-e/dark_duration_ratio)
        high = b-c/dark_duration_ratio
        if high < low:
            return dict(result, status="incompatible")
        result["net"].append([low, high])
    (r, R), (b, B) = result["net"]
    g, h = red_gain
    # Bound red and blue contributions separately after removing the
    # unknown efficiency. Taking the ratio cancels the common power.
    u, v = 1-efficiency_error, 1+efficiency_error
    lo = r*u/(r*u+B*h*v) if r else 0.
    hi = R*v/(R*v+b*g*u) if b else 1.
    x = [max(-1., 2*(lo-split_error)-1), min(1., 2*(hi+split_error)-1)]
    offsets = [t*half_nm for t in x]
    return dict(result, status="outer_bound", normalized=x, offset_nm=offsets,
                centroid_nm=[center_nm+y for y in offsets], half_bound_nm=max(map(abs, offsets)))


if __name__ == "__main__":
    json.dump(infer(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
