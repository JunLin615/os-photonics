"""Calibrate a common step timebase with independently bounded reference lifetimes."""
from math import inf, isfinite
from .step_decay import solve as decay, _number


def _nominal(sample):
    if sample.get("clock_radius") is not None:
        raise ValueError("use nominal intervals without a separate clock radius")
    row = decay(readings_K=sample["readings_K"], errors_K=sample["errors_K"],
                interval_s=sample["interval_s"])
    if row["status"] != "compatible":
        return None
    lo, hi = row["nominal_s"]
    return lo, inf if hi is None else hi


def _scale(x, y, divide=False):
    result = x/y if divide else x*y
    if (x > 0 and 0 < y < inf and x < inf) and not 0 < result < inf:
        raise ArithmeticError("unresolved timebase scale")
    return result


def solve(*, target, references):
    """Three readings per independent channel. Physical seconds per nominal second."""
    readings = _nominal(target)
    lower, upper = 0., inf
    incompatible = readings is None
    for ref in references:
        a, b = map(_number, ref["lifetime_s"])
        if not 0 < a <= b or not float(a) > 0 or not isfinite(float(b)):
            raise ValueError("need finite ordered positive reference lifetimes")
        interval = _nominal(ref)
        if interval is None:
            incompatible = True
            continue
        lo, hi = interval
        lower = max(lower, _scale(float(a), hi, True))
        if lo > 0:
            upper = min(upper, _scale(float(b), lo, True))
    if incompatible or lower > upper:
        return dict(status="incompatible")
    low, high = readings
    return dict(status="compatible", clock_scale=[lower, upper if upper < inf else None],
                lifetime_s=[_scale(low, lower),
                            _scale(high, upper) if high < inf and upper < inf else None])
