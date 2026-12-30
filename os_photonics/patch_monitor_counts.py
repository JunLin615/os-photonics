"""Fixed-design on/off pump monitor counts with a common unknown scale."""
from fractions import Fraction as Q
import json
from math import log
import sys

from .count_limits import _mean_interval
from .film_loads import _finite, _vector
from .patch_gain import patch_gain
from .patch_influence import _bounds


def prepare(*, gain_limits, source, kind, frames, alpha, simultaneous,
            unsaturated, linear_poisson, stable_background, common_scale):
    """Eliminate one unknown positive monitor scale from joint mean intervals."""
    if (not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured")
            or not _finite(alpha) or not 1e-12 <= alpha < 1
            or not isinstance(frames, list) or not frames):
        raise ValueError("need named fixed monitor family and a family risk")
    report = dict(source=source, kind=kind, alpha=alpha)
    flags = simultaneous, unsaturated, linear_poisson, stable_background, common_scale
    if not all(v is True for v in flags):
        return dict(report, status="unresolved", reason="monitor assumptions unavailable")
    if (len(frames) != len(gain_limits)
            or not all(isinstance(k, str) and k.strip() for k in gain_limits)
            or any(not _vector(v, 2) or not 0 < v[0] <= v[1] for v in gain_limits.values())):
        raise ValueError("provide one frame per group with positive ordered gain limits")
    threshold = log(4*len(frames)/alpha)
    channels, signals = {}, {}
    fields = {"gain_group", "count", "dark_count", "duration_ratio", "response"}
    for row in frames:
        if set(row) != fields:
            raise ValueError("expected on/off totals, duration ratio, response and gain group")
        key, scale, pair = row["gain_group"], row["duration_ratio"], row["response"]
        if (key not in gain_limits or key in channels
                or any(type(v) is not int or not 0 <= v <= 10**12
                       for v in (row["count"], row["dark_count"]))
                or not _finite(scale) or not 1e-9 <= scale <= 1e9
                or not _vector(pair, 2) or not 0 < pair[0] <= pair[1]):
            raise ValueError("expected unique groups, raw counts and positive exposure responses")
        low, high = map(Q, _mean_interval(row["count"], threshold))
        a, b = [Q(x)/Q(scale) for x in _mean_interval(row["dark_count"], threshold)]
        lo, hi = max(Q(0), low-b), high-a
        if hi <= 0:
            return dict(report, status="incompatible", reason="no positive net mean", group=key)
        signals[key] = lo/Q(pair[1]), hi/Q(pair[0])
        channels[key] = dict(on=_bounds(low, high), dark_on_scale=_bounds(a, b), net=_bounds(lo, hi),
                             scaled_gain=_bounds(*signals[key]),
                             exact_scaled_gain=list(map(str, signals[key])))
    # Each channel gives [a_i/g_i, b_i/g_i] for a common positive
    # scale. These intervals intersect iff they intersect pairwise.
    report["channels"] = channels
    ratios = []
    pairs = list(signals.items())
    for index, (i, (a, b)) in enumerate(pairs):
        for j, (c, d) in pairs[:index]:
            lo = max(a/d, Q(gain_limits[i][0])/Q(gain_limits[j][1]))
            hi = Q(gain_limits[i][1])/Q(gain_limits[j][0])
            if c:
                hi = min(hi, b/c)
            if hi < lo:
                return dict(report, status="incompatible", reason="gain ratio outside prior",
                            groups=[i, j])
            ratios.append(dict(numerator=i, denominator=j, interval=_bounds(lo, hi),
                               exact_interval=[str(lo), str(hi)]))
    return dict(report, status="prepared", ratios=ratios)


def solve(*, sensitivity, observations, forecast, gain_limits, monitor):
    """Transfer one simultaneous count family to a grouped OPD forecast."""
    prepared = prepare(gain_limits=gain_limits, **monitor)
    if prepared["status"] != "prepared":
        return dict(status=prepared["status"], monitor=prepared)
    ratios = [dict(r, interval=list(map(Q, r["exact_interval"]))) for r in prepared["ratios"]]
    result = patch_gain(sensitivity=sensitivity, observations=observations, forecast=forecast,
                        gain_limits=gain_limits, ratios=ratios)
    if result["status"] == "computed":
        for witness in result["witnesses"]:
            bounds = [[Q(v)/Q(witness["gains"][k]) for v in channel["exact_scaled_gain"]]
                      for k, channel in prepared["channels"].items()]
            low = max(pair[0] for pair in bounds)
            high = min(pair[1] for pair in bounds)
            if low > high or high <= 0:
                raise ArithmeticError("missing common monitor scale")
            witness["monitor_scale"] = str((low+high)/2)
    return dict(status=result["status"], monitor=prepared, prediction=result)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
