"""Assign two gate records by one externally calibrated affine clock."""
from fractions import Fraction as F


def _rat(x):
    if type(x) not in (int, str, F):
        raise ValueError("use rational strings, fractions or integers")
    return F(x)


def clock_fit(observations, slope_range):
    """Return a feasible (slope, offset) or None for t = slope*u + offset.

    Each observation is (u, earliest_t, latest_t), both clocks in seconds.
    """
    lo, hi = map(_rat, slope_range)
    obs = [tuple(map(_rat, row)) for row in observations]
    if not 0 < lo <= hi or not obs or any(a > b for u, a, b in obs):
        raise ValueError("require a positive clock rate range and ordered times")
    # All lower bounds on offset must lie below all upper bounds.
    for u, a, _ in obs:
        for v, _, b in obs:
            if u > v:
                lo = max(lo, (a-b)/(u-v))
            elif u < v:
                hi = min(hi, (a-b)/(u-v))
            elif a > b:
                return None
    if lo > hi:
        return None
    return lo, max(a-lo*u for u, a, _ in obs)


def assignments(*, timestamps_s, centers_s, tolerance_s, anchors, slope_range):
    """List feasible record indices in physical gate order, with witnesses."""
    stamps = list(map(_rat, timestamps_s))
    centers = list(map(_rat, centers_s))
    radius = _rat(tolerance_s)
    anchors = list(anchors)
    if len(stamps) != 2 or len(centers) != 2 or centers[0] >= centers[1] or radius < 0 or not anchors:
        raise ValueError("require two ordered gates, two timestamps and external anchors")
    out = []
    for order in ((0, 1), (1, 0)):
        pairs = [(stamps[i], t-radius, t+radius) for i, t in zip(order, centers)]
        fit = clock_fit(anchors+pairs, slope_range)
        if fit is not None:
            out.append(dict(order=list(order), rate=str(fit[0]), offset_s=str(fit[1])))
    return out


def combine(*, records, weights, floor_N, calibration):
    """Average the force enclosures of the two raw-order gate results."""
    from flint import arb
    from .line_readback import render_force
    from .radial_enclosure import _real

    w = list(map(_rat, weights))
    floor = _real(floor_N)
    if len(records) != 2 or len(w) != 2 or min(w) <= 0 or not floor >= 0:
        raise ValueError("require two records, positive weights and a nonnegative force floor")
    options = assignments(**calibration)
    report = dict(assignments=options)
    if not options or any(r["status"] == "incompatible" for r in records):
        return dict(report, status="incompatible")
    if any("force_N" not in r for r in records):
        return dict(report, status="unresolved")
    if any(len(r["force_N"]) != 2 for r in records):
        raise ValueError("require two material responses")
    hull = []
    for k in range(2):
        values = [sum(arb(str(x/sum(w)))*arb(records[i]["force_N"][k])
                      for x, i in zip(w, opt["order"])) for opt in options]
        hull.append(values[0].union(values[-1]))
    text, signs = render_force(hull, floor)
    status = "unresolved" if 0 in signs else "same" if signs[0] == signs[1] else "opposite"
    return dict(report, status=status, signs=signs, force_N=text)
