"""Test one common gain, initial rise and dark across non-reset detector gates."""
from fractions import Fraction as F
from math import exp, isfinite


def compatible(*, lower_K, upper_K, elapsed_s, tau_s, readings_K, errors_K,
               gain, initial_K):
    """Necessary condition given zero-initial-state envelopes and fixed elapsed seconds."""
    def number(x):
        if not isfinite(x):
            raise ValueError("expected finite inputs")
        return F(str(x))

    g, h = map(number, gain)
    c, d = map(number, initial_K)
    u, v = tau_s
    if not (0 < g <= h and 0 <= c <= d and 0 < u <= v < float("inf")
            and len(readings_K) == len(errors_K) == len(lower_K) == len(upper_K)
            == len(elapsed_s) > 0):
        raise ValueError("invalid gain, initial state, lifetime or gate count")
    rows = []
    for t, y, err, lo, hi in zip(elapsed_s, readings_K, errors_K, lower_K, upper_K):
        y, err, lo, hi = map(number, (y, err, lo, hi))
        if not (0 <= t < float("inf") and err >= 0 and lo <= hi):
            raise ValueError("invalid gate or response bounds")
        rows.append((y-err, y+err, lo, hi, number(exp(-t/u)), number(exp(-t/v))))
    # Coordinates are gain and gain times initial rise. Intersect all
    # lower dark bounds with every upper one by clipping a trapezoid.
    polygon = [(g,g*c), (h,h*c), (h,h*d), (g,g*d)]
    for low, _, _, big, _, slow in rows:
        for _, high, small, _, fast, _ in rows:
            def slack(p):
                return high-low+(big-small)*p[0]+(slow-fast)*p[1]
            points = []
            a = polygon[-1]
            sa = slack(a)
            for b in polygon:
                sb = slack(b)
                if (sa < 0 < sb) or (sb < 0 < sa):
                    points.append(tuple(x+sa*(z-x)/(sa-sb) for x,z in zip(a,b)))
                if sb >= 0:
                    points.append(b)
                a, sa = b, sb
            if not points:
                return False
            polygon = points
    return True
