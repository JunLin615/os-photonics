"""Exact linear optimization over a Lipschitz wavelength calibration."""
from fractions import Fraction as F


def maximize_bias(points, coefficients, bias_range, slope):
    """Return the support value and one maximizing bias in increasing t order.

    Inputs are rational values or strings, points strictly increasing. Each
    prefix optimum as a function of its last bias is concave piecewise linear.
    Moving to the next point takes a sliding maximum. This shifts positive
    slopes left and negative slopes right, inserting a flat top. Adding the
    next observation shifts all slopes vertically. O(n²) time, O(n) space.
    """
    t = list(map(F, points))
    costs = list(map(F, coefficients))
    lo, hi = map(F, bias_range)
    rate = F(slope)
    if not (len(t) == len(costs) > 0 and -1 <= t[0] and t[-1] <= 1
            and all(x < y for x, y in zip(t, t[1:]))
            and -1 <= 3*lo <= 3*hi <= 1 and rate >= 0):
        raise ValueError("need increasing normalized wavelengths, one cost per point and valid bias bounds")
    steps = [rate*(y-x) for x, y in zip(t, t[1:])]
    # Segments store (left endpoint, slope), with the last ending at hi.
    pieces = [(lo, costs[0])]
    peaks = []
    for i, cost in enumerate(costs):
        if i:
            step = steps[i-1]
            peak = peaks[-1]
            updated = []
            for j, (x, m) in enumerate(pieces):
                end = pieces[j+1][0] if j+1 < len(pieces) else hi
                if x < peak and end > lo+step:
                    updated.append((max(lo, x-step), m+cost))
            if step:
                updated.append((max(lo, peak-step), cost))
            for x, m in pieces:
                if x >= peak and x+step < hi:
                    updated.append((x+step, m+cost))
            pieces = updated
        peaks.append(next((x for x, m in pieces if m <= 0), hi))

    # Any interval-constrained concave maximum can use the clipped peak.
    path = [peaks[-1]]
    for peak, step in reversed(list(zip(peaks, steps))):
        path.append(min(path[-1]+step, max(path[-1]-step, peak)))
    path.reverse()
    return sum(c*b for c, b in zip(costs, path)), tuple(path)
