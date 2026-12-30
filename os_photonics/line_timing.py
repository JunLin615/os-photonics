"""Average constant gate responses over a window with ordered boundary errors."""
from fractions import Fraction as F
from flint import arb


def boundaries(ranges_s, count, variable_window=False):
    if (len(ranges_s) != count+1 or count < 1 or any(len(b) != 2 for b in ranges_s)
            or any(type(x) not in (int, str) for b in ranges_s for x in b)
            or type(variable_window) is not bool):
        raise ValueError("require one more boundary than gates, with integer or rational-string limits")
    bounds = [(F(a), F(b)) for a, b in ranges_s]
    start, stop = bounds[0][0], bounds[-1][1]
    if start >= stop or any(a > b for a, b in bounds):
        raise ValueError("require ordered ranges and a possible positive window")
    if not variable_window and (start != bounds[0][1] or stop != bounds[-1][0]
                                or any(a < start or b > stop for a, b in bounds)):
        raise ValueError("require a fixed window containing the ranges")
    earliest = start
    for a, b in bounds:
        earliest = max(earliest, a)
        if earliest > b:
            raise ValueError("no ordered boundary assignment")
    return bounds


def time_box(values, ranges_s, variable_window=False):
    """Bound sum(v[i]*(t[i+1]-t[i])) / (stop-start), allowing empty gates."""
    bounds = boundaries(ranges_s, len(values), variable_window)
    knots = sorted(set(x for b in bounds for x in b))

    def extremum(upper):
        c = [F(str((v.upper() if upper else v.lower()).fmpq())) for v in values]
        choose = max if upper else min
        # Every vertex has each block of equal times pinned to a range endpoint.
        # For each possible start retain the best unnormalized integral up to
        # each knot. Normalize only at the final edge, with positive duration.
        optimum = None
        for start in knots:
            if not bounds[0][0] <= start <= bounds[0][1]:
                continue
            previous = {start: -c[0]*start}
            for j, (lo, hi) in enumerate(bounds[1:], 1):
                current, best = {}, None
                for t in knots:
                    if t in previous:
                        best = previous[t] if best is None else choose(best, previous[t])
                    if lo <= t <= hi and best is not None:
                        if j < len(c):
                            current[t] = best+(c[j-1]-c[j])*t
                        elif t > start:
                            average = (best+c[-1]*t)/(t-start)
                            optimum = average if optimum is None else choose(optimum, average)
                previous = current
        if optimum is None:
            raise ValueError("no positive window")
        return arb(str(optimum))

    return extremum(False).union(extremum(True))
