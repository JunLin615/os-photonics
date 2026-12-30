"""Average constant gate responses over a window with ordered boundary errors."""
from fractions import Fraction as F
from flint import arb


def boundaries(ranges_s, count):
    if (len(ranges_s) != count+1 or count < 1 or any(len(b) != 2 for b in ranges_s)
            or any(type(x) not in (int, str) for b in ranges_s for x in b)):
        raise ValueError("require one more boundary than gates, with integer or rational-string limits")
    bounds = [(F(a), F(b)) for a, b in ranges_s]
    start, stop = bounds[0][0], bounds[-1][0]
    if (start >= stop or start != bounds[0][1] or stop != bounds[-1][1]
            or any(not start <= a <= b <= stop for a, b in bounds)):
        raise ValueError("require a fixed positive window and ordered ranges inside it")
    earliest = start
    for a, b in bounds:
        earliest = max(earliest, a)
        if earliest > b:
            raise ValueError("no ordered boundary assignment")
    return bounds


def time_box(values, ranges_s):
    """Bound sum(v[i]*(t[i+1]-t[i])) / (stop-start), allowing empty gates."""
    bounds = boundaries(ranges_s, len(values))
    start, stop = bounds[0][0], bounds[-1][0]
    knots = sorted(set(x for b in bounds for x in b))

    def extremum(upper):
        c = [F(str((v.upper() if upper else v.lower()).fmpq())) for v in values]
        # Every vertex has each block of equal times pinned to a range endpoint.
        # Scan candidate times in order and carry forward the best prefix.
        previous = {start: c[-1]*stop-c[0]*start}
        for j, (lo, hi) in enumerate(bounds[1:-1], 1):
            current, best = {}, None
            for t in knots:
                if t in previous:
                    best = previous[t] if best is None else (max if upper else min)(best, previous[t])
                if lo <= t <= hi and best is not None:
                    current[t] = best+(c[j-1]-c[j])*t
            previous = current
        optimum = (max if upper else min)(previous.values())
        return arb(str(optimum/(stop-start)))

    return extremum(False).union(extremum(True))
