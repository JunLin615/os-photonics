"""Exact minimum mean distance between two calibrated complementary count models."""
from fractions import Fraction as F


def compare(*, red_pair, nominal_counts, split_error, relative_error,
            dark_means, dark_change):
    """Minimize the maximum absolute arm difference in expected light counts.

    Dark means are shutter expectations scaled to one light exposure.
    They agree between alternatives, but each light exposure may have
    independent nonnegative background within dark_change of its baseline.
    Both efficiencies and the red gain can vary independently by relative_error.
    Split shifts are complementary within each candidate and independent across them.
    """
    p, q = map(F, red_pair)
    n, s, e, d = map(F, (nominal_counts, split_error, relative_error, dark_change))
    dark = tuple(map(F, dark_means))
    if (not (0 <= p <= 1 and 0 <= q <= 1 and n > 0 and 0 <= s <= 1 and 0 <= e < 1)
            or len(dark) != 2 or min(*dark, d) < 0):
        raise ValueError("invalid fraction, dose, calibration or background")
    mid = (p+q)/2
    # Moving the smaller red fraction up and the larger down until they
    # meet decreases both positive arm gaps, since blue order is reversed.
    red = [max(x-s, min(mid, x+s)) for x in (p, q)]
    result = []
    for j, baseline in enumerate(dark):
        bare = [n*(1-x if j else x) for x in red]
        low, high = (F(1), F(1)) if j else (1-e, 1+e)
        a, b = max(F(0), baseline-d), baseline+d
        intervals = [(x*low*(1-e)+a, x*high*(1+e)+b) for x in bare]
        target = max(lo for lo, hi in intervals)
        arms = []
        for x, (lo, hi) in zip(bare, intervals):
            mean = min(target, hi)
            signal = max(mean-b, x*low*(1-e))
            gain = max(low, signal/(x*(1+e))) if x else low
            efficiency = signal/(x*gain) if x else F(1)
            background = mean-signal
            if not (lo <= mean <= hi and low <= gain <= high and 1-e <= efficiency <= 1+e
                    and a <= background <= b and x*gain*efficiency+background == mean):
                raise ArithmeticError("inconsistent count witness")
            arms.append(dict(gain=str(gain), efficiency=str(efficiency),
                             background=str(background), mean=str(mean)))
        result.append(arms)
    gap = max(abs(F(x["mean"])-F(y["mean"])) for x, y in result)
    return dict(equal=gap == 0, gap_counts=str(gap), fractions=list(map(str, red)), arms=result)


def _matching(costs, limit):
    """Augment each new row along alternating edges with cost at most limit."""
    rows, cols = {}, {}
    for start in range(len(costs)):
        queue, parent = [start], {}
        for row in queue:
            for col, cost in enumerate(costs[row]):
                if col in parent or cost > limit:
                    continue
                parent[col] = row
                if col in cols:
                    queue.append(cols[col])
                    continue
                while True:
                    source = parent[col]
                    previous = rows.get(source)
                    rows[source], cols[col] = col, source
                    if previous is None:
                        break
                    col = previous
                break
            else:
                continue
            break
        else:
            return None
    return [rows[i] for i in range(len(rows))]


def match_gates(*, first, second, nominal_counts, split_error, relative_error,
                dark_means, dark_change):
    """Minimize the worst arm-mean gap under an unknown whole-record permutation.

    Supply one sequence of nominal red fractions per alternative. All gates
    use the same dose and uncertainty limits as compare. Nuisance parameters
    may vary independently across gates. Each matched edge keeps both arms.
    """
    a, b = list(first), list(second)
    if not a or len(a) != len(b):
        raise ValueError("require two nonempty schedules of equal length")
    dark = tuple(dark_means)
    edges = [[compare(red_pair=(p, q), nominal_counts=nominal_counts,
                      split_error=split_error, relative_error=relative_error,
                      dark_means=dark, dark_change=dark_change) for q in b] for p in a]
    costs = [[F(edge["gap_counts"]) for edge in row] for row in edges]
    identity = max(row[i] for i, row in enumerate(costs))
    levels = sorted({cost for row in costs for cost in row})
    lo, hi = 0, len(levels)-1
    while lo < hi:
        mid = (lo+hi)//2
        if _matching(costs, levels[mid]) is None:
            lo = mid+1
        else:
            hi = mid
    order = _matching(costs, levels[lo])
    return dict(known_gap_counts=str(identity), gap_counts=str(levels[lo]),
                equal=levels[lo] == 0, order=order,
                witnesses=[edges[i][j] for i, j in enumerate(order)])
