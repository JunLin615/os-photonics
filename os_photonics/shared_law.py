"""Exact equal-law witnesses for complementary gates with common calibration."""
from fractions import Fraction as F

from .split_law import compare


def _intersection(intervals):
    return max(lo for lo, _ in intervals), min(hi for _, hi in intervals)


def _constant(a, b, settings):
    # Both alternatives can use a constant split. Closest endpoints
    # simultaneously minimize both arm gaps if the intervals are disjoint.
    (l, u), (v, w) = map(_intersection, (a, b))
    if l > u or v > w:
        return None
    pair = (u, v) if u < v else (w, l) if w < l else (max(l, v),)*2
    row = compare(red_pair=pair, split_error=0, **settings)
    if row["equal"]:
        arms = [[{k: val for k, val in arm.items() if k != "mean"}
                 for arm in side] for side in row["arms"]]
        return dict(kind="constant", fractions=[row["fractions"]]*len(a), arms=arms)


def _affine(a, b, n, e, background):
    # For nonconstant splits, x = t*y + c from red equality. Blue
    # equality must have the same slope and intercept. List affine
    # bounds on c as (intercept, slope), then eliminate c exactly.
    lower = [(l, -w) for (l, u), (v, w) in zip(a, b)]
    upper = [(u, -v) for (l, u), (v, w) in zip(a, b)]
    for j, (l, u) in enumerate(background):
        h = (u-l)/(n*(1-e)**(2-j))
        lower.extend([(j-h, -j), (j, -j-h)])
        upper.extend([(j+h, -j), (j, -j+h)])
    low, high = (1-e)/(1+e), (1+e)/(1-e)
    for i, m in lower:
        for k, p in upper:
            if m > p:
                high = min(high, (k-i)/(m-p))
            elif m < p:
                low = max(low, (k-i)/(m-p))
            elif i > k:
                return None
            if low > high:
                return None
    t = low
    c = max(i+m*t for i, m in lower)
    fractions = []
    for (l, u), (v, w) in zip(a, b):
        y = max(v, (l-c)/t)
        fractions.append([str(t*y+c), str(y)])
    arms = []
    for j, (l, u) in enumerate(background):
        # Use the smallest simultaneous scales, maximizing drift allowance.
        eff = (1-e)/min(1, t)
        gain = 1 if j else 1-e
        delta = (1-t-c if j else c)*n*eff*gain
        arms.append([dict(gain=str(gain), efficiency=str(effect), background=str(dark))
                     for effect, dark in ((eff, l+max(0, -delta)), (eff*t, l+max(0, delta)))])
    return dict(kind="affine", fractions=fractions, arms=arms)


def match(*, first, second, nominal_counts, split_error, relative_error,
          dark_means, dark_change, unknown_labels=False):
    """Decide equality of independent Poisson laws for equal-dose gates.

    Settings follow split_law.compare. Within each alternative only the split
    perturbation varies across gates. Report splits in first schedule order,
    paired with second[order[i]]. Each arm holds two calibration records,
    one per alternative. Inputs are interpreted as fractions.
    """
    a, b = tuple(map(F, first)), tuple(map(F, second))
    n, s, e, d = map(F, (nominal_counts, split_error, relative_error, dark_change))
    dark = tuple(map(F, dark_means))
    if (not a or len(a) != len(b) or not isinstance(unknown_labels, bool)
            or not (0 <= min(a+b) and max(a+b) <= 1 and n > 0 and 0 <= s <= 1 and 0 <= e < 1)
            or len(dark) != 2 or min(*dark, d) < 0):
        raise ValueError("invalid schedules, label flag, dose or calibration")
    order = list(range(len(a)))
    if unknown_labels:
        for i, j in zip(sorted(order, key=a.__getitem__), sorted(order, key=b.__getitem__)):
            order[i] = j
    x = [(max(F(0), p-s), min(F(1), p+s)) for p in a]
    y = [(max(F(0), b[j]-s), min(F(1), b[j]+s)) for j in order]
    settings = dict(nominal_counts=n, relative_error=e, dark_means=dark, dark_change=d)
    background = [(max(F(0), z-d), z+d) for z in dark]
    witness = _constant(x, y, settings) or _affine(x, y, n, e, background)
    return dict(equal=witness is not None, order=order, witness=witness)
