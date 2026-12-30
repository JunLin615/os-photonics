"""Complementary Poisson gates with fixed calibration and bounded backgrounds."""
from fractions import Fraction as F
from itertools import permutations, product

from .count_decimal import interval


def _clip(poly, a, b, c):
    """Clip reciprocal scales to a*x+b*y+c <= 0, retaining boundary ties."""
    result = []
    left = poly[-1]
    v = a*left[0]+b*left[1]+c
    for right in poly:
        w = a*right[0]+b*right[1]+c
        if v*w < 0:
            result.append(tuple((v*r-w*l)/(v-w) for l, r in zip(left, right)))
        if w <= 0:
            result.append(right)
        left, v = right, w
    return result


def _combine(a, b):
    return tuple(x+y for x, y in zip(a, b))


def _feasible(ranges, means, doses, dark):
    # Each row (a,b,c) means a*u+b*v+c. With inverse scales u,v,
    # X=u*dark_red and Y=v*dark_blue, eliminate each actual split.
    # Its interval intersects the two transformed count intervals iff
    # their pairwise intersections constrain X, Y and X+Y as below.
    xl, xh = ([(z, 0, 0)] for z in dark[0])
    yl, yh = ([(0, z, 0)] for z in dark[1])
    sl, sh = [], []
    for ((r, R), (b, B)), (lo, hi) in zip(means, ranges):
        xl.append((r, 0, -hi))
        xh.append((R, 0, -lo))
        yl.append((0, b, lo-1))
        yh.append((0, B, hi-1))
        sl.append((r, b, -1))
        sh.append((R, B, -1))
    (p, q), (g, h) = doses
    poly = [(1/p, 1/g), (1/p, 1/h), (1/q, 1/h), (1/q, 1/g)]
    groups = [(xl, xh), (yl, yh), (sl, sh),
              ([_combine(x, y) for x, y in product(xl, yl)], sh),
              (sl, [_combine(x, y) for x, y in product(xh, yh)])]
    for lower, upper in groups:
        for left, right in product(lower, upper):
            poly = _clip(poly, *(l-r for l, r in zip(left, right)))
            if not poly:
                return None
    u, v = poly[0]

    def value(box):
        return [a*u+b*v+c for a, b, c in box]

    x, y = max(value(xl)), max(value(yl))
    total = max(x+y, max(value(sl)))
    x = max(x, total-min(value(yh)))
    y = total-x
    fractions = []
    for ((r, R), (b, B)), (lo, hi) in zip(means, ranges):
        f = max(lo, r*u-x, 1+y-B*v)
        if f > min(hi, R*u-x, 1+y-b*v):
            raise ArithmeticError("failed shared calibration construction")
        fractions.append(str(f))
    return dict(fractions=fractions, signal_counts=[str(1/u), str(1/v)],
                backgrounds=[str(x/u), str(y/v)])


def fit(*, counts, red_fractions, nominal_counts, split_error, relative_error,
        dark_means, dark_change, alpha, unknown_labels=False):
    """Fit a fixed schedule to simultaneous light-mean boxes.

    Each row holds observed red and blue counts. Dark baselines are known,
    scaled to one gate. One background per arm applies across all gates.
    The optional unknown order costs factorial time in the worst case.
    """
    rows = [tuple(row) for row in counts]
    red = tuple(map(F, red_fractions))
    n, s, e, d, risk = map(F, (nominal_counts, split_error, relative_error, dark_change, alpha))
    dark = tuple(map(F, dark_means))
    if (not rows or len(red) != len(rows) or any(len(row) != 2 for row in rows)
            or not isinstance(unknown_labels, bool) or not 0 < risk < 1
            or not (0 <= min(red) and max(red) <= 1 and n > 0 and 0 <= s <= 1 and 0 <= e < 1)
            or len(dark) != 2 or min(*dark, d) < 0):
        raise ValueError("invalid observations, fractions, risk or calibration")
    ranges = [(max(F(0), p-s), min(F(1), p+s)) for p in red]
    means = [[interval(k, risk=risk/(2*len(rows)))["bounds"] for k in row] for row in rows]
    doses = [(n*(1-e)**j, n*(1+e)**j) for j in (2, 1)]
    bounds = [(max(F(0), z-d), z+d) for z in dark]
    indices = tuple(range(len(rows)))
    for order in permutations(indices) if unknown_labels else [indices]:
        witness = _feasible(ranges, [means[j] for j in order], doses, bounds)
        if witness is not None:
            return dict(status="compatible", order=list(order), **witness)
    return dict(status="incompatible")


def solve(*, source, kind, candidates, counts, nominal_counts, split_error,
          relative_error, dark_means, dark_change, alpha, unknown_labels,
          equal_dose=False, common_calibration=False, stable_source=False,
          known_dark=False, linear_poisson=False, unsaturated=False):
    """Compare named fixed schedules using the same simultaneous mean boxes."""
    if (not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured")
            or not isinstance(candidates, dict) or not candidates
            or any(not isinstance(k, str) or not k.strip() for k in candidates)):
        raise ValueError("provide a source, kind and named schedules")
    if not all(flag is True for flag in (equal_dose, common_calibration, stable_source,
                                         known_dark, linear_poisson, unsaturated)):
        return dict(status="unsupported", source=source, kind=kind,
                    reason="missing exposure, source or calibration assumption")
    rows = [tuple(row) for row in counts]
    dark = tuple(dark_means)
    results = {key: fit(counts=rows, red_fractions=red, nominal_counts=nominal_counts,
                        split_error=split_error, relative_error=relative_error,
                        dark_means=dark, dark_change=dark_change, alpha=alpha,
                        unknown_labels=unknown_labels) for key, red in candidates.items()}
    compatible = [key for key, result in results.items() if result["status"] == "compatible"]
    status = "multiple" if len(compatible) > 1 else "single" if compatible else "none"
    return dict(status=status, source=source, kind=kind, alpha=str(F(alpha)),
                unknown_labels=unknown_labels, compatible=compatible, results=results)


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
