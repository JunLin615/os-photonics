"""Unknown-dose monitor intervals and continuous-support response bounds."""
from fractions import Fraction as F

from .count_decimal import interval


def readings(*, counts, dark_means, relative_error, split_error, risk):
    """Return unit mass and raw moment 1..3 boxes, then a red fraction box.

    Four red/blue Poisson rows with known additive dark means per row,
    positive unknown doses, identical normalized input spectrum. Independent
    calibration ranges on both efficiencies and the red gain (blue gain one).
    Only the mean split fraction may shift by split_error per row.
    None means the mean boxes cannot admit positive signal in every row.
    """
    rows = [tuple(row) for row in counts]
    dark = [tuple(map(F, row)) for row in dark_means]
    e, s, alpha = map(F, (relative_error, split_error, risk))
    if (len(rows) != 4 or len(dark) != 4 or any(len(row) != 2 for row in rows+dark)
            or min(min(row) for row in dark) < 0
            or not (0 <= e < 1 and 0 <= s <= 1 and 0 < alpha < 1)):
        raise ValueError("invalid four-channel readings, calibration or risk")
    means = [[interval(k, risk=alpha/8)["bounds"] for k in row] for row in rows]
    boxes = [(F(1), F(1))]
    for i, (row, offsets) in enumerate(zip(means, dark)):
        net = [(max(F(0), a-z)/(1+e)**(2-j), (b-z)/(1-e)**(2-j))
               for j, ((a, b), z) in enumerate(zip(row, offsets))]
        (r, R), (b, B) = net
        if min(R, B) < 0 or R+B <= 0:
            return None
        lo = max(F(0), (r/(r+B) if r else F(0))-s)
        hi = min(F(1), (R/(R+b) if b else F(1))+s)
        boxes.append((2*lo-1, 2*hi-1) if i in (0, 2) else (lo, hi))
    return boxes


def enclose(*, boxes, response, transition, ramp, coefficients, panels, remainder):
    """Include the worst independent monitor perturbation in a dual bound."""
    from flint import arb
    from .line_ramp_dual import certify

    ranges = [(F(a), F(b)) for a, b in boxes]
    c = list(map(F, coefficients))
    if (len(ranges) != 5 or ranges[0] != (1, 1)
            or any(not low <= a <= b <= 1 for low, (a, b) in zip((1, -1, 0, -1, 0), ranges))):
        raise ValueError("expected unit mass, three raw moments and a red fraction")
    center = [(a+b)/2 for a, b in ranges]
    result = certify(response=response, transition=transition, ramp=ramp,
                     target=center[:4], red=center[4], coefficients=c,
                     panels=panels, remainder=remainder)
    radius = sum(abs(z)*(b-a)/2 for z, (a, b) in zip(c, ranges))
    return result+arb(0, arb(str(radius)))
