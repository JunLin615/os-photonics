"""Exact zero-sum finite shutter contrasts for a bounded slew."""
from fractions import Fraction

from .guided_gate_floor import _readings


def _cost(rows, weights):
    """Integrate the absolute signed CDF, splitting each strict sign crossing."""
    events = {}
    for (x, w, *_), a in zip(rows, weights, strict=True):
        for edge, delta in ((x-w/2, a/w), (x+w/2, -a/w)):
            events[edge] = events.get(edge, Fraction(0))+delta
    previous = min(events)
    total = value = slope = Fraction(0)
    for edge in sorted(events):
        width = edge-previous
        right = value+width*slope
        if value*right < 0:
            total += width*(value*value+right*right)/(2*abs(value-right))
        else:
            total += width*(abs(value)+abs(right))/2
        slope += events[edge]
        value, previous = right, edge
    if slope or value:
        raise ArithmeticError("nonclosing shutter contrast")
    return total


def contrast(*, readings, weights, gain, offset_W, slew_W_s):
    """Necessary condition only. Supply a nonzero zero-sum integer weight vector."""
    rows = _readings(readings, gain, offset_W, slew_W_s, 1, 1)
    return check(rows, weights, Fraction(gain[1])*Fraction(slew_W_s))


def check(rows, weights, gain_slew):
    """Apply a contrast to validated rational SI readings."""
    if (not isinstance(weights, (tuple, list)) or len(weights) != len(rows)
            or any(type(a) is not int for a in weights) or not any(weights) or sum(weights)):
        raise ValueError("one integer per gate, nonzero vector with zero sum required")
    cost = _cost(rows, weights)
    jitter = sum(abs(a)*r[2] for r, a in zip(rows, weights))
    observed = abs(sum(a*r[3] for r, a in zip(rows, weights)))
    error = sum(abs(a)*r[4] for r, a in zip(rows, weights))
    excess = observed-error-gain_slew*(cost+jitter)
    return dict(status="inconsistent" if excess > 0 else "unresolved",
                weights=list(weights), cost_s=str(cost), jitter_s=str(jitter),
                observed_W=str(observed), error_W=str(error), excess_W=str(excess))
