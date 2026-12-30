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


def search(rows, gain_slew, *, pieces=2):
    """Seek a strict conflict. Only the exact contrast can reject the data."""
    from math import gcd
    if type(pieces) is not int or pieces < 1:
        raise ValueError("positive integer quadrature count required")
    try:
        import numpy as np
        from scipy.optimize import linprog
    except ModuleNotFoundError as exc:
        if exc.name not in ("numpy", "scipy"):
            raise
        return dict(status="missing_dependency", dependency=exc.name)
    edges = sorted({x+s*w/2 for x, w, *_ in rows for s in (-1, 1)})
    grid = [a+(b-a)*j/pieces for a, b in zip(edges, edges[1:]) for j in range(pieces)]
    grid.append(edges[-1])
    # Nonnegative weights on absolute cumulative mass give an upper
    # trapezoid estimate. A grid can miss a useful sign change.
    n, m = len(rows), len(grid)-2
    costs = np.zeros(2*n+m)
    equality = np.zeros_like(costs)
    equality[:n], equality[n:2*n] = 1, -1
    matrix = np.zeros((2*m+1, len(costs)))
    matrix[-1, :2*n] = 1
    rhs = np.zeros(2*m+1)
    rhs[-1] = 1
    for i, (x, w, j, y, e) in enumerate(rows):
        penalty = e+gain_slew*j
        costs[i], costs[n+i] = float(penalty-y), float(penalty+y)
    for i, t in enumerate(grid[1:-1]):
        costs[2*n+i] = float(gain_slew*(grid[i+2]-grid[i])/2)
        for j, (x, w, *_rest) in enumerate(rows):
            cdf = float(max(0, min(1, (t-x)/w+Fraction(1, 2))))
            matrix[2*i, j], matrix[2*i, n+j] = cdf, -cdf
            matrix[2*i+1, j], matrix[2*i+1, n+j] = -cdf, cdf
        matrix[2*i:2*i+2, 2*n+i] = -1
    result = linprog(costs, matrix, rhs, equality[None, :], [0.])
    report = dict(status="unresolved", pieces=pieces, solver_status=int(result.status))
    if not result.success:
        return report
    approximate = result.x[:n]-result.x[n:2*n]
    pivot = int(np.argmax(abs(approximate)))
    vector = [round(float(a)*10**9) for a in approximate]
    vector[pivot] -= sum(vector)
    scale = gcd(*vector)
    if scale:
        verified = check(rows, [a//scale for a in vector], gain_slew)
        report.update(status=verified["status"], verified=verified)
    return report


def search_csv(*, gates_csv, gain, offset_W, slew_W_s, pieces=2):
    """Search integer shutters with gain and slew treated as parsed numbers."""
    from .guided_trace_csv import parse
    _readings([[0, 1, 0, 0, 0]], gain, offset_W, slew_W_s, 1, 1)
    return search(parse(gates_csv), Fraction(gain[1])*Fraction(slew_W_s), pieces=pieces)
