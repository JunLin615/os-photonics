"""Separate finite shutter contrasts using exact sign changes."""
from fractions import Fraction
from math import gcd
from .guided_gate_contrast import check
from .guided_gate_floor import _readings
from .guided_trace_csv import parse


def _support(rows, weights):
    """Return one supporting linear function of the integrated absolute CDF."""
    edges = sorted({x+s*w/2 for x, w, *_ in rows for s in (-1, 1)})
    result = [Fraction(0)]*len(rows)
    old = [Fraction(0)]*len(rows)
    previous = edges[0]
    for t in edges[1:]:
        new = [max(Fraction(0), min(Fraction(1), (t-x)/w+Fraction(1, 2))) for x, w, *_ in rows]
        a = sum(c*u for c, u in zip(weights, old))
        b = sum(c*v for c, v in zip(weights, new))
        width = t-previous
        if a or b:
            sign = 1 if (a or b) > 0 else -1
            q = a/(a-b) if a*b < 0 else Fraction(1)
            for j, (u, v) in enumerate(zip(old, new)):
                # Integral on [0,q] minus integral on [q,1].
                result[j] += sign*width*(2*u*q+(v-u)*q*q-(u+v)/2)
        old, previous = new, t
    return tuple(result)


def separate(rows, gain_slew, *, rounds=32):
    """Minimize a piecewise linear relaxation and verify a strict excess exactly."""
    if type(rounds) is not int or rounds < 1:
        raise ValueError("positive integer round count required")
    try:
        import numpy as np
        from scipy.optimize import linprog
    except ModuleNotFoundError as exc:
        if exc.name not in ("numpy", "scipy"):
            raise
        return dict(status="missing_dependency", dependency=exc.name)
    n = len(rows)
    costs = np.zeros(2*n+1)
    equality = np.zeros_like(costs)
    equality[:n], equality[n:2*n] = 1, -1
    constraints = [[1.]*(2*n)+[0.]]
    rhs = [1.]
    costs[-1] = float(gain_slew)
    for i, (_, _, j, y, e) in enumerate(rows):
        penalty = e+gain_slew*j
        costs[i], costs[n+i] = float(penalty-y), float(penalty+y)
    seen = set()
    for iteration in range(1, rounds+1):
        fit = linprog(costs, constraints, rhs, equality[None, :], [0.])
        if not fit.success:
            return dict(status="unresolved", solver_status=int(fit.status), iterations=iteration)
        values = fit.x[:n]-fit.x[n:2*n]
        vector = [round(float(x)*10**9) for x in values]
        vector[int(np.argmax(abs(values)))] -= sum(vector)
        scale = gcd(*vector)
        if not scale:
            break
        weights = [a//scale for a in vector]
        proof = check(rows, weights, gain_slew)
        if proof["status"] == "inconsistent":
            return dict(status="inconsistent", verified=proof, iterations=iteration)
        cut = _support(rows, weights)
        if sum(a*b for a, b in zip(weights, cut)) != Fraction(proof["cost_s"]):
            raise ArithmeticError("support differs from absolute integral")
        if cut in seen:
            break
        seen.add(cut)
        constraints.append([float(c) for c in cut]+[-float(c) for c in cut]+[-1.])
        rhs.append(0.)
    return dict(status="unresolved", iterations=iteration)


def separate_csv(*, gates_csv, gain, offset_W, slew_W_s, rounds=32):
    """Only the CSV integers and the parsed gain and slew ceilings enter the proof."""
    _readings([[0, 1, 0, 0, 0]], gain, offset_W, slew_W_s, 1, 1)
    return separate(parse(gates_csv), Fraction(gain[1])*Fraction(slew_W_s), rounds=rounds)
