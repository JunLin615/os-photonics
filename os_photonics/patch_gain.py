"""Grouped pump-gain uncertainty in spatial heat and force predictions."""
from fractions import Fraction as Q

from .film_loads import _vector
from .patch_influence import _bounds, _dot, _problem, _upper


def _support(problem, groups, limits, sign, weights):
    rows, intervals, nominal, widths = problem
    w = list(map(Q, weights))
    residual = [sign*x-_dot(w, col) for x, col in zip(rows[-1], zip(*rows[:-1]))]
    support = _dot(residual, nominal)+_dot(list(map(abs, residual)), widths)
    # The same gain divides every signed contribution in a group.
    contributions = dict.fromkeys(limits, Q(0))
    for v, key, (a, b) in zip(w, groups, intervals):
        contributions[key] += max(a*v, b*v)
    same = contributions.pop(groups[-1])
    for key, value in contributions.items():
        support += max(value/g for g in limits[key])
    return same+max(g*support for g in limits[groups[-1]])


def _program(problem, groups, limits):
    # G is the forecast gain. Use z=G/g for each training group and
    # p_j=G*(x_j-c_j)/e_j for each uncertain coefficient.
    rows, intervals, nominal, widths = problem
    keys = [k for k in limits if k != groups[-1]]
    active = [j for j, e in enumerate(widths) if e]
    count = 1+len(keys)+len(active)
    lo, hi = limits[groups[-1]]
    bounds = [(float(lo), float(hi))]+[(None, None)]*(count-1)
    matrix, rhs, scales = [], [], []

    def objective(row):
        return [_dot(row, nominal)]+[0]*len(keys)+[row[j]*widths[j] for j in active]

    for row, key, (a, b) in zip(rows[:-1], groups, intervals):
        terms = objective(row)
        scale = max(map(abs, [a, b, *terms])) or Q(1)
        scales.append(scale)
        for s, value in ((1, b), (-1, a)):
            line = [s*x for x in terms]
            if key in keys:
                line[1+keys.index(key)] -= s*value
            matrix.append([float(v/scale) for v in line])
            rhs.append(0. if key in keys else float(s*value/scale))
    for j, key in enumerate(keys, 1):
        a, b = limits[key]
        for s, g in ((1, b), (-1, a)):
            line = [0.]*count
            line[0], line[j] = s, -s*float(g)
            matrix.append(line)
            rhs.append(0.)
    for j in range(1+len(keys), count):
        for s in (1, -1):
            line = [0.]*count
            line[0], line[j] = -1., s
            matrix.append(line)
            rhs.append(0.)
    return matrix, rhs, bounds, scales, objective(rows[-1]), active, keys


def _witness(problem, groups, limits, active, keys, point):
    rows, intervals, nominal, widths = problem
    def clamp(x, pair):
        return min(max(x, pair[0]), pair[1])
    gain = clamp(point[0], limits[groups[-1]])
    gains = {groups[-1]: gain}
    for key, z in zip(keys, point[1:]):
        if z <= 0:
            return None
        gains[key] = clamp(gain/z, limits[key])
    x = nominal.copy()
    for j, p in zip(active, point[1+len(keys):]):
        x[j] += widths[j]*clamp(p/gain, (-1, 1))
    if not all(a <= gains[key]*_dot(row, x) <= b
               for row, key, (a, b) in zip(rows[:-1], groups, intervals)):
        return None
    value = gain*_dot(rows[-1], x)
    raw = list(map(str, x))
    return value, dict(gains={k: str(v) for k, v in gains.items()},
                       heat_per_W=raw[::4], force_per_N=[raw[i+1:i+4] for i in range(0, len(raw), 4)],
                       predicted=_bounds(value, value))


def patch_gain(*, sensitivity, observations, forecast, gain_limits):
    """Enclose one forecast with a positive power multiplier per named group.

    Each row supplies gain_group in addition to patch_span fields.
    Endpoint witnesses encode exact rational gains and coefficients.
    """
    from scipy.optimize import linprog

    if not isinstance(observations, (list, tuple)) or not observations or "interval" in forecast:
        raise ValueError("need training observations and one unlabeled forecast")
    all_rows = [*observations, dict(forecast, interval=[0, 0])]
    groups = [row["gain_group"] for row in all_rows]
    if (not all(isinstance(k, str) and k.strip() for k in groups)
            or set(gain_limits) != set(groups)
            or any(not _vector(v, 2) or not 0 < v[0] <= v[1] for v in gain_limits.values())):
        raise ValueError("provide positive ordered pump gain limits for each named group")
    limits = {k: tuple(map(Q, v)) for k, v in gain_limits.items()}
    *problem, missing = _problem(sensitivity, all_rows)
    report = dict(unit=sensitivity["unit"], source=sensitivity["source"],
                  training=[r["source"] for r in observations], forecast=forecast["source"])
    if any(missing):
        return dict(report, status="unresolved", missing_sensitivity_m2=missing)
    A, b, bounds, scales, obj, active, keys = _program(problem, groups, limits)
    # Find room inside the training intervals before approaching extrema.
    m, n = len(observations), len(obj)
    interior = linprog([0]*n+[-1], A_ub=[row+[int(i < 2*m)] for i, row in enumerate(A)],
                       b_ub=b, bounds=bounds+[(None, None)], method="highs-ds")
    if not interior.success:
        return dict(report, status="unresolved", reason="no interior proposal")
    center = [Q(float(v)) for v in interior.x[:-1]]
    scale = max(map(abs, obj)) or Q(1)
    outer, inner, witnesses = [], [], []
    for sign in (-1, 1):
        weights = [0]*m
        bound = _support(problem, groups, limits, sign, weights)
        best = _witness(problem, groups, limits, active, keys, center)
        result = linprog([-sign*float(v/scale) for v in obj], A_ub=A, b_ub=b,
                         bounds=bounds, method="highs-ds")
        if result.success:
            dual = result.ineqlin.marginals[:2*m]
            candidate = [float(Q(float(y-x))*scale/k) for x, y, k in zip(dual[::2], dual[1::2], scales)]
            value = _support(problem, groups, limits, sign, candidate)
            if value < bound:
                bound, weights = value, candidate
            edge = [Q(float(v)) for v in result.x]
            for bit in (None, 42, 32, 22, 12, 2):
                t = Q(0) if bit is None else Q(1, 2**bit)
                point = [x+t*(y-x) for x, y in zip(edge, center)]
                trial = _witness(problem, groups, limits, active, keys, point)
                if trial is not None:
                    if best is None or sign*trial[0] > sign*best[0]:
                        best = trial
                    break
        if best is None:
            return dict(report, status="unresolved", reason="no feasible gain witness verified")
        outer.append(sign*_upper(bound))
        inner.append(-sign*_upper(-sign*best[0]))
        witnesses.append(dict(best[1], weights=weights))
    return dict(report, status="computed", outer=outer,
                inner=inner if inner[0] <= inner[1] else None, witnesses=witnesses)
