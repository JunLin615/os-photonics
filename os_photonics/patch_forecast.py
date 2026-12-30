"""Enclose linear predictions over every compatible calibration."""
from fractions import Fraction as Q
from math import nextafter

from .patch_influence import _bounds, _dot, _problem, _upper, _verify_or_fit


def _endpoint(problem, target, sign, weights):
    # For every feasible x, bound signed target*x by
    # weights*(A*x) + (signed target - weights*A)*x.
    rows, intervals, nominal, widths, _ = problem
    w = list(map(Q, weights))
    residual = [sign*t-_dot(w, column) for t, column in zip(target, zip(*rows))]
    support = sum(max(a*v, b*v) for v, (a, b) in zip(w, intervals))
    return support+_dot(residual, nominal)+_dot(list(map(abs, residual)), widths)


def _optimize(problem, target, sign, anchor, linprog):
    rows, intervals, nominal, widths, _ = problem
    A, b, scales = [], [], []
    for row, (lo, hi) in zip(rows, intervals):
        center = _dot(row, nominal)
        a = [x*r for x, r in zip(row, widths)]
        scale = max(map(abs, [lo-center, hi-center, *a])) or Q(1)
        A.extend([[float(s*x/scale) for x in a] for s in (1, -1)])
        b.extend([float((hi-center)/scale), float((center-lo)/scale)])
        scales.append(scale)
    obj = [sign*x*r for x, r in zip(target, widths)]
    scale = max(map(abs, obj)) or Q(1)
    result = linprog([-float(x/scale) for x in obj], A_ub=A, b_ub=b, bounds=(-1, 1),
                     method="highs-ds")
    weights = [0]*len(rows)
    point = anchor
    if result.success:
        dual = result.ineqlin.marginals
        proposed = [float(Q(float(y-x))*scale/k) for x, y, k in zip(dual[::2], dual[1::2], scales)]
        if _endpoint(problem, target, sign, proposed) < _endpoint(problem, target, sign, weights):
            weights = proposed

        # Boundary optima often lie a few ulps outside. Move toward a
        # checked interior point and verify each rounded candidate.
        corner = [c+r*Q(max(-1., min(1., float(x)))) for c, r, x in zip(nominal, widths, result.x)]

        def inward(x, c, r):
            f = float(x)
            return Q(f if abs(Q(f)-c) <= r else nextafter(f, float(c)))

        for bit in (None, 44, 36, 28, 20, 12, 4):
            t = Q(0) if bit is None else Q(1, 2**bit)
            trial = [inward(x+t*(y-x), c, r)
                     for x, y, c, r in zip(corner, anchor, nominal, widths)]
            if (all(abs(v-c) <= r for v, c, r in zip(trial, nominal, widths))
                    and all(lo <= _dot(row, trial) <= hi for row, (lo, hi) in zip(rows, intervals))):
                if sign*_dot(trial, target) > sign*_dot(point, target):
                    point = trial
                break
    return weights, point


def patch_forecast(*, sensitivity, observations, forecasts):
    """Bound each new full patch using one common training set and box.

    No target values enter from forecasts. Extremizers may differ across
    forecasts. An inner range is backed by two feasible vectors per row.
    """
    from scipy.optimize import linprog

    if (not isinstance(forecasts, (list, tuple)) or not forecasts
            or any("interval" in f for f in forecasts)):
        raise ValueError("supply new loads without target intervals")
    if not isinstance(observations, (list, tuple)) or not observations:
        raise ValueError("need a nonempty training list")
    m = len(observations)
    combined = list(observations)+[dict(f, interval=[0, 0]) for f in forecasts]
    rows, intervals, nominal, widths, missing = _problem(sensitivity, combined)
    problem = rows[:m], intervals[:m], nominal, widths, missing[:m]
    fit = _verify_or_fit(sensitivity, observations, linprog=linprog, problem=problem)
    report = dict(training=fit, unit=sensitivity["unit"])
    if fit["status"] != "compatible":
        return dict(report, status=fit["status"], forecasts=None)
    anchor = [Q(v) for h, f in zip(fit["heat_per_W"], fit["force_per_N"]) for v in (h, *f)]
    results = []
    for obs, target, gap in zip(forecasts, rows[m:], missing[m:]):
        row = dict(source=obs["source"])
        if gap:
            results.append(dict(row, status="unresolved", missing_sensitivity_m2=gap))
            continue
        witnesses, outer, inner = [], [], []
        for sign in (-1, 1):
            weights, point = _optimize(problem, target, sign, anchor, linprog)
            outer.append(sign*_upper(_endpoint(problem, target, sign, weights)))
            value = _dot(target, point)
            inner.append(-sign*_upper(-sign*value))
            raw = list(map(float, point))
            witnesses.append(dict(weights=weights, predicted=_bounds(value, value),
                                  heat_per_W=raw[::4],
                                  force_per_N=[raw[i+1:i+4] for i in range(0, len(raw), 4)]))
        value = _dot(target, nominal)
        results.append(dict(row, status="computed", nominal=_bounds(value, value),
                            outer=outer, inner=inner if inner[0] <= inner[1] else None,
                            witnesses=witnesses))
    return dict(report, status="computed", forecasts=results)
