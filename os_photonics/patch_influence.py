"""Check one shared box of nodal heat and force sensitivities against many loads."""
from fractions import Fraction as Q
from math import nextafter

from .film_loads import _vector
from .patch_observable import _areas, _inputs, _matrix, _surface, _upper


def _dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def _flatten(rows):
    return [x for row in rows for x in row]


def _problem(sensitivity, observations):
    sensor, plane = _surface(sensitivity, "sensitivity")
    labels = sensitivity["source"], sensitivity["unit"]
    if (not isinstance(observations, (list, tuple)) or not observations
            or not all(isinstance(v, str) and v.strip() for v in labels)):
        raise ValueError("identify sensitivity, unit and observations")
    rows, targets, missing = [], [], []
    for obs in observations:
        if not isinstance(obs["source"], str) or not obs["source"].strip():
            raise ValueError("identify each loading")
        pair = obs["interval"]
        if not _vector(pair, 2) or pair[0] > pair[1]:
            raise ValueError("expected ordered readout interval")
        targets.append(tuple(map(Q, pair)))
        footprint = obs["footprint"]
        src, z = _surface(footprint, "footprint")
        if z != plane:
            raise ValueError("sensitivity and loads must share a plane")
        loads, coeff, errors = _inputs(footprint, obs["flux_W_m2"], obs["traction_Pa"], sensitivity)
        weights = _matrix(src, sensor, [])[0]
        gap = sum(_areas(src, [])[0].values())-sum(weights.values())
        if gap < 0:
            raise ValueError("excess readout coverage")
        missing.append(_upper(gap))
        row = [0]*(4*len(coeff))
        for (i, j), area in weights.items():
            for d, value in enumerate(loads[i]):
                row[4*j+d] += area*value
        rows.append(row)
    widths = _flatten(errors) if errors is not None else [0]*len(row)
    return rows, targets, _flatten(coeff), widths, missing


def _bounds(lo, hi):
    return [-_upper(-lo), _upper(hi)]


def _separator(rows, targets, nominal, widths, weights):
    w = list(map(Q, weights))
    combo = [_dot(w, column) for column in zip(*rows)]
    center = _dot(combo, nominal)
    radius = _dot(list(map(abs, combo)), widths)
    low = sum(min(v*a, v*b) for v, (a, b) in zip(w, targets))
    high = sum(max(v*a, v*b) for v, (a, b) in zip(w, targets))
    return dict(weights=weights, model=_bounds(center-radius, center+radius),
                target=_bounds(low, high))


def patch_influence(*, sensitivity, observations):
    """Find a common coefficient witness or a separating readout combination.

    Each observation supplies the full patch and a closed interval in the
    sensitivity unit. SciPy proposes candidates. Exact rational checks of
    their binary values determine the reported status.
    """
    from scipy.optimize import linprog

    return _verify_or_fit(sensitivity, observations, linprog=linprog)


def verify_patch_influence(*, sensitivity, observations, certificate):
    """Check a candidate coefficient vector or separator without optimizing."""
    if certificate.get("status") not in ("compatible", "incompatible"):
        raise ValueError("expected coefficient or separation certificate")
    return _verify_or_fit(sensitivity, observations, certificate=certificate)


def _verify_or_fit(sensitivity, observations, *, linprog=None, certificate=None, problem=None):
    rows, targets, nominal, widths, missing = problem or _problem(sensitivity, observations)
    report = dict(source=sensitivity["source"], unit=sensitivity["unit"],
                  observations=[v["source"] for v in observations])
    if any(missing):
        return dict(report, status="unresolved", missing_sensitivity_m2=missing)

    report["nominal"] = []
    for row in rows:
        heat = _dot(row[::4], nominal[::4])
        force = [_dot(row[j::4], nominal[j::4]) for j in (1, 2, 3)]
        report["nominal"].append(dict(heat=float(heat), force_xyz=list(map(float, force)),
                                      value=float(heat+sum(force))))
    if certificate is not None:
        if certificate["status"] == "compatible":
            heat, forces = certificate["heat_per_W"], certificate["force_per_N"]
            if (not _vector(heat, len(nominal)//4) or len(forces) != len(heat)
                    or not all(_vector(row, 3) for row in forces)):
                raise ValueError("expected nodal heat and force coefficients")
            vector = [Q(x) for h, f in zip(heat, forces) for x in (h, *f)]
            weights = None
        else:
            weights = certificate["separator"]["weights"]
            if not _vector(weights, len(rows)):
                raise ValueError("expected one weight per observation")
            vector = None
    else:
        vector, weights = _propose(rows, targets, nominal, widths, linprog)
    if vector is not None:
        predictions = [_dot(row, vector) for row in rows]
        if (all(abs(v-c) <= r for v, c, r in zip(vector, nominal, widths))
                and all(a <= v <= b for v, (a, b) in zip(predictions, targets))):
            values = [int(v) if v.denominator == 1 else float(v) for v in vector]
            return dict(report, status="compatible", heat_per_W=values[::4],
                        force_per_N=[values[i+1:i+4] for i in range(0, len(values), 4)],
                        predicted=[_bounds(v, v) for v in predictions])
    if weights is not None:
        cert = _separator(rows, targets, nominal, widths, weights)
        a, b = cert["model"]
        c, d = cert["target"]
        if b < c or d < a:
            return dict(report, status="incompatible", separator=cert)
    return dict(report, status="unresolved", reason="no certificate verified")


def _propose(rows, targets, nominal, widths, linprog):
    # Minimize the largest signed interval violation, allowing negative
    # values. A single global scale preserves relative row weights.
    A, b = [], []
    for row, (low, high) in zip(rows, targets):
        value = _dot(row, nominal)
        a = [w*r for w, r in zip(row, widths)]
        A.extend([a, [-v for v in a]])
        b.extend([high-value, value-low])
    scale = max(map(abs, b+_flatten(A))) or Q(1)
    result = linprog([0]*len(nominal)+[1],
                     A_ub=[[float(x/scale) for x in row]+[-1] for row in A],
                     b_ub=[float(x/scale) for x in b],
                     bounds=[(-1, 1)]*len(nominal)+[(None, None)], method="highs-ds")
    if not result.success:
        return None, None

    def candidate(x, c, r):
        point = float(c+r*Q(max(-1., min(1., float(x)))))
        if abs(Q(point)-c) > r:
            point = nextafter(point, float(c))
        return Q(point)

    vector = [candidate(x, c, r) for x, c, r in zip(result.x, nominal, widths)]
    dual = result.ineqlin.marginals
    return vector, [float(x-y) for x, y in zip(dual[::2], dual[1::2])]
