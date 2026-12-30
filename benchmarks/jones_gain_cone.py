"""Independent changes in shared main gains. #1110 comment 8236297093."""
from fractions import Fraction as F
import json
import sys
import numpy as np
from scipy.optimize import linprog
from jones_spin_cone import setup, spin_constraints, SHIFT, _functional


def product(x, y, z, xb, yb):
    # Convex envelope for z = x*y on a rectangle.
    for a in xb:
        for b in yb:
            sign = 1 if (a == xb[0]) == (b == yb[0]) else -1
            yield sign*(z-a*y-b*x+a*b*ONE)


LOW, HIGH = F(93, 100), F(107, 100)
ONE, T, B, *VARIABLES = np.array(np.eye(48, dtype=int).tolist(), dtype=object)*F(1)
TB, BB, UB = (F(0), F(1)), (LOW-HIGH, HIGH), (1/HIGH, 1/LOW)
BOUNDS = [TB, BB]+[UB, (F(0), UB[1]), (BB[0]*UB[1], BB[1]*UB[1])]*15


def model(row):
    # T=1/(1+x), B=T*y. All ideal signals are multiplied by T.
    gains = list(map(F, row["gains"]))
    constraints = []
    for ratio, group in ((F(1), gains[:1]), (F(7, 8), row["pilots"])):
        for g in set(map(F, group)):
            constraints.extend([g*T+B/ratio-LOW*ONE, HIGH*ONE-g*T-B/ratio])
    triples = list(zip(*[iter(VARIABLES)]*3))
    for u, a, b in triples:
        constraints.extend(product(T, u, a, TB, UB))
        constraints.extend(product(B, u, b, BB, UB))

    forms = {}
    for key, record in row["responses"].items():
        y = list(map(F, record["signal"]))
        forms[key] = np.array([y[0]*ONE]+[gains[i]*y[i]*a+y[0]*b
                                          for i, (_, a, b) in enumerate(triples, 1)])

    def read(key, v):
        weights = _functional(v)
        return np.array([weights[i] for i in range(16)])@forms[key]/2

    return constraints, read


def lower(rows, target, bounds=BOUNDS):
    # Rows have c + A*x >= 0. Any nonnegative multiplier gives a
    # lower bound by minimizing target minus weighted rows on the box.
    mat = np.array(rows, float)
    scale = np.max(abs(mat), axis=1)
    scale[scale == 0] = 1
    mat /= scale[:, None]
    cost = np.array(target, float)
    norm = max(abs(cost))
    fit = linprog(cost[1:]/norm, A_ub=-mat[:, 1:], b_ub=mat[:, 0],
                  bounds=np.array(bounds, float), options={"dual_feasibility_tolerance": 1e-9})
    if not fit.success or not np.isfinite(fit.ineqlin.marginals).all():
        return dict(status="unresolved", reason="numerical_proposal")
    residual = target.copy()
    weights = {}
    for i, w in enumerate(fit.ineqlin.marginals):
        if w < 0:
            t = -F(w)*F(norm)/F(scale[i])
            residual -= t*rows[i]
            weights[i] = str(t)
    bound = residual[0]+sum(min(c*a, c*b) for c, (a, b) in zip(residual[1:], bounds))
    return dict(status="excluded" if bound > 0 else "unresolved",
                margin_N=str(bound), weights=weights)


def trial(row, wavelength, held):
    constraints, read = model(row)
    physical = list(spin_constraints(wavelength, read, T))
    inverse = [1/F(g) for g in row["gains"][1:]]
    nominal = [F(1), F(1), F(0)]+[c for u in inverse for c in (u, u, F(0))]
    assert all(a@nominal >= 0 for a in constraints+physical)
    for i, v in enumerate(held):
        force = read("axial_N", v)
        sign = 1 if force@nominal > 0 else -1
        target = sign*force-F(SHIFT[0])*T
        for method, extra in (("gains", []), ("spin", physical)):
            yield dict(radius_nm=row["radius_nm"], fixed=row["fixed"], scale=row["scale"],
                       method=method, state=i, nominal_sign=sign, **lower(constraints+extra, target))


if __name__ == "__main__":
    cache = {}
    for line in sys.stdin:
        row = json.loads(line)
        if row["factor"] == 1:
            r = row["radius_nm"]
            w = {142.08: 532, 161: 488}[r]
            if r not in cache:
                cache[r] = setup(r, w)[1]
            for record in trial(row, w, cache[r]):
                print(json.dumps(record, allow_nan=False))
