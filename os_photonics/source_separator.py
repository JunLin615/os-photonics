"""Exact replay of separators for fixed binary64 source-response tables."""
from fractions import Fraction
import numpy as np


def verify(*, matrix, bands, weights, base=None, limit=None, adjustment=None):
    """Bound the gap for nonnegative unit-sum columns, optionally in an L1 ball.

    A positive gap excludes every mixture in the bands. All arithmetic
    after conversion of the supplied data to binary64 is rational.
    """
    a, b, y = [np.asarray(v, float) for v in (matrix, bands, weights)]
    if (a.ndim != 2 or min(a.shape) < 1 or y.shape != (len(a),)
            or b.shape != (len(a), 2) or np.any(b[:, 0] > b[:, 1])
            or not all(np.isfinite(v).all() for v in (a, b, y))):
        raise ValueError("expected finite columns, ordered bands and one weight per row")
    n = a.shape[1]
    if limit is None:
        if base is not None or adjustment is not None:
            raise ValueError("specify the redistribution limit")
        base, adjustment, limit = np.zeros(n), np.zeros(n), 0.
    base, z = np.asarray(base, float), np.asarray(adjustment, float)
    if (base.shape != (n,) or z.shape != (n,) or not np.isfinite(base).all()
            or not np.isfinite(z).all() or not np.all(base >= 0) or not 0 <= limit < np.inf):
        raise ValueError("invalid L1 constraint or adjustment")

    def q(x):
        return Fraction(float(x))

    y, z = list(map(q, y)), list(map(q, z))
    required = sum(v*q(row[int(v < 0)]) for v, row in zip(y, b))
    # y A x = (y A - z) x + z base + z (x - base)
    largest = max(sum(v*q(c) for v, c in zip(y, col))-s for col, s in zip(a.T, z))
    upper = largest+sum(s*q(v) for s, v in zip(z, base))+max(map(abs, z))*q(limit)
    return required-upper


def separate(*, matrix, bands, base=None, limit=None):
    """Search in floating point. Only an exact positive gap counts."""
    from scipy.optimize import linprog
    from scipy.sparse import eye, hstack, vstack, csr_matrix

    a, b = np.asarray(matrix, float), np.asarray(bands, float)
    verify(matrix=a, bands=b, weights=np.zeros(len(a)), base=base, limit=limit,
           adjustment=None if limit is None else np.zeros(a.shape[1]))
    m, n = a.shape
    scale = np.max(abs(a), axis=1)
    scale[scale == 0] = 1
    columns = (a/scale[:, None]).T
    objective = np.r_[-b[:, 0]/scale, b[:, 1]/scale, 1.]
    lhs = csr_matrix(np.column_stack([columns, -columns, -np.ones(n)]))
    bounds = [(0, None)]*(2*m)+[(None, None)]
    if limit is not None:
        objective = np.r_[objective, base, limit]
        bounds += [(None, None)]*n+[(0, None)]
        lhs = vstack([hstack([lhs, -eye(n), csr_matrix((n, 1))]),
                      hstack([csr_matrix((2*n, 2*m+1)), vstack([eye(n), -eye(n)]),
                              csr_matrix(-np.ones((2*n, 1)))])])
    norm = np.zeros(len(objective))
    norm[:2*m] = 1
    fit = linprog(objective, A_ub=vstack([lhs, csr_matrix(norm)]),
                  b_ub=np.r_[np.zeros(lhs.shape[0]), 1.], bounds=bounds,
                  options={"primal_feasibility_tolerance": 1e-10,
                           "dual_feasibility_tolerance": 1e-10})
    if not fit.success:
        return dict(status="unresolved")
    weights = (fit.x[:m]-fit.x[m:2*m])/scale
    adjustment = None if limit is None else fit.x[2*m+1:-1].tolist()
    gap = verify(matrix=a, bands=b, weights=weights, base=base, limit=limit, adjustment=adjustment)
    return dict(status="excluded" if gap > 0 else "unresolved", gap=str(gap),
                weights=weights.tolist(), adjustment=adjustment)
