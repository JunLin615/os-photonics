"""Bounds for the minimum signed response over unit-mass source fractions."""
import numpy as np
from .source_separator import verify


def lower(*, matrix, bands, base, limit, weights, adjustment):
    """Exact lower bound on the last row subject to all earlier bands.

    The final band's endpoints are ignored. Its coefficient must be -1.
    """
    if weights[-1] != -1:
        raise ValueError("use coefficient -1 on the objective row")
    b = np.array(bands, float, copy=True)
    b[-1] = 0.
    return verify(matrix=matrix, bands=b, weights=weights, base=base, limit=limit,
                  adjustment=adjustment)


def minimize(*, matrix, bands, base, limit, inset=0., reserve=0.):
    """Return rational lower bound and unverified numerical candidate.

    Optional inset shrinks the search bands around their midpoints by
    a fraction. Reserve reduces the L1 search limit absolutely.
    Replay the candidate separately. Lower bound always uses the
    original bands and movement limit, even after shrinking.
    """
    from scipy.optimize import linprog
    a, b, x = [np.asarray(v, float) for v in (matrix, bands, base)]
    if (not 0 <= reserve <= limit or not 0 <= inset < 1 or a.ndim != 2
            or len(a) < 2 or b.shape != (len(a), 2)):
        raise ValueError("expected constraints followed by objective, 0 <= inset < 1")
    m, n = len(a)-1, a.shape[1]
    lower(matrix=a, bands=b, base=x, limit=limit, weights=[0.]*m+[-1.],
          adjustment=np.zeros(n))
    scale = np.max(abs(a), axis=1)
    scale[scale == 0] = 1
    t = a[:-1]/scale[:-1, None]
    box = b[:-1]/scale[:-1, None]
    box = (1-inset)*box+inset*box.mean(axis=1, keepdims=True)
    eye, zeros = np.eye(n), np.zeros_like(t)
    ub = np.block([[t, zeros], [-t, zeros], [eye, -eye], [-eye, -eye],
                   [np.zeros((1, n)), np.ones((1, n))]])
    fit = linprog(np.r_[a[-1]/scale[-1], np.zeros(n)], A_ub=ub,
                  b_ub=np.r_[box[:, 1], -box[:, 0], x, -x, limit-reserve],
                  A_eq=[np.r_[np.ones(n), np.zeros(n)]], b_eq=[1.],
                  options=dict(primal_feasibility_tolerance=1e-10,
                               dual_feasibility_tolerance=1e-10))
    if not fit.success:
        return dict(status="unresolved", reason=fit.message)
    y = fit.ineqlin.marginals
    weights = np.r_[(y[:m]-y[m:2*m])*scale[-1]/scale[:-1], -1.]
    adjustment = (y[2*m+n:-1]-y[2*m:2*m+n])*scale[-1]
    result = dict(weights=weights.tolist(), adjustment=adjustment.tolist())
    gap = lower(matrix=a, bands=b, base=x, limit=limit, **result)
    return dict(status="bounded_below", lower=str(gap), fractions=fit.x[:n].tolist(), **result)
