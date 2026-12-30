"""Minimum L1 movement of site totals subject to fixed observation bands."""
from fractions import Fraction
import numpy as np
from .source_separator import verify


def lower(*, matrix, bands, base, profiles, weights, adjustment):
    """Replay a rational movement lower bound from arbitrary dual estimates."""
    n = len(base)
    if (type(profiles) is not int or profiles < 1 or len(adjustment) != n
            or np.shape(matrix) != (len(bands), n*profiles)):
        raise ValueError("expected profile blocks with one column per site")
    gap = verify(matrix=matrix, bands=bands, weights=weights, limit=0.,
                 base=np.pad(np.asarray(base, float), (0, n*(profiles-1))),
                 adjustment=np.tile(adjustment, profiles))
    norm = max(abs(Fraction(float(v))) for v in adjustment)
    return max(Fraction(0), gap/norm) if norm else Fraction(0)


def search(*, matrix, bands, base, profiles, inset=0.):
    """Minimize movement numerically. Replay the primal candidate separately."""
    from scipy.optimize import linprog

    a, b, x = [np.asarray(v, float) for v in (matrix, bands, base)]
    if not 0 <= inset < 1:
        raise ValueError("inset must be in [0, 1)")
    lower(matrix=a, bands=b, base=x, profiles=profiles,
          weights=np.zeros(len(a)), adjustment=np.zeros_like(x))
    m, n = a.shape
    sites = len(x)
    scale = np.max(abs(a), axis=1)
    scale[scale == 0] = 1.
    t = a/scale[:, None]
    box = (b+inset*(b.mean(axis=1, keepdims=True)-b))/scale[:, None]
    eye, zero = np.eye(sites), np.zeros((m, sites))
    totals = np.tile(eye, profiles)
    lhs = np.block([[t, zero], [-t, zero], [totals, -eye], [-totals, -eye]])
    fit = linprog(np.r_[np.zeros(n), np.ones(sites)], A_ub=lhs,
                  b_ub=np.r_[box[:, 1], -box[:, 0], x, -x],
                  A_eq=[np.r_[np.ones(n), np.zeros(sites)]], b_eq=[1.],
                  options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
    if not fit.success:
        return dict(status="unresolved", reason=fit.message)
    y = fit.ineqlin.marginals
    weights = (y[:m]-y[m:2*m])/scale
    adjustment = y[2*m+sites:]-y[2*m:2*m+sites]
    result = dict(weights=weights.tolist(), adjustment=adjustment.tolist())
    value = lower(matrix=a, bands=b, base=x, profiles=profiles, **result)
    return dict(status="bounded_below", lower=str(value), fractions=fit.x[:n].tolist(), **result)
