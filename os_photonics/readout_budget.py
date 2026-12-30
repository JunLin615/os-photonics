"""Minimum uniform budget to admit a signed projection at or below a threshold."""
from fractions import Fraction
import numpy as np
from .source_separator import verify


def bound(*, problem, rows, profiles, weights, adjustment):
    """Exact lower budget in the zero-budget table's readout units.

    Training rows precede detector rows. Last row is a signed projection
    band. The input bands must already pay both tails at zero budget.
    """
    if (type(profiles) is not int or profiles < 1 or not 0 <= rows < len(weights)-1
            or len(adjustment) != len(problem["base"])
            or len(problem["matrix"][0]) != profiles*len(adjustment)):
        raise ValueError("invalid source blocks or readout rows")
    base = np.pad(np.asarray(problem["base"], float), (0, len(adjustment)*(profiles-1)))
    gap = verify(**dict(problem, base=base), weights=weights, adjustment=np.tile(adjustment, profiles))
    norm = sum(abs(Fraction(float(w))) for w in weights[rows:-1])
    if not norm:
        raise ValueError("no weighted detectors")
    return max(Fraction(0), gap/norm)


def search(*, problem, rows, profiles, inset, reserve, guard):
    """Search for dual weights and an unverified source candidate.

    Inset training by a fraction, reserve absolute movement and lower
    the projection threshold by guard for witness search only.
    """
    from scipy.optimize import linprog

    a, b, base = [np.array(problem[k], float) for k in ("matrix", "bands", "base")]
    m, n = a.shape
    sites = len(base)
    if (not 0 <= inset < 1 or not 0 <= reserve <= problem["limit"] or guard < 0
            or type(profiles) is not int or n != profiles*sites or not 0 <= rows < m-1):
        raise ValueError("invalid offsets or shape")
    scale = abs(a).max(axis=1)
    scale[scale == 0.] = 1.
    unit = max(scale[rows:-1])
    b[:rows] += inset*(b[:rows].mean(axis=1, keepdims=True)-b[:rows])
    b[-1, 1] -= guard
    limits = b/scale[:, None]
    cols = a/scale[:, None]
    budget = np.zeros((m, 1))
    budget[rows:-1, 0] = -unit/scale[rows:-1]
    eye, zero = np.eye(sites), np.zeros((m, sites))
    totals, blank = np.tile(eye, profiles), np.zeros((sites, 1))
    lhs = np.block([[cols, zero, budget], [-cols, zero, budget],
                    [totals, -eye, blank], [-totals, -eye, blank],
                    [np.zeros((1, n)), np.ones((1, sites)), np.zeros((1, 1))]])
    fit = linprog(np.r_[np.zeros(n+sites), 1.], A_ub=lhs,
                  b_ub=np.r_[limits[:, 1], -limits[:, 0], base, -base, problem["limit"]-reserve],
                  A_eq=[np.r_[np.ones(n), np.zeros(sites+1)]], b_eq=[1.],
                  options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
    if not fit.success:
        return dict(status="unresolved", reason=fit.message)
    y = fit.ineqlin.marginals
    weights = (y[:m]-y[m:2*m])*unit/scale
    adjustment = (y[2*m+sites:-1]-y[2*m:2*m+sites])*unit
    result = dict(weights=weights.tolist(), adjustment=adjustment.tolist())
    value = bound(problem=problem, rows=rows, profiles=profiles, **result) if any(weights[rows:-1]) else 0
    return dict(status="bounded_below", lower=str(value), fractions=fit.x[:n].tolist(), **result)
