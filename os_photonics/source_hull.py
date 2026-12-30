"""Common separating weights over a convex hull of response tables."""
import numpy as np
from .source_separator import verify


def separate(*, vertices, bands, base, limit):
    """Exclude all unit-mass mixtures in an L1 ball for all convex combinations.

    Vertices have axes (vertex, observable, source). The bands are shared.
    Every vertex must pass exact replay with identical observable weights.
    Per-vertex movement adjustments are auxiliary and may differ.
    """
    from scipy.optimize import linprog
    from scipy.sparse import block_diag, csr_matrix, eye, hstack, vstack

    a, b, x = [np.asarray(v, float) for v in (vertices, bands, base)]
    if a.ndim != 3 or min(a.shape) < 1 or not np.isfinite(a).all():
        raise ValueError("expected finite response vertices")
    count, m, n = a.shape
    verify(matrix=a[0], bands=b, weights=np.zeros(m), base=x, limit=limit,
           adjustment=np.zeros(n))
    scale = np.max(abs(a), axis=(0, 2))
    scale[scale == 0] = 1.
    # Unknowns shared by all vertices: positive/negative weights and gap.
    # Local unknowns: adjustment z, its infinity norm bound, and t >=
    # max_j (y A[:,j] - z[j]). Require gap + z·base + norm*limit + t
    # <= minimum weighted observation over the common bands.
    req = csr_matrix(np.r_[-b[:, 0]/scale, b[:, 1]/scale, 1.])
    shared = []
    for matrix in a:
        cols = (matrix/scale[:, None]).T
        shared.extend([csr_matrix(np.column_stack((cols, -cols, np.zeros(n)))),
                       csr_matrix((2*n, 2*m+1)), req])
    one = csr_matrix(-np.ones((n, 1)))
    zero = csr_matrix((n, 1))
    local = vstack([hstack([-eye(n), zero, one]), hstack([eye(n), one, zero]),
                    hstack([-eye(n), one, zero]), csr_matrix(np.r_[x, limit, 1.])])
    lhs = hstack([vstack(shared), block_diag([local]*count)])
    norm = np.r_[np.ones(2*m), np.zeros(1+(n+2)*count)]
    objective = np.zeros_like(norm)
    objective[2*m] = -1
    fit = linprog(objective, A_ub=vstack([lhs, csr_matrix(norm)]),
                  b_ub=np.r_[np.zeros(lhs.shape[0]), 1.],
                  bounds=[(0, None)]*(2*m)+[(None, None)]*(len(norm)-2*m),
                  options=dict(primal_feasibility_tolerance=1e-10,
                               dual_feasibility_tolerance=1e-10))
    if not fit.success:
        return dict(status="unresolved", reason=fit.message)
    weights = (fit.x[:m]-fit.x[m:2*m])/scale
    adjustments = fit.x[2*m+1:].reshape(count, n+2)[:, :n]
    gaps = [verify(matrix=matrix, bands=b, weights=weights, base=x, limit=limit, adjustment=z)
            for matrix, z in zip(a, adjustments)]
    return dict(status="excluded" if min(gaps) > 0 else "unresolved", gaps=list(map(str, gaps)),
                weights=weights.tolist(), adjustments=adjustments.tolist())
