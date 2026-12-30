"""Witness and separation brackets on a fixed source table."""
from fractions import Fraction as Q
import numpy as np
from .source_separator import separate


def bracket(*, training, target, tolerance, observations, reference, base, relative=None):
    """Minimize worst held relative error, or L1 at a specified relative budget.

    Training and observation rows act on nonnegative unit fractions.
    Targets, coefficients, tolerances and baseline fractions are binary64.
    """
    from scipy.optimize import linprog
    from scipy.sparse import eye, hstack, vstack, csr_matrix

    a, b, c, t, p = [np.asarray(v, float) for v in
                     (training, target, observations, reference, base)]
    n = p.size
    if (p.shape != (n,) or not n or np.any(p < 0) or a.shape != (b.size, n)
            or c.shape != (t.size, n) or b.ndim != 1 or t.ndim != 1 or not len(t)
            or not len(b) or np.any(t == 0) or not 0 <= tolerance < np.inf
            or (relative is not None and not 0 <= relative < np.inf)
            or not all(np.isfinite(v).all() for v in (a, b, c, t, p))):
        raise ValueError("invalid training, held responses or baseline")
    # Propose a solution with exact training equations. Check the
    # serialized candidate after exact normalization, including every band.
    eq = np.vstack([np.ones(n), a])
    scale = np.max(abs(c), axis=1)
    scale[scale == 0] = 1
    held = np.vstack([c, -c])/np.tile(scale, 2)[:, None]
    rhs = np.r_[t, -t]/np.tile(scale, 2)
    if relative is None:
        cost = np.r_[np.zeros(n), 1.]
        ub = csr_matrix(np.column_stack([held, -abs(rhs)]))
    else:
        cost = np.r_[np.zeros(n), np.ones(n)]
        # Inset only for candidate generation.
        rhs += max(0., relative-1e-7)*abs(rhs)
        ident = eye(n)
        ub = vstack([hstack([csr_matrix(held), csr_matrix(held.shape)]),
                     hstack([ident, -ident]), hstack([-ident, -ident])])
        rhs = np.r_[rhs, p, -p]
    eq = hstack([csr_matrix(eq), csr_matrix((len(eq), len(cost)-n))])
    fit = linprog(cost, A_ub=ub, b_ub=rhs, A_eq=eq, b_eq=np.r_[1., b],
                  options={"primal_feasibility_tolerance": 1e-10,
                           "dual_feasibility_tolerance": 1e-10})
    if not fit.success:
        return dict(status="unresolved")
    raw = np.maximum(fit.x[:n], 0).tolist()
    total = sum(map(Q, raw))
    if not total:
        return dict(status="unresolved")
    x = [Q(v)/total for v in raw]

    def evaluate(row):
        return sum(Q(float(w))*v for w, v in zip(row, x) if v)

    train = max(abs(evaluate(row)-Q(float(v))) for row, v in zip(a, b))
    error = max(abs(evaluate(row)/Q(float(v))-1) for row, v in zip(c, t))
    distance = sum(abs(v-Q(float(w))) for v, w in zip(x, p))
    if train > Q(float(tolerance)) or (relative is not None and error > Q(float(relative))):
        return dict(status="unresolved")
    upper = error if relative is None else distance
    record = dict(status="witness", raw=raw, upper=str(upper), training_error=str(train),
                  relative_error=str(error), l1=str(distance), lower=0.)
    for epsilon in (1e-6, 1e-4, 1e-2):
        lower = float(upper)-epsilon
        if lower <= 0:
            continue
        bound = lower if relative is None else relative
        # Expand outward through both multiplication and addition.
        width = np.nextafter(abs(t)*bound, np.inf)
        bounds = np.nextafter(np.vstack([b[:, None]+np.array([-tolerance, tolerance]),
                                        np.column_stack([t-width, t+width])]), [-np.inf, np.inf])
        args = {} if relative is None else dict(base=p, limit=lower)
        cert = separate(matrix=np.vstack([a, c]), bands=bounds, **args)
        if cert["status"] == "excluded":
            record.update(lower=lower, certificate=cert, status="bracketed")
            break
    return record
