"""Individual Jones quadratic extrema with both incident norms fixed."""
import numpy as np


def _maximize(a, p):
    if not a.any():
        return 0., np.array([np.sqrt(p), 0, np.sqrt(1-p), 0], complex)
    if p in (0, 1):
        single = np.zeros(4, complex)
        arm = slice(0, 2) if p == 1 else slice(2, 4)
        values, vectors = np.linalg.eigh(a[arm, arm])
        single[arm] = vectors[:, -1]
        return values[-1], single

    constraint = np.diag([1-p, 1-p, -p, -p])
    # Outside this symmetric bracket the largest eigenvalue is larger
    # than at zero by testing a pure arm in the favorable subspace.
    right = 3/min(p, 1-p)
    left = -right
    for _ in range(80):
        t = (left+right)/2
        values, vectors = np.linalg.eigh(a-t*constraint)
        v = vectors[:, -1]
        if np.vdot(v, constraint@v).real > 0:
            left = t
        else:
            right = t
    # At a cusp, mix two extremal constraint directions within the
    # leading eigenspace before normalizing each arm exactly.
    top = vectors[:, values >= values[-1]-1e-12]
    weights, basis = np.linalg.eigh(top.conj().T@constraint@top)
    lo, hi = weights[0], weights[-1]
    if lo < 0 < hi:
        v = top@(np.sqrt(hi)*basis[:, 0]+np.sqrt(-lo)*basis[:, -1])
    else:
        v = top@basis[:, np.argmin(abs(weights))]
    for arm, target in ((v[:2], p), (v[2:], 1-p)):
        length = np.linalg.norm(arm)
        if not length:
            arm[0] = np.sqrt(target)
        else:
            arm *= np.sqrt(target)/length
    return values[-1], v


def extrema(*, matrix, squared_norm, forward_fraction):
    """Return numerical dual values and feasible inputs for one Hermitian form."""
    a = np.asarray(matrix, complex)
    if (a.shape != (4, 4) or not np.isfinite(a).all() or not np.array_equal(a, a.conj().T)
            or not 0 < squared_norm < np.inf or not 0 <= forward_fraction <= 1):
        raise ValueError("expected finite Hermitian form, positive norm and valid fraction")
    scale = np.max(np.abs(a)) or 1.
    result = {}
    for name, sign in (("minimum", -1), ("maximum", 1)):
        dual, v = _maximize(sign*(a/scale), forward_fraction)
        v = np.sqrt(squared_norm)*v
        achieved = np.vdot(v, a@v).real
        outer = sign*dual*squared_norm*scale
        if not np.isfinite([outer, achieved]).all():
            raise ArithmeticError("nonfinite split optimum")
        result[name] = dict(outer=outer, achieved=achieved, input_xy=v,
                            signed_gap=sign*(outer-achieved))
    return result


def interval(*, matrix, squared_norm, forward_fraction):
    """Individual bounds when the forward share lies in a closed interval.

    The joint numerical range of the Hermitian response and the
    forward-arm projector is convex. Thus a free optimum outside
    the specified band can be replaced by the nearest boundary optimum.
    """
    lo, hi = forward_fraction
    a = np.asarray(matrix, complex)
    if (a.shape != (4, 4) or not np.isfinite(a).all() or not np.array_equal(a, a.conj().T)
            or not 0 < squared_norm < np.inf or not 0 <= lo <= hi <= 1):
        raise ValueError("expected finite Hermitian form, positive norm and ordered interval")
    values, vectors = np.linalg.eigh(a)
    result = {}
    for name, i, sign in (("minimum", 0, -1), ("maximum", -1, 1)):
        v = vectors[:, i]
        p = np.linalg.norm(v[:2])**2
        if p < lo or p > hi:
            p = lo if p < lo else hi
            out = extrema(matrix=a, squared_norm=squared_norm, forward_fraction=p)[name]
        else:
            v = np.sqrt(squared_norm)*v
            achieved = np.vdot(v, a@v).real
            outer = values[i]*squared_norm
            if not np.isfinite([outer, achieved]).all():
                raise ArithmeticError("nonfinite free optimum")
            out = dict(outer=outer, achieved=achieved, input_xy=v,
                       signed_gap=sign*(outer-achieved))
        result[name] = dict(out, fraction=p)
    return result
