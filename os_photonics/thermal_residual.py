"""Signed projection budget for a uniform cubic finite-volume grid."""
from fractions import Fraction as Q
import numpy as np


def _integers(values):
    ratios = [float(x).as_integer_ratio() for x in values]
    scale = max(d for _, d in ratios)
    return np.array([a*(scale//d) for a, d in ratios], dtype=object), scale


def _laplace(values, n):
    u = values.reshape((n,)*3, order="F")
    out = np.zeros_like(u)
    for axis in range(3):
        x, y = (np.moveaxis(v, axis, 0) for v in (u, out))
        delta = x[1:]-x[:-1]
        y[1:] += delta
        y[:-1] -= delta
    out[:, :, 0] += 2*u[:, :, 0]
    return out.ravel(order="F")


def budget(*, n, conductance_W_K, power_W, rise_K, basis, eigenvalue, reported_K):
    """Check x-fastest cubic data, z-min bath and otherwise insulated.

    eigenvalue is dimensionless (including pitch squared). rise_K is
    the already subtracted temperature vector. Each basis column is
    averaged over all cells. Exact binary64 arithmetic until reporting.
    """
    g = float(conductance_W_K)
    p, t, b, e, y = (np.asarray(v, float) for v in
                     (power_W, rise_K, basis, eigenvalue, reported_K))
    if (type(n) is not int or n < 2 or not 0 < g < np.inf or p.shape != (n**3,)
            or t.shape != p.shape or b.shape != (len(p), e.size) or not e.size
            or e.ndim != 1 or y.shape != e.shape or np.any(e <= 0)
            or not all(np.isfinite(v).all() for v in (p, t, b, e, y))):
        raise ValueError("invalid cubic grid, conductance or projection")
    p, sp = _integers(p)
    t, st = _integers(t)
    lap = _laplace(t, n)
    rows = []
    for column, lam, reading in zip(b.T, e, y):
        v, sv = _integers(column)
        # Symmetry gives v^T L t = (L v)^T t exactly.
        exact = Q(int(v@t), st*sv*n**3)
        projected = Q(int(v@lap), st*sv*n**3)/Q(float(lam))
        source = Q(int(v@p), sp*sv*n**3)/Q(g)/Q(float(lam))
        rows.append(dict(source_K=float(source), residual_K=float(projected-source),
                         basis_K=float(exact-projected), reduction_K=float(Q(float(reading))-exact)))
    return rows
