"""Directional modal bounds under exact receiver-node actions."""
from .film_loads import _vector


def load_bounds(*, size_m, xy_m, triangles, power_W, modes, response_m_W, divisions):
    """Bracket real linear objectives of any nonnegative surface power measure.

    Supply a conforming receiver triangulation. Each response row is a
    real linear combination of lateral cos(i π x/Lx) cos(j π y/Ly).
    Return outer ranges in metres plus feasible grid extrema and atoms.
    """
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.optimize import linprog

    xy, faces, b, a = map(np.asarray, (xy_m, triangles, power_W, response_m_W))
    if (not _vector(size_m, 2) or min(size_m) <= 0 or type(divisions) is not int or divisions < 1
            or xy.ndim != 2 or xy.shape[1] != 2 or xy.dtype.kind not in "fiu"
            or not np.isfinite(xy).all() or np.any(xy < 0) or np.any(xy > size_m)
            or faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu"
            or not faces.size or faces.min() < 0 or faces.max() >= len(xy)
            or len(np.unique(faces)) != len(xy) or b.shape != (len(xy),)
            or b.dtype.kind not in "fiu" or not np.isfinite(b).all() or min(b) < 0 or max(b) == 0
            or not isinstance(modes, (list, tuple)) or not modes
            or any(not _vector(r, 2) or any(type(i) is not int or i < 0 for i in r) for r in modes)
            or a.ndim != 2 or a.shape[1] != len(modes) or not a.size
            or a.dtype.kind not in "fiu" or not np.isfinite(a).all()):
        raise ValueError("need surface power, connected nodes, modal indices and real responses")
    vertices = xy.astype(float)[faces]
    if np.any(np.linalg.det(vertices[:, 1:]-vertices[:, :1]) == 0):
        raise ValueError("degenerate face")
    diameter2 = ((vertices-np.roll(vertices, 1, axis=1))**2).sum(axis=2).max()
    bary = np.array([(i, j, divisions-i-j) for i in range(divisions+1)
                     for j in range(divisions+1-i)], float)/divisions
    # A zero nodal action excludes every atom with a positive hat there.
    # Retain all feasible edges and isolated vertices as well as face interiors.
    row, col = np.nonzero(((b[faces] == 0).astype(float) @ bary.T) == 0)
    weights = bary[col]
    sites = (weights[:, None, :] @ vertices[row])[:, 0]
    basis = coo_matrix((weights.ravel(), (faces[row].ravel(), np.repeat(np.arange(len(row)), 3))),
                       shape=(len(xy), len(row))).tocsc()
    basis.eliminate_zeros()
    k = np.pi*np.asarray(modes)/size_m
    values = np.cos(np.outer(sites[:, 0], k[:, 0]))*np.cos(np.outer(sites[:, 1], k[:, 1]))
    # Product-to-sum gives a Hessian norm <= |k|² per mode. The
    # barycentric variance on one subtriangle is <= diameter²/3.
    remainder = (abs(a) @ (k*k).sum(axis=1))*diameter2/(6*divisions**2)
    total = b.astype(float).sum()
    normalized = b/total

    def minimize(c):
        scale = max(abs(c))
        scale = scale if scale else 1.
        objective = c/scale
        fit = linprog(objective, A_eq=basis, b_eq=normalized, method="highs",
                      options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
        if not fit.success or np.linalg.norm(basis @ fit.x-normalized, 1) > 1e-8 or min(fit.x) < -1e-10:
            raise ValueError("unresolved grid fit")
        dual = fit.eqlin.marginals
        low = dual @ normalized+min(objective-basis.T @ dual)
        if not np.isfinite(low) or abs(low-fit.fun) > 1e-7:
            raise ValueError("unresolved dual gap")
        keep = fit.x > 0
        return low*scale*total, dict(xy_m=sites[keep], power_W=fit.x[keep]*total,
                                     value_m=fit.fun*scale*total)

    rows = []
    for direction, slack in zip(a, remainder):
        c = values @ direction
        low, left = minimize(c)
        high, right = minimize(-c)
        right["value_m"] *= -1
        rows.append(dict(interval_m=[low-total*slack, -high+total*slack], curvature_m=total*slack,
                         minimum=left, maximum=right))
    return rows
