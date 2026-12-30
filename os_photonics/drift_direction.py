"""Joint film and calibration discrimination with two drifting bias modes."""
from itertools import combinations, product
import numpy as np


def _nearest(a, z):
    # An optimum on a box lies in the interior of some face. Include
    # vertices and lower-dimensional faces for nonunique least squares.
    candidates = []
    for mask in product((-2., 0., 2.), repeat=2):
        d = np.array(mask)
        free = d == 0
        if free.any():
            d[free] = np.linalg.lstsq(a[:, free], -z-a@d, rcond=None)[0]
        if np.max(abs(d)) <= 2:
            candidates.append((float(np.linalg.norm(z+a@d)), d))
    return min(candidates, key=lambda pair: pair[0])


def compare(*, predictions, covariance, coefficients, training, shift, radius, tolerance):
    """Uniform joint separation over drift directions of specified length."""
    p, cov, b = [np.asarray(x, float) for x in (predictions, covariance, coefficients)]
    if (p.ndim != 2 or len(p) < 2 or type(training) is not int or not 0 < training < p.shape[1]
            or cov.shape != (p.shape[1],)*2 or b.shape != (p.shape[1], 2)
            or not all(np.isfinite(x).all() for x in (p, cov, b)) or not np.array_equal(cov, cov.T)
            or not 0 < shift < np.inf or not 0 <= radius < np.inf or not 0 <= tolerance < np.inf):
        raise ValueError("invalid training, coefficients, covariance or budgets")
    root = np.linalg.cholesky(cov)
    a = np.linalg.solve(root, b)
    rows = []
    for i, j in combinations(range(len(p)), 2):
        z = np.linalg.solve(root, p[i]-p[j])
        distance, d = _nearest(a[:training], z[:training])
        rows.append(dict(pair=[i, j], distance=distance, first_factor=(d/2).tolist(),
                         midpoint=((p[i, :training]+p[j, :training])/2).tolist()))
    train = min(r["distance"] for r in rows)
    change = b.copy()
    change[:training] = 0.
    h = np.linalg.solve(root, change)
    remove = np.linalg.lstsq(a, h, rcond=None)[0]
    _, singular, vh = np.linalg.svd(h-a@remove, full_matrices=False)
    delta = shift*vh[-1]
    lower = float(shift*singular[-1])
    upper, d = _nearest(a, h@delta)
    midpoint = p[0]+change@delta/2
    if not np.isfinite([train, lower, upper]).all() or not np.isfinite(midpoint).all():
        raise ArithmeticError("unresolved design scale")
    if min(train, upper) < 2*radius-tolerance:
        status = "overlap"
    elif min(train, lower) > 2*radius+tolerance:
        status = "separated"
    else:
        status = "unresolved"
    return dict(status=status, training_distance=train, training_pairs=rows,
                drift_lower=lower, drift_upper=upper, drift_vector=delta.tolist(),
                first_factor=(d/2).tolist(), midpoint=midpoint.tolist())


def repeated(*, covariance, training, repeats, shared):
    """Covariance of two stage means for exchangeable repeated blocks."""
    c = np.asarray(covariance, float)
    if (c.ndim != 2 or c.shape[0] != c.shape[1] or not np.array_equal(c, c.T)
            or not np.isfinite(c).all() or type(training) is not int or not 0 < training < len(c)
            or np.any(c[:training, training:]) or len(repeats) != 2 or len(shared) != 2):
        raise ValueError("need two independent covariance blocks")
    result = c.copy()
    for region, n, rho in zip((slice(training), slice(training, None)), repeats, shared):
        if type(n) is not int or n < 1 or not 0 <= rho <= 1:
            raise ValueError("invalid repeats or shared fraction")
        result[region, region] *= rho+(1-rho)/n
    return result
