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


def compare(*, predictions, covariance, coefficients, training, shift, radius, tolerance, drift_coefficients=None):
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
    if drift_coefficients is None:
        change = b.copy()
        change[:training] = 0.
    else:
        change = np.asarray(drift_coefficients, float)
        if change.shape != b.shape or not np.isfinite(change).all() or np.any(change[:training]):
            raise ValueError("drift must vanish on training rows")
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


def equal_budget(*, report, shared, radius, tolerance):
    """Equal repeats with the same exchangeable fraction in both stages.

    report must be from compare at one repeat. The ceiling applies
    even if repeat counts in the two blocks are different.
    """
    from math import floor, sqrt

    if not 0 <= shared <= 1 or not 0 < radius < np.inf or not 0 <= tolerance < 2*radius:
        raise ValueError("invalid shared fraction, radius or margin")
    lo = min(report["training_distance"], report["drift_lower"])
    hi = min(report["training_distance"], report["drift_upper"])
    if not 0 <= lo <= hi+tolerance < np.inf:
        raise ValueError("inconsistent separation bounds")
    result = dict(status="unresolved", repeats=None)
    if hi < (2*radius-tolerance)*sqrt(shared):
        return dict(result, status="overlap_at_limit")
    threshold = (lo/(2*radius+tolerance))**2
    if threshold <= shared:
        return result
    n = max(1, floor((1-shared)/(threshold-shared))+1)
    if n > 2**52:
        return result
    actual = lo/sqrt(shared+(1-shared)/n)
    previous = hi/sqrt(shared+(1-shared)/(n-1)) if n > 1 else None
    minimal = previous is None or previous < 2*radius-tolerance
    if actual <= 2*radius+tolerance:
        return result
    return dict(status="minimum" if minimal else "sufficient", repeats=n,
                distance_lower=actual, previous_upper=previous)
