"""Monotone radial sampling of a clipped linear ramp on volume-weighted sites."""
from math import comb

import numpy as np


def directions(*, sites_nm, volumes_nm3, radius_nm, kink=.5):
    """Return dimensionless, mean-subtracted index slopes in input order.

    The unit ramp is zero up to kink*radius_nm and one at the surface.
    Use points relative to the sphere center. The sphere is represented
    by positive volume weights, normalized by their sum. Cluster radii
    to 12 decimal places in units of the outer radius. A moment fit that
    cannot be verified returns None for 'matched'.
    """
    from scipy.optimize import minimize

    points = np.asarray(sites_nm, float)
    v = np.asarray(volumes_nm3, float)
    if (v.ndim != 1 or not v.size or points.shape != (v.size, 3)
            or not np.all(np.isfinite(points)) or not np.all(v > 0)
            or not np.isfinite(v.sum()) or not 0 < radius_nm < np.inf or not 0 <= kink < 1):
        raise ValueError("expected finite points, positive volumes and radius, 0 <= kink < 1")
    r = np.linalg.norm(points, axis=1)/radius_nm
    if not np.all(r <= 1+1e-12):
        raise ValueError("site outside sphere")
    radii, ids = np.unique(r.round(12), return_inverse=True)
    weights = np.bincount(ids, weights=v/v.sum())
    if not np.all(weights > 0):
        raise ArithmeticError("unresolved shell volume")

    def integral(t, power):
        # Integral of 3 r^(2+power) ramp(r) dr, from 0 to t.
        # Integrate in t-kink to avoid cancellation for thin ramps.
        power = int(power)
        delta = np.maximum(0., t-kink)
        return 3/(1-kink)*sum(comb(power+2, j)*kink**(power+2-j)
                              *delta**(j+2)/(j+2) for j in range(power+3))

    mean = integral(1., 0)
    edges = np.cbrt(np.r_[0., np.cumsum(weights)])
    edges[-1] = 1.
    shells = np.diff(integral(edges, 0))/weights
    if (not 0 <= mean <= 1 or not np.all(np.diff(shells) >= -1e-12)
            or not np.all((shells >= -1e-12) & (shells <= 1+1e-12))
            or not abs(weights@shells-mean) <= 1e-10):
        raise ArithmeticError("unresolved ramp integral")

    powers = np.array([0, 2, 4])
    target = np.array([integral(1., p) for p in powers])-3*mean/(powers+3)
    moments = radii**powers[:, None]*weights
    sampled = np.maximum(0., np.minimum(1., r)-kink)/(1-kink)-mean
    result = dict(point=sampled, shell=shells[ids]-mean, matched=None, target=target)
    if len(weights) < 3:
        return result
    fit = minimize(lambda x: .5*weights@((x-shells)**2), shells,
                   jac=lambda x: weights*(x-shells), method="SLSQP",
                   bounds=[(0, 1)]*len(weights),
                   constraints=[dict(type="eq", fun=lambda x: moments@(x-mean)-target,
                                     jac=lambda x: moments),
                                dict(type="ineq", fun=np.diff)],
                   options=dict(ftol=1e-13, maxiter=200))
    y = fit.x[ids]-mean
    residual = (r**powers[:, None]*v/v.sum())@y-target
    if (fit.success and np.all(abs(residual) <= 1e-10)
            and np.all(np.diff(fit.x) >= -1e-12) and min(fit.x) >= 0 and max(fit.x) <= 1):
        result["matched"] = y
    return result
