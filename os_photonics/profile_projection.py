"""Moment matching of continuous perturbation profiles for site sensitivities."""
from itertools import product

import numpy as np


def project(*, sites_nm, volumes_nm3, samples, points_nm, weights_nm3, values,
            degree, center_nm, radius_nm):
    """Minimize weighted change from samples subject to polynomial moments.

    Values and samples are complex scalar perturbations. Weights must be
    positive. Returns effective site values for derivative contractions.
    No range, sign or passivity constraint is imposed on these values.
    """
    center = np.asarray(center_nm, dtype=float)
    if (type(degree) is not int or not 0 <= degree <= 8 or center.shape != (3,)
            or not np.isfinite(center).all() or not np.isfinite(radius_nm) or radius_nm <= 0):
        raise ValueError("use degree 0–8, a finite center and positive radius")
    powers = [p for p in product(range(degree+1), repeat=3) if sum(p) <= degree]

    def table(points, weights, profile):
        x = np.asarray(points, dtype=float)
        w = np.asarray(weights, dtype=float)
        g = np.asarray(profile, dtype=complex)
        if (w.ndim != 1 or not w.size or x.shape != (w.size, 3) or g.shape != w.shape
                or not np.all(w > 0) or not all(np.isfinite(a).all() for a in (x, w, g))):
            raise ValueError("expected finite triples, positive volumes and scalar profiles")
        t = (x-center)/radius_nm
        if np.any(np.linalg.norm(t, axis=1) > 1+1e-12):
            raise ValueError("outside projection sphere")
        factors = t[:, :, None]**np.arange(degree+1)
        basis = np.column_stack([factors[:, 0, i]*factors[:, 1, j]*factors[:, 2, k]
                                 for i, j, k in powers])
        return basis, w, g

    B, w, g = table(sites_nm, volumes_nm3, samples)
    T, v, h = table(points_nm, weights_nm3, values)
    desired = T.T@(v*h)
    root = np.sqrt(w)
    # B.T sqrt(W) y = residual, with y = sqrt(W) (effective - g).
    y, _, rank, singular = np.linalg.lstsq(B.T*root, desired-B.T@(w*g), rcond=None)
    if rank != len(powers):
        raise ValueError("site basis does not span the requested moments")
    projected = g+y/root
    achieved = B.T@(w*projected)
    if not np.isfinite(achieved).all():
        raise ArithmeticError("unresolved profile moments")
    return dict(effective=projected, powers=powers, target=desired, achieved=achieved,
                condition=float(singular[0]/singular[-1]),
                rms_change=float(np.linalg.norm(y)/np.sqrt(w.sum())))
