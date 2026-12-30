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


def passive_sites(*, sites_nm, volumes_nm3, sampled_index, points_nm, weights_nm3,
                  index, host_index, degree, center_nm, radius_nm):
    """Project permittivity contrast and take the passive square root.

    Returns numerical site indices. No constraint on the fitted real-index
    range is imposed. Extrapolation is relative to supplied quadrature data.
    """
    n, g = np.asarray(index, complex), np.asarray(sampled_index, complex)
    if (np.ndim(host_index) or not np.isfinite(host_index)
            or host_index.real <= 0 or host_index.imag < 0
            or any(not np.all((v.real > 0) & (v.imag >= 0)) for v in (n, g))):
        raise ValueError("expected passive positive-index materials")
    ref = complex(host_index)**2
    fit = project(sites_nm=sites_nm, volumes_nm3=volumes_nm3, samples=g*g-ref,
                  points_nm=points_nm, weights_nm3=weights_nm3, values=n*n-ref,
                  degree=degree, center_nm=center_nm, radius_nm=radius_nm)
    result = np.sqrt(ref+fit["effective"])
    if not np.all((result.real > 0) & (result.imag >= 0) & np.isfinite(result)):
        raise ArithmeticError("projected indices outside passive positive branch")
    outside = np.maximum(0., np.maximum(n.real.min()-result.real, result.real-n.real.max()))
    return dict(indices=result, real_extrapolation=outside,
                condition=fit["condition"], rms_epsilon_change=fit["rms_change"])
