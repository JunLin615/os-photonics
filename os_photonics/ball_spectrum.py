"""Least-squares reconstruction and Fourier integration on a solid ball."""
from itertools import product
from math import factorial, pi

import numpy as np
from scipy.special import spherical_jn


def powers(degree):
    if type(degree) is not int or not 0 <= degree <= 10:
        raise ValueError("expected polynomial degree 0 through 10")
    return [a for a in product(range(degree+1), repeat=3) if sum(a) <= degree]


def moments(q, degree):
    """Integrals of u**alpha exp(-i q.u) on the unit ball, in powers() order."""
    q = np.asarray(q, dtype=float)
    if q.ndim != 2 or q.shape[1] != 3 or not np.isfinite(q).all():
        raise ValueError("expected finite dimensionless frequency triples")
    alpha = powers(degree)
    t = np.linalg.norm(q, axis=1)
    radial = {}
    for n in range(1, degree+2):
        # j_n(t)/t**n is regular at zero.
        small = t < 1e-4
        ratio = np.empty_like(t)
        ratio[small] = (1-t[small]**2/(4*n+6))/np.prod(np.arange(1, 2*n+2, 2))
        ratio[~small] = spherical_jn(n, t[~small])/t[~small]**n
        radial[n] = 4*pi*ratio
    out = np.zeros((len(q), len(alpha)), complex)
    # Each pair of derivatives on the same axis contributes a Kronecker
    # delta, replacing two q factors and removing one radial derivative.
    for col, a in enumerate(alpha):
        for pairs in product(*(range(v//2+1) for v in a)):
            b = sum(pairs)
            term = (-1j)**sum(a)*(-1)**b*radial[1+sum(a)-b]
            for x, v, count in zip(q.T, a, pairs):
                left = v-2*count
                ways = factorial(v)//(2**count*factorial(count)*factorial(left))
                term *= ways*x**left
            out[:, col] += term
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite Fourier moment")
    return out


def spectrum(*, points_nm, radius_nm, density, weights, wavevectors_per_nm, degree):
    """Transform fitted complex density columns on an origin-centred sphere.

    Result is integral of density times exp(-i k.r) in nm³ times density.
    Weights are positive relative sample weights. No 2π in k conversion.
    """
    p = np.asarray(points_nm, float)
    w = np.asarray(weights, float)
    y = np.asarray(density, complex)
    if (w.ndim != 1 or p.shape != (len(w), 3) or y.ndim != 2 or len(y) != len(w)
            or not y.size or not np.all(w > 0) or not np.isfinite(radius_nm)
            or radius_nm <= 0 or not all(np.isfinite(v).all() for v in (p, w, y))
            or np.any(np.linalg.norm(p, axis=1) > radius_nm*(1+1e-12))):
        raise ValueError("expected finite interior samples with positive weights and radius")
    basis = np.prod((p[:, None, :]/radius_nm)**np.array(powers(degree)), axis=2)
    root = np.sqrt(w/w.max())[:, None]
    coeff, _, rank, s = np.linalg.lstsq(root*basis, root*y, rcond=None)
    if rank != basis.shape[1] or s[0]/s[-1] > 1e8:
        raise ArithmeticError("unresolved polynomial fit")
    q = np.asarray(wavevectors_per_nm, float)*radius_nm
    transformed = radius_nm**3*(moments(q, degree)@coeff)
    if not np.isfinite(transformed).all():
        raise ArithmeticError("nonfinite integrated density")
    return transformed, float(s[0]/s[-1])
