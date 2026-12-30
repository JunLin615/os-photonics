"""Nonnegative cubature adjustment on cubic sphere grids. NumPy and SciPy."""
from itertools import combinations_with_replacement, permutations
from math import comb, prod, pi

import numpy as np
from scipy.optimize import lsq_linear


def _moment(alpha, power):
    # Uniform angular average of a product of even direction cosines.
    degree = sum(alpha)
    angular = prod(prod(range(1, a, 2)) for a in alpha)/prod(range(1, degree+2, 2))
    # t=2r-1 gives a positive binomial sum for the radial integral.
    radial = sum(comb(degree+2, k)/(power+1+k) for k in range(degree+3))/2**(degree+3)
    return 4*pi*angular*radial


def adjust(*, points_nm, volumes_nm3, radius_nm, degrees, power, cap, penalty=1e-6):
    """Fit orbit-constant multipliers for ramp^power times homogeneous moments.

    Input axes are the cubic grid axes. Only permutation-averaged even
    monomials are fitted. The reported residual checks every monomial
    with even exponents separately. Odd moments require reflection symmetry.
    """
    p = np.asarray(points_nm, float)
    w = np.asarray(volumes_nm3, float)
    degrees = tuple(degrees)
    if (p.shape != (len(w), 3) or w.ndim != 1 or not len(w) or not np.all(w > 0)
            or not np.isfinite(p).all() or not np.isfinite(w).all()
            or not np.isfinite([radius_nm, cap, penalty]).all()
            or radius_nm <= 0 or cap < 1 or penalty <= 0
            or type(power) is not int or not 1 <= power <= 12 or not degrees
            or any(type(d) is not int or d % 2 or not 0 <= d <= 20 for d in degrees)
            or len(set(degrees)) != len(degrees)):
        raise ValueError("expected positive volumes, radius, penalty and distinct even degrees 0–20")
    x = p/radius_nm
    r = np.linalg.norm(x, axis=1)
    if np.any(r > 1+1e-12) or not np.any(r > .5):
        raise ValueError("expected sites inside ball and at least one in shell")
    _, orbit = np.unique(np.round(np.sort(abs(x), axis=1), 12), axis=0, return_inverse=True)
    orbit = orbit.ravel()
    count = int(orbit.max())+1
    weights = w/radius_nm**3*np.maximum(0, 2*r-1)**power
    rows, checks = [], []
    for d in degrees:
        for a in combinations_with_replacement(range(0, d+1, 2), 3):
            if sum(a) != d:
                continue
            group = []
            for b in sorted(set(permutations(a))):
                values = np.prod(x**b, axis=1)*weights/_moment(b, power)
                group.append(np.bincount(orbit, weights=values, minlength=count))
            rows.append(np.mean(group, axis=0))
            checks.extend(group)
    matrix = np.vstack([rows, penalty*np.eye(count)])
    target = np.r_[np.ones(len(rows)), penalty*np.ones(count)]
    fit = lsq_linear(matrix, target, bounds=(0., cap), method="bvls")
    if not fit.success or not np.isfinite(fit.x).all():
        raise ArithmeticError("unresolved weight adjustment")
    factors = fit.x[orbit]
    return dict(weights_nm3=w*factors, factors=factors, orbits=count,
                relative_residual=float(np.max(abs(np.asarray(checks)@fit.x-1))))
