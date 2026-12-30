"""Separate two signed azimuthal index profiles in a circular shell series."""
import numpy as np
from .vector_shell import replay


def separate(*, series, windings, weights, degree=None):
    """Weight a sum of two distinct winding profiles, returning a new series.

    The nominal profile must be their sum, with fixed radial and polar
    dependence for each. Weights are complex relative to those components.
    The caller must independently check the new index and truncation.
    """
    a, b = windings
    x, y = map(complex, weights)
    if (type(a) is not int or type(b) is not int or a == b or not np.isfinite([x, y]).all()):
        raise ValueError("use distinct integer windings and finite complex weights")
    order = series["order"]
    if degree is None:
        degree = len(series["boundaries"])-1
    if type(degree) is not int or not 0 <= degree < len(series["boundaries"]):
        raise ValueError("degree outside stored series")
    if series["azimuth"] <= 2*order+degree*max(abs(a), abs(b)):
        raise ValueError("increase angular sampling to avoid winding aliases")
    m = np.concatenate([np.arange(-l, l+1) for l in range(1, order+1)])
    terms = series["boundaries"][:degree+1]
    output = np.zeros_like(terms)
    # k factors, i with winding a and the rest with b.
    # m-spin = i*a+(k-i)*b identifies the monomial including its
    # already summed scattering paths. No binomial factor is needed.
    for k, term in enumerate(terms):
        for i in range(k+1):
            pick = m == series["spin"]+i*a+(k-i)*b
            output[k, pick] = x**i*y**(k-i)*term[pick]
    if not np.isfinite(output).all():
        raise ArithmeticError("nonfinite weighted shell response")
    return dict(series, boundaries=output)


def response(*, series, windings, weights, degree=None, angle_deg=0.):
    """Exterior response, optionally followed by an active rotation about +z."""
    model = separate(series=series, windings=windings, weights=weights, degree=degree)
    return replay(series=model, scale=1., angle_deg=angle_deg)
