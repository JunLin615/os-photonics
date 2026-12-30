"""Continuous propagating Gaussian spectrum, omitted-angle error only."""
from math import acos, erf, erfc, isfinite, pi, sqrt


def bound(*, wavelength_nm, waist_nm, width_nm, u, sigma):
    """Bound the change in signed window flux at fixed incident normalization."""
    if (not all(type(x) in (int, float) and isfinite(x)
                for x in (wavelength_nm, waist_nm, width_nm, u, sigma))
            or min(wavelength_nm, waist_nm, width_nm, sigma) <= 0 or abs(u) >= 1):
        raise ValueError("invalid beam, window or cutoff")
    h = sqrt(1-u*u)
    scale = 2*pi*waist_nm/wavelength_nm
    if not 0 < scale < float("inf"):
        raise ArithmeticError("unresolved beam scale")
    if sigma >= h*scale:
        return dict(limit=h, omitted_upper=0., flux_error=0.)
    # Bound both untruncated Gaussian tails, relative to propagating power.
    norm = erf(h*scale/sqrt(2))
    tail = erfc(sigma/sqrt(2))
    if not norm or not tail:
        raise ArithmeticError("unresolved angular mass")
    power = min(1., tail/norm)
    cutoff = sigma/scale
    if not 0 < cutoff < h:
        raise ArithmeticError("unresolved cutoff")
    # Integral over |v|>cutoff of 1/sqrt(h²-v²).
    beta = 2*acos(cutoff/h)
    missing = sqrt(beta*power)
    error = width_nm/wavelength_nm*missing*(2*sqrt(pi)+missing)
    if not 0 < error < float("inf"):
        raise ArithmeticError("unresolved flux scale")
    return dict(limit=cutoff, omitted_upper=power, flux_error=error)
