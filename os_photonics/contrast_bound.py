"""Loss-weighted perturbation bounds for calibrated complex far fields."""
from math import isfinite, pi, sqrt


def _positive(x, *, zero=False):
    if type(x) not in (int,float) or not isfinite(x) or x < 0 or (not zero and x == 0):
        raise ValueError("expected a finite positive scale or nonnegative bound")
    return x


def bound(*, source, wavelength_nm, direct_nm2, reciprocal_nm2, relative_contrast,
          gain_cap=1, required_change=None):
    """Bound one absolute dimensionless S change for a local permittivity change.

    Give upper absorption cross sections of the *reference* in the changed
    region for the direct illumination and the reciprocal plane wave. Use
    ess sup |epsilon_new-epsilon_ref|/Im epsilon_ref in that region.
    """
    if not isinstance(source,str) or not source.strip():
        raise ValueError("supply provenance for the assumed bounds")
    k = 2*pi/_positive(wavelength_nm)
    a = _positive(relative_contrast,zero=True)
    direct = _positive(direct_nm2,zero=True)
    reverse = _positive(reciprocal_nm2,zero=True)
    scale = _positive(gain_cap)*k*k/(4*pi)*sqrt(direct)*sqrt(reverse)
    if not isfinite(scale) or (direct and reverse and scale == 0):
        raise ArithmeticError("unresolved field scale")
    report = dict(source=source, wavelength_nm=wavelength_nm, relative_contrast=a,
                  direct_nm2=direct, reciprocal_nm2=reverse, gain_cap=gain_cap,
                  scale=scale)
    if required_change is not None:
        need = _positive(required_change)
        # This lower bound remains necessary if the true contrast is >= 1.
        report.update(required_change=need, necessary_relative_contrast=need/(scale+need))
    if a >= 1:
        return dict(report,status="unresolved",reason="contrast reaches reference loss")
    upper = scale*a/(1-a)
    if not isfinite(upper):
        raise ArithmeticError("unresolved perturbation bound")
    return dict(report, status="bounded", amplitude_change=upper)


def sphere_absorption(*, coefficient_range, wavelength_nm, counter_modulus=0):
    """Whole-sphere absorption upper bound for the correlated Mie model."""
    if coefficient_range.get("status") != "bounded":
        raise ValueError("require a bounded Mie coefficient range")
    k = 2*pi/_positive(wavelength_nm)
    q = 1+_positive(counter_modulus,zero=True)
    terms = coefficient_range["terms"]
    if not terms:
        raise ValueError("empty multipole list")
    weighted = _positive(coefficient_range["amplitude_tail"],zero=True)
    for l,row in enumerate(terms,1):
        if row["l"] != l:
            raise ValueError("expected consecutive multipoles")
        for key in ("a","b"):
            term = row[key]
            z = complex(*term["center"])
            radius = (abs(complex(*term["radius"])) + abs(complex(*term["index"]))
                      + _positive(term["error"],zero=True))
            # Re c - |c|² = 1/4 - |c-1/2|²
            lower = max(0.,abs(z-.5)-radius)
            weighted += (2*l+1)*max(0.,(.5-lower)*(.5+lower))
    upper = 2*pi/k**2*q*q*weighted
    if not isfinite(upper):
        raise ArithmeticError("unresolved absorption envelope")
    return upper


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(bound(**json.load(sys.stdin)),allow_nan=False))
