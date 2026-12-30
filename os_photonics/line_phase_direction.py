"""Synchronous unit phases from count-difference directions only."""
from math import asin, isfinite, sin, pi, ulp

from .probe_counts import infer


def directions(*, counts, photons, pilot_counts, pilot_photons, alpha,
               differential_rad, timing=None):
    """Allow independent positive scales for signal and pilot quadratures.

    The four arms in one row must share a common positive scale, with
    equal additive dark means in each opposed pair. The photon fields
    are positive nominal metadata and do not normalize the differences.
    """
    if (timing is not None or len(counts) != len(pilot_counts)
            or not 0 <= differential_rad < float("inf")
            or not all(0 < x < float("inf") for x in (photons, pilot_photons))):
        raise ValueError("require aligned synchronous quadratures and positive nominal doses")
    signal = infer(counts=counts, photons=1, alpha=alpha/2)
    pilot = infer(counts=pilot_counts, photons=1, alpha=alpha/2)
    centers, errors = [], []
    for z, e, a, r in zip(signal["centers"], signal["errors"], pilot["centers"], pilot["errors"]):
        # infer's pair differences at unit denominator enclose a positive
        # multiple of each unit phasor. Use tangents from zero, avoiding
        # any unit-modulus restriction on the raw magnitudes.
        e += 16*ulp(max(1., abs(z), e))
        r += 16*ulp(max(1., abs(a), r))
        if not isfinite(abs(a)+abs(z)+e+r) or abs(z) <= e or abs(a) <= r:
            return dict(status="unresolved")
        half = min(pi, asin(min(1., e/abs(z)))+asin(min(1., r/abs(a)))+differential_rad)
        centers.append((z/abs(z))*(a.conjugate()/abs(a)))
        errors.append(2*sin(half/2)+64*ulp(1.))
    return dict(status="outer_bound", centers=centers, errors=errors)
