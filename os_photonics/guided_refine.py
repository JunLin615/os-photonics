"""Mesh extrapolation of scalar complex responses near an isolated pole."""
from math import isfinite


def _finite(value):
    return isfinite(value.real) and isfinite(value.imag)


def _parts(triple):
    total, selected, denominator = map(complex, triple)
    if not all(map(_finite, (total, selected, denominator))) or not denominator:
        raise ValueError("need finite responses and a nonzero modal denominator")
    return total, total-selected, selected*denominator, denominator


def _combine(direct, background, numerator, denominator):
    if not denominator or not all(map(_finite, (direct, background, numerator, denominator))):
        raise ValueError("singular or nonfinite extrapolation")
    projected = background+numerator/denominator
    if not _finite(projected):
        raise ValueError("nonfinite extrapolated response")
    return dict(direct=direct, projected=projected, background=background,
                numerator=numerator, denominator_per_s2=denominator)


def refine_response(*, coarse, fine):
    """Extrapolate one signed observable on successively halved mesh spacing.

    Supply triples (full phasor, selected modal contribution, complex
    denominator in s^-2). Both meshes must represent the same physical
    drive, frequency, readout, modal branch and phasor convention.
    Assumes leading error proportional to squared element size.
    """
    return _combine(*(f+(f-c)/3 for c, f in zip(_parts(coarse), _parts(fine))))


def refine_axes(*, fine, coarse_xy, coarse_z, coarse_both=None):
    """Remove separate quadratic lateral and axial spacing errors.

    Supply refine_response triples. Double xy spacing in coarse_xy,
    z spacing in coarse_z. Optionally include the doubly coarse mesh
    to remove the product of the two squared spacings as well.
    """
    f, x, z = map(_parts, (fine, coarse_xy, coarse_z))
    mixed = [0j]*4 if coarse_both is None else [
        (a-b-c+d)/9 for a, b, c, d in zip(f, x, z, _parts(coarse_both))]
    return _combine(*(a+(a-b)/3+(a-c)/3+m for a, b, c, m in zip(f, x, z, mixed)))
