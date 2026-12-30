"""Mesh extrapolation of scalar complex responses near an isolated pole."""
from math import isfinite


def refine_response(*, coarse, fine):
    """Extrapolate one signed observable on successively halved mesh spacing.

    Supply triples (full phasor, first modal contribution, complex
    denominator in s^-2). Both meshes must represent the same physical
    drive, frequency, readout, modal branch and phasor convention.
    Assumes leading error proportional to squared element size.
    """
    def finite(value):
        return isfinite(value.real) and isfinite(value.imag)

    def parts(triple):
        total, first, denominator = map(complex, triple)
        if not all(map(finite, (total, first, denominator))) or not denominator:
            raise ValueError("need finite responses and a nonzero modal denominator")
        return total, total-first, first*denominator, denominator

    direct, background, numerator, denominator = (
        f+(f-c)/3 for c, f in zip(parts(coarse), parts(fine)))
    if not denominator or not all(map(finite, (direct, background, numerator, denominator))):
        raise ValueError("singular or nonfinite extrapolation")
    projected = background+numerator/denominator
    if not finite(projected):
        raise ValueError("nonfinite extrapolated response")
    return dict(direct=direct, projected=projected, background=background,
                numerator=numerator, denominator_per_s2=denominator)
