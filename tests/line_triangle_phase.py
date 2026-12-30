"""Common phase over a constant response and a linear response."""
from fractions import Fraction as F

from flint import arb, ctx
from os_photonics.line_common_phase import phase_interval
from os_photonics.line_triangle import quadratures

with ctx.workprec(224):
    model = dict(coefficients_N=[arb(2)], quadrature_N=[arb(0), arb(1)],
                 remainder_N=arb("1e-12"))
    spectra = [{1: 1}, {-1: F(1, 4), 1: F(3, 4)}]
    pairs = quadratures(model, iter(spectra), ".5", ".1", 0, 0)
    assert len(pairs) == 2
    for (a, b), value in zip(pairs, (.5, .25)):
        assert a.contains(2) and b.contains(value)
        assert arb("9e-13") < a.rad() < arb("2e-12")
        assert arb("9e-13") < b.rad() < arb("2e-12")
        bound = phase_interval(a, b, ".1")
        for endpoint in map(arb, ("-.1", "0", ".1")):
            assert bound.contains(2*endpoint.cos()+value*endpoint.sin())
    try:
        quadratures(model, [{1: 2}], ".1", 0, 0, 0)
    except ValueError:
        pass
    else:
        raise AssertionError("nonunit mixture accepted")
