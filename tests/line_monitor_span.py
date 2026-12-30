"""Sharp Chebyshev tail, signed constant and conserved mass controls."""
from flint import arb, arb_poly, ctx
from os_photonics.line_monitor_span import half_gap

with ctx.workprec(160):
    x = arb_poly([0, 1])
    zero = arb_poly()
    settings = dict(cosine=(8*x**4-8*x**2+1, zero), sine=(zero, zero),
                    raw_degree=3, signed_degree=0, remainder_N=0, radius_rad=0, half_error=0)
    # Uniform on {-1/sqrt(2),1/sqrt(2)} vs 1/4,1/2,1/4 on {-1,0,1}.
    # Both match raw moments through order three. T4 differs by exactly two.
    result = half_gap(**settings)
    assert result["half_gap_N"] == 1
    assert half_gap(**dict(settings, raw_degree=4))["half_gap_N"] == 0
    settings.update(cosine=(100+3*x, arb_poly([5])), half_error=".01")
    bound = half_gap(**settings)
    assert bound["sensitivity_N"] == 8
    assert arb(".07999") < bound["half_gap_N"] < arb(".08001")
    for bad in [dict(signed_degree=-1), dict(half_error=2), dict(radius_rad="1.58"),
                dict(remainder_N=-1)]:
        try:
            half_gap(**dict(settings, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)
