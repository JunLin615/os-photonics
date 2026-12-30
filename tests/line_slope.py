"""Signed linear response on two positive nodes with known support."""
from fractions import Fraction as F
from flint import arb, ctx
from os_photonics.line_kernel_box import slope_table, slope_envelope

with ctx.workprec(160):
    points = [F(1, 4), F(1, 2)]
    table = slope_table(dict(coefficients_N=[arb(0), arb(1)]), points, [1, 1])
    diff = dict(zip(points, [-1, 1]))
    args = dict(table=table, weights=diff, remainder_N=arb(".001"), bias_range=["-.1", ".1"])
    # At q=1 the response is the signed bias. The difference spans ±.025.
    v = slope_envelope(**args, slope=".1")
    assert v.contains(arb("-.027")) and v.contains(arb(".027")) and abs(v) < arb(".02701")
    # Shared constant bias multiplied by 1/2 and 1 respectively.
    v = slope_envelope(**args, slope=0, half_width=".5")
    assert v.contains(arb("-.052")) and v.contains(arb(".052")) and abs(v) < arb(".05201")
    for kwargs in [dict(slope=-1), dict(half_width=-1, slope=1)]:
        try:
            slope_envelope(**args, **kwargs)
        except ValueError:
            continue
        raise AssertionError(kwargs)
