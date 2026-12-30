"""At offsets ±.1 the sine quadrature can saturate the drift term."""
from flint import arb, arb_poly, ctx
from os_photonics.line_monitor_span import phase_gap

with ctx.workprec(160):
    z = arb_poly()
    case = dict(cosine=(z, z), sine=(arb_poly([3]), z), remainder_N=0, raw_degree=0,
                signed_degree=0, half_error=0, radius_rad=".1", separation_rad=".2")
    r = phase_gap(**case)
    assert r["common_N"] == 0
    # Arb interval union can increase the radius at fixed mantissa precision.
    assert 0 <= r["half_gap_N"]-3*arb(".1").sin() < arb("1e-10")
    assert phase_gap(**dict(case, separation_rad=0))["half_gap_N"] == 0
    for bad in (-1, "3.15"):
        try:
            phase_gap(**dict(case, separation_rad=bad))
        except ValueError:
            continue
        raise AssertionError(bad)
