"""Uniform quantile transport, outward errors and nominal conflicts."""
from fractions import Fraction
from math import nextafter
from os_photonics.guided_trace_report import assess, example


def run():
    case = example()
    case["settings"].update(slew_W_s=1., step_s=.05, gain=[1., 1.],
                            readings=[[.5, 1., 0., 1.8, .01], [1.5, 1., 0., 1.8, .01],
                                      [1., 2., 0., 2.1, .01]])
    radii = dict(center_ns=1, width_ns=1, reading_uW=1)
    row = assess(**case, rounding=radii)
    target = Fraction(.01)+Fraction(1, 10**6)+Fraction(5, 4*10**9)
    for upper in row["outer_error_W"]:
        assert nextafter(upper, 0.) < target <= upper
    assert row["status"] == "inconsistent"
    # Relaxing the contradiction does not prove feasibility for actual gates.
    radii["center_ns"] = 400_000_000
    relaxed = assess(**case, rounding=radii)
    assert relaxed["status"] == "unresolved_compatibility"
    assert relaxed["limit_s"] is None
    assert "nominal_conflict" in relaxed["compatibility"]
    for bad in (dict(width_ns=10**9), dict(center_ns=-1), dict(reading_uW=True)):
        try:
            assess(**case, rounding=dict(radii, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)


if __name__ == "__main__":
    run()
