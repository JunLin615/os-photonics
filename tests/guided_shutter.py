"""Check rational floor conversion and explicit zero history."""
from fractions import Fraction
from flint import arb, ctx
from os_photonics.guided_ramp_arb import shutter


def check():
    data = dict(segments=64, bits=96, readings=[[.0, .001, 0., .8, 0.]], gain=[1., 1.],
                offset_W=[0., 0.], slew_W_s=0., rounds=24, step_s=2e-5)
    report = shutter(**data)
    assert report["status"] == "exit" and all(x == .8 for x in report["lower_W"])
    expected = Fraction(data["step_s"])*report["comparison"]["step"]
    with ctx.workprec(96):
        assert arb(report["limit_s"]).overlaps(arb(expected.numerator)/expected.denominator)
    conflict = shutter(**dict(data, readings=data["readings"]+[[.0, .001, 0., .6, .01]]))
    assert conflict["status"] == "inconsistent" and conflict["limit_s"] is None
    skipped = shutter(**dict(data, readings=[[.0, 1., 0., .01, 0.]], slew_W_s=1.))
    assert skipped["status"] == "unresolved" and skipped["limit_s"] is None
    assert skipped["skipped_steps"] == 24 and arb(skipped["comparison"]["comparison_rise_K"]) == 0


if __name__ == "__main__":
    check()
