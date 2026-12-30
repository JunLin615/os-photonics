"""Verify the front comparison never feeds a larger rise back into the film."""
from flint import arb, ctx
from os_photonics.guided_ramp_arb import check
from os_photonics.guided_thermal_report import assess, example


def run():
    params = dict(refine=True, multiple=True, preheat=True, coupled=True, steps=96)
    old = check(64, ".08", 2, **params)
    new = check(64, ".08", 2, **params, front=True)
    assert old["status"] == "unresolved" and new["status"] == "exit"
    assert arb(new["uniform_rise_K"]) < arb(old["comparison_rise_K"]) < 20
    assert arb(new["front_rise_K"]) > arb("20.00001")
    for front in (False, True):
        row = check(64, ".09", 2, **params, front=front)
        assert row["status"] == "unresolved"
        if not front:
            terminal = row["comparison_rise_K"]
    assert terminal == row["uniform_rise_K"]
    report = assess(**dict(example("ramp_arb"), front=True, steps=96))
    assert report["comparison"] == new and report["physical_front_peak_K"] is None
    try:
        check(64, ".08", front=True)
    except ValueError:
        return
    raise AssertionError("accepted front comparison without refinement")


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
