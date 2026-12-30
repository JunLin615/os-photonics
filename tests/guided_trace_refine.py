"""Consistent subinterval grouping, absent dependencies and invalid refinements."""
import json
from importlib.util import find_spec
import subprocess
import sys
from os_photonics.guided_trace_refine import refine, example


def run():
    args = example()
    cmd = [sys.executable, "-I", "-m", "os_photonics.guided_trace_refine"]
    assert json.loads(subprocess.check_output(cmd+["--example"])) == args
    report = refine(**args)
    assert json.loads(subprocess.check_output(cmd, input=json.dumps(args), text=True)) == report
    for factor in (1, 3, 0, 1.5):
        try:
            refine(**dict(args, factor=factor))
        except ValueError:
            continue
        raise AssertionError(factor)
    if any(find_spec(x) is None for x in ("numpy", "scipy", "flint")):
        assert report["coarse"]["status"] == "missing_dependency" and not report["fine"]
        return
    assert report["same_partition"] and report["fine"]["status"] == "exit"
    gates = [[.5, 1., 0., 1.8, .01], [1.5, 1., 0., 1.8, .01], [1., 2., 0., 2.1, .01]]
    args["case"]["settings"].update(readings=gates, slew_W_s=1., step_s=1.)
    conflict = refine(**args)
    assert conflict["coarse"]["status"] == "inconsistent" and conflict["fine"] is None
    args["case"]["settings"]["subdivisions"] = 3
    try:
        refine(**dict(args, factor=3))
    except ValueError as exc:
        assert "time axis" in str(exc)
        return
    raise AssertionError("accepted a change in duration")


if __name__ == "__main__":
    run()
