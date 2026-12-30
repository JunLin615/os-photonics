"""Installed trace and phase-advance paths retain the optical method."""
from flint import arb, ctx
import json
import subprocess
import sys
from os_photonics.guided_layer_band import layer_band
from os_photonics.guided_trace_report import assess, example


def run():
    case = example()
    try:
        assess(**case, phase=True)
    except ValueError:
        pass
    else:
        raise AssertionError("explicit thermal radius required")
    case.update(phase=True, radius_ppm=5000)
    answer = assess(**case)
    assert answer["input"] == case and answer["status"] == "exit"
    cli = [sys.executable, "-I", "-m", "os_photonics.guided_trace_report"]
    assert json.loads(subprocess.check_output(cli, input=json.dumps(case), text=True)) == answer
    with ctx.workprec(96):
        settings = dict(max_ratio=".09", radius_ppm=5000, segments=64, steps=12)
        old = layer_band(**settings)
        new = layer_band(**settings, phase=True)
        assert "optical" not in old and new["optical"] == answer["conditional"]["optical"]
        assert new["status"] == old["status"] == "unresolved"
        assert arb(new["comparison_rise_K"]) > arb(old["comparison_rise_K"])


if __name__ == "__main__":
    run()
