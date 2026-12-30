"""Installed independent thermal factors and a common gate witness."""
import json
import subprocess
import sys
from os_photonics.guided_trace_report import assess, example


def run():
    case = dict(example(), radius_ppm=5000)
    cli = [sys.executable, "-I", "-m", "os_photonics.guided_trace_report"]
    row = json.loads(subprocess.check_output(cli, input=json.dumps(case), text=True))
    assert row == assess(**case) and row["input"] == case
    if row["status"] == "missing_dependency":
        assert row["limit_s"] is None
        return
    assert row["status"] == "exit" and row["compatibility"]["status"] == "witness"
    assert row["conditional"]["step"] == 9 and row["physical_front_peak_K"] is None
    gates = [[.5, 1., 0., 1.8, .01], [1.5, 1., 0., 1.8, .01], [1., 2., 0., 2.1, .01]]
    case["settings"].update(readings=gates, slew_W_s=1., step_s=.05)
    assert assess(**case)["status"] == "inconsistent"
    gates[2][2] = .4
    row = assess(**case)
    assert row["status"] == "unresolved_compatibility" and row["limit_s"] is None
    assert row["conditional"]["status"] == "exit"


if __name__ == "__main__":
    run()
