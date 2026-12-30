"""Installed joint gate/film replay, compatibility failures and absent numerics."""
from importlib.util import find_spec
import json
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics.guided_trace_report import assess, example


def run():
    command = [sys.executable, "-I", "-m", "os_photonics.guided_trace_report"]
    with TemporaryDirectory() as root:
        data = json.loads(subprocess.check_output(command+["--example"], cwd=root))
        assert data == example()
        row = assess(**data)
        cli = subprocess.check_output(command, input=json.dumps(data), text=True, cwd=root)
        assert json.loads(cli) == row and row["input"] == data
        assert row["physical_front_peak_K"] is None
        if any(find_spec(name) is None for name in ("numpy", "scipy", "flint")):
            assert row["status"] == "missing_dependency" and row["limit_s"] is None
            return
        assert row["status"] == "exit" and row["limit_s"]
        assert row["compatibility"]["status"] == "witness"
        gates = [[.5, 1., 0., 1.8, .01], [1.5, 1., 0., 1.8, .01], [1., 2., 0., 2.1, .01]]
        data["settings"].update(readings=gates, slew_W_s=1., step_s=.05)
        rejected = assess(**data)
        assert rejected["status"] == "inconsistent" and rejected["limit_s"] is None
        gates[2][2] = .4
        unknown = assess(**data)
        assert unknown["conditional"]["status"] == "exit"
        assert unknown["status"] == "unresolved_compatibility" and unknown["limit_s"] is None


if __name__ == "__main__":
    run()
