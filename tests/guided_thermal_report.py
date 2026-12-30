"""Installed CLI parity with and without the numerical dependency."""
from importlib.util import find_spec
import json
import subprocess
import sys
from tempfile import TemporaryDirectory

from os_photonics.guided_thermal_report import example, assess


def check():
    cmd = [sys.executable, "-I", "-m", "os_photonics.guided_thermal_report"]
    with TemporaryDirectory() as cwd:
        for method, status in (("steady", "unique_in_box"), ("weighted", "excluded"),
                               ("recovery", "unique_in_box"), ("recovery", "unresolved_overlap"),
                               ("region", "unique_per_drive"), ("shifted", "unique_in_box"),
                               ("disturbance", "unique_in_box")):
            data = json.loads(subprocess.check_output(cmd+["--example", method], cwd=cwd))
            assert data == example(method)
            if status == "unresolved_overlap":
                data["peak_W"] = .27
            result = assess(**data)
            cli = subprocess.check_output(cmd, cwd=cwd, input=json.dumps(data), text=True)
            assert json.loads(cli) == result and result["input"] == data
            if find_spec("numpy") is None:
                assert result["status"] == "missing_dependency" and result["dependency"] == "numpy"
                continue
            assert result["status"] == status
            if status in ("unique_in_box", "unique_per_drive"):
                assert result["physical_front_peak_K"][1] < 320.
            else:
                assert result["physical_front_peak_K"] is None
                assert "projected_only_front_peak_K" in result
            if method == "shifted":
                assert result["recovery"]["independent_rates_per_s"] == [1000., 5000.]
            if method == "disturbance":
                assert [r["status"] for r in result["disturbance"]["checks"]] == ["in_box", "in_box"]
            if method == "recovery":
                rates = result["recovery"]["checks"]
                if status == "unique_in_box":
                    assert [r["status"] for r in rates] == ["decay"]*3+["unresolved_rate"]
                else:
                    assert rates == [] and result["recovery"]["status"] == "unavailable"
        bad = dict(example("steady"), peak_W=.1)
        proc = subprocess.run(cmd, cwd=cwd, input=json.dumps(bad), capture_output=True, text=True)
        assert proc.returncode == 2 and "zero modulation" in proc.stderr


if __name__ == "__main__":
    check()
