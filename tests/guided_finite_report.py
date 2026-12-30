"""Finite confinement, sustained floor, and ball arithmetic report replay."""
from importlib.util import find_spec
import json
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics.guided_thermal_report import assess, example


def check():
    command = [sys.executable, "-I", "-m", "os_photonics.guided_thermal_report"]
    with TemporaryDirectory() as root:
        for method, package, status in (("confinement", "numpy", "exit"),
                                        ("plateau", "numpy", "exit"),
                                        ("gate_floor", "numpy", "exit"),
                                        ("ramp_arb", "flint", "unresolved")):
            data = json.loads(subprocess.check_output(command+["--example", method], cwd=root))
            assert data == example(method)
            row = assess(**data)
            cli = subprocess.check_output(command, input=json.dumps(data), text=True, cwd=root)
            assert json.loads(cli) == row and row["input"] == data
            assert row["scope"].startswith("finite") and row["physical_front_peak_K"] is None
            if find_spec(package) is None:
                assert row["status"] == "missing_dependency"
                assert row["dependency"] == ("python-flint" if package == "flint" else package)
            else:
                assert row["status"] == row["comparison"]["status"] == status
                if status == "exit":
                    assert row["comparison"]["limit_s"] > 0
                else:
                    assert "limit_s" not in row["comparison"]
        for bad in (dict(source="measurement"), dict(ratio="NaN"), dict(ratio=.08), dict(bits=True)):
            p = subprocess.run(command, input=json.dumps(dict(example("ramp_arb"), **bad)),
                               cwd=root, capture_output=True, text=True)
            assert p.returncode == 2 and "Traceback" not in p.stderr


if __name__ == "__main__":
    check()
