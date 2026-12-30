"""Offline replay of three instrument controls, including minimal installs."""
from importlib import import_module
from importlib.util import find_spec
import json
import subprocess
import sys
from os_photonics.utilities import guide

for key, status in (("drift_read", "stable_possible"), ("port_report", "excluded"), ("port_scan", "excluded"),
                    ("ramp_dark", "outer")):
    info = guide(key)
    case = info["example"]
    result = import_module("os_photonics."+key).solve(**case)
    output = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics."+key],
                                     input=json.dumps(case).encode())
    assert json.loads(output) == result
    if any(find_spec(pkg) is None for pkg in guide()[key].get("requires_python_packages", [])):
        assert result["status"] == "missing_dependency"
        continue
    assert result["status"] == status
    if key == "drift_read":
        from os_photonics.drift_read import solve
        assert abs(case["observed"][-2]-.009073651497465944) < 1e-16
        assert solve(**dict(case, reference_changes=[[]]*10))["status"] == "drift_required"
