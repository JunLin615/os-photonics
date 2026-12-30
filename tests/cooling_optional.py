"""Exercise the optional dependency contract without changing the installation."""
import sys
from os_photonics.utilities import guide

sys.modules["numpy"] = None
from os_photonics.cooling_receiver import solve

info = guide("cooling_receiver")
assert info["requires_python_packages"] == ["numpy"]
assert solve(**info["example"]) == dict(status="missing_dependency", package="numpy", gates=[])
