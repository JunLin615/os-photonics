"""Installed guide with a weak but sign-resolved synthetic example."""
import sys
from os_photonics.utilities import guide
from os_photonics.line_report import solve

info = guide("line_report")
assert info["requires_python_packages"] == ["python-flint"]
assert not info["requires_node"]
if sys.argv[1:] == ["--minimal"]:
    assert solve(**info["example"]) == dict(status="missing_dependency", package="python-flint")
else:
    result = solve(**info["example"])
    assert result["status"] == "same" and result["sign_test"]["signs"] == [-1, -1]
    assert result["magnitude"] == ["below", "below"]
