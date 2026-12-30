"""Installed complementary count example and explicit model gates."""
import json
import subprocess
import sys

from os_photonics.shared_counts import solve
from os_photonics.utilities import guide

example = guide("shared_counts")["example"]
result = solve(**example)
assert result["status"] == "multiple" and result["compatible"] == ["A", "B"]
assert result["results"]["B"]["order"] == [2, 1, 0]
assert solve(**dict(example, unknown_labels=False))["compatible"] == ["A"]
assert solve(**dict(example, candidates={"D": [1, 1, 1]}))["status"] == "none"
for key in ("equal_dose", "common_calibration", "stable_source",
            "known_dark", "linear_poisson", "unsaturated"):
    assert solve(**dict(example, **{key: False}))["status"] == "unsupported"
run = subprocess.run([sys.executable, "-I", "-m", "os_photonics.shared_counts"],
                     input=json.dumps(example), text=True, capture_output=True, check=True)
assert json.loads(run.stdout) == result
