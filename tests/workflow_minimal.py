"""Installed utility discovery and example with or without optional NumPy."""
from importlib.util import find_spec
import json
import subprocess
import sys
from os_photonics import workflow
from os_photonics.utilities import guide

case = guide("workflow")["example"]
result = json.loads(subprocess.check_output([sys.executable,"-I","-m","os_photonics.workflow"],
                                            input=json.dumps(case).encode()))
assert result == workflow.solve(**case)
if find_spec("numpy") is None:
    assert result == dict(status="missing_dependency", dependency="numpy", step="path", executed=[])
else:
    assert result["status"] == "completed"
print(result)

# Generate camera inputs in a minimal installation without importing its solver.
for name in ("spectral_camera","event_camera"):
    request = workflow.example(name)
    assert request["steps"][0]["call"]=="space_spectrum.solve"
    if find_spec("numpy") is None:
        assert workflow.solve(**request)["dependency"]=="numpy"
