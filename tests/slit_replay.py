"""Run against an installed wheel, including its offline example."""
import json
import subprocess
import sys
from copy import deepcopy
from os_photonics.utilities import guide
from os_photonics.slit_replay import replay

page = guide("slit_replay")
assert page["requires_node"]
q = page["example"]
result = replay(**q)
assert result == json.loads(subprocess.check_output(
    [sys.executable,"-I","-m","os_photonics.slit_replay"],input=json.dumps(q),text=True))
assert result["fit"] == dict(status="within",passed=11,total=11)
assert result["holdout"] == dict(status="outside",passed=3,total=11)
assert replay(**dict(q,amplitude_margin=.001))["status"] == "unresolved"
changed = deepcopy(q)
changed["exposures"][-1]["samples"][0]["S1"] = [2,0]
assert replay(**changed)["exposures"][:2] == result["exposures"][:2]
changed["exposures"][0]["drift_deg"] = .001
changed["exposures"][1]["drift_deg"] = -.001
for bad in (dict(changed,drift_limit_deg=.001),dict(q,gain=[1,.00101]),
            dict(q,offset_limit_deg=.001),dict(q,force_error_N=-1)):
    try:
        replay(**bad)
    except ValueError:
        continue
    raise AssertionError("accepted invalid witness")
