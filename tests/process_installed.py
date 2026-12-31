"""Installed utility inputs round-trip through CLI and study on a trusted machine."""
import json
import subprocess
import sys
from os_photonics.utilities import guide
from os_photonics.study import record,replay

for name in ("order_process","sheet_heat"):
    example = guide(name)["example"]
    actual = json.loads(subprocess.check_output([sys.executable,"-I","-m","os_photonics."+name],
                        input=json.dumps(example),text=True))
    saved = record(dict(utility=name,arguments=example),source="synthetic test")
    assert actual==saved["result"]
    assert replay(saved,atol=0,rtol=0)["matches"]
    if name=="order_process":
        assert not actual["shortlist"]
        assert actual["records"]["strip"]["nominal"]["status"]=="pass"
        assert actual["records"]["strip"]["biased"]["status"]=="process_violation"
    else:
        assert actual["status"]=="converged" and actual["absorbed_W"]>0
    print(name,actual["status"])
