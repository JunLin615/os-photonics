"""Exercise installed catalog, JSON and Python with or without SciPy."""
import json
import subprocess
import sys
from os_photonics.utilities import guide
from os_photonics.slit_visible import compare

name = "slit_visible"
entry = guide(name)
assert entry["requires_node"] and name in entry["markdown"]
cmd = [sys.executable,"-I","-m","os_photonics"]
data = subprocess.check_output(cmd+["--python-example",name])
case = json.loads(data)
assert case==entry["example"]
report = compare(**case)
assert report==json.loads(subprocess.check_output([*cmd[:-1],entry["module"]],input=data))
print(report["status"],report["scores"])
assert report["status"]=="excluded" and report["scores"]["annular"]["signed_lower"]>1e-4
assert report["scores"]["both"]["status"]=="unresolved"
