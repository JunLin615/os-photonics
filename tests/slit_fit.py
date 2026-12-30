"""Check the installed fit, replay and failure states."""
import json
import subprocess
import sys
from os_photonics.utilities import guide
from os_photonics.slit_fit import fit
from os_photonics.slit_replay import replay

q = guide("slit_fit")["example"]
r = fit(**q)
assert json.loads(subprocess.check_output(
    [sys.executable,"-I","-m","os_photonics.slit_fit"],input=json.dumps(q),text=True)) == r
assert r["status"] == "not_excluded" and r["verification"]["passed"] == 6
assert r["witness"]["offset_deg"] == -.0015625
assert replay(**r["witness"])["status"] == "within"
assert fit(**dict(q,budget=1))["status"] == "unresolved"
assert fit(**dict(q,offset_limit_deg=0))["status"] == "excluded"
assert fit(**dict(q,amplitude_margin=.001))["status"] == "unresolved"
for extra in (dict(split="holdout"),dict(force_N=0),dict(drift_deg=.01)):
    try:
        fit(**dict(q,exposures=[dict(q["exposures"][0],**extra)]))
    except ValueError:
        continue
    raise AssertionError("accepted non-calibration input")
