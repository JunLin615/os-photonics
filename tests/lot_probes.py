"""Independent Airy cases at witness and discriminating wavelengths."""
import json
from math import isclose
import subprocess
import sys

from os_photonics.lot_probes import plan
from os_photonics.study import record
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
job["protocol"]["design"]["candidates"] = guide("coating_record")["example"]["design"]["candidates"][:2]
saved = record(dict(utility="coating_manifest", arguments=job), source="synthetic")
probe = dict(wavelength_nm=600, angle_deg=0, polarization="s", quantity="R", abs_error=.01)
args = dict(saved=saved, unit="A", probes=[probe, dict(probe, wavelength_nm=400),
                                         dict(probe, wavelength_nm=400, abs_error=.2),
                                         dict(probe, wavelength_nm=532, angle_deg=45)])
result = plan(**args)
assert result["separated"] == [1,3]
assert [p["status"] for p in result["probes"]] == ["overlap","separated","overlap","separated"]
assert isclose(result["probes"][1]["min_margin"], .36-.02)
assert json.loads(subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.lot_probes"],
                                          input=json.dumps(args), text=True)) == result
missing = plan(**dict(args, unit="C"))
assert not missing["separated"] and missing["unavailable"][0]["reason"] == "missing_record"
