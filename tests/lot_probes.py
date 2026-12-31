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

from os_photonics.lot_probes import compare

band = dict(source="synthetic", coordinate="nm", width=2, bins=2, angle_width_deg=2, angle_bins=2)
spectrum = dict(source="synthetic", instrument="ideal", kind="synthetic", specimen="A",
                wavelength_unit="um", power_unit="percent",
                text="wavelength,angle_deg,polarization,R,abs_error_R,T,abs_error_T\n"
                     ".532,45,s,3.66,1,96.34,1\n.600,0,unpolarized,0,1,,\n")
held = compare(saved=saved, unit="A", spectrum=spectrum, band=band)
assert [m["agreement"] for m in held["models"]] == ["compatible", "incompatible"]
assert len(held["probes"]) == 3 and held["spectrum"]["rows"][0]["wavelength_nm"] == 532
points = [dict(probe,wavelength_nm=w,angle_deg=a) for w in [531.5,532.5] for a in [44.5,45.5]]
independent = plan(saved=saved, unit="A", probes=points)
assert isclose(held["probes"][0]["predictions"][0]["fraction"],
               sum(row["predictions"][0]["fraction"] for row in independent["probes"])/4)

from os_photonics.coating_manifest import supplement
from os_photonics.study import replay

request = supplement(saved, verification=[dict(unit="A", spectrum=spectrum, band=band)])
later = record(request, source="synthetic independent observation")
assert later["result"] == dict(saved["result"], verification=[held])
assert replay(later, atol=0, rtol=0)["matches"]
