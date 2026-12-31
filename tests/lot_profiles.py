"""Independent discrete slit and two distinct ambiguous probe conditions."""
from math import isclose
from os_photonics.coating_manifest import supplement
from os_photonics.lot_probes import plan
from os_photonics.study import record, replay
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
candidates = guide("coating_record")["example"]["design"]["candidates"][:2]
from copy import deepcopy
third = deepcopy(candidates[0])
third["id"] = "D450"
third["stack"]["layers"][0].update(thickness_nm=450, bounds_nm=[100,500])
candidates.append(third)
job["protocol"]["design"]["candidates"] = candidates
saved = record(dict(utility="coating_manifest", arguments=job), source="synthetic")
args = dict(saved=saved, unit="A")
probe = dict(wavelength_nm=400, angle_deg=0, polarization="s", quantity="R", abs_error=.01)
other = dict(probe, wavelength_nm=450)
p = plan(**args, probes=[probe, other])
assert not p["separated"] and p["joint"] == dict(status="separated", selected=[0,1], remaining_pairs=[])
profile = dict(source="synthetic", offsets=[[0,0,3],[50,0,1]])
mixed = plan(**args, probes=[dict(probe, band=profile)])
assert isclose(mixed["probes"][0]["predictions"][0]["fraction"], (.36*3+27/91)/4)
assert mixed["joint"]["status"] == "separated"

def check(w, value, band=None):
    spectrum = dict(source="synthetic", instrument="ideal", kind="synthetic", specimen="A",
                    wavelength_unit="nm", power_unit="percent",
                    text=f"wavelength,angle_deg,polarization,R,abs_error_R\n{w},0,s,{value},1\n")
    return dict(unit="A", spectrum=spectrum, band=band)

later = record(supplement(saved, verification=[check(400,36)]), source="synthetic")
later = record(supplement(later, verification=[check(450,30),check(400,34.4,profile)]), source="synthetic")
joint = later["result"]["joint_verification"][0]
assert [m["agreement"] for m in joint["models"]] == ["compatible","incompatible","incompatible"]
assert replay(later, atol=0, rtol=0)["matches"]
