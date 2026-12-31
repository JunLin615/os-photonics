"""Raw optical constants and per-unit absolute thickness measurements."""
from os_photonics.coating_manifest import supplement
from os_photonics.lot_report import rows
from os_photonics.study import record, replay
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
protocol = job["protocol"]
layer = protocol["design"].pop("candidates")[0]["stack"]["layers"][0]
del layer["n"]
spec = dict(kind="synthetic", source="synthetic deposition", batch="D",
            instrument="ideal", conditions=dict(substrate_n=1), layers=[layer])
header = "site,x_mm,y_mm,weight,layer,material_id,thickness_nm\n"
job["deposition"] = dict(spec=spec, constants="material_id,wavelength_nm,n,k\nH,400,2,0\nH,1200,2,0\n",
                         thickness={"A":header+"center,0,0,1,0,H,150\n"})
receiver = protocol["receiver"]
receiver["calibration"]["specimens"][1]["site"] = "center"
for band in receiver["bands"]:
    band["rays"][0]["site"] = "center"
request = dict(utility="coating_manifest", arguments=job)
saved = record(request, source="synthetic")
assert saved["result"]["pass_count"] == [1,3]
assert [u["pending_thickness"] for u in rows(saved)] == [False,True,True]
new = supplement(saved, thickness={"B":header+"center,0,0,1,0,H,200\n"})
updated = record(new, source="synthetic")
assert replay(updated, atol=0, rtol=0)["matches"]
unit = updated["result"]["units"][1]
model = unit["report"]["batch"]["result"]["products"][0]["site_models"][0]["model"]
assert model["layers"][0]["thickness_nm"] == 200
assert unit["report"]["checks"][0]["grades"]["holdout"] == "pass"
assert updated["result"]["pass_count"] == [1,2]
