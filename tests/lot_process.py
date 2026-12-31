"""Raw map plus correlated front and rear shifts from separate CSV rows."""
from hashlib import sha256
from os_photonics.coating_manifest import prepare
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
p = job["protocol"]
layer = p["design"].pop("candidates")[0]["stack"]["layers"][0]
del layer["n"]
spec = dict(kind="synthetic", source="synthetic deposition", batch="D", instrument="ideal",
            conditions=dict(substrate_n=1.5, substrate_thickness_nm=1e6), layers=[layer], back_layers=[layer])
thickness = ("site,x_mm,y_mm,weight,layer,material_id,thickness_nm\n"
             "C,0,0,1,0,H,150\nC,0,0,1,1,H,160\nE,1,0,1,0,H,152\nE,1,0,1,1,H,163\n")
drift = "unit,layer,delta_nm\nA,0,3\nA,1,-4\nB,0,0\nB,1,0\nC,0,0\nC,1,0\n"
job["deposition"] = dict(spec=spec, constants="material_id,wavelength_nm,n,k\nH,400,2,0\nH,1200,2,0\n",
                         thickness={"A":thickness}, drift=drift)
lot, raw = prepare(**job)
mapping = lot["records"]["A"]["site_maps"]["D"]
assert [p["delta_nm"] for p in mapping["points"]] == [[3,6],[5,9]]
assert mapping["provenance"]["thickness_sha256"] == sha256(thickness.encode()).hexdigest()
assert raw["deposition"]["drift_sha256"] == sha256(drift.encode()).hexdigest()
assert raw["deposition"]["pending"] == ["B","C"]
for bad in (drift+"A,1,1\n", drift.replace("C,0,0\n",""), drift.replace("-4","-170")):
    try:
        prepare(**dict(job,deposition=dict(job["deposition"],drift=bad)))
    except ValueError:
        continue
    raise AssertionError("invalid paired drift")
