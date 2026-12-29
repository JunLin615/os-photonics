"""Synthetic site projection from the installed deposition reader."""
from pathlib import Path
import json
from os_photonics import solve
from os_photonics.deposition import import_batch
from os_photonics.site_pupil import reflected_pupil

folder = Path(__file__).resolve().parent
spec = json.loads((folder/"batch.json").read_text())
batch = import_batch(spec, folder/"constants.csv", folder/"thickness.csv")
site = dict(area_mm2=1, opd_m=0)
settings = dict(surface_center_mm=[0, 0], source="synthetic aperture",
                power_W=1, focal_length_m=0.1, x_m=[0], y_m=[0])
req = reflected_pupil(batch, sites=dict(center=site, edge=site), **settings)
assert req["projection"]["provenance"] == batch["provenance"]
assert req["thickness_nm"] == [[150, 200], [75, 200]]
equal = solve(req)["result"]
weighted = reflected_pupil(batch, sites=dict(center=dict(site, area_mm2=3), edge=site), **settings)
ratio = solve(weighted)["result"]
assert abs(equal["reflected_W"] - 0.18) < 1e-12
assert abs(ratio["reflected_W"] - 0.09) < 1e-12
oblique = reflected_pupil(dict(batch, angle_deg=60), sites=dict(center=site, edge=site), **settings)
assert abs(oblique["points_m"][1][0] + 0.001) < 1e-15
assert abs(sum(oblique["area_m2"]) - 1e-6) < 1e-18
assert abs(solve(oblique)["result"]["balance_error_W"]) < 1e-12
try:
    reflected_pupil(batch, sites=dict(center=site), **settings)
except ValueError:
    pass
else:
    raise AssertionError("missing area accepted")
print(json.dumps(dict(equal_W=equal["reflected_W"], area_ratio_W=ratio["reflected_W"])))
