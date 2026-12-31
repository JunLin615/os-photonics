"""Offline native export without OS Optics installed."""
from decimal import Decimal
import json
from os_photonics import optics_coating
from os_photonics.utilities import guide

case = guide("optics_coating")["example"]
report = optics_coating.solve(**case)
assert report["status"] == "sampled_pass" and report["sampled_points"] == 25
assert report["worst"]["reflectance_s"]["error"] > 8e-4
assert report["project_coating"]["angular_spectrum"]["status"] == "DECLARED"
assert "phase" not in report["project_coating"]
bad = optics_coating.solve(**dict(case, power_atol=1e-5))
assert bad["status"] == "unresolved" and bad["project_coating"] is bad["engine_coating"] is None

# Normal-incidence Fresnel interface, Brewster node and exact decimal passivity.
import math
air = dict(case, stack=dict(layers=[], substrate_n=1.5), aoi_deg=[0, math.degrees(math.atan(1.5))],
           power_atol=.1)
out = optics_coating.solve(**air)
t = json.loads(json.dumps(out["engine_coating"]), parse_float=Decimal)
assert abs(t["reflectance_s"][0][0]-Decimal(".04")) < Decimal("1e-15")
assert t["reflectance_p"][0][1] < Decimal("1e-24")
for pol in "sp":
    for r, tr in zip(t["reflectance_"+pol], t["transmittance_"+pol]):
        assert all(0 <= 1-x-y < Decimal("1e-14") for x, y in zip(r, tr))

for change in [dict(aoi_deg=[0,0]), dict(aoi_deg=[0,90]), dict(coating_id="bad id"),
               dict(stack=dict(case["stack"], side="reverse"))]:
    try:
        optics_coating.solve(**dict(case, **change))
    except ValueError:
        continue
    raise AssertionError(change)
