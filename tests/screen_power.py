import math
from os_photonics.screen_power import solve
from os_photonics.utilities import guide
from os_photonics.study import record, replay

case = guide("screen_power")["example"]
study = record(dict(utility="screen_power", arguments=case), source="synthetic")
assert replay(study, atol=0, rtol=0)["matches"]
r = study["result"]
a, b = r["planes"]
assert r["status"] == "covered" and math.isclose(r["incident_W"], .003)
assert all(math.isclose(p, .0015) for p in a["pixel_W"][0])
assert math.isclose(b["active_W"], .0015)
green = r["modes"][0]
assert abs(complex(*green["saved"][0]["ex"][0][0])-1j) < 1e-12
assert math.isclose(green["field_unit_v_m"]**2*4e-14/(2*376.730313), .001)
case["steps"][1]["detector"]["center_nm"] = [100, 0]
partial = solve(**case)
assert partial["status"] == "partial" and partial["planes"][1]["active_W"] is None
assert math.isclose(partial["planes"][1]["covered_W"], .00075)
case["modes"][0]["ex"] = [[[0, 0]]]
try:
    solve(**case)
except ValueError as exc:
    assert "positive forward" in str(exc)
else:
    raise AssertionError("normalized an empty wave")
