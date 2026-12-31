from math import isclose
from os_photonics.screen_power import solve
from os_photonics.study import record, replay
from os_photonics.utilities import guide

case = guide("screen_power")["example"]
case["target"] = dict(shape=[1, 1], origin_nm=[100, 300])
green, red = case["modes"]
green["object"] = dict(dx_nm=100, dy_nm=100, origin_nm=[50, 150], magnification=2)
red.update(object=dict(dx_nm=200, dy_nm=200, origin_nm=[100, 300]),
           ex=[[[0, 0]]*2], ey=[[[0, 2]]*2])
study = record(dict(utility="screen_power", arguments=case), source="synthetic")
assert replay(study, atol=0, rtol=0)["matches"]
r = study["result"]
assert isclose(r["incident_W"], .003)
assert isclose(r["image_W"], .002)
assert isclose(r["planes"][0]["active_W"], .002)
assert isclose(r["planes"][1]["active_W"], .00125)
red["object"]["origin_nm"] = [150, 300]
try:
    solve(**case)
except ValueError as exc:
    assert "red: incomplete image coverage" in str(exc)
else:
    raise AssertionError("missing image silently completed")
red["object"]["periodic_extension"] = True
assert solve(**case)["modes"][1]["relay"]["coverage"] == .75
