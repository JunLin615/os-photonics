from math import pi
from os_photonics.field_coupler import solve
from os_photonics.utilities import guide
from os_photonics.study import record, replay

case = guide("field_coupler")["example"]
study = record(dict(utility="field_coupler", arguments=case), source="synthetic")
assert replay(study, atol=0, rtol=0)["matches"]
for phase, fraction in ((0, 0), (pi/2, .5), (pi, 1)):
    case["arms"][1]["phase_rad"] = phase
    r = solve(**case)
    assert abs(r["balance_W"]/r["image_W"]) < 1e-12
    assert abs(r["ports"][0]["power_W"]/r["image_W"]-fraction) < 1e-12
    if phase == 0:
        z = r["ports"][1]["output"]["ex"][0][0]
        assert abs(complex(*z)+2**1.5) < 1e-12
other = case["arms"][1]
other["ex"], other["ey"] = other["ey"], other["ex"]
r = solve(**case)
assert abs(r["ports"][0]["power_W"]/r["image_W"]-.5) < 1e-12
other["origin_nm"] = [0,0]
assert solve(**case)["ports"] is None
