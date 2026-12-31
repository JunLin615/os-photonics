"""Constant normal width in an oblique straight span and a reverse S path."""
import math
from os_photonics import hybrid_bend
from os_photonics.utilities import guide

bend = guide("hybrid_bend")["example"]
bend.pop("offset_nm")
bend.pop("length_nm")
wave = bend.pop("wavelength_nm")
bend.update(knots=[[0,-150,0],[500,-100,.2],[1500,100,.2],[2000,150,0]],axis="x",slices=5)
params = hybrid_bend.normal_sections(**bend)
for j in (1,2,3):
    guide = params["layers"][j]["guide"]
    assert abs(guide["core_nm"][0]-250*math.hypot(1,.2)) < 1e-10
    assert abs(guide["center_nm"][0]-80*(j-2)) < 1e-10
assert bend["guide"]["core_nm"] == [250,250]
try:
    hybrid_bend.normal_sections(**dict(bend,knots=[[0,0,0],[100,300,0]]))
except ValueError as exc:
    assert "fold" in str(exc)
else:
    raise AssertionError("unresolved normal offset")
r = hybrid_bend.solve(**dict(bend,axis="y",slices=2,knots=[[0,0,0],[450,40,0],[900,0,0]]),
                      wavelength_nm=wave)
q = r["refined"]["fine"]
assert all(abs(d["balance_W"]) < 1e-10 for d in q["drives"])
for i in (0,1):
    for j in (0,1):
        assert abs(complex(*q["S"][i][j])-complex(*q["S"][i+2][j+2])) < 1e-10
print(r["status"],r["max_S_change"],q["drives"][0]["right"])
