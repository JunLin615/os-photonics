"""Terminal sensor segmentation, displaced facet return and finite readout."""
from math import isclose
from os_photonics import aperture_patches
from os_photonics.utilities import guide

case = guide("aperture_return")["example"]
def patch(x,z,r=.4,cols=1):
    return dict(frame=dict(case["frame"],origin_nm=[x,0,z]),dx_nm=200,dy_nm=200,
                shape=[1,cols],r=[r,0],t=[0,0])
def facet(x,z):
    return dict(screen=patch(x,z),detector=dict(shape=[1,1],center_nm=[0,0],
             pitch_nm=[180,180],samples_per_axis=2))
probe = dict(patch(0,1400),gap=1)
del probe["r"],probe["t"]
case.update(screens=[patch(0,900)],probes=[probe])
full = aperture_patches.solve(**dict(case,screens=case["screens"]+[patch(-100,2000,cols=2)]))
sensor = [facet(-100,2000),facet(100,2000)]
split = aperture_patches.solve(**case,sensor=sensor)
assert full["status"]==split["status"]=="converged"
def returned(out):
    return complex(*out["incident_back"][0]["ex"][0][0])
assert abs(returned(full)-returned(split))<1e-15
for axis in "xyz":
    def e(out):
        return complex(*out["observations"][0]["E_V_m"][axis][0][0])
    assert abs(e(full)-e(split))<1e-15
sensor[1]["screen"]["frame"].update(origin_nm=[130,0,2150],u=[.8,0,-.6])
moved = aperture_patches.solve(**case,sensor=sensor)
assert abs(returned(moved)-returned(split))>1e-7
assert moved["first_sensor_index"]==1
assert all(r["detector"]["active_W"]>0 for r in moved["sensor_incident"])
print(returned(split),returned(moved),[r["detector"]["active_W"] for r in moved["sensor_incident"]])
# With no upstream scatterer the sensor incident field equals an open probe.
free = aperture_patches.solve(**dict(case,screens=[],probes=[]),sensor=sensor)
one = dict(sensor[1]["screen"],gap=0,detector=sensor[1]["detector"])
del one["t"],one["r"]
# Make the reference patch transparent so there is no return.
ref = aperture_patches.solve(**dict(case,screens=[dict(patch(0,3100,0),t=[1,0])],probes=[one]))
assert isclose(ref["observations"][0]["detector"]["active_W"],
               free["sensor_incident"][1]["detector"]["active_W"],rel_tol=1e-13)
sensor[0]["detector"]["center_nm"]=[50,0]
try:
    aperture_patches.solve(**case,sensor=sensor)
except ValueError as exc:
    assert "active pixels" in str(exc)
else:
    raise AssertionError("off-facet detector accepted")
