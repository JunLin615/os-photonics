"""Transparent cross-solver limit and lossy multilayer power checks."""
import numpy as np

from os_photonics.focus_loss import solve
from os_photonics.utilities import guide
from os_photonics import solve as js
case=guide('focus_loss')['example']
layers=[dict(n=1.24,n_z=1.29,thickness_nm=110),dict(n=1.42,thickness_nm=30)]
pupil = dict(case["glass_pupil"],source="synthetic",origin_xy_nm=[12,27],radial=24)
support = dict(n=1.5,glass_pupil=pupil,support_layers=layers,gap_nm=15,panels=5,
               polarization=case["jones"],near_nm=case["near_nm"],feedback_rtol=1e-11)
patch = js(dict(task="array_patch",operation="finite",source="synthetic",periods=[1,1],
                   indices=[[[1.4,.04]]],pixel_nm=30,support=support,wavelength_nm=532))

ref = patch["result"]["finite"]
cell = dict(n=[1.4,.04],center_nm=[0,0,30])
out = solve(**dict(case,support_layers=layers,glass_pupil=pupil),cells=[cell],pitch_nm=30)
assert out["status"]=="computed"
for name in ("reflected_W","transmitted_W"):
    assert abs(ref["beam"][name]-out[name])<1e-14
assert abs(ref["beam"]["absorbed_W"]-out["cell_absorbed_W"][0])<1e-14
for name,target in (("total","E"),("total_h","Z0H")):
    error = np.max(abs(np.array(ref["near"]["rows"][0][name])-out["rows"][0][target]))
    print(name,error)
    assert error<1e-10

# Two distinct lossy films, two displaced dipoles, immersed exterior.
case["support_layers"][1]["n"] = [1.42,.04]
case.update(host_n=1.13,glass_pupil=dict(pupil,azimuth=32),near_nm=[[7,-9,-55],[8,6,-125]])
dev = dict(cells=[cell,dict(n=[1.8,.07],center_nm=[35,-12,55])],pitch_nm=30)
empty = solve(**case)
out = solve(**case,**dev)
print(out["absorbed_W"],out["cell_absorbed_W"],out["balance_error_W"])
assert out["status"]=="computed"
assert min(out["cell_absorbed_W"]+out["absorbed_W"])>0
assert abs(out["balance_error_W"])<1e-13
assert abs(out["absorbed_W"][0]-empty["absorbed_W"][0])>1e-8
assert abs(out["absorbed_W"][1]-empty["absorbed_W"][1])>1e-9

# Independently differentiate total Poynting flux in each layer.
for row in out["rows"]:
    d = .01
    points = [[x+sign*d*(i==j) for j,x in enumerate(row["point_nm"])]
              for i in range(3) for sign in (1,-1)]
    rows = solve(**dict(case,near_nm=points),**dev)["rows"]
    heat = sum((rows[2*i+1]["poynting_W_m2"][i]-rows[2*i]["poynting_W_m2"][i])/(2*d*1e-9)
               for i in range(3))
    print(heat/row["density_W_m3"]-1)
    assert abs(heat/row["density_W_m3"]-1)<1e-7

# Splitting a layer preserves the joint solution including its net loss.
part = dict(case["support_layers"][0],thickness_nm=55)
split = solve(**dict(case,support_layers=[part,part,case["support_layers"][1]]),**dev)
assert abs(sum(split["absorbed_W"][:2])-out["absorbed_W"][0])<1e-14
assert max(abs(np.array(split["cell_absorbed_W"])-out["cell_absorbed_W"]))<1e-14
assert solve(**dict(case,tolerance=1e-16),**dev)["status"]=="quadrature_unresolved"
