"""Synthetic elbow, three coincident solids and native thermal balance."""
import json
import numpy as np
from os_photonics import space_guide,space_grid
from os_physics import solve

frames = space_guide.frames([[0,0,-2],[0,0,0],[2,0,0]], [0,1,0])
boxes = space_guide.heat(frames,[dict(segment=i, center_nm=[0,0,1],
                                     size_nm=[2,2,2],power_W=(i+1)*4e-9)
                                for i in range(2)])["boxes"]
target = dict(frame="bench",origin_m=[-2e-9]*3,spacing_m=[2e-9]*3,shape=[2]*3)
case = dict(boxes=boxes+[boxes[1]],materials=["core","coat","duplicate"],target=target)
r = space_grid.partition(**case)
# Intersection dimensions 1 x 2 x 1 nm. Third box covered entirely.
np.testing.assert_allclose([r["owned_W"],r["displaced_W"],r["outside_W"]],
                           [10e-9,10e-9,0],atol=1e-22)
np.testing.assert_allclose([sum(v) for v in r["material_fraction"].values()],[1,.75,0],atol=1e-13)
assert min(r["free_fraction"])>=-1e-13
hot = solve(json.loads(json.dumps(dict(kind="thermal",grid=dict(
    r["grid"],k_W_mK=1,faces={"z-":{"temperature_K":300}})))))
np.testing.assert_allclose(sum(hot["environment_W"]),10e-9,atol=1e-18)
means = [row["covered_mean_K"] for row in space_grid.partition(
    **case,temperature_K=hot["temperature_K"])["rows"]]
assert min(means[:2])>300 and means[2] is None
print(r["owned_W"],means)
# Rotate the whole elbow within one target cell. Integrated occupancy is invariant.
angle = .31
rot = np.array([[np.cos(angle),0,np.sin(angle)],[0,1,0],[-np.sin(angle),0,np.cos(angle)]])
rotated = [dict(b,axes=rot@b["axes"],center_m=rot@b["center_m"]) for b in boxes]
one = dict(target,origin_m=[-4e-9]*3,spacing_m=[8e-9]*3,shape=[1]*3)
r = space_grid.partition(boxes=rotated[::-1],materials=["solid"]*2,target=one)
np.testing.assert_allclose(r["owned_W"],11e-9,atol=1e-22,rtol=0)
np.testing.assert_allclose(r["material_fraction"]["solid"],[14/512])
