"""Analytic cuts of a tilted box and a conservative thermal return."""
import numpy as np
from os_photonics import space_guide, space_grid

frames = space_guide.frames([[0,0,0],[1,2,3]], [0,1,0], [.7])
box = space_guide.heat(frames, [dict(segment=0, center_nm=[0,0,1], size_nm=[.9,1.2,1.8],
                                     power_W=.6)])["boxes"][0]
# Every plane through the inversion center bisects this uniform source.
pitch = np.array([2.,2.,2.])*1e-9
target = dict(frame="bench", origin_m=(box["center_m"]-pitch).tolist(),
              spacing_m=pitch.tolist(),shape=[2,2,2])
temps = np.arange(8)+300
result = space_grid.project(boxes=[box],target=target,temperature_K=temps)
heat = np.array(result["covered_heat_W"]).reshape(2,2,2)
for axis in range(3):
    np.testing.assert_allclose(heat.take(0,axis=axis).sum(),.3,atol=1e-14,rtol=0)
assert abs(result["rows"][0]["mean_K"]-303.5)<1e-11
assert abs(heat.ravel()@temps-.6*303.5)<1e-11
half = space_grid.project(boxes=[box],target=dict(target,shape=[1,2,2]),temperature_K=temps[::2])
assert half["rows"][0]["mean_K"] is None and abs(half["remainder_W"]-.3)<1e-14
np.testing.assert_allclose(half["covered_heat_W"],heat[:,:,0].ravel())
# Independent off-centre cut, square rotated 45 degrees. The outer triangle is 1/8.
r = np.sqrt(.5)
square = dict(box,axes=[[r,-r,0],[r,r,0],[0,0,1]],size_m=[2*r,2*r,1],center_m=[0,0,0])
cut = dict(frame="bench",origin_m=[.5,-2,-1],spacing_m=[1,4,2],shape=[1,1,1])
q = space_grid.project(boxes=[square],target=cut)
np.testing.assert_allclose(q["covered_heat_W"],[.6/8])
print(result["remainder_W"],half["remainder_W"],q["covered_heat_W"])
assert half["grid"] is None
# Optional native thermal exchange with a small integrated power.
import json
from os_physics import solve
small = dict(box,power_W=6e-9)
source = space_grid.project(boxes=[small],target=target)
problem = dict(kind="thermal",grid=dict(source["grid"],k_W_mK=1,faces={"z-":{"temperature_K":300}}))
hot = solve(json.loads(json.dumps(problem)))
assert abs(sum(hot["environment_W"])-6e-9)<1e-18
sample = space_grid.project(boxes=[small],target=target,temperature_K=hot["temperature_K"])
print(sample["rows"][0]["mean_K"])
assert sample["rows"][0]["mean_K"]>300
