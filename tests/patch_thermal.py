"""Synthetic steady patch compared with an independent 1D resistance chain."""
import numpy as np
from os_photonics import patch_thermal as patch

job = patch.example()
coarse = patch.steady(**dict(job,case=dict(job["case"],nodes=12)))
assert coarse["status"]=="unresolved_optical" and coarse["optical"]["max_change"]>.001
grid = job["grid"]
grid.update(origin_m=[-120e-9,-30e-9,0.],spacing_m=[160e-9,60e-9,25e-9],shape=[1,1,4])
r = patch.steady(**job)
print(r["status"],r["history"])
assert r["status"]=="converged"
parts = r["optical"]["parts"]
power = np.zeros(4)
for p,q in zip(parts,r["optical"]["fine"]["heat_W"]):
    a,b = p["low_nm"][2],p["high_nm"][2]
    # Only the first layer crosses the 25 nm face.
    top = max(0,min(b,25)-a)/(b-a)
    power[:2] += q*np.array([top,1-top])
np.testing.assert_allclose(power,np.array(r["grid"]["generation_W_m3"])*np.prod(grid["spacing_m"]),
                           rtol=1e-12,atol=1e-22)
flux = np.cumsum(power)
flux[-1] /= 2
temp = 300+np.cumsum(flux[::-1])[::-1]*25e-9/(160e-9*60e-9)
np.testing.assert_allclose(r["thermal"]["temperature_K"],temp,rtol=1e-12)
np.testing.assert_allclose(r["history"][-1]["proposal_K"],
                           [(25*temp[0]+2*temp[1])/27,temp[1]],rtol=1e-12)
for i,t in enumerate(r["used_K"]):
    n,k = r["optical"]["layers"][i]["segments"][0][1]
    np.testing.assert_allclose(k,[.03,.01][i]+(t-300)*.0001)
assert patch.steady(**dict(job,max_steps=1,relaxation=1e-10))["status"]=="unresolved"
assert patch.steady(**dict(job,grid=dict(grid,shape=[1,1,1])))["status"]=="incomplete_coverage"
job["laws"][0]["valid_K"] = [290,300]
assert patch.steady(**job)["status"]=="outside_temperature_range"
job["case"]["support"][0]["epsilon_r"] = [1.69,.01]
with np.testing.assert_raises_regex(ValueError,"lossy support"):
    patch.steady(**job)
