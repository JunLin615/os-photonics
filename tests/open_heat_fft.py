"""Finite array self heating with thermal links across depth."""
import numpy as np
from os_photonics import open_heat
from os_photonics.utilities import guide

job = guide("open_heat")["example"]
first = job["lines"][0]
job.update(columns=True,lines=[first,dict(first,wavelength_nm=610,polarization=[0,1,0])])
small = open_heat.solve(**job)
fast = open_heat.solve(**job,backend="fft")
for key in ("column_received_W","column_one_way_W","temperature_K","line_cell_W"):
    np.testing.assert_allclose(small[key],fast[key],rtol=1e-8,atol=1e-20)
assert fast["column_ijk"]==[[0,0,2]]
stalled = open_heat.solve(**dict(job,backend="fft",lines=[dict(first,max_iterations=1)]))
assert stalled["status"]=="unresolved" and not stalled["optics"][0]["linear_converged"]

# One support cell and 8 x 9 two-cell columns. Only the rear cell is anchored.
array = [[x,y,z] for x in range(-4,4) for y in range(-4,5) for z in (2,3)]
line = dict(first,n=[[1.4,.04]]+[[1.5,.15]]*144,dn_dK=[-.001]+[[0,.0005]]*144)
large = open_heat.solve(**dict(job,backend="fft",ijk=[[0,0,0]]+array,receiver_start=1,
    bath_W_K=[1e-9]+[0,2e-10]*72,links=[[i,i+1,3e-10] for i in range(1,145,2)],lines=[line]))
print(large["status"],len(large["optics"][0]["edge_E"]),sum(large["column_received_W"]),
      max(large["temperature_K"]),large["history"][-1]["residual_K"])
assert large["thermal_resolved"] and large["optics"][0]["linear_converged"]
t = np.array(large["temperature_K"][1:]).reshape(72,2)
w = np.array(large["line_cell_W"][0][1:]).reshape(72,2)
np.testing.assert_allclose((t[:,1]-300)*2e-10,large["column_received_W"],rtol=0,atol=2e-16)
np.testing.assert_allclose((t[:,0]-t[:,1])*3e-10,w[:,0],rtol=0,atol=6e-16)
np.testing.assert_allclose(w.sum(axis=1),large["column_received_W"],rtol=1e-12)
