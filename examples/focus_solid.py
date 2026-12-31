"""Synthetic constrained thermal bow over a nonmatching optical lattice."""
import itertools
import numpy as np
from os_physics import solve
from os_photonics import cubepolar, focus_solid

pupil=dict(source="synthetic",power_W=.001,na=.84,origin_xy_nm=[5,0])
cold=cubepolar.curved_focus("synthetic",[[[0]*3],[[20]*3]],[[1.45,.03]],20,60,
                             dict(glass_pupil=pupil),[532])
nodes=[[x*1e-9,y*1e-9,z*1e-9] for z in (0,20) for y in (-10,10) for x in (-30,0,30)]
cells=[[i,i+a,i+a+b,i+10] for i in (0,1) for a,b,c in itertools.permutations([1,3,6])]
solid=dict(kind="solid",frame="bench",nodes_m=nodes,tetrahedra=cells,
           materials=[dict(E_Pa=7e10,nu=.25,alpha_per_K=2e-5)],material_ids=[0]*len(cells),
           fixed=[3*i+j for i in range(len(nodes)) for j in range(3) if j!=2 or i<6],
           delta_K=[20 if i%3==1 else 0 for i in range(len(nodes))])
result=solve(solid)
options=dict(solid=solid,result=result,origin_m=[0]*3,axes_bench=np.eye(3).tolist(),
             tolerance_m=1e-20,source="synthetic")
moved=focus_solid.return_focus(cold,**options)
sites=moved["solid_projection"]["displacement_field"]["sites"]
z=[s["delta_nm"][2] for s in sites]
assert z[1]>max(z[0],z[2])
exposures=[dict(wavelength_nm=532,weight=1,ensemble=[[1,[1,0],[0,0]]])]
def heat(packet):
    return cubepolar.curved_power(packet,exposures)["material_W"][0]
print(z,heat(cold),heat(moved))
assert abs(heat(cold)-heat(moved))>1e-16
# Independent affine check on clipped cells.
affine=np.array(nodes)*[.0001,.0002,.0003]
linear=dict(result,displacement_m=affine.tolist(),deformed_m=(np.array(nodes)+affine).tolist())
projection=focus_solid.project(cold,**dict(options,result=linear))
for i,s in enumerate(projection["displacement_field"]["sites"]):
    assert np.allclose(s["delta_nm"],[(i-1)*.002,0,.003],rtol=0,atol=1e-15)
with np.testing.assert_raises(ValueError):
    focus_solid.project(cold,**dict(options,origin_m=[0,0,1e-9]))
