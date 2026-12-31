"""Synthetic self-heating, solid constraint and focused finite plate equilibrium."""
import itertools
import json
from os_photonics.cubepolar import curved_focus, steady_focus, curved_power

pupil=dict(source="synthetic",power_W=.001,na=.84,origin_xy_nm=[20,0])
cold=curved_focus("synthetic",[[[0]*3],[[20]*3]],[[1.45,.03]],20,60,
                  dict(glass_pupil=pupil),[532])
nodes=[[x*1e-9,y*1e-9,z*1e-9] for z in (0,20) for y in (-10,10) for x in (-30,0,30)]
cells=[[i,i+a,i+a+b,i+10] for i in (0,1) for a,b,c in itertools.permutations([1,3,6])]
solid=dict(kind="solid",frame="bench",nodes_m=nodes,tetrahedra=cells,
           materials=[dict(E_Pa=7e10,nu=.25,alpha_per_K=2e-5)],material_ids=[0]*len(cells),
           fixed=[3*i+j for i in range(len(nodes)) for j in range(3) if j!=2 or i<6])
grid=dict(frame="bench",shape=[3,1,1],origin_m=[-30e-9,-10e-9,0],spacing_m=[20e-9]*3,
          k_W_mK=1.,faces={"z-":dict(temperature_K=300)})
exposures=[dict(wavelength_nm=532,weight=1,ensemble=[[1,[1,0],[0,0]]])]
optical=dict(source="synthetic",origin_m=[0,0,0],axes_bench=[[1,0,0],[0,1,0],[0,0,1]])
data=dict(packet=cold,grid=grid,optical=optical,source="synthetic",exposures=exposures,
          reference_K=300,valid_K=[280,320],slopes_per_K=[[.001,.0002]],max_steps=8,
          tolerance_K=1e-6,power_tolerance_W=1e-14,mechanics=dict(solid=solid,tolerance_m=1e-18))
r=steady_focus(**data)
assert r["status"]=="converged"
hot=json.loads(json.dumps(r["packet"],allow_nan=False))
assert curved_power(hot,exposures)==r["reading"]
shift=[s["delta_nm"][2] for s in hot["solid_projection"]["displacement_field"]["sites"]]
assert min(shift)>0 and max(shift)>min(shift)
power,=r["reading"]["material_W"]
assert abs(power-sum((t-300)*4e-8 for t in r["thermal"]["temperature_K"]))<1e-14
assert abs(power-r["history"][0]["heat_W"])>1e-10
print(len(r["history"]),power,r["thermal"]["temperature_K"],shift)
assert steady_focus(**dict(data,max_steps=1))["status"]=="unresolved"
