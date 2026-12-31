"""Two equal drives on a matched resistive sheet and a reactive control."""
from math import isclose
from os_photonics import sheet_heat
from os_photonics.utilities import guide

case = guide("aperture_return")["example"]
case["plane"]["ey"] = [[[0,0]]]
def grid(z):
    return dict(frame=dict(case["frame"],origin_nm=[0,0,z]),shape=[1,1],dx_nm=200,dy_nm=200)
y = 2/376.730313
sheet = dict(source="synthetic matched sheet",kind="synthetic",wavelength_nm=500,
             admittance_S=[y,0],heat_fraction=.7)
case.update(screens=[dict(grid(1000),sheet=sheet)],probes=[dict(grid(1500),gap=1)])
one = sheet_heat.solve(**case,radiation=dict(polar=8,azimuth=16))
record = one["sheets"][0]
incident = one["optical"]["radiation"]["upstream"][0]["front_W"]
assert isclose(record["absorbed_W"],.5*incident,rel_tol=1e-13)
assert abs(record["loss_minus_absorbed_W"])<1e-13*incident
assert isclose(record["heat"]["total_W"],.35*incident,rel_tol=1e-13)
assert isclose(record["heat"]["points_m"][0][2],1e-6)
rear = dict(plane=case["plane"],frame=dict(case["frame"],origin_nm=[0,0,2000],v=[0,-1,0]))
both = sheet_heat.solve(**case,rear=rear)["sheets"][0]
print(incident,both["absorbed_W"],both["heat"]["total_W"])
assert isclose(both["absorbed_W"],2*incident,rel_tol=1e-13)
rear["plane"] = dict(case["plane"],ex=[[[-1,0]]])
assert sheet_heat.solve(**case,rear=rear)["sheets"][0]["absorbed_W"]<1e-24*incident
sheet["admittance_S"] = [0,y]
assert sheet_heat.solve(**case)["sheets"][0]["heat"]["total_W"]==0
case["screens"].append(dict(grid(1200),r=[.5,0],t=[0,0]))
case["probes"][0]["gap"] = 2
assert sheet_heat.solve(**dict(case,max_sweeps=1))["sheets"][0]["heat"] is None
