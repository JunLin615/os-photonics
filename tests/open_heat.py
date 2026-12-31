"""Independent circuit elimination and direct optical superposition."""
import math
from os_photonics import open_heat,open3d
from os_photonics.utilities import guide

job = guide("open_heat")["example"]
first, = job["lines"]
second = dict(first,wavelength_nm=620,polarization=[0,1,0],irradiance_W_m2=5e5,
              n=[1.2,[1.45,.04],[1.4,.1]],dn_dK=[0,0,0])
hot = open_heat.solve(**dict(job,lines=[first,second]))
print(hot["status"],hot["history"][-1])
assert hot["thermal_resolved"] and not hot["grid_refinement_verified"]
a,b,c = hot["history"][-1]["cell_W"]
t = hot["temperature_K"]
for x,y in zip(t,[300+(a+b)/2e-10+a/1e-10,300+(a+b)/2e-10,300+c/1e-10]):
    assert abs(x-y)<=job["tolerance_K"]
assert max(map(abs,hot["residual_W"]))<4e-16
assert abs(sum(hot["bath_W"])-a-b-c)<4e-16
for line,indices,powers,result in zip([first,second],[
        [[1.8,.02+.001*(t[0]-300)],[1.3-.001*(t[1]-300),.07],
         [1.5+.002*(t[2]-300),.15+.001*(t[2]-300)]],second["n"]],
        hot["line_cell_W"],hot["optics"]):
    bare = open3d.solve(source="synthetic combined cubes",pitch_nm=40,wavelength_nm=line["wavelength_nm"],
                         polarization=line.get("polarization",[1,0,0]),
                         cells=[dict(ijk=p,n=n) for p,n in zip(job["ijk"],indices)])
    for x,y in zip(bare["fine"]["cell_absorption_nm2"],powers):
        assert math.isclose(x*line["irradiance_W_m2"]*1e-18,y,abs_tol=1e-23)
    assert math.isclose(powers[-1],result["fine"]["detection"]["received_W"])
assert open_heat.solve(**dict(job,max_iterations=2,relaxation=1e-9))["status"]=="unresolved"
strict = open_heat.solve(**dict(job,lines=[dict(second,rtol=1e-16)]))
assert strict["thermal_resolved"] and strict["status"]=="unresolved"
for bad in [dict(links=[]),dict(valid_K=[299,300.01]),dict(receiver_start=3)]:
    try:
        open_heat.solve(**dict(job,**bad))
    except ValueError:
        continue
    raise AssertionError(bad)
