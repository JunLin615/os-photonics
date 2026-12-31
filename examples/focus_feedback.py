"""Synthetic two-line heating on a one-cell OS Physics grid."""
from os_photonics.cubepolar import build, steady_focus

pupil = dict(source="synthetic",power_W=.001,na=1.4,inner_na=.8,origin_xy_nm=[9,15])
receive = dict(source="synthetic",reference_sqrt_W=[1e-4,0],phase_rad=[0,1])
objective = dict(na=1.4,inner_na=.8,analyzer=[1,0,0],receive=receive)
support = dict(n=1.5,gap_nm=0,feedback_rtol=1e-11,glass_pupil=pupil,collection=objective)
case = dict(task="array_patch",source="synthetic",periods=[1,1],
            indices=[[[1.4,.04]]],pixel_nm=30,support=support)
packet = build(case,wavelengths_nm=[532,550])
exposures = [dict(weight=.5,wavelength_nm=w,ensemble=[[1,[.6,0],[0,.8]]]) for w in (532,550)]
thermal = dict(source="synthetic",origin_m=[0,0,0],axes_bench=[[0,1,0],[-1,0,0],[0,0,1]],
               local_conversion=dict(source="synthetic",layer_fractions=[.5]))
grid = dict(frame="bench",shape=[1,1,1],origin_m=[-15e-9,-15e-9,0],spacing_m=[30e-9]*3,
            k_W_mK=1,faces={"z-":dict(temperature_K=300)})
data = dict(packet=packet,exposures=exposures,optical=thermal,grid=grid,
            source="synthetic",reference_K=300,valid_K=[290,320],slopes_per_K=[[.001,.0002]],
            max_steps=8,tolerance_K=1e-6,power_tolerance_W=1e-13)
result = steady_focus(**data)
assert result["status"]=="converged",result["status"]
first,last = result["history"][0],result["history"][-1]
assert last["absorbed_W"]>first["absorbed_W"]
assert abs(last["absorbed_W"]-2*last["heat_W"])<1e-18
# One cold face at half a cell from the unknown, other faces insulated.
temperature, = result["thermal"]["temperature_K"]
assert abs(temperature-300-last["heat_W"]/(2*30e-9))<1e-9
assert result["reading"]["channels"][0]["status"]=="computed"
print(first,last,temperature,result["reading"]["channels"][0]["covered_contribution"]["signal_W"])
assert steady_focus(**dict(data,max_steps=1))["status"]=="unresolved"
