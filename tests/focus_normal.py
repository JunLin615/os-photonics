"""Check normal series resistance, parallel stripes and Physics temperature rise."""
from os_photonics.focus_membrane import thermal_grid
from os_physics import solve
import numpy as np

def material(k):
    return dict(k_W_mK=dict(source="synthetic",csv_text=f"T_K,k_W_mK\n290,{k}\n400,{k}\n"))
grid = dict(frame="bench",shape=[1,1,2],origin_m=[0,0,-100e-9],
            spacing_m=[100e-9]*3,faces={"z-":dict(temperature_K=300)})
args = dict(grid=grid,support_layers=[dict(thickness_nm=40)],materials=dict(film=4,fill=1),
            layer_names=["film"],background="fill",series_z=True,mix_cells=True)
args["materials"] = {k:material(v) for k,v in args["materials"].items()}
def check(args,kz,kx):
    mesh = thermal_grid(**args)
    table = mesh["materials"]["mixed_0"]["k_W_mK"]["csv_text"]
    np.testing.assert_allclose(list(map(float,table.splitlines()[1].split(",")[1:])),[kx,kx,kz])
    r = solve(dict(kind="thermal",grid=dict(mesh,generation_W_m3=[0,1e14])))
    print(kz,r["temperature_K"])
    np.testing.assert_allclose(r["temperature_K"],[300+.5/kz,300+1/kz+.5],atol=1e-9,rtol=0)
check(args,1/(.4/4+.6),2.2)
# A backing column over a full-area base. Parallel paths differ in their series lengths.
check(dict(args,voxel_backing=dict(layers=1,pitch_nm=40,shape_xy=[1,1],origin_xy_nm=[20,20]),
           support_layers=[dict(thickness_nm=40),dict(thickness_nm=60)],layer_names=["film","fill"]),
      .16/(.4/4+.6)+.84,1+.16*.4*3)

# Reverse two equal-thickness materials around a point heater. Both full-cell
# conductivities are identical, but the heat division must reverse.
for order in (["fill","film"],["film","fill"]):
    bench = dict(grid,origin_m=[0,0,-200e-9],shape=[1,1,3],
                 faces={"z-":dict(temperature_K=300),"z+":dict(temperature_K=310)},
                 contacts=[[1,0,2e-8]])
    request = dict(args,grid=bench,half_z=True,layer_names=order,
                   support_layers=[dict(thickness_nm=50)]*2)
    mesh = thermal_grid(**request)
    r = solve(dict(kind="thermal",grid=dict(mesh,generation_W_m3=[0,1e14,0])))
    ktop,kbottom = [args["materials"][name]["k_W_mK"]["csv_text"].splitlines()[1].split(",")[1]
                    for name in order]
    bottom,top = 120e-9+50e-9/float(kbottom),100e-9+50e-9/float(ktop)
    center = (1e7+300/bottom+310/top)/(1/bottom+1/top)
    expected = [300+(center-300)*50e-9/bottom,center,310+(center-310)*50e-9/top]
    print(mesh["contacts"],r["temperature_K"])
    np.testing.assert_allclose(r["temperature_K"],expected,atol=1e-9,rtol=0)
    assert bench["contacts"]==[[1,0,2e-8]]
with np.testing.assert_raises_regex(ValueError,"exterior half"):
    thermal_grid(**dict(args,half_z=True))
