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
