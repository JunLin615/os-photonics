"""Average temperature sees depth lost by a centroid-preserving sheet."""
import json
from os_photonics import solve
from os_physics import solve as thermal

L = 40e-9
area = 2*L**2
k = 1.
ambient = 300.
device = dict(task="cubewave",wavelength_nm=532,pitch_nm=40,
              cells=[dict(ijk=[i,0,0],n=[1.8,.02]) for i in range(2)])
case = dict(task="voxelheat",device=device,source="synthetic uniform slab",
            irradiance_W_m2=1e6,origin_m=[0,0,0],sheet_z_m=0,
            axes_bench=[[1,0,0],[0,1,0],[0,0,1]])
result = solve(case)["result"]
assert result["status"] == "projected"
P = result["volume"]["total_W"]
sheet = sum(result["heat"]["power_W"])
assert abs(sheet/P-1)<1e-12
depth = result["projection"]["depth"]
assert depth["signed_W_m"]==0
bias = depth["second_W_m2"]/(2*k*area*L)
scale = P*L/(k*area)
assert abs(bias-scale/24)<1e-15


def response(watts):
    step = L/len(watts)
    grid = dict(frame='bench',origin_m=[-L/2]*3,shape=[1,1,len(watts)],spacing_m=[2*L,L,step],
                generation_W_m3=[p/(area*step) for p in watts],
                k_W_mK=k,faces={"z-":dict(temperature_K=ambient)})
    out = thermal(dict(kind="thermal",grid=grid))
    assert abs(sum(out["environment_W"])/P-1)<1e-5
    rise = [v-ambient for v in out["temperature_K"]]
    assert abs(rise[-1]-scale/2)<1e-9
    return sum(rise)/len(rise)


for n in (2,4,8,16):
    bulk = response([P/n]*n)
    surface = response([sheet/2 if i in (n//2-1,n//2) else 0 for i in range(n)])
    assert abs(surface-3*scale/8)<1e-9
    assert abs(bulk-scale*(1/3+1/(6*n*n)))<1e-9
    ratio = (surface-bulk)/bias
    assert abs(ratio-(1-4/n**2))<1e-4
    print(json.dumps(dict(depth_cells=n,absorbed_W=P,sheet_mean_K=surface,
                          bulk_mean_K=bulk,continuum_bias_K=bias,bias_fraction=ratio)))
